//! Globe: an orthographic Earth shaded by the Sun, with coastlines, the day/night terminator, the telescopes (lit
//! while the target is above their horizon), great-circle baselines between co-visible stations and the
//! sub-spacecraft point; next to it the selected station and the target's path across its sky.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use ratatui::buffer::Buffer;
use ratatui::layout::Rect;
use ratatui::style::{Color, Modifier, Style};
use ratatui::text::{Line, Span};
use ratatui::widgets::{Paragraph, Widget};

use crate::app::App;
use crate::draw::{Braille, Frame2, Marks, bayer, fit, panel, put, put_centered, stars};
use crate::math::{V3, add, cross, deg, dot, eng, lonlat, norm, sample, sample_angle, scale, sub, unit};
use crate::{coast, theme, ui};

pub fn view(app: &App, buf: &mut Buffer, area: Rect) {
    let (s, x, i) = (&app.scene, app.idx(), app.i());
    let (main, side) = ui::with_side(app, area, 40, 40);
    let below = (sample_angle(&s.target.sub_lon, x), sample(&s.target.sub_lat, x));
    let sun = lonlat(sample_angle(&s.earth.sun_lon, x), sample(&s.earth.sun_lat, x));
    let code = &s.target.code;
    let (title, lon0, lat0) = match app.zoom() {
        0 => (format!("the Earth as {code} sees it"), below.0, below.1),
        1 => ("centered on the selected station".into(), s.stations[app.sel].lon, s.stations[app.sel].lat),
        _ => ("from above the north pole".into(), below.0 + PI, FRAC_PI_2),
    };
    let inner = panel(buf, main, format!(" globe · {title} "));
    stars(buf, inner, app.anim);
    let mut c = Braille::new(inner);
    let (w, h) = c.size();
    let o = Ortho::new(lon0, lat0, w / 2.0, h / 2.0, (w.min(h) / 2.0 - 3.0).max(4.0));
    let project = |p: V3| o.project(p);
    earth(&mut c, &o, Some(sun));

    // Baselines between co-visible stations as great-circle arcs: those of the selected station, all, or none.
    let n_rx = s.n_rx();
    let unit_of = |j: usize| lonlat(s.stations[j].lon, s.stations[j].lat);
    let on = |j: usize| s.station_series[j].visible[i];
    let arc = |c: &mut Braille, j: usize, k: usize, color: Color, prio: u8, dash: usize| {
        o.arc(c, unit_of(j), unit_of(k), color, prio, dash);
    };
    let mut covisible = 0;
    for j in 0..n_rx {
        for k in j + 1..n_rx {
            if on(j) && on(k) {
                covisible += 1;
                let mine = j == app.sel || k == app.sel;
                if app.mode() == 1 && !mine {
                    arc(&mut c, j, k, theme::lerp(theme::SIGNAL_DIM, theme::PANEL, 0.3), 4, 3);
                } else if app.mode() < 2 && mine {
                    arc(&mut c, j, k, theme::SIGNAL_DIM, 5, 2);
                }
            }
        }
    }
    if app.sel != app.reference {
        let live = on(app.sel) && on(app.reference);
        arc(
            &mut c,
            app.reference,
            app.sel,
            if live { theme::SIGNAL } else { theme::CARAMEL },
            6,
            if live { 1 } else { 3 },
        );
    }
    c.render(buf);

    // Markers and labels, most important first: labels avoid cells that are already taken.
    let mut marks = Marks::new(inner);
    let mut mark = |buf: &mut Buffer, p: V3, glyph: &str, style: Style, label: Option<(&str, Style)>| {
        if let Some((px, py)) = project(p) {
            marks.mark(buf, (px / 2.0).floor() as i32, (py / 4.0).floor() as i32, glyph, style, label);
        }
    };
    let transmitting = s.uplink_at(app.t).map(|u| u.station);
    mark(buf, sun, "☼", theme::fg(theme::CREMA), Some(("Sun", theme::fg(theme::CREMA))));
    mark(buf, lonlat(below.0, below.1), "✦", theme::fg(theme::FOAM), Some((code, theme::strong())));
    mark(buf, unit_of(app.sel), "◉", theme::strong(), Some((&s.stations[app.sel].code, theme::strong())));
    mark(
        buf,
        unit_of(app.reference),
        "◉",
        theme::fg(theme::CREMA),
        Some((&s.stations[app.reference].code, theme::fg(theme::CREMA).add_modifier(Modifier::BOLD))),
    );
    for (j, st) in s.stations.iter().enumerate() {
        if st.uplink_only {
            let live = transmitting == Some(j);
            let style = if live { theme::fg(theme::SIGNAL).add_modifier(Modifier::BOLD) } else { theme::muted() };
            mark(buf, unit_of(j), if live { "▲" } else { "△" }, style, live.then_some((st.name.as_str(), style)));
        } else if on(j) {
            mark(buf, unit_of(j), "●", theme::fg(theme::CREMA), Some((&st.code, theme::text())));
        } else {
            mark(buf, unit_of(j), "○", theme::muted(), None);
        }
    }
    let legend = format!(" ● target up  ○ below limit  ▲ uplink  ✦ sub-{code} point  ☼ sub-solar point ");
    if usize::from(inner.width) > legend.chars().count() {
        put(buf, inner, 0, i32::from(inner.height) - 1, &legend, theme::muted());
    }

    if side.width > 0 {
        let inner = panel(buf, side, " station ");
        let (st, ss) = (&s.stations[app.sel], &s.station_series[app.sel]);
        let kv = |k: &str, v: String| {
            Line::from(vec![Span::styled(format!(" {k:<10}"), theme::label()), Span::styled(v, theme::text())])
        };
        let state = if ss.visible[i] {
            Span::styled("target up", theme::fg(theme::GOOD))
        } else if s.target.occulted[i] && ss.el[i] > st.min_el {
            Span::styled(format!("occulted by {}", s.bodies[s.target.center].name), theme::fg(theme::HOT))
        } else {
            Span::styled("target below the limit", theme::muted())
        };
        let mut lines = vec![
            Line::from(vec![
                Span::styled(format!(" {} ", st.code), theme::strong()),
                Span::styled(st.name.clone(), theme::fg(theme::CREMA)),
            ]),
            Line::styled(format!(" {}", fit(&st.origin, inner.width.saturating_sub(2) as usize)), theme::muted()),
            kv("position", format!("{:.2}°, {:.2}°, {:.0} m", st.lat.to_degrees(), st.lon.to_degrees(), st.height)),
            kv("az / el", format!("{} / {}", deg(sample_angle(&ss.az, x)), deg(sample(&ss.el, x)))),
            Line::from(vec![Span::styled(" state     ", theme::label()), state]),
        ];
        let shift = sample(&ss.doppler, x);
        if shift.is_finite() {
            lines.push(kv("Doppler", format!("{shift:+.3} Hz")));
        }
        if let Some((b, flip)) = s.baseline(app.reference, app.sel) {
            let bl = &s.baselines[b];
            let length = norm(sub(st.xyz, s.stations[app.reference].xyz));
            let sign = if flip { -1.0 } else { 1.0 };
            lines.push(kv(
                &format!("to {}", s.stations[app.reference].code),
                format!("{:.0} km, {}", length / 1e3, eng(sign * sample(&bl.delay, x), "s")),
            ));
        }
        lines.extend(ui::legacy_line(app, 10));
        let shown = ["of the selected station", "all co-visible", "hidden"][app.mode().min(2)];
        lines.extend([Line::raw(""), kv("baselines", format!("{covisible} co-visible")), kv("arcs", shown.into())]);
        // The local sky takes the lower part of a tall panel; the elevation bars get what is left in between.
        let dial = if inner.height >= 30 { (inner.width / 2 + 1).min(inner.height - 18) } else { 0 };
        let room = (inner.height as usize).saturating_sub(lines.len() + 1 + dial as usize);
        lines.extend(ui::target_up(app, inner.width, room));
        Paragraph::new(lines).render(inner, buf);
        if dial > 0 {
            sky(app, buf, Rect { y: inner.bottom() - dial, height: dial, ..inner });
        }
    }
}

/// Orthographic projection of the unit sphere about (`lon0`, `lat0`) onto a Braille canvas: `c0` toward the viewer,
/// `east` right, `north` up; the sphere is `r` dots in radius about dot (`ox`, `oy`).
pub struct Ortho {
    pub c0: V3,
    pub east: V3,
    pub north: V3,
    pub ox: f64,
    pub oy: f64,
    pub r: f64,
}

impl Ortho {
    pub fn new(lon0: f64, lat0: f64, ox: f64, oy: f64, r: f64) -> Ortho {
        let c0 = lonlat(lon0, lat0);
        let east = [-lon0.sin(), lon0.cos(), 0.0];
        Ortho { c0, east, north: cross(c0, east), ox, oy, r }
    }
    /// Dot of a point of the near side; `None` on the far side.
    pub fn project(&self, p: V3) -> Option<(f64, f64)> {
        (dot(p, self.c0) > 0.0).then(|| (self.ox + self.r * dot(p, self.east), self.oy - self.r * dot(p, self.north)))
    }
    /// The great-circle arc between two unit vectors, where it is on the near side.
    pub fn arc(&self, c: &mut Braille, p: V3, q: V3, color: Color, prio: u8, dash: usize) {
        let angle = dot(p, q).clamp(-1.0, 1.0).acos();
        let steps = ((angle * self.r).ceil() as usize).max(2);
        for m in (0..=steps).step_by(dash) {
            let f = m as f64 / steps as f64;
            // Spherical interpolation.
            let v = add(scale(p, ((1.0 - f) * angle).sin()), scale(q, (f * angle).sin()));
            if let Some((px, py)) = self.project(unit(v)) {
                c.dot(px, py, color, prio);
            }
        }
    }
}

/// The Earth under projection `o`: the surface dithered to the sunlight it gets (the sub-solar point `sun` as an
/// Earth-fixed unit vector), the terminator, a graticule, the limb and the coastlines. Without a Sun the whole
/// disk is in even light and there is no terminator.
pub fn earth(c: &mut Braille, o: &Ortho, sun: Option<V3>) {
    let (ox, oy, r, c0, east, north) = (o.ox, o.oy, o.r, o.c0, o.east, o.north);
    let project = |p: V3| o.project(p);
    // The surface, dithered to the sunlight it gets: land warm and dense by day and a ghost at night, the sea a
    // thin cool wash by day (on globes big enough to carry it) and empty at night, with five degrees of twilight
    // either side of the terminator.
    let night_land = theme::lerp(theme::ROAST, theme::MUTED, 0.25);
    let sea = theme::lerp(theme::PANEL, theme::SIGNAL_DIM, 0.55);
    let wash = if r >= 40.0 { 1.0 } else { 0.0 };
    c.shade(ox, oy, r, 0, |dx, dy| {
        let (px, py) = (dx / r, -dy / r);
        let p = add(add(scale(east, px), scale(north, py)), scale(c0, (1.0 - px * px - py * py).max(0.0).sqrt()));
        let (noon, lit) = match sun {
            Some(sun) => (dot(p, sun).max(0.0), ((dot(p, sun) + 0.09) / 0.18).clamp(0.0, 1.0)),
            None => (0.5, 1.0),
        };
        let threshold = bayer(dx.floor() as i64, dy.floor() as i64);
        if coast::is_land(p) {
            let day_land = theme::lerp(theme::ROAST, theme::CARAMEL, 0.2 + 0.8 * noon);
            (0.16 + lit * (0.17 + 0.4 * noon) > threshold).then(|| theme::lerp(night_land, day_land, lit))
        } else {
            (wash * lit * (0.05 + 0.13 * noon) > threshold).then_some(sea)
        }
    });
    // The terminator: a dashed great circle.
    if let Some(sun) = sun {
        let a = unit(cross(sun, [0.3, 0.5, 0.8]));
        let b = cross(sun, a);
        for k in 0..720 {
            let t = f64::from(k) / 720.0 * TAU;
            if let Some((px, py)) = project(add(scale(a, t.cos()), scale(b, t.sin()))).filter(|_| k % 3 != 2) {
                c.dot(px, py, theme::CARAMEL, 2);
            }
        }
    }
    // Graticule every 30 degrees, where the globe is big enough to carry it.
    if r >= 40.0 {
        let grid = theme::lerp(theme::PANEL, theme::BORDER, 0.8);
        for k in 0..12 {
            for m in -44..=44 {
                if let Some((px, py)) = project(lonlat(f64::from(k * 30).to_radians(), f64::from(m * 2).to_radians())) {
                    c.dot(px, py, grid, 1);
                }
            }
        }
        for lat in [-60.0_f64, -30.0, 0.0, 30.0, 60.0] {
            for m in 0..180 {
                if let Some((px, py)) = project(lonlat(f64::from(m * 2).to_radians(), lat.to_radians())) {
                    c.dot(px, py, grid, 1);
                }
            }
        }
    }
    // The limb, with a hint of atmosphere.
    c.circle(ox, oy, r + 1.0, theme::SIGNAL_DIM, 2, 1);
    c.circle(ox, oy, r + 2.6, theme::lerp(theme::SIGNAL_DIM, theme::PANEL, 0.6), 1, 2);
    // Coastlines, brighter in daylight.
    for ring in coast::rings() {
        for seg in ring.windows(2) {
            if dot(seg[0], seg[1]) < 0.94 {
                continue; // the chain jumps to another landmass
            }
            if let (Some(p), Some(q)) = (project(seg[0]), project(seg[1])) {
                let day = sun.is_none_or(|sun| dot(unit(add(seg[0], seg[1])), sun) > 0.0);
                c.line(p.0, p.1, q.0, q.1, if day { theme::CREMA } else { theme::MUTED }, 3, 1);
            }
        }
    }
}

/// The target's path across the sky of the selected station: zenith in the center, horizon on the rim, north up
/// and east right as on a compass. The path is bright while the station can see the target.
fn sky(app: &App, buf: &mut Buffer, area: Rect) {
    let (s, x, j) = (&app.scene, app.idx(), app.sel);
    let (st, ss) = (&s.stations[j], &s.station_series[j]);
    put(buf, area, 1, 0, &format!("sky at {}", st.code), theme::label());
    let dial = Rect { y: area.y + 1, height: area.height.saturating_sub(1), ..area };
    let mut c = Braille::new(dial);
    let fr = Frame2::fit(&c, 0.0, 0.0, 1.12);
    let (ox, oy) = fr.to(0.0, 0.0);
    // Zenith distance in units of 90 degrees.
    let at = |az: f64, el: f64| {
        let z = 1.0 - el / FRAC_PI_2;
        (z * az.sin(), z * az.cos())
    };
    c.circle(ox, oy, fr.scale, theme::BORDER, 1, 1);
    for el in [30.0, 60.0] {
        c.circle(ox, oy, (1.0 - el / 90.0) * fr.scale, theme::BORDER, 0, 4);
    }
    c.circle(ox, oy, (1.0 - st.min_el / FRAC_PI_2) * fr.scale, theme::ROAST, 1, 2);
    let mut prev: Option<(f64, f64)> = None;
    for k in 0..s.time.n {
        if ss.el[k] <= 0.0 {
            prev = None;
            continue;
        }
        let (wx, wy) = at(ss.az[k], ss.el[k]);
        let p = fr.to(wx, wy);
        let q = prev.unwrap_or(p);
        let (color, prio) = if ss.visible[k] { (theme::SIGNAL, 3) } else { (theme::SIGNAL_DIM, 2) };
        c.line(q.0, q.1, p.0, p.1, color, prio, 1);
        prev = Some(p);
    }
    c.render(buf);
    let (cx, cy) = fr.cell(0.0, 0.0);
    let reach = (fr.scale / 2.0) as i32;
    put(buf, dial, cx, 0, "N", theme::muted());
    put(buf, dial, cx, i32::from(dial.height) - 1, "S", theme::muted());
    put(buf, dial, cx + reach + 1, cy, "E", theme::muted());
    put(buf, dial, cx - reach - 1, cy, "W", theme::muted());
    let (az, el) = (sample_angle(&ss.az, x), sample(&ss.el, x));
    if el > 0.0 {
        let (wx, wy) = at(az, el);
        let (mx, my) = fr.cell(wx, wy);
        put(buf, dial, mx, my, "✦", theme::strong());
    } else {
        put_centered(buf, dial, cx, cy, "below the horizon", theme::muted());
    }
}
