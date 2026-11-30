//! Orrery: where everything is, at three scales. Light pulses run Earth -> spacecraft -> Earth at the true light
//! time (in simulated time), so at x300 a pulse needs a little over two seconds to cover 700 light-seconds.

use ratatui::buffer::Buffer;
use ratatui::layout::Rect;
use ratatui::style::{Color, Modifier, Style};
use ratatui::text::{Line, Span};
use ratatui::widgets::{Paragraph, Widget};

use crate::app::App;
use crate::draw::{Braille, Curve, Frame2, Marks, bayer, chart, panel, put, stars};
use crate::math::{AU, C, V3, cross, dot, norm, sample, sample3, scale, sub, unit, utc_string};
use crate::scene::BodyKind;
use crate::{theme, ui};

/// Pulses in flight per leg.
const PULSES: f64 = 4.0;

type Labels = Vec<(i32, i32, String, Style)>;

/// A light pulse at fraction `f` of the way from dot `a` to dot `b`, shifted sideways by `lane` dots: a white head
/// and a tail of `color` that fades out behind it.
fn pulse(c: &mut Braille, a: (f64, f64), b: (f64, f64), f: f64, lane: f64, color: Color) {
    const TAIL: u8 = 14;
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let len = dx.hypot(dy).max(1e-9);
    let (ux, uy) = (dx / len, dy / len);
    for k in (0..TAIL).rev() {
        let d = f * len - f64::from(k);
        if d >= 0.0 {
            let shade = if k < 2 {
                theme::FOAM
            } else {
                theme::lerp(color, theme::PANEL, 0.75 * f64::from(k) / f64::from(TAIL))
            };
            c.dot(a.0 + ux * d - uy * lane, a.1 + uy * d + ux * lane, shade, 5 + (TAIL - k) / 4);
        }
    }
}

pub(crate) fn body_color(name: &str) -> Color {
    match name {
        "Earth" => theme::SIGNAL,
        "Mars" => theme::MARS,
        "Venus" => theme::CREMA,
        "Sun" => theme::FOAM,
        _ => theme::MUTED,
    }
}

pub fn view(app: &App, buf: &mut Buffer, area: Rect) {
    let (s, x, zoom) = (&app.scene, app.idx(), app.zoom());
    let (main, side) = ui::with_side(app, area, 38, 70);
    let (code, center) = (&s.target.code, &s.bodies[s.target.center]);
    // a spacecraft in cruise has no planet to show: its second view is the solar system again
    let zoom = if zoom == 1 && s.target.center == 0 { 0 } else { zoom };
    let names = [
        "inner solar system, from the ecliptic north".to_string(),
        format!("{} system, as seen from Earth", center.name),
        "Earth and Moon, from the ecliptic north".to_string(),
    ];
    let inner = panel(buf, main, format!(" orrery · {} ", names[zoom.min(2)]));
    stars(buf, inner, app.anim);
    let mut c = Braille::new(inner);
    let mut labels: Labels = vec![];
    let drawn = match zoom {
        0 => solar(app, &mut c, &mut labels),
        1 => system(app, &mut c, &mut labels),
        _ => earth_moon(app, &mut c, &mut labels),
    };
    c.render(buf);
    // Later labels are the more important ones: place them first so that they win collisions.
    let mut marks = Marks::new(inner);
    for (lx, ly, text, style) in labels.into_iter().rev() {
        marks.mark(buf, lx - 1, ly, "", style, Some((&text, style)));
    }
    if let Some((fr, length, label)) = drawn {
        let cells = ((length * fr.scale / 2.0).round() as usize).clamp(2, inner.width.saturating_sub(4) as usize);
        let bar = format!(" ├{}┤ ", "─".repeat(cells - 2));
        put(buf, inner, 0, i32::from(inner.height) - 1, &bar, theme::fg(theme::CREMA));
        put(buf, inner, cells as i32 + 2, i32::from(inner.height) - 1, &format!("{label} "), theme::muted());
    }

    if side.width > 0 {
        let inner = panel(buf, side, " light ");
        let tg = &s.target;
        let kv = |k: &str, v: String| {
            Line::from(vec![Span::styled(format!(" {k:<11}"), theme::label()), Span::styled(v, theme::text())])
        };
        let lt = sample(&tg.light_time, x);
        let clock = |t: f64| utc_string(s.time.epoch_unix + t)[11..].to_string();
        let up = s
            .uplink_at(app.t)
            .map_or("none now".into(), |u| format!("{:.1} MHz, {}", u.freq / 1e6, s.stations[u.station].name));
        let mut lines = vec![
            kv(&format!("Earth–{code}"), format!("{:.5} au", sample(&tg.range, x) / AU)),
            kv("one-way", format!("{:.1} s = {:.2} min", lt, lt / 60.0)),
            kv("two-way", format!("{:.1} s = {:.2} min", 2.0 * lt, lt / 30.0)),
            kv("range rate", format!("{:+.3} km/s", sample(&tg.range_rate, x) / 1e3)),
        ];
        if let Some(e) = s.body("Earth") {
            let (pe, pm) = (sample3(&s.bodies[e].pos, x), sample3(&tg.pos, x));
            let elong = (dot(unit(scale(pe, -1.0)), unit(sub(pm, pe)))).acos().to_degrees();
            lines.extend([
                kv("Sun–Earth", format!("{:.4} au", norm(pe) / AU)),
                kv(&format!("Sun–{code}"), format!("{:.4} au", norm(pm) / AU)),
                kv("elongation", format!("{elong:.1}° from the Sun")),
            ]);
        }
        lines.extend([
            Line::raw(""),
            Line::styled(" a pulse transmitted now", theme::muted()),
            kv("leaves", format!("{} UTC", clock(app.t))),
            kv(&format!("at {code}"), format!("{} UTC", clock(app.t + lt))),
            kv("returns", format!("{} UTC", clock(app.t + 2.0 * lt))),
            Line::raw(""),
            Line::from(vec![
                Span::styled(" ━ ", theme::fg(theme::SIGNAL)),
                Span::styled(format!("uplink   {up}"), theme::text()),
            ]),
            Line::from(vec![
                Span::styled(" ━ ", theme::fg(theme::CREMA)),
                Span::styled(format!("downlink {:.1} MHz", s.meta.downlink_freq / 1e6), theme::text()),
            ]),
        ]);
        // With room to spare: what the orbit does to the link, over the whole window.
        let mut top = inner.y + lines.len() as u16 + 1;
        Paragraph::new(lines).render(inner, buf);
        let mut strip = |title: &str, y: &[f64], color: Color, unit: &str| {
            let rows = (inner.bottom().saturating_sub(top) / 2).min(14);
            if rows >= 6 {
                put(buf, inner, 1, i32::from(top - inner.y), title, theme::label());
                let rect = Rect { y: top + 1, height: rows - 2, ..inner };
                chart(buf, rect, &s.time, &[Curve { y, live: None, color }], app.window(None), x, unit);
                top += rows;
            }
        };
        let rate: Vec<f64> = tg.range_rate.iter().map(|v| v / 1e3).collect();
        strip("range rate [km/s]", &rate, theme::SIGNAL, "");
        if let Some(moon) = s.moons().next() {
            let gap: Vec<f64> = moon.pos.iter().zip(&tg.pos).map(|(a, b)| norm(sub(*a, *b))).collect();
            strip(&format!("{code}–{} distance", moon.name), &gap, theme::CREMA, "m");
        }
    }
}

/// Phase in [0, 1) of the pulse train: one pulse leaves every `light_time / PULSES` simulated seconds.
fn pulse_phase(app: &App) -> f64 {
    let lt = sample(&app.scene.target.light_time, app.idx()).max(1.0);
    (app.t / (lt / PULSES)).fract()
}

fn solar(app: &App, c: &mut Braille, labels: &mut Labels) -> Option<(Frame2, f64, String)> {
    let (s, x) = (&app.scene, app.idx());
    let fr = Frame2::fit(c, 0.0, 0.0, 1.78 * AU);
    let orbits = app.mode() == 0;
    for b in &s.bodies {
        let p = sample3(&b.pos, x);
        let (px, py) = fr.to(p[0], p[1]);
        let (lx, ly) = fr.cell(p[0], p[1]);
        match b.kind {
            BodyKind::Star => {
                // A white-hot core in a corona that thins out with distance (white noise: no dither pattern).
                c.shade(px, py, 9.0, 5, |dx, dy| {
                    let d = dx.hypot(dy);
                    let noise = ((dx.floor() * 12.9898 + dy.floor() * 78.233).sin() * 43_758.545).rem_euclid(1.0);
                    (d < 3.0 || (1.0 - (d - 3.0) / 6.0).powi(2) > noise)
                        .then(|| theme::ramp(&[theme::FOAM, theme::CREMA, theme::CARAMEL, theme::ROAST], d / 9.0))
                });
                labels.push((lx + 4, ly, b.name.clone(), theme::fg(theme::CREMA)));
            }
            BodyKind::Planet => {
                if orbits {
                    // The two ends of the link get orbits in their own colour.
                    let link = b.name == "Earth" || s.bodies[s.target.center].name == b.name;
                    let (color, dash) = match link {
                        true => (theme::lerp(body_color(&b.name), theme::PANEL, 0.55), 1),
                        false => (theme::BORDER, 2),
                    };
                    for w in b.orbit.windows(2) {
                        let (a, z) = (fr.to(w[0][0], w[0][1]), fr.to(w[1][0], w[1][1]));
                        c.line(a.0, a.1, z.0, z.1, color, 1, dash);
                    }
                }
                c.disc(px, py, 1.8, body_color(&b.name), 7, |_, _| true);
                let name = match s.bodies[s.target.center].name == b.name {
                    true => format!("{} + {}", b.name, s.target.code),
                    false => b.name.clone(),
                };
                labels.push((lx + 2, ly, name, theme::fg(body_color(&b.name)).add_modifier(Modifier::BOLD)));
            }
            BodyKind::Moon => {}
        }
    }
    // The link and the pulses on it: uplink in one lane, downlink in the other.
    let e = sample3(&s.bodies[s.body("Earth")?].pos, x);
    let m = sample3(&s.target.pos, x);
    let (a, b) = (fr.to(e[0], e[1]), fr.to(m[0], m[1]));
    c.line(a.0, a.1, b.0, b.1, theme::SIGNAL_DIM, 2, 3);
    let phase = pulse_phase(app);
    for j in 0..PULSES as usize {
        pulse(c, a, b, (phase + j as f64) / PULSES, 1.6, theme::SIGNAL);
        pulse(c, b, a, (phase + j as f64) / PULSES, 1.6, theme::CREMA);
    }
    Some((fr, 0.5 * AU, format!("0.5 au = {:.2} light-min", 0.5 * AU / C / 60.0)))
}

/// The planet the spacecraft orbits, its moons and the spacecraft, on the plane of the sky.
fn system(app: &App, c: &mut Braille, labels: &mut Labels) -> Option<(Frame2, f64, String)> {
    let (s, x, tg) = (&app.scene, app.idx(), &app.scene.target);
    let center = &s.bodies[tg.center];
    let code = &tg.code;
    let cpos = sample3(&center.pos, x);
    let earth = sample3(&s.bodies[s.body("Earth")?].pos, x);
    // Sky-plane basis of an observer on the Earth: `los` away from us, ecliptic north up, east to the left.
    let los = unit(sub(cpos, earth));
    let up = unit(sub([0.0, 0.0, 1.0], scale(los, los[2])));
    let right = cross(los, up);
    let proj = |p: V3| (dot(p, right), dot(p, up), dot(p, los));
    let r = center.radius;
    let hidden = |p: (f64, f64, f64)| p.2 > 0.0 && p.0.hypot(p.1) < r;
    // the frame holds the whole orbit of the spacecraft
    let reach = tg.orbit.iter().chain(&tg.pos_centric).map(|p| norm(*p)).fold(2.0 * r, f64::max);
    let fr = Frame2::fit(c, 0.0, 0.0, 1.15 * reach);
    let (ox, oy) = fr.to(0.0, 0.0);
    let tint = body_color(&center.name);

    // The disc, dithered to the sunlight it gets, so that it shows its phase and reads as a sphere.
    let sun = proj(unit(scale(cpos, -1.0)));
    c.shade(ox, oy, r * fr.scale, 3, |dx, dy| {
        let (wx, wy) = (dx / fr.scale / r, -dy / fr.scale / r);
        let wz = -(1.0 - wx * wx - wy * wy).max(0.0).sqrt();
        let light = (wx * sun.0 + wy * sun.1 + wz * sun.2).max(0.0);
        (0.06 + 0.8 * light > bayer(dx.floor() as i64, dy.floor() as i64))
            .then(|| theme::lerp(theme::ROAST, tint, (0.25 + light).min(1.0)))
    });
    c.circle(ox, oy, r * fr.scale, theme::lerp(tint, theme::PANEL, 0.3), 3, 1);
    // The label sits off the upper-left limb, clear of the equatorial moons and the polar orbit.
    let (lx, ly) = fr.cell(-0.8 * r, 0.8 * r);
    labels.push((
        lx - center.name.chars().count() as i32,
        ly,
        center.name.clone(),
        theme::fg(tint).add_modifier(Modifier::BOLD),
    ));

    let path = |c: &mut Braille, pts: &[V3], near: Color, far: Color, prio: u8| {
        for w in pts.windows(2) {
            let (a, b) = (proj(w[0]), proj(w[1]));
            if hidden(a) || hidden(b) {
                continue;
            }
            let (pa, pb) = (fr.to(a.0, a.1), fr.to(b.0, b.1));
            let behind = a.2 + b.2 > 0.0;
            c.line(pa.0, pa.1, pb.0, pb.1, if behind { far } else { near }, prio, if behind { 2 } else { 1 });
        }
    };
    if app.mode() == 0 {
        for b in s.bodies.iter().filter(|b| b.parent == Some(tg.center)) {
            path(c, &b.orbit, theme::CARAMEL, theme::ROAST, 1);
        }
        path(c, &tg.orbit, theme::SIGNAL_DIM, theme::lerp(theme::SIGNAL_DIM, theme::PANEL, 0.55), 2);
    }
    for b in s.bodies.iter().filter(|b| b.parent == Some(tg.center)) {
        let p = proj(sub(sample3(&b.pos, x), cpos));
        if !hidden(p) {
            let (px, py) = fr.to(p.0, p.1);
            c.disc(px, py, 1.6, theme::CREMA, 6, |_, _| true);
            let (lx, ly) = fr.cell(p.0, p.1);
            labels.push((lx + 2, ly, b.name.clone(), theme::fg(theme::CREMA)));
        }
    }
    // The spacecraft: a fading trail of the last 40 minutes, then the marker.
    for k in (1..=40).rev() {
        let p = proj(sample3(&tg.pos_centric, x - f64::from(k) * 60.0 / s.time.step));
        if !hidden(p) && x - f64::from(k) * 60.0 / s.time.step >= 0.0 {
            let (px, py) = fr.to(p.0, p.1);
            c.dot(px, py, theme::lerp(theme::FOAM, theme::SIGNAL_DIM, f64::from(k) / 40.0), 5);
        }
    }
    let p = proj(sample3(&tg.pos_centric, x));
    let (px, py) = fr.to(p.0, p.1);
    let (lx, ly) = fr.cell(p.0, p.1);
    if hidden(p) {
        labels.push((lx + 2, ly, format!("{code} occulted"), theme::fg(theme::HOT)));
    } else {
        // A ripple leaves the spacecraft whenever a pulse of the train arrives.
        c.circle(px, py, pulse_phase(app) * 0.13 * reach * fr.scale, theme::SIGNAL_DIM, 4, 3);
        c.disc(px, py, 2.0, theme::FOAM, 8, |_, _| true);
        // During the fly-by the two dots merge; say so.
        let near = s
            .bodies
            .iter()
            .filter(|b| b.parent == Some(tg.center))
            .find(|b| norm(sub(sub(sample3(&b.pos, x), cpos), sample3(&tg.pos_centric, x))) < 1.5e6);
        let (text, color) = match near {
            Some(b) => (format!("{code} × {} fly-by", b.name), theme::HOT),
            None => (code.clone(), theme::FOAM),
        };
        labels.push((lx + 2, ly, text, theme::fg(color).add_modifier(Modifier::BOLD)));
    }
    labels.push((1, 0, " N ↑  E ←   ⊙ Earth is behind you ".into(), theme::muted()));
    // a round scale bar of about a third of the frame
    let bar = [5.0, 2.0, 1.0].map(|m| m * 10_f64.powf((reach / 2.0).log10().floor()));
    let bar = bar.into_iter().find(|b| *b <= reach / 2.0).unwrap_or(bar[2]);
    Some((fr, bar, format!("{:.0} km", bar / 1e3)))
}

fn earth_moon(app: &App, c: &mut Braille, labels: &mut Labels) -> Option<(Frame2, f64, String)> {
    let (s, x) = (&app.scene, app.idx());
    let earth = &s.bodies[s.body("Earth")?];
    let e = sample3(&earth.pos, x);
    let fr = Frame2::fit(c, 0.0, 0.0, 4.3e8);
    let (ox, oy) = fr.to(0.0, 0.0);
    if let Some(moon) = s.body("Moon").map(|i| &s.bodies[i]) {
        if app.mode() == 0 {
            for w in moon.orbit.windows(2) {
                let (a, b) = (fr.to(w[0][0], w[0][1]), fr.to(w[1][0], w[1][1]));
                c.line(a.0, a.1, b.0, b.1, theme::BORDER, 1, 2);
            }
        }
        let p = sub(sample3(&moon.pos, x), e);
        let (px, py) = fr.to(p[0], p[1]);
        c.disc(px, py, 1.6, theme::FOAM, 6, |_, _| true);
        let (lx, ly) = fr.cell(p[0], p[1]);
        labels.push((lx + 2, ly, "Moon".into(), theme::fg(theme::FOAM)));
    }
    // Rays to the spacecraft and to the Sun, to the edge of the canvas.
    let reach = 4.0e8 * 2.2;
    let ray = |c: &mut Braille, dir: V3, color: Color, dash: usize| {
        let d = unit([dir[0], dir[1], 0.0]);
        let (bx, by) = fr.to(d[0] * reach, d[1] * reach);
        c.line(ox, oy, bx, by, color, 2, dash);
        fr.cell(d[0] * 2.6e8, d[1] * 2.6e8)
    };
    let to_sc = sub(sample3(&s.target.pos, x), e);
    let (lx, ly) = ray(c, scale(e, -1.0), theme::ROAST, 4);
    labels.push((lx + 1, ly, "to the Sun".into(), theme::fg(theme::CARAMEL)));
    let (lx, ly) = ray(c, to_sc, theme::SIGNAL_DIM, 3);
    let to = format!("to {}, {:.2} au", s.target.code, norm(to_sc) / AU);
    labels.push((lx + 1, ly + 1, to, theme::fg(theme::SIGNAL)));
    // Pulses in real time: light needs 1.28 s to the Moon's distance, whatever the simulation speed. The uplink
    // runs outward in one lane, the downlink inward in the other.
    let d = unit([to_sc[0], to_sc[1], 0.0]);
    let far = fr.to(d[0] * reach, d[1] * reach);
    let spacing = 0.5 * C;
    for j in 0..6 {
        let f = ((app.anim * C).rem_euclid(spacing) + f64::from(j) * spacing) / reach;
        if f < 1.0 {
            pulse(c, (ox, oy), far, f, 1.6, theme::SIGNAL);
            pulse(c, far, (ox, oy), f, 1.6, theme::CREMA);
        }
    }
    c.disc(ox, oy, 2.4, theme::SIGNAL, 7, |_, _| true);
    labels.push((
        fr.cell(0.0, 0.0).0 + 2,
        fr.cell(0.0, 0.0).1 - 1,
        "Earth".into(),
        theme::fg(theme::SIGNAL).add_modifier(Modifier::BOLD),
    ));
    labels.push((1, 0, " pulses in real time: 1.28 s to the Moon's distance ".into(), theme::muted()));
    Some((fr, 1e8, format!("100 000 km = {:.2} light-s", 1e8 / C)))
}
