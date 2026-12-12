//! Wavefront: why near-field VLBI needs its own delay model. Spherical wavefronts from the spacecraft sweep across
//! the Earth next to the plane wave of a quasar in the same direction; the telescopes light up as the front passes.
//!
//! The picture is a cut through the Earth's centre seen from the side: the source is up, east at the sub-spacecraft
//! point is right. At true scale a 1.4 au wavefront is flat to 1 part in 30 000, so the curvature is exaggerated by
//! moving the source closer; the numbers in the table are always the true ones from the scene.

use ratatui::buffer::Buffer;
use ratatui::layout::Rect;
use ratatui::style::Modifier;
use ratatui::text::{Line, Span};
use ratatui::widgets::{Paragraph, Widget, Wrap};

use crate::app::App;
use crate::draw::{Braille, Frame2, Marks, panel, put, put_centered, stars};
use crate::math::{AU, C, cross, dot, eng, lonlat, sample, sample_angle, unit};
use crate::scene::Scene;
use crate::{theme, ui};

/// Curvature exaggeration per zoom level.
const EXAGGERATION: [f64; 7] = [1.0, 100.0, 1000.0, 3000.0, 6000.0, 10_000.0, 20_000.0];
const R_EARTH: f64 = 6.371e6;
/// Front speed [Earth radii per wall-clock second]; every n-th front is a pulse that lights the stations.
const SPEED: f64 = 0.45;
const PULSE: i64 = 4;

pub fn view(app: &App, buf: &mut Buffer, area: Rect) {
    let (s, x) = (&app.scene, app.idx());
    let (main, side) = ui::with_side(app, area, if area.width >= 130 { 50 } else { 40 }, 40);
    let ex = EXAGGERATION[app.zoom().min(6)];
    let range = sample(&s.target.range, x) / R_EARTH;
    // Distance of the drawn source [Earth radii]; a source closer than that would sit inside the picture's Earth.
    let d = (range / ex).max(1.5);
    let (curved, plane) = (app.mode() != 2, app.mode() != 1);
    let what = ["curved and plane fronts", "curved fronts only", "plane fronts only"][app.mode().min(2)];
    let inner = panel(buf, main, format!(" wavefront · {what} "));
    stars(buf, inner, app.anim);
    let canvas = Rect { height: inner.height.saturating_sub(2), ..inner };
    let mut c = Braille::new(canvas);
    let fr = Frame2::fit(&c, 0.0, 0.28, 1.5);
    let (w, h) = c.size();
    // Fronts 0.3 Earth radii apart, but never closer than 11 dots on small canvases.
    let spacing = (11.0 / fr.scale).max(0.3);
    let world = |px: f64, py: f64| ((px - w / 2.0) / fr.scale, 0.28 - (py - h / 2.0) / fr.scale);
    let (x_max, y_top, y_bottom) = (world(w, 0.0).0, world(0.0, 0.0).1, world(0.0, h).1);

    // What a front does at a point: 2 = free space, 1 = over the hemisphere that sees the source, 0 = blocked.
    let reach = |qx: f64, qy: f64, dist: Option<f64>| -> u8 {
        let inside = qx * qx + qy * qy < 1.0;
        match dist {
            None => match (inside, qy > 0.0, qx.abs() < 1.0) {
                (true, lit, _) => u8::from(lit),
                (false, false, true) => 0,
                _ => 2,
            },
            Some(d) => {
                if inside {
                    return u8::from(qy > 1.0 / d);
                }
                // Does the ray from the source to the point cross the Earth first?
                let (dx, dy) = (qx, qy - d);
                let len = dx.hypot(dy);
                let t = d * -dy / len; // along-ray distance of the closest approach to the centre
                let miss = (d * d - t * t).max(0.0).sqrt();
                if t > 0.0 && t < len && miss < 1.0 { 0 } else { 2 }
            }
        }
    };

    // Fronts: integer n, on-axis height s_n = y_top + spacing - (anim * SPEED) + n * spacing, moving down.
    let travel = app.anim * SPEED;
    let n_first = ((travel - spacing) / spacing).floor() as i64;
    let fronts: Vec<(i64, f64)> = (0..64)
        .map(|k| n_first - k)
        .map(|n| (n, y_top + spacing - travel + n as f64 * spacing))
        .take_while(|(_, sy)| *sy > y_bottom - 1.0)
        .collect();
    for &(n, sy) in &fronts {
        let pulse = n.rem_euclid(PULSE) == 0;
        if plane {
            let (color, dim) = if pulse { (theme::CREMA, theme::ROAST) } else { (theme::MUTED, theme::BORDER) };
            for px in (0..w as usize).step_by(if curved { 3 } else { 1 }) {
                let (qx, _) = world(px as f64, 0.0);
                let (dx, dy) = fr.to(qx, sy);
                match reach(qx, sy, None) {
                    2 => c.dot(dx, dy, color, 2 + u8::from(pulse)),
                    1 => c.dot(dx, dy, dim, 1),
                    _ => {}
                }
            }
        }
        if curved {
            let rho = d - sy;
            if rho <= 0.0 {
                continue;
            }
            let (color, dim) = if pulse {
                (theme::FOAM, theme::SIGNAL_DIM)
            } else {
                (theme::SIGNAL, theme::lerp(theme::SIGNAL_DIM, theme::PANEL, 0.4))
            };
            let phi_max = (x_max * 1.05 / rho).min(1.0).asin();
            let steps = ((2.0 * phi_max * rho * fr.scale).ceil() as usize).clamp(2, 4000);
            for k in 0..=steps {
                let phi = -phi_max + 2.0 * phi_max * k as f64 / steps as f64;
                let (qx, qy) = (rho * phi.sin(), d - rho * phi.cos());
                let (dx, dy) = fr.to(qx, qy);
                match reach(qx, qy, Some(d)) {
                    2 => c.dot(dx, dy, color, 4 + u8::from(pulse)),
                    1 => c.dot(dx, dy, dim, 3),
                    _ => {}
                }
            }
        }
    }

    // The Earth: limb, and a dither on the side that cannot see the source.
    let (ox, oy) = fr.to(0.0, 0.0);
    let horizon = if curved { 1.0 / d } else { 0.0 };
    c.disc(ox, oy, fr.scale, theme::lerp(theme::PANEL, theme::ROAST, 0.6), 0, |dx, dy| {
        -dy / fr.scale < horizon && (dx.floor() as i64 + 2 * dy.floor() as i64).rem_euclid(5) == 0
    });
    c.circle(ox, oy, fr.scale, theme::CARAMEL, 6, 1);

    let site = |j: usize| site(s, x, j);
    // Height on the axis of the front that passes through a point: where the pulse must be to light it.
    let arrival = |p: (f64, f64)| if curved { d - p.0.hypot(p.1 - d) } else { p.1 };
    let glow = |p: (f64, f64)| {
        fronts
            .iter()
            .filter(|(n, sy)| n.rem_euclid(PULSE) == 0 && *sy <= arrival(p))
            .map(|(_, sy)| (-(arrival(p) - sy) / SPEED / 0.45).exp())
            .fold(0.0, f64::max)
    };
    let (pr, ps) = (site(app.reference), site(app.sel));
    // "Lit" in the picture means above the horizon of the drawn (exaggerated) geometry.
    let lit = |j: usize| site(j).1 > horizon;
    let bracket = lit(app.reference) && lit(app.sel) && app.reference != app.sel;
    if bracket {
        // The baseline, and the extra path c*tau along the source direction.
        let (a, b) = (fr.to(pr.0, pr.1), fr.to(ps.0, ps.1));
        c.line(a.0, a.1, b.0, b.1, theme::CARAMEL, 7, 1);
        let corner = fr.to(ps.0, pr.1);
        c.line(b.0, b.1, corner.0, corner.1, theme::HOT, 7, 2);
        c.line(a.0, a.1, corner.0, corner.1, theme::BORDER, 6, 3);
    }
    c.render(buf);
    let mut marks = Marks::new(canvas);
    if bracket {
        let (cx, cy) = fr.cell(ps.0, (pr.1 + ps.1) / 2.0);
        marks.mark(buf, cx + 1, cy, "c", theme::fg(theme::HOT), Some(("·τ", theme::fg(theme::HOT))));
    }
    // Selected and reference first so that their labels win; then by brightness.
    let mut order: Vec<usize> = (0..s.n_rx()).collect();
    order.sort_by_key(|&j| (j != app.sel, j != app.reference));
    for j in order {
        let p = site(j);
        let (cx, cy) = fr.cell(p.0, p.1);
        if !lit(j) {
            marks.mark(buf, cx, cy, "·", theme::muted(), None);
            continue;
        }
        let g = glow(p);
        let chosen = j == app.sel || j == app.reference;
        let dot = theme::fg(theme::lerp(theme::CARAMEL, theme::FOAM, g)).add_modifier(Modifier::BOLD);
        let label = if chosen { theme::strong() } else { theme::fg(theme::lerp(theme::MUTED, theme::FOAM, g)) };
        marks.mark(buf, cx, cy, "●", dot, Some((&s.stations[j].code, label)));
    }
    // The source, if it fits; otherwise say where it is.
    let (sx, sy) = fr.cell(0.0, d);
    let roomy = canvas.width >= 70;
    if sy >= 1 {
        put(buf, canvas, sx, sy, "✦", theme::strong());
        put(buf, canvas, sx + 2, sy, &s.target.name, theme::fg(theme::SIGNAL));
    } else {
        let note = if roomy {
            format!("↑ {}, drawn {d:.digits$} Earth radii away", s.target.name, digits = usize::from(d < 100.0))
        } else {
            format!("↑ {}, drawn at {d:.1} R⊕", s.target.code)
        };
        put_centered(buf, canvas, i32::from(canvas.width) / 2, 0, &note, theme::fg(theme::SIGNAL));
    }
    if roomy {
        if plane {
            put(buf, canvas, 1, i32::from(canvas.height) - 1, "· · plane wave of a quasar", theme::fg(theme::MUTED));
        }
        if curved {
            let tag = "━━ spherical wave of the spacecraft";
            put(
                buf,
                canvas,
                i32::from(canvas.width) - tag.chars().count() as i32 - 1,
                i32::from(canvas.height) - 1,
                tag,
                theme::fg(theme::SIGNAL),
            );
        }
    }

    // The exaggeration slider.
    let row = i32::from(inner.height) - 1;
    let label = format!(" curvature ×{ex:<6} ");
    let mut cx = put(buf, inner, 0, row, &label, theme::label()) as i32;
    for (z, _) in EXAGGERATION.iter().enumerate() {
        let (glyph, style) = if z == app.zoom() {
            ("●", theme::fg(theme::FOAM))
        } else if z < app.zoom() {
            ("━", theme::fg(theme::CARAMEL))
        } else {
            ("─", theme::fg(theme::BORDER))
        };
        cx += put(buf, inner, cx, row, &glyph.repeat(if z == app.zoom() { 1 } else { 2 }), style) as i32;
    }
    let note = if roomy {
        format!("  z/Z · true distance {:.4} au = {range:.0} R⊕", range * R_EARTH / AU)
    } else {
        "  z/Z".into()
    };
    put(buf, inner, cx, row, &note, theme::muted());

    if side.width > 0 {
        table(app, buf, side);
    }
}

/// Station `j` in the picture's frame at fractional sample `x` [Earth radii]: (east of the sub-spacecraft point,
/// toward the source). The higher a station, the earlier the wavefront reaches it.
pub fn site(s: &Scene, x: f64, j: usize) -> (f64, f64) {
    let k = lonlat(sample_angle(&s.target.sub_lon, x), sample(&s.target.sub_lat, x));
    let p = lonlat(s.stations[j].lon, s.stations[j].lat);
    (dot(p, unit(cross([0.0, 0.0, 1.0], k))), dot(p, k))
}

/// Delays from the reference station to every other one: plane wave, curved wavefront, difference.
fn table(app: &App, buf: &mut Buffer, area: Rect) {
    let (s, x, i) = (&app.scene, app.idx(), app.i());
    let reference = &s.stations[app.reference].code;
    let inner = panel(buf, area, format!(" delays from {reference} "));
    let wide = inner.width >= 46;
    // (station, plane-wave delay, curvature term), signs for t(station) - t(reference).
    let mut rows: Vec<(usize, f64, f64)> = (0..s.n_rx())
        .filter(|&j| j != app.reference)
        .filter_map(|j| {
            let (b, flip) = s.baseline(app.reference, j)?;
            let sign = if flip { -1.0 } else { 1.0 };
            let t = &s.baselines[b].terms;
            Some((j, sign * sample(&t.geometric, x), sign * sample(&t.curvature, x)))
        })
        .collect();
    let on = |j: usize| s.station_series[j].visible[i] && s.station_series[app.reference].visible[i];
    rows.sort_by(|a, b| on(b.0).cmp(&on(a.0)).then(a.1.total_cmp(&b.1)));

    let mut lines: Vec<Line> = vec![];
    if let Some(&(j, pw, cv)) = rows.iter().find(|r| r.0 == app.sel) {
        let turns = cv * s.meta.downlink_freq;
        let kv = |k: &str, v: String, style| {
            Line::from(vec![Span::styled(format!(" {k:<13}"), theme::label()), Span::styled(v, style)])
        };
        lines.extend([
            Line::from(vec![
                Span::styled(format!(" {reference} → {}", s.stations[j].code), theme::strong()),
                Span::styled(if on(j) { "  target up at both" } else { "  not co-visible" }, theme::muted()),
            ]),
            kv("plane wave", format!("{:+.6} ms", pw * 1e3), theme::fg(theme::CREMA)),
            kv("curved front", format!("{:+.6} ms", (pw + cv) * 1e3), theme::fg(theme::SIGNAL)),
            kv(
                "difference",
                format!("{} = {:+.0} turns", eng(cv, "s"), turns),
                theme::fg(theme::HOT).add_modifier(Modifier::BOLD),
            ),
            kv("as path", format!("{:+.2} m of extra path", cv * C), theme::text()),
        ]);
        lines.extend(ui::legacy_line(app, 13));
        lines.push(Line::raw(""));
    }
    let head = if wide { "         plane wave   curved front  difference" } else { "         plane wave  difference" };
    lines.push(Line::styled(head, theme::muted()));
    let room = (inner.height as usize).saturating_sub(lines.len() + 1);
    for &(j, pw, cv) in rows.iter().take(room) {
        let live = on(j);
        let code = Span::styled(
            format!(" {} {:<3}", if j == app.sel { "▸" } else { " " }, s.stations[j].code),
            if j == app.sel {
                theme::strong()
            } else if live {
                theme::text()
            } else {
                theme::muted()
            },
        );
        let c = |color| if live { theme::fg(color) } else { theme::fg(theme::BORDER) };
        let mut spans = vec![code, Span::styled(format!("{:>+10.6} ms", pw * 1e3), c(theme::CREMA))];
        if wide {
            spans.push(Span::styled(format!("{:>+12.6} ms", (pw + cv) * 1e3), c(theme::SIGNAL)));
        }
        spans.push(Span::styled(format!("{:>12}", eng(cv, "s")), c(theme::HOT)));
        lines.push(Line::from(spans));
    }
    let n_on = rows.iter().filter(|r| on(r.0)).count();
    lines.push(Line::styled(format!(" in order of arrival · {n_on} co-visible"), theme::muted()));
    // With room to spare: what the picture means, in numbers.
    if inner.height as usize >= lines.len() + 7 {
        let range = sample(&s.target.range, x);
        let sag = R_EARTH * R_EARTH / (2.0 * range);
        let text = format!(
            "A wavefront from {:.2} au bulges by R²/2D = {:.0} m across the Earth: up to {}, or {:.0} turns of phase at {:.1} GHz. \
             A plane-wave (quasar) model would lose the fringes within seconds.",
            range / AU,
            sag,
            eng(sag / C, "s"),
            sag / C * s.meta.downlink_freq,
            s.meta.downlink_freq / 1e9
        );
        let note = Rect {
            x: inner.x + 1,
            y: inner.y + lines.len() as u16 + 1,
            width: inner.width.saturating_sub(2),
            height: inner.height - lines.len() as u16 - 1,
        };
        Paragraph::new(text).style(theme::muted()).wrap(Wrap { trim: true }).render(note, buf);
    }
    Paragraph::new(lines).render(inner, buf);
}
