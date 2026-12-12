//! Mission control: experiment summary, the stations x time timeline (who can see the target, who is scheduled, who
//! is transmitting), live readouts and the event log.

use ratatui::buffer::Buffer;
use ratatui::layout::{Constraint, Layout, Rect};
use ratatui::style::{Color, Modifier, Style};
use ratatui::text::{Line, Span};
use ratatui::widgets::{Paragraph, Widget};
use tui_big_text::{BigText, PixelSize};

use crate::app::App;
use crate::draw::{Curve, chart, fit, panel, plot, put, put_centered, time_axis};
use crate::math::{AU, deg, hhmm, norm, sample, sample_angle, sample3, sub};
use crate::scene::{EventKind, Scene};
use crate::{theme, ui};

/// Width of the station-code column left of the timeline and of the elevation tracks.
const GUTTER: u16 = 4;
/// Band colours of the uplink stations, in order of first appearance.
const UPLINK: [Color; 3] = [theme::SIGNAL, Color::Rgb(0x3f, 0x8f, 0xc4), Color::Rgb(0x9a, 0xc4, 0xee)];

/// `12h40m02.1s` or `-01°59′23″` for an angle [rad] already divided into the wanted unit.
fn sexagesimal(rad: f64, unit: &str) -> String {
    let v = rad.to_degrees();
    let (sign, a) = (
        if v < 0.0 {
            "-"
        } else if unit == "h" {
            ""
        } else {
            "+"
        },
        v.abs() + 1e-9,
    );
    let (d, m, sec) = (a.floor(), (a.fract() * 60.0).floor(), a.fract() * 3600.0 % 60.0);
    if unit == "h" {
        format!("{sign}{d:02.0}h{m:02.0}m{sec:04.1}s")
    } else {
        format!("{sign}{d:02.0}°{m:02.0}′{sec:02.0}″")
    }
}

fn minutes(seconds: f64) -> String {
    format!("{} min {:04.1} s", (seconds / 60.0) as u32, seconds % 60.0)
}

pub fn view(app: &App, buf: &mut Buffer, area: Rect) {
    if app.focus {
        return tracks(app, buf, area);
    }
    if area.width >= 120 && area.height >= 30 {
        let [left, right] = Layout::horizontal([Constraint::Length(42), Constraint::Fill(1)]).areas(area);
        let [brand, live] = Layout::vertical([Constraint::Length(14), Constraint::Fill(1)]).areas(left);
        let need = app.scene.n_rx() as u16 + 4 + u16::from(!app.scene.scans.is_empty());
        let gantt_rows = match area.height - (area.height / 5).max(8) {
            h if h < need => need.min(area.height - 5), // squeeze the log to show every station
            h if h < need + 8 => need,                  // rows the elevation tracks cannot use go to the log
            h => h,
        };
        let [gantt, log] = Layout::vertical([Constraint::Length(gantt_rows), Constraint::Fill(1)]).areas(right);
        summary(app, buf, brand);
        readouts(app, buf, live);
        tracks(app, buf, gantt);
        events(app, buf, log);
    } else if area.height < 14 {
        timeline(app, buf, area);
    } else {
        let [gantt, bottom] =
            Layout::vertical([Constraint::Fill(1), Constraint::Length(10.min(area.height / 2))]).areas(area);
        let [live, log] =
            Layout::horizontal([Constraint::Length(40.min(area.width / 2)), Constraint::Fill(1)]).areas(bottom);
        timeline(app, buf, gantt);
        readouts(app, buf, live);
        events(app, buf, log);
    }
}

fn kv<'a>(k: &str, v: impl Into<Span<'a>>) -> Line<'a> {
    Line::from(vec![Span::styled(format!(" {k:<11}"), theme::label()), v.into()])
}

fn summary(app: &App, buf: &mut Buffer, area: Rect) {
    let (s, m) = (&app.scene, &app.scene.meta);
    let inner = panel(buf, area, format!(" {} ", m.experiment));
    let logo = Rect { x: inner.x + 1, height: 4.min(inner.height), ..inner };
    BigText::builder().pixel_size(PixelSize::Quadrant).lines(vec![Line::raw("crema")]).build().render(logo, buf);
    for r in 0..logo.height {
        for c in 0..logo.width {
            if let Some(cell) = buf.cell_mut((logo.x + c, logo.y + r)) {
                cell.set_fg(theme::coffee(1.0 - f64::from(r) / 4.0));
            }
        }
    }
    put(buf, inner, 23, 1, "on top of", theme::muted());
    put(buf, inner, 23, 2, "doppio", theme::fg(theme::CREMA).add_modifier(Modifier::BOLD));
    let text = |v: String| Span::styled(v, theme::text());
    let carrier = match m.uplink_freq > 0.0 {
        true => format!("↑ {:.1}  ↓ {:.1} MHz", m.uplink_freq / 1e6, m.downlink_freq / 1e6),
        false => format!("↓ {:.1} MHz, band centre", m.downlink_freq / 1e6),
    };
    let tracking = match m.uplink_freq > 0.0 {
        true => format!("{} {} band, {}/{}", m.doppler_mode, m.band, m.turnaround.0, m.turnaround.1),
        false => format!("{} band, {}", m.band, m.doppler_mode),
    };
    let mut lines = vec![
        kv("experiment", Span::styled(m.description.clone(), theme::strong())),
        kv("target", text(format!("{} ({})", s.target.name, s.target.code))),
        kv("tracking", text(tracking)),
        kv("carrier", text(carrier)),
        kv("array", text(format!("{} telescopes, {} baselines", s.n_rx(), s.baselines.len()))),
    ];
    if !s.scans.is_empty() {
        let on = s.scans.iter().filter(|x| x.near_field).count();
        lines.push(kv("schedule", text(format!("{} scans, {on} on {}", s.scans.len(), s.target.code))));
    }
    let source = if m.synthetic { theme::fg(theme::HOT) } else { theme::fg(theme::SIGNAL) };
    lines.push(kv("source", Span::styled(m.source.clone(), source)));
    Paragraph::new(lines).render(Rect { y: inner.y + 5, height: inner.height.saturating_sub(5), ..inner }, buf);
}

fn readouts(app: &App, buf: &mut Buffer, area: Rect) {
    let (s, x, i) = (&app.scene, app.idx(), app.i());
    let inner = panel(buf, area, " live ");
    let tg = &s.target;
    let text = |v: String| Span::styled(v, theme::text());
    let lt = sample(&tg.light_time, x);
    let range = sample(&tg.range, x);
    let center = &s.bodies[tg.center];
    let altitude = norm(sample3(&tg.pos_centric, x)) - center.radius;
    let st = &s.station_series[app.sel];
    let code = &s.stations[app.sel].code;
    // who transmitted what the selected station receives now
    let up = st.tx[i].map_or("--", |j| s.stations[j].name.as_str());
    let on = st.visible[i];
    let shift = sample(&st.doppler, x);
    let doppler = if !on && tg.occulted[i] {
        Span::styled(format!("occulted by {}", center.name), theme::fg(theme::HOT))
    } else if !on {
        Span::styled("target below the horizon", theme::muted())
    } else if st.doppler.is_empty() {
        Span::styled("no uplink table given", theme::muted())
    } else if shift.is_nan() {
        Span::styled("no uplink reaches this epoch", theme::muted())
    } else {
        Span::styled(format!("{shift:+.3} Hz"), theme::strong())
    };
    let pointing =
        format!("{} {}", sexagesimal(sample_angle(&tg.ra, x) / 15.0, "h"), sexagesimal(sample(&tg.dec, x), "°"));
    let az_el = format!("{} / {}", deg(sample_angle(&st.az, x)), deg(sample(&st.el, x)));
    // Most important first: small terminals show only the top of the list.
    let mut lines = vec![
        kv("range", text(format!("{:.5} au  {:.2} Gm", range / AU, range / 1e9))),
        kv("light time", text(format!("{} one-way", minutes(lt)))),
        kv("range rate", text(format!("{:+.3} km/s", sample(&tg.range_rate, x) / 1e3))),
        kv("pointing", text(pointing)),
        kv("link", Span::styled(format!("{up} → {} → {code}", tg.code), theme::fg(theme::SIGNAL))),
        kv(&format!("Doppler {code}"), doppler),
        kv(&format!("az / el {code}"), Span::styled(az_el, if on { theme::text() } else { theme::muted() })),
    ];
    lines.extend(ui::legacy_line(app, 11));
    if tg.center > 0 {
        lines.push(kv("altitude", text(format!("{:.0} km above {}", altitude / 1e3, center.name))));
    }
    // the nearest moon of the planet the spacecraft orbits
    let here = sample3(&tg.pos, x);
    let gap = |b: &crate::scene::Body| norm(sub(sample3(&b.pos, x), here));
    if let Some(moon) = s.moons().min_by(|a, b| gap(a).total_cmp(&gap(b))) {
        let d = gap(moon);
        let style = if d < 1e6 { theme::fg(theme::HOT).add_modifier(Modifier::BOLD) } else { theme::text() };
        lines.push(kv(&moon.name, Span::styled(format!("{:.0} km away", d / 1e3), style)));
    }
    let scan = s.scan_at(app.t);
    if let Some(scan) = scan {
        let state = if app.t < scan.t_stop { "" } else { ", over" };
        let style = if scan.near_field { theme::fg(theme::SIGNAL) } else { theme::fg(theme::CREMA) };
        lines.push(kv("scan", Span::styled(format!("{} {}{state}", scan.name, scan.source), style)));
    }
    // On the target at the cursor: `Scene::observing` holds for the whole step around a sample, in which the array
    // may go to the calibrator and back, so under a schedule the scan named above has the last word.
    let running = scan.filter(|x| app.t < x.t_stop);
    let on = |j: usize| running.is_some_and(|x| x.near_field && x.stations.contains(&j)) || s.scans.is_empty();
    let n_on = (0..s.n_rx()).filter(|&j| s.observing(j, i) && on(j)).count();
    lines.push(kv("on target", text(format!("{n_on} of {} telescopes", s.n_rx()))));
    // Elevation bars for whoever has the target up, scheduled on it or not, under a count of their own; a tall
    // panel keeps its last rows for a Doppler strip.
    let strip = inner.height >= 26 && !st.doppler.is_empty();
    let room = (inner.height as usize).saturating_sub(lines.len() + 1 + if strip { 9 } else { 0 });
    if room >= 3 {
        let n_up = (0..s.n_rx()).filter(|&j| s.station_series[j].visible[i]).count();
        lines.push(kv("target up", text(format!("at {n_up}, by elevation:"))));
        lines.extend(ui::target_up(app, inner.width, room - 1));
    }
    let chart_rows = if strip { (inner.height as usize).saturating_sub(lines.len() + 1).min(16) as u16 } else { 0 };
    Paragraph::new(lines).render(inner, buf);
    if chart_rows >= 4 {
        let rect = Rect { y: inner.bottom() - chart_rows, height: chart_rows, ..inner };
        put(buf, rect, 1, 0, &format!("Doppler {code}, ±2 h"), theme::label());
        let half = 7200.0 / s.time.step;
        let curve = Curve { y: &st.doppler, live: Some(&st.visible), color: theme::SIGNAL };
        chart(
            buf,
            Rect { y: rect.y + 1, height: chart_rows - 1, ..rect },
            &s.time,
            &[curve],
            (x - half, x + half),
            x,
            "Hz",
        );
    }
}

/// The visibility timeline, with the elevation tracks underneath when the area is taller than the timeline needs.
fn tracks(app: &App, buf: &mut Buffer, area: Rect) {
    let need = app.scene.n_rx() as u16 + 4 + u16::from(!app.scene.scans.is_empty());
    if area.height >= need + 8 {
        let [gantt, el] = Layout::vertical([Constraint::Length(need), Constraint::Fill(1)]).areas(area);
        timeline(app, buf, gantt);
        elevation(app, buf, el);
    } else {
        timeline(app, buf, area);
    }
}

/// Elevation of the target at every telescope, on the same time axis as the timeline above it.
fn elevation(app: &App, buf: &mut Buffer, area: Rect) {
    let s = &app.scene;
    let code = |j: usize| s.stations[j].code.as_str();
    let inner =
        panel(buf, area, format!(" elevation · {} selected, {} reference ", code(app.sel), code(app.reference)));
    if inner.width < GUTTER + 8 || inner.height < 3 {
        return;
    }
    let rect = Rect { x: inner.x + GUTTER, width: inner.width - GUTTER, height: inner.height - 1, ..inner };
    let win = app.window((app.zoom() == 1).then_some(6.0));
    // Degrees above the horizon; nothing is drawn below it.
    let series: Vec<Vec<f64>> = (0..s.n_rx())
        .map(|j| s.station_series[j].el.iter().map(|e| if *e > 0.0 { e.to_degrees() } else { f64::NAN }).collect())
        .collect();
    let mut order: Vec<usize> = (0..s.n_rx()).collect();
    order.sort_by_key(|&j| (j == app.sel, j == app.reference));
    let curves: Vec<Curve> = order
        .iter()
        .map(|&j| {
            let color = match j {
                j if j == app.sel => theme::FOAM,
                j if j == app.reference => theme::CREMA,
                _ => theme::lerp(theme::CARAMEL, theme::PANEL, 0.5),
            };
            Curve { y: &series[j], live: Some(&s.station_series[j].visible), color }
        })
        .collect();
    time_axis(buf, Rect { y: inner.bottom() - 1, height: 1, ..rect }, &s.time, win);
    if let Some((_, hi)) = plot(buf, rect, &curves, win, app.idx()) {
        put(buf, inner, 0, 0, &format!("{hi:>2.0}°"), theme::muted());
        put(buf, inner, 0, i32::from(rect.height) - 1, " 0°", theme::muted());
    }
}

/// Seconds of the scans overlapping `[t0, t1)` [s since epoch], of those with station `j` (`None`: any station):
/// (on the target, on other sources).
fn scheduled(s: &Scene, j: Option<usize>, t0: f64, t1: f64) -> (f64, f64) {
    let first = s.scans.partition_point(|x| x.t_stop <= t0);
    let (mut target, mut other) = (0.0, 0.0);
    for scan in s.scans[first..].iter().take_while(|x| x.t_start < t1) {
        if j.is_none_or(|j| scan.stations.contains(&j)) {
            let overlap = (scan.t_stop.min(t1) - scan.t_start.max(t0)).max(0.0);
            if scan.near_field { target += overlap } else { other += overlap }
        }
    }
    (target, other)
}

/// Stations x time: one row per telescope, lit while it observes with the target above its elevation limit and not
/// occulted, a low bar while the target is up but the station is not scheduled. Above them the uplink (in transmit
/// time) and what the array is scheduled on.
fn timeline(app: &App, buf: &mut Buffer, area: Rect) {
    let (s, time) = (&app.scene, &app.scene.time);
    let n_rx = s.n_rx();
    let head = 1 + u16::from(!s.scans.is_empty()); // uplink band, schedule strip
    let rows = area.height.saturating_sub(3 + head) as usize; // borders, bands, time axis
    let first = if n_rx > rows { app.sel.saturating_sub(rows / 2).min(n_rx - rows) } else { 0 };
    let shown = rows.min(n_rx);
    let scroll =
        if shown < n_rx { format!(" · stations {}–{} of {n_rx}", first + 1, first + shown) } else { String::new() };
    let by_schedule = app.mode() == 1 && !s.scans.is_empty();
    let mut title = vec![Span::raw(format!(" timeline{scroll} · "))];
    if by_schedule {
        title.extend([
            Span::styled(format!("▆ on {} ", s.target.code), theme::fg(theme::SIGNAL)),
            Span::styled("▆ on a calibrator ", theme::fg(theme::CREMA)),
        ]);
    } else {
        title.push(Span::styled("▆ observing, by elevation ", theme::fg(theme::CREMA)));
    }
    if !s.scans.is_empty() {
        title.push(Span::styled("▂ up, not scheduled ", theme::fg(theme::BORDER)));
    }
    if s.target.center > 0 {
        title.push(Span::styled("▂ occulted ", theme::fg(theme::MARS)));
    }
    let inner = panel(buf, area, Line::from(title));
    if inner.width < 12 || inner.height < 3 {
        return;
    }
    let bars = Rect { x: inner.x + GUTTER, width: inner.width - GUTTER, ..inner };
    // Everything, or six hours around now.
    let win = app.window((app.zoom() == 1).then_some(6.0));
    let w = f64::from(bars.width);
    let at = |c: f64| win.0 + (win.1 - win.0) * c / w;
    let col_range = |c: u16| {
        let (a, b) = (at(f64::from(c)).floor() as usize, at(f64::from(c) + 1.0).ceil() as usize);
        a.min(time.n - 1)..b.clamp(a + 1, time.n)
    };
    // the time span of a column [s since epoch]
    let col_time = |c: u16| (at(f64::from(c)) * time.step, at(f64::from(c) + 1.0) * time.step);
    let cursor = ((app.idx() - win.0) / (win.1 - win.0).max(1e-9) * w).floor() as i32;

    // Uplink band (in transmit time): consecutive rows of a station are one band.
    put(buf, inner, 0, 0, " ↑", theme::fg(theme::SIGNAL));
    let x = |t: f64| {
        (((t / time.step - win.0) / (win.1 - win.0).max(1e-9) * w).round() as i32).clamp(0, i32::from(bars.width))
    };
    let mut palette: Vec<usize> = vec![];
    let mut k = 0;
    while k < s.uplink.len() {
        let station = s.uplink[k].station;
        let mut last = k;
        while last + 1 < s.uplink.len() && s.uplink[last + 1].station == station {
            last += 1;
        }
        if !palette.contains(&station) {
            palette.push(station);
        }
        let color = UPLINK[palette.iter().position(|p| *p == station).unwrap_or(0) % UPLINK.len()];
        let (x0, x1) = (x(s.uplink[k].t_start), x(s.uplink[last].t_stop));
        for c in x0..x1 {
            put(buf, bars, c, 0, " ", Style::new().bg(color));
        }
        let name = &s.stations[station].name;
        if x1 - x0 > name.len() as i32 + 1 {
            let style = Style::new().fg(theme::BG).bg(color).add_modifier(Modifier::BOLD);
            put_centered(buf, bars, (x0 + x1) / 2, 0, name, style);
        }
        k = last + 1;
    }
    if s.uplink.is_empty() {
        put(buf, bars, 1, 0, "no uplink table", theme::muted());
    }
    // Schedule strip: the share of each column the array spends on the target (the rest is calibrators).
    if !s.scans.is_empty() {
        put(buf, inner, 0, 1, " ⌖", theme::fg(theme::CREMA));
        for c in 0..bars.width {
            let (t0, t1) = col_time(c);
            let (target, other) = scheduled(s, None, t0, t1);
            if target + other > 0.0 {
                let color = theme::lerp(theme::CREMA, theme::SIGNAL, target / (target + other));
                put(buf, bars, i32::from(c), 1, "▄", theme::fg(color));
            }
        }
    }

    for (row, j) in (first..first + shown).enumerate() {
        let (st, ss) = (&s.stations[j], &s.station_series[j]);
        let y = row as i32 + i32::from(head);
        let label = if j == app.sel {
            theme::fg(theme::FOAM).add_modifier(Modifier::BOLD)
        } else if j == app.reference {
            theme::fg(theme::CREMA)
        } else {
            theme::muted()
        };
        put(buf, inner, 0, y, if j == app.sel { "▸" } else { " " }, theme::fg(theme::CREMA));
        put(buf, inner, 1, y, &st.code, label);
        for c in 0..bars.width {
            let r = col_range(c);
            let up = r.clone().any(|k| ss.visible[k]);
            let observing = r.clone().any(|k| ss.visible[k] && ss.scheduled[k]);
            let hidden = r.clone().filter(|&k| s.target.occulted[k] && ss.el[k] > st.min_el).count() * 2 > r.len();
            let el = r.map(|k| ss.el[k]).fold(f64::MIN, f64::max);
            let (glyph, color) = if hidden {
                ("▂", theme::MARS)
            } else if observing && by_schedule {
                let (t0, t1) = col_time(c);
                let (target, other) = scheduled(s, Some(j), t0, t1);
                ("▆", theme::lerp(theme::CREMA, theme::SIGNAL, target / (target + other).max(1e-9)))
            } else if observing {
                let level = ((el - st.min_el) / (80_f64.to_radians() - st.min_el)).clamp(0.0, 1.0);
                ("▆", theme::coffee(0.12 + 0.88 * level))
            } else if up {
                ("▂", theme::BORDER)
            } else if el > 0.0 && st.min_el > 0.0 {
                ("─", theme::BORDER)
            } else {
                (" ", theme::BORDER)
            };
            put(buf, bars, i32::from(c), y, glyph, theme::fg(color));
        }
    }
    // Current-time cursor through the station rows, with a marker on the axis.
    let axis = Rect { y: inner.y + shown as u16 + head, height: 1, ..bars };
    if axis.y < inner.bottom() {
        time_axis(buf, axis, time, win);
        put(buf, inner, 0, i32::from(axis.y - inner.y), "UTC", theme::muted());
    }
    if (0..i32::from(bars.width)).contains(&cursor) {
        for y in head..head + shown as u16 {
            if let Some(cell) = buf.cell_mut((bars.x + cursor as u16, bars.y + y)) {
                if cell.symbol() == "▆" {
                    cell.set_fg(theme::FOAM);
                } else {
                    cell.set_char('│').set_fg(theme::MUTED);
                }
            }
        }
        // The marker goes on the axis row unless a tick label is there.
        if let Some(cell) =
            buf.cell_mut((bars.x + cursor as u16, axis.y)).filter(|c| c.symbol() == " " && axis.y < inner.bottom())
        {
            cell.set_char('▲').set_fg(theme::FOAM);
        }
    }
}

fn events(app: &App, buf: &mut Buffer, area: Rect) {
    let s = &app.scene;
    let inner = panel(buf, area, " events ");
    let rows = inner.height as usize;
    if rows == 0 {
        return;
    }
    let past = s.events.iter().take_while(|e| e.t <= app.t).count();
    let next = s.events.get(past);
    let room = rows - usize::from(next.is_some() && rows > 1);
    let width = (inner.width as usize).saturating_sub(9);
    let mut lines: Vec<Line> = s.events[past.saturating_sub(room)..past]
        .iter()
        .map(|e| {
            let (mark, style) = match e.kind {
                EventKind::Info => ("·", theme::text()),
                EventKind::Aos => ("▲", theme::fg(theme::GOOD)),
                EventKind::Los => ("▽", theme::muted()),
                EventKind::Uplink => ("↑", theme::fg(theme::SIGNAL)),
                EventKind::Schedule => ("≡", theme::fg(theme::CARAMEL)),
                EventKind::Geometry => ("◆", theme::fg(theme::CREMA)),
                EventKind::Key => ("◆", theme::fg(theme::HOT).add_modifier(Modifier::BOLD)),
            };
            Line::from(vec![
                Span::styled(format!(" {} ", hhmm(s.time.epoch_unix + e.t)), theme::muted()),
                Span::styled(format!("{mark} {}", fit(&e.text, width)), style),
            ])
        })
        .collect();
    if let Some(e) = next.filter(|_| rows > 1) {
        let wait = e.t - app.t;
        let eta = if wait >= 3600.0 {
            format!("{:.0} h {:02.0} min", (wait / 3600.0).floor(), wait % 3600.0 / 60.0)
        } else {
            format!("{:.0} min", wait / 60.0)
        };
        let text = fit(&format!("in {eta}: {}", e.text), width + 2);
        lines.push(Line::styled(format!(" next  {text}"), theme::fg(theme::BORDER)));
    }
    Paragraph::new(lines).render(inner, buf);
}
