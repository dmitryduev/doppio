//! Bug museum: the legacy-defect registry and what every defect does to the loaded experiment. For each one the
//! scene holds legacy minus modern for the delay of every station against the geocentre and for its Doppler; the
//! list quotes the peaks, the matrix shows which stations are hit, the curves the selected baseline and station
//! against time. Switching a defect on (enter) recomputes the observables; the other screens then show legacy
//! against modern.

use ratatui::buffer::Buffer;
use ratatui::layout::{Constraint, Layout, Rect};
use ratatui::style::{Color, Modifier, Style};
use ratatui::text::{Line, Span};
use ratatui::widgets::{Paragraph, Widget, Wrap};

use crate::app::{App, Legacy};
use crate::draw::{Curve, chart, fit, panel, put};
use crate::math::{hhmm, mhz, ps};
use crate::scene::{Change, LegacyDefect, Measured};
use crate::theme;

/// Rows under the defect list: what is measured, what is switched on, what that does.
const FOOT: u16 = 4;

pub fn view(app: &App, buf: &mut Buffer, area: Rect) {
    if app.scene.defects.is_empty() {
        panel(buf, area, " bug museum · the scene lists no legacy defects ");
        return;
    }
    // the list and the matrix show the same rows of the registry, side by side
    let rows = area.height.saturating_sub(3 + FOOT) as usize;
    let n = app.scene.defects.len();
    let first = if n > rows { app.defect.saturating_sub(rows / 2).min(n - rows) } else { 0 };
    let shown = first..(first + rows).min(n);
    let matrix_width = (2 * app.scene.n_rx() as u16 + 4).max(24);
    if app.focus {
        return matrix(app, buf, area, shown);
    }
    if area.width >= 54 + matrix_width + 44 {
        let [left, middle, right] =
            Layout::horizontal([Constraint::Length(54), Constraint::Length(matrix_width), Constraint::Fill(1)])
                .areas(area);
        list(app, buf, left, shown.clone());
        matrix(app, buf, middle, shown);
        detail(app, buf, right);
    } else {
        let list_width = if area.width >= 100 { 54 } else { 40.min(area.width / 2) };
        let [left, right] = Layout::horizontal([Constraint::Length(list_width), Constraint::Fill(1)]).areas(area);
        list(app, buf, left, shown.clone());
        if app.zoom() == 0 { detail(app, buf, right) } else { matrix(app, buf, right, shown) }
    }
}

/// A magnitude in three significant digits without a unit: `479`, `1.36`, `0.005`, `2e-5`.
fn compact(v: f64) -> String {
    match v.abs() {
        0.0 => "0".into(),
        a if a >= 100.0 => format!("{a:.0}"),
        a if a >= 10.0 => format!("{a:.1}"),
        a if a >= 1.0 => format!("{a:.2}"),
        a if a >= 0.001 => format!("{a:.3}"),
        a => format!("{a:.0e}"),
    }
}

/// Largest finite |x| of a series and where it is; `None` when no sample is finite.
fn peak(y: &[f64]) -> Option<(usize, f64)> {
    y.iter().enumerate().filter(|(_, x)| x.is_finite()).map(|(i, x)| (i, x.abs())).max_by(|a, b| a.1.total_cmp(&b.1))
}

/// The peak over all stations of one observable of a change: (station, sample, |value|).
fn worst(rows: &[Vec<f64>]) -> Option<(usize, usize, f64)> {
    rows.iter().enumerate().filter_map(|(j, y)| peak(y).map(|(i, v)| (j, i, v))).max_by(|a, b| a.2.total_cmp(&b.2))
}

/// A change on every `stride`-th sample of the scene with the samples blanked (NaN) at which a station does not
/// observe the target: a media model that goes wild on the horizon is not what a defect is worth.
fn observed(app: &App, change: &Change, stride: usize) -> Change {
    let s = &app.scene;
    let keep = |rows: &[Vec<f64>]| -> Vec<Vec<f64>> {
        let masked = |j: usize, y: &Vec<f64>| -> Vec<f64> {
            // a station that never observes on this grid keeps its numbers
            let any = (0..y.len()).any(|i| s.observing(j, i * stride));
            y.iter().enumerate().map(|(i, v)| if s.observing(j, i * stride) || !any { *v } else { f64::NAN }).collect()
        };
        rows.iter().enumerate().map(|(j, y)| masked(j, y)).collect()
    };
    Change { delay: keep(&change.delay), doppler: keep(&change.doppler) }
}

fn list(app: &App, buf: &mut Buffer, area: Rect, shown: std::ops::Range<usize>) {
    let s = &app.scene;
    let scroll = if shown.len() < s.defects.len() {
        format!(" · {}–{} of {}", shown.start + 1, shown.end, s.defects.len())
    } else {
        format!(" · {} defects", s.defects.len())
    };
    let inner = panel(buf, area, format!(" bug museum · legacy − modern{scroll} "));
    let width = inner.width as usize;
    let room = width.saturating_sub(23);
    let mut lines =
        vec![Line::styled(format!("   {:<room$}{:>9}{:>10} ", "defect", "|Δτ| ps", "|Δf| mHz"), theme::muted())];
    for k in shown {
        let d = &s.defects[k];
        let on = app.enabled.get(k).copied().unwrap_or(false);
        let base = if k == app.defect { Style::new().bg(theme::ROAST) } else { Style::new() };
        let (delay, doppler, color) = match &d.measured {
            Measured::Pending => ("…".to_string(), "…".to_string(), theme::BORDER),
            Measured::Unavailable(_) => ("n/a".to_string(), "n/a".to_string(), theme::HOT),
            Measured::Done(c) => {
                let c = observed(app, c, s.coarse);
                let cell = |rows: &[Vec<f64>], scale: f64| match worst(rows) {
                    Some((_, _, v)) => compact(v * scale),
                    None if rows.iter().all(Vec::is_empty) => "–".to_string(),
                    None => "NaN".to_string(),
                };
                (cell(&c.delay, 1e12), cell(&c.doppler, 1e3), theme::TEXT)
            }
        };
        lines.push(Line::from(vec![
            Span::styled(if k == app.defect { "▸" } else { " " }, base.fg(theme::CREMA)),
            Span::styled(if on { "■ " } else { "□ " }, base.fg(if on { theme::MARS } else { theme::MUTED })),
            Span::styled(format!("{:<room$}", fit(&d.id, room)), base.fg(if on { theme::FOAM } else { theme::TEXT })),
            Span::styled(format!("{delay:>9}"), base.fg(if color == theme::TEXT { theme::CREMA } else { color })),
            Span::styled(format!("{doppler:>10} "), base.fg(if color == theme::TEXT { theme::SIGNAL } else { color })),
        ]));
    }
    Paragraph::new(lines).render(inner, buf);

    // What is measured, what is switched on, and what that does.
    let done = s.defects.iter().filter(|d| !matches!(d.measured, Measured::Pending)).count();
    let grid = s.time.coarse(s.coarse);
    let measured = if s.meta.synthetic {
        "synthetic series of the demo".to_string()
    } else if done < s.defects.len() {
        format!("measuring on {} · {done} of {}", s.meta.experiment, s.defects.len())
    } else {
        format!("measured on {}: {} epochs × {} stations", s.meta.experiment, grid.n, s.n_rx())
    };
    let ids = app.enabled_ids();
    let enabled = match ids.is_empty() {
        true => Line::styled(" enter switches the selected defect on", theme::muted()),
        false => Line::from(vec![
            Span::styled(" ■ on  ", theme::fg(theme::MARS)),
            Span::styled(fit(&ids.join(" + "), width.saturating_sub(8)), theme::fg(theme::FOAM)),
        ]),
    };
    let effect = match &app.legacy {
        Legacy::Off => Line::styled(" then every screen shows legacy against modern", theme::muted()),
        Legacy::Computing => Line::styled(
            format!(" recomputing {} stations × {} epochs with them…", s.n_rx(), s.time.n),
            theme::fg(theme::CREMA),
        ),
        Legacy::Failed(why) => Line::styled(format!(" {}", fit(why, width.saturating_sub(2))), theme::fg(theme::HOT)),
        Legacy::Ready(c) => {
            let c = observed(app, c, 1);
            let delay = worst(&c.delay).map_or("--".into(), |w| format!("{} ps", compact(w.2 * 1e12)));
            let doppler = worst(&c.doppler).map_or(String::new(), |w| format!(" · |Δf| {} mHz", compact(w.2 * 1e3)));
            Line::styled(
                format!(" together, {} epochs: |Δτ| {delay}{doppler}", s.time.n),
                theme::fg(theme::MARS).add_modifier(Modifier::BOLD),
            )
        }
    };
    let foot = Rect { y: inner.bottom().saturating_sub(FOOT - 1), height: (FOOT - 1).min(inner.height), ..inner };
    Paragraph::new(vec![
        Line::styled(format!(" {}", fit(&measured, width.saturating_sub(2))), theme::label()),
        enabled,
        effect,
    ])
    .render(foot, buf);
    // With rows to spare: what the two columns are.
    let used = 1 + s.defects.len() as u16;
    if inner.height >= used + FOOT + 6 {
        let legend = "|Δτ|, |Δf|: largest change of the delay geocentre → station and of the Doppler shift, \
                      over the array, while a station observes the target. Each defect is switched on alone.";
        let rect = Rect { x: inner.x + 1, y: inner.y + used + 1, width: inner.width.saturating_sub(2), height: 5 };
        Paragraph::new(legend).style(theme::muted()).wrap(Wrap { trim: true }).render(rect, buf);
    }
}

/// Heat of a magnitude on a logarithmic scale from `lo` to `hi` decades.
fn heat(v: f64, lo: f64, hi: f64, doppler: bool) -> Color {
    let level = ((v.log10() - lo) / (hi - lo)).clamp(0.0, 1.0);
    match doppler {
        true => theme::ramp(
            &[theme::lerp(theme::PANEL, theme::SIGNAL_DIM, 0.5), theme::SIGNAL_DIM, theme::SIGNAL, theme::FOAM],
            level,
        ),
        false => theme::ramp(
            &[theme::lerp(theme::PANEL, theme::ROAST, 0.6), theme::ROAST, theme::CARAMEL, theme::CREMA, theme::FOAM],
            level,
        ),
    }
}

/// Defects (rows) against stations (columns): the peak change each defect causes at each station.
fn matrix(app: &App, buf: &mut Buffer, area: Rect, shown: std::ops::Range<usize>) {
    let s = &app.scene;
    let doppler = app.mode() == 1;
    // decades of the colour scale: 0.01 ps to 1 ns, 1 µHz to 10 mHz
    let (what, unit, scale, lo, hi) =
        if doppler { ("|Δf|", "mHz", 1e3, -3.0, 1.0) } else { ("|Δτ|", "ps", 1e12, -2.0, 3.0) };
    let inner = panel(buf, area, format!(" stations · peak {what} · t "));
    let n_rx = s.n_rx();
    // with room to spare the rows carry the defect ids (the list may not be next to the matrix)
    let gutter = if inner.width as usize >= 2 * n_rx + 22 { 20 } else { 1 };
    let cols = ((inner.width as usize).saturating_sub(gutter) / 2).min(n_rx);
    // keep the selected station in view
    let first = if n_rx > cols { app.sel.saturating_sub(cols / 2).min(n_rx - cols) } else { 0 };
    for (c, j) in (first..first + cols).enumerate() {
        let style = match j {
            j if j == app.sel => theme::strong(),
            j if j == app.reference => theme::fg(theme::CREMA),
            j if j % 2 == 0 => theme::text(),
            _ => theme::muted(),
        };
        put(buf, inner, (gutter + 2 * c) as i32, 0, &fit(&s.stations[j].code, 2), style);
    }
    let changes: Vec<Option<Change>> = shown
        .clone()
        .map(|k| match &s.defects[k].measured {
            Measured::Done(change) => Some(observed(app, change, s.coarse)),
            _ => None,
        })
        .collect();
    for (row, k) in shown.enumerate() {
        let (d, y) = (&s.defects[k], row as i32 + 1);
        if gutter > 1 {
            let style = if k == app.defect { theme::strong() } else { theme::muted() };
            put(buf, inner, 0, y, &fit(&d.id, gutter - 1), style);
        } else if k == app.defect {
            put(buf, inner, 0, y, "▸", theme::fg(theme::CREMA));
        }
        for (c, j) in (first..first + cols).enumerate() {
            let x = (gutter + 2 * c) as i32;
            let Some(change) = changes[row].as_ref() else {
                let pending = matches!(d.measured, Measured::Pending);
                put(buf, inner, x, y, if pending { "· " } else { "– " }, theme::fg(theme::BORDER));
                continue;
            };
            let series = if doppler { change.doppler.get(j) } else { change.delay.get(j) };
            let (glyph, color) = match series.map(|y| (peak(y), y.iter().any(|x| !x.is_finite()))) {
                None | Some((None, false)) => ("– ", theme::BORDER),
                Some((None, true)) => ("✕ ", theme::HOT),
                Some((Some((_, 0.0)), _)) => ("· ", theme::BORDER),
                Some((Some((_, v)), _)) => ("▇▇", heat(v * scale, lo, hi, doppler)),
            };
            put(buf, inner, x, y, glyph, theme::fg(color));
        }
    }
    // The scale.
    let y = i32::from(inner.height) - 1;
    let low = if doppler { "1 µHz" } else { "0.01 ps" };
    let high = if doppler { "10 mHz" } else { "1 ns" };
    let mut x = put(buf, inner, 1, y, low, theme::muted()) as i32 + 2;
    let steps = (inner.width as i32 - x - high.chars().count() as i32 - 20).clamp(4, 16);
    for k in 0..steps {
        let v = 10_f64.powf(lo + (hi - lo) * f64::from(k) / f64::from(steps - 1));
        x += put(buf, inner, x, y, "▇", theme::fg(heat(v, lo, hi, doppler))) as i32;
    }
    x += put(buf, inner, x + 1, y, high, theme::muted()) as i32 + 3;
    x += put(buf, inner, x, y, "·", theme::fg(theme::BORDER)) as i32;
    x += put(buf, inner, x, y, " 0  ", theme::muted()) as i32;
    x += put(buf, inner, x, y, "✕", theme::fg(theme::HOT)) as i32;
    put(buf, inner, x, y, &format!(" NaN  {unit}"), theme::muted());
}

/// One line of the detail panel: what the defect changes most, where and when.
fn worst_line(app: &App, label: &str, rows: &[Vec<f64>], show: fn(f64) -> String) -> Line<'static> {
    let s = &app.scene;
    let grid = s.time.coarse(s.coarse);
    let finite: Vec<f64> = rows.iter().flatten().copied().filter(|x| x.is_finite()).collect();
    let text = match worst(rows) {
        Some((_, _, 0.0)) => "no change".to_string(),
        Some((j, i, _)) => format!(
            "{} at {} {} · mean {}",
            show(rows[j][i]),
            s.stations[j].code,
            hhmm(grid.epoch_unix + i as f64 * grid.step),
            show(finite.iter().sum::<f64>() / finite.len().max(1) as f64)
        ),
        None => "no value".to_string(),
    };
    Line::from(vec![Span::styled(format!(" {label:<9}"), theme::label()), Span::styled(text, theme::text())])
}

fn detail(app: &App, buf: &mut Buffer, area: Rect) {
    let s = &app.scene;
    let d: &LegacyDefect = &s.defects[app.defect.min(s.defects.len() - 1)];
    let inner = panel(buf, area, format!(" {} ", d.id));
    let width = inner.width.saturating_sub(2) as usize;
    let kv = |k: &str, v: &str, style: Style| {
        Line::from(vec![Span::styled(format!(" {k:<9}"), theme::label()), Span::styled(v.to_string(), style)])
    };
    let source = if s.meta.synthetic { "demo" } else { "registry" };
    let mut lines = vec![
        Line::styled(format!(" {}", d.name), theme::strong()),
        kv("pypride", &d.location, theme::fg(theme::SIGNAL)),
        kv("affects", &d.affects, theme::text()),
        kv(source, &d.description, theme::muted()),
    ];
    let change: Option<&Change> = match &d.measured {
        Measured::Pending => {
            lines.push(kv("here", "being measured…", theme::muted()));
            None
        }
        Measured::Unavailable(why) => {
            lines.push(kv("here", &format!("not measurable: {why}"), theme::fg(theme::HOT)));
            None
        }
        Measured::Done(change) => {
            let seen = observed(app, change, s.coarse);
            lines.push(worst_line(app, "here Δτ", &seen.delay, ps));
            if change.doppler.iter().any(|y| !y.is_empty()) {
                lines.push(worst_line(app, "here Δf", &seen.doppler, mhz));
            }
            let lost: Vec<&str> = (0..s.n_rx())
                .filter(|&j| change.delay.get(j).is_some_and(|y| y.iter().any(|x| !x.is_finite())))
                .map(|j| s.stations[j].code.as_str())
                .collect();
            if !lost.is_empty() {
                lines.push(kv("no value", &format!("NaN at {}", lost.join(" ")), theme::fg(theme::HOT)));
            }
            Some(change)
        }
    };
    // Wrapped text takes what it needs (estimated); the curves get the rest.
    let text_rows: u16 = lines.iter().map(|l| (l.width().max(1) as u16).div_ceil(inner.width.max(1))).sum();
    let text_rows = text_rows.min(inner.height.saturating_sub(if change.is_some() { 8 } else { 0 }));
    Paragraph::new(lines).wrap(Wrap { trim: false }).render(Rect { height: text_rows, ..inner }, buf);
    let Some(change) = change else { return };
    let plots = Rect { y: inner.y + text_rows, height: inner.height - text_rows, ..inner };
    if plots.height < 6 {
        return;
    }

    // The selected baseline and station against time, on the grid the defect was measured on; the enabled
    // defects together (recomputed on the full grid) alongside.
    let grid = s.time.coarse(s.coarse);
    let x = app.idx() / s.coarse.max(1) as f64;
    let win = (0.0, grid.n.saturating_sub(1) as f64);
    let coarse = |y: &[f64]| -> Vec<f64> { y.iter().step_by(s.coarse.max(1)).copied().collect() };
    let pair = format!("{}→{}", s.stations[app.reference].code, s.stations[app.sel].code);
    let code = &s.stations[app.sel].code;
    // a defect that leaves one observable alone gives its room to the other
    let moves = |rows: &[Vec<f64>]| rows.iter().flatten().any(|x| x.is_finite() && *x != 0.0);
    let has_doppler = change.doppler.get(app.sel).is_some_and(|y| !y.is_empty()) && moves(&change.doppler);
    let has_delay = moves(&change.delay) || !has_doppler;
    let empty = Rect { height: 0, ..plots };
    let [top, bottom] = match (has_delay, has_doppler) {
        (true, true) => Layout::vertical([Constraint::Fill(1), Constraint::Fill(1)]).areas(plots),
        (true, false) => [plots, empty],
        (false, _) => [empty, plots],
    };
    let together = app.overlay().filter(|_| app.enabled.get(app.defect) != Some(&true) || app.enabled_ids().len() > 1);
    let mut draw = |area: Rect,
                    title: String,
                    own: Vec<f64>,
                    all: Option<Vec<f64>>,
                    live: Vec<bool>,
                    color: Color,
                    unit: &str| {
        let mut label = vec![Span::styled(format!(" {title} "), theme::fg(color))];
        if all.is_some() {
            label.push(Span::styled("━ all enabled ", theme::fg(theme::MARS)));
        }
        Line::from(label).render(Rect { height: 1, ..area }, buf);
        let mut curves = vec![Curve { y: &own, live: Some(&live), color }];
        if let Some(all) = &all {
            curves.push(Curve { y: all, live: Some(&live), color: theme::MARS });
        }
        chart(buf, Rect { y: area.y + 1, height: area.height.saturating_sub(1), ..area }, &grid, &curves, win, x, unit);
    };
    let live: Vec<bool> = s.covisible(app.reference, app.sel).into_iter().step_by(s.coarse.max(1)).collect();
    if has_delay {
        draw(
            top,
            fit(&format!("Δτ {pair} · legacy − modern"), width),
            change.baseline(app.reference, app.sel),
            together.map(|c| coarse(&c.baseline(app.reference, app.sel))),
            live,
            theme::CREMA,
            "s",
        );
    }
    if has_doppler {
        let live: Vec<bool> = s.station_series[app.sel].visible.iter().step_by(s.coarse.max(1)).copied().collect();
        draw(
            bottom,
            fit(&format!("Δf {code} · legacy − modern"), width),
            change.doppler[app.sel].clone(),
            together.and_then(|c| c.doppler.get(app.sel)).map(|y| coarse(y)),
            live,
            theme::SIGNAL,
            "Hz",
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn magnitudes_and_peaks() {
        assert_eq!(
            (compact(479.3), compact(-1.357), compact(0.0049), compact(0.0)),
            ("479".into(), "1.36".into(), "0.005".into(), "0".into())
        );
        assert_eq!(compact(2.4e-5), "2e-5");
        assert_eq!(peak(&[1.0, f64::NAN, -3.0, 2.0]), Some((2, 3.0)));
        assert_eq!(peak(&[f64::NAN]), None);
        assert_eq!(worst(&[vec![1.0, -2.0], vec![f64::NAN], vec![0.5, 5.0]]), Some((2, 1, 5.0)));
    }
}
