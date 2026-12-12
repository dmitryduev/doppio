//! Observables: the delay of the selected baseline and the Doppler shift of the selected station against time, as
//! totals, term by term, or as the legacy-minus-doppio residual; and the fringe waterfall.
//!
//! The waterfall shows `cos(2 pi nu tau(t))` over time and frequency channel for one delay term: the fringes that
//! a correlator would be left with if its model lacked that term. The time span adapts so that the fringes stay
//! resolved; they speed up, slow down and tilt with the delay and its rate.

use std::f64::consts::TAU;

use ratatui::buffer::Buffer;
use ratatui::layout::{Constraint, Layout, Rect};
use ratatui::style::Color;

use crate::app::{App, Legacy};
use crate::draw::{Curve, chart, fit, heatmap, panel, plot, put, put_centered, time_axis};
use crate::math::{eng, mhz, ps, sample};
use crate::theme;

const TERM_COLORS: [Color; 6] = [theme::CREMA, theme::MARS, theme::GOOD, theme::SIGNAL, theme::FOAM, theme::CARAMEL];
const WATERFALL: [&str; 5] =
    ["near-field curvature", "troposphere", "ionosphere", "gravitational delay", "legacy defects"];

pub fn view(app: &App, buf: &mut Buffer, area: Rect) {
    if app.focus {
        return waterfall(app, buf, area);
    }
    let rows = (area.height / 4).clamp(5, 14);
    let [charts, fall] = Layout::vertical([Constraint::Fill(1), Constraint::Length(rows)]).areas(area);
    waterfall(app, buf, fall);
    let win = app.window([None, Some(8.0), Some(2.0), Some(0.5)][app.zoom().min(3)]);
    match app.mode() {
        1 => terms(app, buf, charts, win),
        mode => totals(app, buf, charts, win, mode == 2),
    }
}

/// The selected baseline as (index, sign) with sign -1 when stored reversed, and its co-visibility mask.
fn baseline(app: &App) -> Option<(usize, f64, Vec<bool>)> {
    let s = &app.scene;
    let (b, flip) = s.baseline(app.reference, app.sel)?;
    Some((b, if flip { -1.0 } else { 1.0 }, s.covisible(app.reference, app.sel)))
}

fn name(app: &App) -> String {
    format!("{}→{}", app.scene.stations[app.reference].code, app.scene.stations[app.sel].code)
}

/// What the legacy overlay is made of, for a title `room` cells wide.
fn legacy_state(app: &App, room: usize) -> String {
    match &app.legacy {
        Legacy::Off => "no defect switched on (museum: 7, enter)".into(),
        Legacy::Computing => "recomputing with the enabled defects…".into(),
        Legacy::Failed(why) => fit(why, room),
        Legacy::Ready(_) => fit(&app.enabled_ids().join(" + "), room),
    }
}

/// Legacy minus modern delay of the selected baseline [s]; empty while there is nothing to show.
fn legacy_delay(app: &App) -> Vec<f64> {
    app.overlay().map_or(vec![], |c| c.baseline(app.reference, app.sel))
}

fn totals(app: &App, buf: &mut Buffer, area: Rect, win: (f64, f64), residual: bool) {
    let (s, x) = (&app.scene, app.idx());
    let [top, bottom] = Layout::vertical([Constraint::Fill(1), Constraint::Fill(1)]).areas(area);
    let zoom = ["", " · 8 h", " · 2 h", " · 30 min"][app.zoom().min(3)];
    let room = (area.width as usize).saturating_sub(56);
    let code = &s.stations[app.sel].code;

    // Delay.
    let live = baseline(app).map(|b| b.2);
    let (y, title) = if residual {
        let y = legacy_delay(app);
        let now = if y.is_empty() { String::new() } else { format!("· {} ", ps(sample(&y, x))) };
        (y, format!(" delay {} · legacy − modern · {}{zoom} {now}", name(app), legacy_state(app, room)))
    } else if let Some((b, sign, _)) = baseline(app) {
        let y: Vec<f64> = s.baselines[b].delay.iter().map(|v| sign * v).collect();
        let title = format!(" delay {} · total{zoom} · {} ", name(app), eng(sample(&y, x), "s"));
        (y, title)
    } else {
        (vec![], " delay · select a second station ".into())
    };
    let inner = panel(buf, top, title);
    chart(buf, inner, &s.time, &[Curve { y: &y, live: live.as_deref(), color: theme::CREMA }], win, x, "s");

    // Doppler.
    let st = &s.station_series[app.sel];
    let (y, title) = if st.doppler.is_empty() {
        (vec![], format!(" Doppler {code} · no uplink table (--uplink FILE): nothing to predict "))
    } else if residual {
        let y = app.overlay().and_then(|c| c.doppler.get(app.sel)).cloned().unwrap_or_default();
        let now = if y.is_empty() { String::new() } else { format!("· {} ", mhz(sample(&y, x))) };
        (y, format!(" Doppler {code} · legacy − modern · {}{zoom} {now}", legacy_state(app, room)))
    } else {
        let title = format!(" Doppler {code} · total{zoom} · {} ", eng(sample(&st.doppler, x), "Hz"));
        (st.doppler.clone(), title)
    };
    let inner = panel(buf, bottom, title);
    chart(buf, inner, &s.time, &[Curve { y: &y, live: Some(&st.visible), color: theme::SIGNAL }], win, x, "Hz");
}

/// Small multiples: one strip per term, each on its own scale, delay on the left and Doppler on the right.
fn terms(app: &App, buf: &mut Buffer, area: Rect, win: (f64, f64)) {
    let (s, x) = (&app.scene, app.idx());
    let [left, right] = Layout::horizontal([Constraint::Fill(1), Constraint::Fill(1)]).areas(area);
    let strips = |buf: &mut Buffer, inner: Rect, series: &[(&str, Vec<f64>)], live: &[bool], unit: &str| {
        const GUTTER: u16 = 15;
        if inner.width < GUTTER + 6 || inner.height < 3 {
            return;
        }
        // Every strip gets at least two rows; terms that do not fit are named on the axis row.
        let count = (series.len() as u16).min((inner.height - 1) / 2).max(1);
        let (each, extra) = ((inner.height - 1) / count, (inner.height - 1) % count);
        let mut top = inner.y;
        for (k, (name, y)) in series.iter().take(count as usize).enumerate() {
            let color = TERM_COLORS[k % TERM_COLORS.len()];
            let rows = each + u16::from((k as u16) < extra);
            let rect = Rect { x: inner.x + GUTTER, y: top, width: inner.width - GUTTER, height: rows };
            let gutter = Rect { x: inner.x, width: GUTTER, ..rect };
            top += rows;
            let range = plot(buf, rect, &[Curve { y, live: Some(live), color }], win, x);
            put(buf, gutter, 1, 0, name, theme::fg(color));
            put(buf, gutter, 1, 1, &eng(sample(y, x), unit), theme::text());
            if let Some((lo, hi)) = range.filter(|_| rows >= 4) {
                put(buf, gutter, 1, i32::from(rows) - 1, &format!("±{}", eng((hi - lo) / 2.0, unit)), theme::muted());
            }
        }
        time_axis(buf, Rect { x: inner.x + GUTTER, y: top, width: inner.width - GUTTER, height: 1 }, &s.time, win);
        if series.len() > count as usize {
            put(
                buf,
                inner,
                1,
                i32::from(top - inner.y),
                &format!("+{} more", series.len() - count as usize),
                theme::muted(),
            );
        }
    };

    if let Some((b, sign, live)) = baseline(app) {
        let bl = &s.baselines[b];
        let title = format!(" delay {} · terms · {} ", name(app), eng(sign * sample(&bl.delay, x), "s"));
        let inner = panel(buf, left, title);
        let scaled = |y: &[f64]| y.iter().map(|v| sign * v).collect();
        let mut series: Vec<(&str, Vec<f64>)> = bl.terms.additive().into_iter().map(|(n, y)| (n, scaled(y))).collect();
        if !bl.terms.clock.is_empty() {
            series.push(("clock, apart", scaled(&bl.terms.clock)));
        }
        strips(buf, inner, &series, &live, "s");
    } else {
        panel(buf, left, " delay · select a second station ");
    }
    let (st, code) = (&s.station_series[app.sel], &s.stations[app.sel].code);
    if st.terms.is_empty() {
        panel(buf, right, format!(" Doppler {code} · no uplink table (--uplink FILE): nothing to predict "));
        return;
    }
    let inner = panel(buf, right, format!(" Doppler {code} · terms · {} ", eng(sample(&st.doppler, x), "Hz")));
    let series: Vec<(&str, Vec<f64>)> = st.terms.iter().map(|t| (t.name, t.y.clone())).collect();
    strips(buf, inner, &series, &st.visible, "Hz");
}

fn waterfall(app: &App, buf: &mut Buffer, area: Rect) {
    let (s, x) = (&app.scene, app.idx());
    let which = app.waterfall.min(WATERFALL.len() - 1);
    // The delay series behind the fringes [s], who it belongs to, and when both its stations see the target.
    let (tau, pair, live): (Vec<f64>, String, Vec<bool>) = match baseline(app) {
        Some((_, _, live)) if which == 4 => (legacy_delay(app), name(app), live),
        Some((b, sign, live)) => {
            let t = &s.baselines[b].terms;
            let series = [&t.curvature, &t.troposphere, &t.ionosphere, &t.gravitational][which];
            (series.iter().map(|v| sign * v).collect(), name(app), live)
        }
        None => (vec![], String::new(), vec![]),
    };
    let (f0, bw) = s.meta.subband;
    let title =
        format!(" fringes {pair} · {} · {:.0}–{:.0} MHz · w next ", WATERFALL[which], f0 / 1e6, (f0 + bw) / 1e6);
    let inner = panel(buf, area, title);
    if tau.is_empty() || inner.height < 2 || inner.width < 8 {
        let why =
            if which == 4 { legacy_state(app, inner.width as usize) } else { "not modelled in this scene".into() };
        put_centered(buf, inner, i32::from(inner.width) / 2, i32::from(inner.height) / 2, &why, theme::muted());
        return;
    }
    let img = Rect { height: inner.height - 1, ..inner };
    // One time span for the whole experiment: the longest whose fastest fringe, while both stations see the target,
    // still takes six pixels per turn. With the span fixed, the fringes visibly speed up and slow down.
    let step = s.time.step;
    let rate = |k: usize| ((tau[(k + 1).min(tau.len() - 1)] - tau[k]) / step * (f0 + bw / 2.0)).abs();
    let on = |k: usize| live.get(k).copied().unwrap_or(false);
    let fastest = (0..tau.len()).filter(|&k| on(k) || !live.contains(&true)).map(rate).fold(0.0, f64::max);
    const LADDER: [f64; 14] =
        [43_200.0, 28_800.0, 14_400.0, 7200.0, 3600.0, 1800.0, 1200.0, 600.0, 300.0, 120.0, 60.0, 30.0, 20.0, 10.0];
    let span = LADDER.into_iter().find(|span| fastest * span / f64::from(img.width) <= 1.0 / 6.0).unwrap_or(10.0);
    heatmap(buf, img, |px, py, nx, ny| {
        let t = x + ((px as f64 + 0.5) / nx as f64 - 0.5) * span / step;
        let nu = f0 + bw * (1.0 - (py as f64 + 0.5) / ny as f64);
        let color = theme::fringe((TAU * nu * sample(&tau, t)).cos());
        // No fringes to be had while the baseline is off source: those columns are dimmed.
        if on(t.round().max(0.0) as usize) { color } else { theme::lerp(color, theme::PANEL, 0.7) }
    });
    // Axis: the span, with "now" in the middle.
    let label = |sec: f64| {
        if sec >= 3600.0 {
            format!("{:.0} h", sec / 3600.0)
        } else if sec >= 60.0 {
            format!("{:.0} min", sec / 60.0)
        } else {
            format!("{sec:.0} s")
        }
    };
    let row = i32::from(inner.height) - 1;
    put(buf, inner, 0, row, &format!("−{}", label(span / 2.0)), theme::muted());
    let right = format!("+{}", label(span / 2.0));
    put(buf, inner, i32::from(inner.width) - right.chars().count() as i32, row, &right, theme::muted());
    let now =
        format!("▲ now · residual {} · {:+.2} turns", eng(sample(&tau, x), "s"), sample(&tau, x) * (f0 + bw / 2.0));
    put_centered(buf, inner, i32::from(inner.width) / 2, row, &now, theme::fg(theme::CREMA));
}
