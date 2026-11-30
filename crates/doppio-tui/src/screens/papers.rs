//! Papers: the two published residual offsets of PRIDE spacecraft positions against what doppio can and cannot
//! explain. Left of each panel the sky (offsets in mas, east to the left) with the published points and the
//! budget as vectors; underneath, offset against time with the prediction.
//!
//! Every number is a constant of `papers_data.rs`, which a script copies from `docs/verification/*.json`; the
//! published points of GR035 are the digitized Fig. 14 kept with the validation tests. Nothing here depends on
//! the loaded scene.

use std::sync::OnceLock;

use ratatui::buffer::Buffer;
use ratatui::layout::{Constraint, Layout, Rect};
use ratatui::style::{Color, Modifier, Style};
use ratatui::text::{Line, Span};
use ratatui::widgets::{Paragraph, Widget, Wrap};

use crate::app::App;
use crate::draw::{Braille, Frame2, Marks, panel, put};
use crate::papers_data::*;
use crate::theme;

/// Fig. 14 of Duev et al. 2016 (A&A 593, A34), digitized: (hours since 2013-12-28T00:00 UTC, displacement [mas])
/// of the RA and of the Dec markers. The file is test data of doppio-validate (see `REFERENCES.md`).
type Fig14 = (Vec<(f64, f64)>, Vec<(f64, f64)>);

fn fig14() -> &'static Fig14 {
    static POINTS: OnceLock<Fig14> = OnceLock::new();
    POINTS.get_or_init(|| {
        let csv = include_str!("../../../doppio-validate/tests/data/gr035/fig14_digitized.csv");
        let (mut ra, mut dec) = (vec![], vec![]);
        for line in csv.lines().filter(|l| !l.starts_with('#')) {
            let mut f = line.split(',');
            if let (Some(Ok(t)), Some(Ok(v)), Some(coord)) =
                (f.next().map(str::parse::<f64>), f.next().map(str::parse::<f64>), f.next())
            {
                if coord.trim() == "RA" { ra.push((t, v)) } else { dec.push((t, v)) }
            }
        }
        (ra, dec)
    })
}

/// The RA markers of Fig. 14 with the Dec marker nearest in time (within 3 minutes): (hours, [RA cos Dec, Dec]).
fn fig14_pairs() -> Vec<(f64, [f64; 2])> {
    let (ra, dec) = fig14();
    ra.iter()
        .filter_map(|&(t, x)| {
            let near = dec.iter().min_by(|a, b| (a.0 - t).abs().total_cmp(&(b.0 - t).abs()))?;
            ((near.0 - t).abs() < 0.05).then_some((t, [x, near.1]))
        })
        .collect()
}

pub fn view(app: &App, buf: &mut Buffer, area: Rect) {
    match (app.zoom(), area.width >= 150) {
        (0, true) => {
            let [left, right] = Layout::horizontal([Constraint::Fill(1), Constraint::Fill(1)]).areas(area);
            gr035(buf, left);
            em081c(buf, right);
        }
        (2, _) => em081c(buf, area),
        _ => gr035(buf, area),
    }
}

/// `(+0.06, -0.19)`.
fn pair(v: [f64; 2]) -> String {
    format!("({:+.2}, {:+.2})", v[0], v[1])
}

/// A vector on the sky plot: from `from` to `to` [mas], with a marker at its head. The table next to the plot is
/// the legend; `label` is written only where the vector leaves the frame.
struct Arrow {
    from: [f64; 2],
    to: [f64; 2],
    color: Color,
    dash: usize,
    glyph: &'static str,
    label: &'static str,
}

/// Offsets on the sky, east to the left, `half` mas to the edge: points, a 1-sigma ellipse, vectors head to tail.
/// A vector that leaves the frame is drawn to the edge and labelled there.
fn sky(
    buf: &mut Buffer,
    area: Rect,
    half: f64,
    points: &[([f64; 2], Color)],
    ellipse: Option<([f64; 2], [f64; 2])>,
    arrows: &[Arrow],
) {
    let mut c = Braille::new(area);
    let fr = Frame2::fit(&c, 0.0, 0.0, half);
    let at = |v: [f64; 2]| fr.to(-v[0], v[1]);
    let (ox, oy) = at([0.0, 0.0]);
    let (w, h) = c.size();
    c.line(0.0, oy, w, oy, theme::BORDER, 0, 4);
    c.line(ox, 0.0, ox, h, theme::BORDER, 0, 4);
    let rings = (half / 0.5).floor() as usize;
    for ring in 1..=rings {
        c.circle(ox, oy, ring as f64 * 0.5 * fr.scale, theme::BORDER, 0, if ring % 2 == 0 { 2 } else { 5 });
    }
    for (v, color) in points {
        let (px, py) = at(*v);
        c.dot(px, py, *color, 2);
    }
    if let Some((centre, sd)) = ellipse {
        for k in 0..180 {
            let a = f64::from(k) / 180.0 * std::f64::consts::TAU;
            let (px, py) = at([centre[0] + sd[0] * a.cos(), centre[1] + sd[1] * a.sin()]);
            c.dot(px, py, theme::HOT, 4);
        }
    }
    for arrow in arrows {
        let (a, b) = (at(arrow.from), at(arrow.to));
        c.line(a.0, a.1, b.0, b.1, arrow.color, 5, arrow.dash);
    }
    c.render(buf);

    let mut marks = Marks::new(area);
    marks.mark(buf, 0, 0, "", theme::muted(), Some(("N ↑  E ←", theme::muted())));
    let caption = format!("mas · ±{half:.1}");
    let cx = i32::from(area.width) - caption.chars().count() as i32 - 1;
    marks.mark(buf, cx, i32::from(area.height) - 1, "", theme::muted(), Some((&caption, theme::muted())));
    // heads, most important first; a head outside the frame is marked and named where the vector leaves it
    for arrow in arrows {
        let reach = arrow.to[0].abs().max(arrow.to[1].abs());
        let style = theme::fg(arrow.color).add_modifier(Modifier::BOLD);
        if reach <= half {
            let (x, y) = fr.cell(-arrow.to[0], arrow.to[1]);
            marks.mark(buf, x, y, arrow.glyph, style, None);
            continue;
        }
        let f = 0.88 * half / reach;
        let lerp = |k: usize| arrow.from[k] + (arrow.to[k] - arrow.from[k]) * f;
        let (x, y) = fr.cell(-lerp(0), lerp(1));
        let len = arrow.label.chars().count() as i32;
        // the name goes right of the head; near the right edge it goes left of it
        if x + 2 + len < i32::from(area.width) {
            marks.mark(buf, x, y, arrow.glyph, style, Some((&format!(" {}", arrow.label), theme::fg(arrow.color))));
        } else {
            marks.mark(buf, x, y, arrow.glyph, style, None);
            marks.mark(buf, x - len - 2, y, "", style, Some((&format!("{} ", arrow.label), theme::fg(arrow.color))));
        }
    }
    marks.mark(buf, fr.cell(0.0, 0.0).0, fr.cell(0.0, 0.0).1, "+", theme::muted(), Some((" a priori", theme::muted())));
    for ring in (1..=rings).filter(|r| r % 2 == 0) {
        let (x, y) = fr.cell(ring as f64 * 0.5, 0.0);
        put(buf, area, x - 1, y + 1, &format!("{}", ring / 2), theme::muted());
    }
}

/// One series of a time plot: (x, y) points, as dots or as a line.
struct Trace<'a> {
    points: &'a [(f64, f64)],
    color: Color,
    /// 0: dots; otherwise a line with this dash.
    line: usize,
}

/// Offset [mas] against time [hours]: `x` and `y` are the ranges shown, `shade` a time range to set apart.
/// The last row is the UTC axis; hours count on through midnight.
fn timeplot(
    buf: &mut Buffer,
    area: Rect,
    label: Line,
    x: (f64, f64),
    y: (f64, f64),
    shade: Option<(f64, f64)>,
    traces: &[Trace],
) {
    const GUTTER: u16 = 6;
    if area.width < GUTTER + 10 || area.height < 4 {
        return;
    }
    label.render(Rect { height: 1, ..area }, buf);
    let plot = Rect { x: area.x + GUTTER, y: area.y + 1, width: area.width - GUTTER, height: area.height - 2 };
    let mut c = Braille::new(plot);
    let (w, h) = c.size();
    let px = |t: f64| (t - x.0) / (x.1 - x.0) * (w - 1.0);
    let py = |v: f64| (y.1 - v) / (y.1 - y.0) * (h - 1.0);
    if let Some((a, b)) = shade {
        let tint = Style::new().bg(theme::lerp(theme::PANEL, theme::ROAST, 0.28));
        for col in (px(a) / 2.0).floor().max(0.0) as u16..((px(b) / 2.0).ceil() as u16).min(plot.width) {
            for row in 0..plot.height {
                if let Some(cell) = buf.cell_mut((plot.x + col, plot.y + row)) {
                    cell.set_style(tint);
                }
            }
        }
    }
    c.line(0.0, py(0.0), w, py(0.0), theme::BORDER, 0, 3);
    for trace in traces {
        if trace.line == 0 {
            for &(t, v) in trace.points {
                for (dx, dy) in [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0)] {
                    c.dot(px(t) + dx, py(v) + dy, trace.color, 3);
                }
            }
        } else {
            for seg in trace.points.windows(2) {
                c.line(px(seg[0].0), py(seg[0].1), px(seg[1].0), py(seg[1].1), trace.color, 2, trace.line);
            }
        }
    }
    c.render(buf);
    let row = |v: f64| (py(v) / 4.0).floor() as i32 + 1;
    for v in [y.1, 0.0, y.0] {
        put(buf, area, 0, row(v).clamp(1, i32::from(plot.height)), &format!("{v:>+5.1}"), theme::muted());
    }
    // UTC ticks every one to three hours
    let step = [0.5, 1.0, 2.0, 3.0].into_iter().find(|s| (x.1 - x.0) / s <= f64::from(plot.width) / 9.0).unwrap_or(6.0);
    let mut t = (x.0 / step).ceil() * step;
    while t <= x.1 {
        let col = (px(t) / 2.0).round() as i32 + i32::from(GUTTER);
        let (hh, mm) = ((t.rem_euclid(24.0)) as u32, (t.fract() * 60.0).round() as u32);
        if col >= i32::from(GUTTER) + 2 && col + 3 < i32::from(area.width) {
            put(buf, area, col - 2, i32::from(area.height) - 1, &format!("{hh:02}:{mm:02}"), theme::muted());
        }
        t += step;
    }
    put(buf, area, 0, i32::from(area.height) - 1, "UTC", theme::muted());
}

/// One row of a budget table: label, offset [mas], and a remark for tables wide enough to hold it.
fn row(label: &str, v: [f64; 2], color: Color, remark: &str) -> Line<'static> {
    Line::from(vec![
        Span::styled(format!(" {label:<26}"), theme::fg(color)),
        Span::styled(format!("{:>+5.2} {:>+5.2}", v[0], v[1]), theme::fg(color).add_modifier(Modifier::BOLD)),
        Span::styled(format!("  {remark}"), theme::muted()),
    ])
}

fn heading(text: &str) -> Line<'static> {
    Line::styled(format!(" {text:<26}{:>5} {:>5}", "RA·cδ", "Dec"), theme::muted())
}

/// Columns of a table without its remarks.
const TABLE: u16 = 39;

/// Renders a budget table; a narrow one loses its remarks rather than showing half of them.
fn table(buf: &mut Buffer, area: Rect, mut lines: Vec<Line<'static>>) {
    if area.width < TABLE + 30 {
        lines.iter_mut().filter(|l| l.spans.len() == 3).for_each(|l| l.spans.truncate(2));
    }
    Paragraph::new(lines).render(area, buf);
}

/// Rows of the longer of the two budget tables.
const TABLE_ROWS: u16 = 17;

/// The layout of one paper: (sky plot, table, time plots, caveats). A wide panel gives its left to the sky plot
/// and stacks table and time plots right of it; a narrow one puts the table next to a smaller sky plot and the
/// time plots underneath. The caveats come last; on a short terminal the time plots give way first.
fn layout(inner: Rect, time_rows: u16, text_rows: u16) -> (Rect, Rect, Rect, Rect) {
    if inner.width >= 130 && inner.height >= 30 {
        let [upper, text] = Layout::vertical([Constraint::Fill(1), Constraint::Length(6)]).areas(inner);
        let side = upper.height.min(upper.width * 2 / 5 / 2);
        let [left, right] = Layout::horizontal([Constraint::Length(side * 2), Constraint::Fill(1)]).areas(upper);
        let [table, time] = Layout::vertical([Constraint::Length(TABLE_ROWS + 1), Constraint::Fill(1)]).areas(right);
        return (Rect { height: side, ..left }, table, time, text);
    }
    let side = TABLE_ROWS.min(inner.height.saturating_sub(6)).min(inner.width.saturating_sub(TABLE) / 2).max(4);
    let time = match inner.height.saturating_sub(side + text_rows) {
        rows if rows >= 7 => rows.min(time_rows),
        _ => 0,
    };
    let [top, middle, bottom] =
        Layout::vertical([Constraint::Length(side), Constraint::Length(time), Constraint::Fill(1)]).areas(inner);
    let [sky, table] = Layout::horizontal([Constraint::Length(side * 2), Constraint::Fill(1)]).areas(top);
    (sky, table, middle, bottom)
}

fn gr035(buf: &mut Buffer, area: Rect) {
    let inner = panel(buf, area, format!(" {GR035_TITLE} "));
    let (sky_area, legend, time, text) = layout(inner, 16, 11);
    let predicted_dec = |walk: [f64; 2], step: [f64; 2]| [walk[0] + step[0], walk[1] + step[1]];
    let (after_eph, after_cal) = (GR035_DE405, predicted_dec(GR035_DE405, GR035_CALIBRATOR));

    // --- sky: the digitized markers, their mean, and the budget head to tail
    let inside = |t: f64| (GR035_WINDOW_H[0]..GR035_WINDOW_H[1]).contains(&t);
    let points: Vec<([f64; 2], Color)> = fig14_pairs()
        .into_iter()
        .map(|(t, v)| (v, if inside(t) { theme::SIGNAL } else { theme::SIGNAL_DIM }))
        .collect();
    let arrow = |from, to, color, dash, glyph, label| Arrow { from, to, color, dash, glyph, label };
    let arrows = [
        arrow(GR035_PUBLISHED, GR035_PUBLISHED, theme::HOT, 1, "✚", ""),
        arrow(after_cal, GR035_PREDICTED, theme::FOAM, 1, "◆", ""),
        arrow([0.0; 2], after_eph, theme::CARAMEL, 1, "●", ""),
        arrow(after_eph, after_cal, theme::CREMA, 1, "●", ""),
        arrow(GR035_PREDICTED, GR035_PUBLISHED, theme::HOT, 3, "", ""),
        arrow(GR035_GROUP_PREDICTED, GR035_GROUP_PREDICTED, theme::SIGNAL, 1, "◇", ""),
        arrow(GR035_DE421_PREDICTED, GR035_DE421_PREDICTED, theme::GOOD, 1, "◇", ""),
        arrow([0.0; 2], GR035_SHAPIRO, theme::MARS, 2, "✕", "double Shapiro"),
    ];
    sky(buf, sky_area, 1.7, &points, Some((GR035_PUBLISHED, GR035_PUBLISHED_SD)), &arrows);

    // --- the budget
    let hours = |h: f64| format!("{:02.0}:{:02.0}", h.rem_euclid(24.0).floor(), h.fract() * 60.0);
    let window = format!("{}–{} UTC", hours(GR035_WINDOW_H[0]), hours(GR035_WINDOW_H[1]));
    let n = format!(
        "± {:.2} {:.2}, n {}/{}",
        GR035_PUBLISHED_SD[0], GR035_PUBLISHED_SD[1], GR035_PUBLISHED_N[0], GR035_PUBLISHED_N[1]
    );
    let lines = vec![
        Line::styled(format!(" measured − a priori, mas · {window}"), theme::label()),
        heading("Fig. 14, digitized"),
        row("✚ published", GR035_PUBLISHED, theme::HOT, &n),
        Line::raw(""),
        heading("doppio vs DE440 + ICRF3"),
        row("● DE405 instead of DE440", GR035_DE405, theme::CARAMEL, "inferred, not recorded"),
        row("● calibrator J1232-0224", GR035_CALIBRATOR, theme::CREMA, "pypride's catalogue − ICRF3"),
        row("  everything else", GR035_REST, theme::TEXT, "stations, EOP, tides, media"),
        row("◆ predicted", GR035_PREDICTED, theme::FOAM, "the three rows together"),
        Line::raw(""),
        heading("published − predicted"),
        row("  IF the iono did no harm", GR035_REMAINDER, theme::FOAM, "the row above"),
        row("◇ iono at the group sign", GR035_GROUP_REMAINDER, theme::SIGNAL, "pypride's default; ◇ is its prediction"),
        row("  no ionosphere at all", GR035_NO_IONO_REMAINDER, theme::MUTED, ""),
        row("◇ if DE421 was used", GR035_DE421_REMAINDER, theme::GOOD, "◇ is its prediction"),
        Line::raw(""),
        row(
            "✕ double-counted Shapiro",
            GR035_SHAPIRO,
            theme::MARS,
            &format!("± {:.2} {:.2} from scan to scan: excluded", GR035_SHAPIRO_SD[0], GR035_SHAPIRO_SD[1]),
        ),
    ];
    table(buf, legend, lines);

    // --- against time: the markers, the prediction, and what the double Shapiro delay would have done
    if time.height > 0 {
        let (ra, dec) = fig14();
        let pick = |series: &[(f64, f64, f64)], dec: bool| -> Vec<(f64, f64)> {
            series.iter().map(|&(t, a, d)| (t, if dec { d } else { a })).collect()
        };
        let x = (18.0, 42.6);
        // with one plot's worth of rows only the declination, where most of the offset is
        let [top, bottom] = match time.height >= 12 {
            true => Layout::vertical([Constraint::Fill(1), Constraint::Fill(1)]).areas(time),
            false => [Rect { height: 0, ..time }, time],
        };
        for (area, name, published, dec) in [(top, "RA cos Dec", ra, false), (bottom, "Dec", dec, true)] {
            let (predicted, shapiro) = (pick(&GR035_HOURLY_PREDICTED, dec), pick(&GR035_HOURLY_SHAPIRO, dec));
            let label = Line::from(vec![
                Span::styled(format!(" {name} "), theme::label()),
                Span::styled("▪ Fig. 14 ", theme::fg(theme::SIGNAL)),
                Span::styled("━ predicted ", theme::fg(theme::FOAM)),
                Span::styled("╌ double Shapiro ", theme::fg(theme::MARS)),
                Span::styled("█", theme::fg(theme::lerp(theme::PANEL, theme::ROAST, 0.5))),
                Span::styled(" best range", theme::muted()),
            ]);
            let traces = [
                Trace { points: &shapiro, color: theme::MARS, line: 2 },
                Trace { points: &predicted, color: theme::FOAM, line: 1 },
                Trace { points: published, color: theme::SIGNAL, line: 0 },
            ];
            timeplot(buf, area, label, x, (-2.2, 1.2), Some((GR035_WINDOW_H[0], GR035_WINDOW_H[1])), &traces);
        }
    }

    // --- what the numbers do and do not say
    let late = GR035_WINDOWS[GR035_WINDOWS.len() - 1];
    let caveats = format!(
        "The {} mas of Fig. 14 are reproduced to {} by two a priori inputs, not by a delay-model bug: the DE405 \
         ephemeris and the catalogue position of the phase calibrator. That holds IF the ionosphere did no harm in \
         the original correlation: applied at the group sign, pypride's default, {} are left; with DE421 instead \
         of DE405, {}. That DE405 was used is inferred from the code's defaults, not recorded. The double-counted \
         Shapiro delay of delay_nf_moyer would smear the image by several mas (baseline rms {:.0} ps, still {:.0} ps \
         after the best offset) and is excluded by the figure. Not explained: {}–{} UTC, observed {} against \
         predicted {}.",
        pair(GR035_PUBLISHED),
        pair(GR035_REMAINDER),
        pair(GR035_GROUP_REMAINDER),
        pair(GR035_DE421_REMAINDER),
        GR035_SHAPIRO_RMS_PS[0],
        GR035_SHAPIRO_RMS_PS[1],
        hours(late.0),
        hours(late.1),
        pair([late.2, late.3]),
        pair([late.4, late.5]),
    );
    footnote(
        buf,
        text,
        &caveats,
        &format!("docs/verification/gr035_offsets.json, fig14_digitized.csv · against {GR035_TRUTH}"),
    );
}

fn em081c(buf: &mut Buffer, area: Rect) {
    let inner = panel(buf, area, format!(" {EM081C_TITLE} "));
    let (sky_area, legend, time, text) = layout(inner, 16, 11);
    // centimetres of zenith delay that give the published offset, by least squares along the troposphere vector
    let t = EM081C_TROPO_CM;
    let cm = (EM081C_PUBLISHED[0] * t[0] + EM081C_PUBLISHED[1] * t[1]) / (t[0] * t[0] + t[1] * t[1]);
    let scaled = [t[0] * cm, t[1] * cm];

    let arrow = |from, to, color, dash, glyph, label| Arrow { from, to, color, dash, glyph, label };
    let arrows = [
        arrow(EM081C_PUBLISHED, EM081C_PUBLISHED, theme::HOT, 1, "✚", ""),
        arrow([0.0; 2], EM081C_MIXED, theme::CARAMEL, 1, "●", ""),
        arrow([0.0; 2], scaled, theme::SIGNAL, 2, "", ""),
        arrow([0.0; 2], t, theme::SIGNAL, 1, "●", ""),
        arrow(EM081C_DE405, EM081C_DE405, theme::CREMA, 1, "◇", ""),
        arrow(EM081C_DE421, EM081C_DE421, theme::GOOD, 1, "◇", ""),
        arrow(EM081C_EARTH_SHAPIRO, EM081C_EARTH_SHAPIRO, theme::FOAM, 1, "◇", ""),
        arrow([0.0; 2], EM081C_SHAPIRO, theme::MARS, 2, "✕", "double Shapiro"),
    ];
    sky(buf, sky_area, 1.9, &[], None, &arrows);

    // the published value and the rows are means over the whole session, not over the best range of Fig. 10
    let session = [EM081C_TROPO_SCANS[0].0, EM081C_TROPO_SCANS[EM081C_TROPO_SCANS.len() - 1].0];
    let range = format!(
        "{:02.0}:{:02.0}–{:02.0}:{:02.0} UTC",
        session[0].floor(),
        session[0].fract() * 60.0,
        session[1].floor(),
        session[1].fract() * 60.0
    );
    let lines = vec![
        Line::styled(format!(" measured − a priori, mas · {range}"), theme::label()),
        heading("Fig. 10, read by eye"),
        row("✚ published", EM081C_PUBLISHED, theme::HOT, "about 1.2 km at Venus"),
        Line::raw(""),
        heading("a priori and model errors"),
        row(
            "● mixed DE405 and DE421",
            EM081C_MIXED,
            theme::CARAMEL,
            "spacecraft on DE405, Earth on DE421: the wrong sign",
        ),
        row("◇ DE405 throughout", EM081C_DE405, theme::CREMA, "south"),
        row("◇ DE421 throughout", EM081C_DE421, theme::GOOD, "south"),
        row(
            "◇ Earth's term dropped",
            EM081C_EARTH_SHAPIRO,
            theme::FOAM,
            "north, a quarter of it, if the 2012 code did",
        ),
        row(
            "✕ double-counted Shapiro",
            EM081C_SHAPIRO,
            theme::MARS,
            "excluded by its size and by the paper's equations",
        ),
        Line::raw(""),
        heading("the paper's explanation"),
        row("● troposphere, 1 cm short", t, theme::SIGNAL, "under-modelled at every station"),
        row(&format!("╌ the same × {cm:.1} cm"), scaled, theme::SIGNAL, "what the published offset needs"),
    ];
    table(buf, legend, lines);

    if time.height > 0 {
        let needed: Vec<(f64, f64)> = EM081C_TROPO_SCANS.iter().map(|&(h, v)| (h, v * cm)).collect();
        let label = Line::from(vec![
            Span::styled(" Dec ", theme::label()),
            Span::styled("▪ Fig. 9 peaks, by eye ", theme::fg(theme::HOT)),
            Span::styled(format!("━ tropo 1 cm ╌ {cm:.1} cm "), theme::fg(theme::SIGNAL)),
            Span::styled("━ DE405 + DE421 ", theme::fg(theme::CARAMEL)),
            Span::styled("█", theme::fg(theme::lerp(theme::PANEL, theme::ROAST, 0.5))),
            Span::styled(" best range", theme::muted()),
        ]);
        let traces = [
            Trace { points: &EM081C_MIXED_SCANS, color: theme::CARAMEL, line: 1 },
            Trace { points: &EM081C_TROPO_SCANS, color: theme::SIGNAL, line: 1 },
            Trace { points: &needed, color: theme::SIGNAL, line: 3 },
            Trace { points: &EM081C_FIG9, color: theme::HOT, line: 0 },
        ];
        let x = (EM081C_TROPO_SCANS[0].0 - 0.1, EM081C_TROPO_SCANS[EM081C_TROPO_SCANS.len() - 1].0 + 0.1);
        timeplot(buf, time, label, x, (-1.2, 2.2), Some((EM081C_RANGE_H[0], EM081C_RANGE_H[1])), &traces);
    }

    let caveats = format!(
        "No a priori or model error reproduces the published {} mas. The mixed ephemeris (spacecraft on DE405, \
         Earth on DE421) gives {}: {:.0} % of the size, the wrong sign; every ephemeris variant points south, so \
         correcting for it makes the unexplained offset larger. A zenith troposphere under-modelled by 1 cm at \
         every station gives {} mas per cm, north and almost nothing in RA: the paper's own explanation, a \
         differential troposphere error, is supported in sign and size, not proven. The 2011 phases and ray-traced \
         delays are not available.",
        pair(EM081C_PUBLISHED),
        pair(EM081C_MIXED),
        100.0 * (EM081C_MIXED[1] / EM081C_PUBLISHED[1]).abs(),
        pair(t),
    );
    footnote(buf, text, &caveats, &format!("docs/verification/em081c_offsets.json · against {EM081C_TRUTH}"));
}

/// The caveats, with the source of the numbers on the last row.
fn footnote(buf: &mut Buffer, area: Rect, caveats: &str, source: &str) {
    if area.height == 0 {
        return;
    }
    let text = Rect { x: area.x + 1, width: area.width.saturating_sub(2), height: area.height - 1, ..area };
    Paragraph::new(caveats).style(theme::text()).wrap(Wrap { trim: true }).render(text, buf);
    let source = crate::draw::fit(&format!("source: {source}"), area.width.saturating_sub(2) as usize);
    put(buf, area, 1, i32::from(area.height) - 1, &source, theme::fg(theme::SIGNAL_DIM));
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The digitized figure is read whole, and its best window gives the published mean of the verification JSON.
    #[test]
    fn digitized_figure_matches_the_published_mean() {
        let (ra, dec) = fig14();
        assert_eq!((ra.len(), dec.len()), (150, 165));
        for (points, published, n) in
            [(ra, GR035_PUBLISHED[0], GR035_PUBLISHED_N[0]), (dec, GR035_PUBLISHED[1], GR035_PUBLISHED_N[1])]
        {
            let inside: Vec<f64> =
                points.iter().filter(|p| (GR035_WINDOW_H[0]..GR035_WINDOW_H[1]).contains(&p.0)).map(|p| p.1).collect();
            assert_eq!(inside.len(), n as usize);
            let mean = inside.iter().sum::<f64>() / inside.len() as f64;
            assert!((mean - published).abs() < 1e-3, "mean {mean} against published {published}");
        }
        // most RA markers find their Dec marker
        assert!(fig14_pairs().len() > 120);
    }

    /// The budget adds up as the screen says it does.
    #[test]
    fn budget_adds_up() {
        for k in 0..2 {
            let sum = GR035_DE405[k] + GR035_CALIBRATOR[k] + GR035_REST[k];
            assert!((sum - GR035_PREDICTED[k]).abs() < 1e-3);
            // the remainders are means of point-by-point differences: equal to the difference of the means to
            // the rounding of the JSON
            assert!((GR035_PUBLISHED[k] - GR035_PREDICTED[k] - GR035_REMAINDER[k]).abs() < 0.03);
            assert!((GR035_PUBLISHED[k] - GR035_GROUP_PREDICTED[k] - GR035_GROUP_REMAINDER[k]).abs() < 0.03);
        }
        // the mixed ephemeris of EM081c points south, the troposphere and the published offset north
        let signs = [EM081C_MIXED[1], EM081C_TROPO_CM[1], EM081C_PUBLISHED[1]].map(f64::signum);
        assert_eq!(signs, [-1.0, 1.0, 1.0]);
    }
}
