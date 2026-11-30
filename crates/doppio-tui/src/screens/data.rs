//! Data: the files behind the scene and what a reader must know about the run, straight from `Scene::data` and
//! `Meta::notes`.

use ratatui::buffer::Buffer;
use ratatui::layout::{Constraint, Layout, Rect};
use ratatui::style::{Modifier, Style};
use ratatui::text::{Line, Span};
use ratatui::widgets::{Cell, Paragraph, Row, Table, Widget, Wrap};

use crate::app::App;
use crate::draw::panel;
use crate::math::utc_string;
use crate::scene::DataStatus;
use crate::theme;

fn size(bytes: u64) -> String {
    match bytes {
        0 => "–".into(),
        b if b >= 1 << 20 => format!("{:.1} MB", b as f64 / f64::from(1 << 20)),
        b if b >= 1 << 10 => format!("{:.1} kB", b as f64 / 1024.0),
        b => format!("{b} B"),
    }
}

pub fn view(app: &App, buf: &mut Buffer, area: Rect) {
    let s = &app.scene;
    let notes = 6 + s.meta.notes.len().min(8) as u16;
    let [top, bottom] =
        Layout::vertical([Constraint::Fill(1), Constraint::Length(notes.min(area.height / 2))]).areas(area);

    let count = |status: DataStatus| s.data.iter().filter(|d| d.status == status).count();
    let mut title = format!(" data · {} entries · {}", s.data.len(), size(s.data.iter().map(|d| d.bytes).sum()));
    for (status, word) in [(DataStatus::Ok, "fetched"), (DataStatus::Local, "local"), (DataStatus::Demo, "model")] {
        if count(status) > 0 {
            title += &format!(" · {} {word}", count(status));
        }
    }
    let inner = panel(buf, top, title + " ");
    let narrow = inner.width < 96;
    // Header and its margin take two rows; the list scrolls to keep the selected row in view.
    let visible = (inner.height as usize).saturating_sub(2);
    let first = (app.data_row + 1).saturating_sub(visible);
    let rows = s.data.iter().enumerate().skip(first).take(visible).map(|(i, d)| {
        let (dot, color, word) = match d.status {
            DataStatus::Ok => ("●", theme::GOOD, "fetched"),
            DataStatus::Local => ("●", theme::CARAMEL, "local"),
            DataStatus::Demo => ("○", theme::SIGNAL, "model"),
        };
        let row = Row::new([
            Cell::new(Span::styled(d.kind.as_str(), theme::label())),
            Cell::new(Span::styled(d.name.as_str(), theme::text())),
            Cell::new(Span::styled(d.detail.as_str(), theme::muted())),
            Cell::new(Line::styled(size(d.bytes), theme::muted()).right_aligned()),
            Cell::new(Line::from(vec![
                Span::styled(dot, theme::fg(color)),
                Span::styled(format!(" {word}"), theme::fg(color)),
            ])),
        ]);
        if i == app.data_row { row.style(Style::new().bg(theme::ROAST).add_modifier(Modifier::BOLD)) } else { row }
    });
    let header =
        Row::new(["used as", "file", "sha256 · origin", "size", "status"]).style(theme::muted()).bottom_margin(1);
    let widths = [
        Constraint::Length(if narrow { 14 } else { 36 }),
        Constraint::Length(if narrow { 24 } else { 54 }),
        Constraint::Fill(1),
        Constraint::Length(10),
        Constraint::Length(9),
    ];
    Table::new(rows, widths).header(header).column_spacing(2).render(inner, buf);
    // The selected row in full, under the table when it leaves room.
    let used = (s.data.len().min(visible) + 3) as u16;
    if let Some(d) = s.data.get(app.data_row).filter(|d| !d.more.is_empty() && inner.height >= used + 4) {
        let lines = vec![
            Line::from(vec![
                Span::styled(format!(" ▸ {} ", d.name), theme::strong()),
                Span::styled(d.kind.clone(), theme::label()),
            ]),
            Line::styled(format!("   {}", d.more), theme::muted()),
        ];
        let rect = Rect { y: inner.y + used, height: inner.height - used, ..inner };
        Paragraph::new(lines).wrap(Wrap { trim: false }).render(rect, buf);
    }

    let inner = panel(buf, bottom, " scene ");
    let t = &s.time;
    let kv = |k: &str, v: String| {
        Line::from(vec![Span::styled(format!(" {k:<11}"), theme::label()), Span::styled(v, theme::text())])
    };
    let floats = |v: &[Vec<f64>]| v.iter().map(Vec::len).sum::<usize>();
    let per_baseline = s.baselines.first().map_or(0, |b| {
        floats(&[b.delay.clone(), b.u.clone(), b.v.clone(), b.w.clone()])
            + b.terms.additive().iter().map(|t| t.1.len()).sum::<usize>()
    });
    let samples = s.baselines.len() * per_baseline + s.stations.len() * t.n * 8;
    let mut lines = vec![
        kv("source", format!("{} · {} {}", s.meta.source, s.meta.experiment, s.meta.description)),
        kv("window", format!("{} → {} UTC", utc_string(t.epoch_unix), utc_string(t.epoch_unix + t.span()))),
        kv("grid", format!("{} samples every {} s", t.n, t.step)),
        kv(
            "contents",
            format!(
                "{} stations ({} receiving), {} baselines, {} scans, {} defects, {} events",
                s.stations.len(),
                s.n_rx(),
                s.baselines.len(),
                s.scans.len(),
                s.defects.len(),
                s.events.len()
            ),
        ),
        kv("in memory", format!("{:.0} MB of series", samples as f64 * 8.0 / 1e6)),
    ];
    let note = if s.meta.synthetic { theme::fg(theme::HOT) } else { theme::muted() };
    lines.extend(
        s.meta
            .notes
            .iter()
            .map(|n| Line::from(vec![Span::styled(" note       ", theme::label()), Span::styled(n.clone(), note)])),
    );
    Paragraph::new(lines).wrap(Wrap { trim: false }).render(inner, buf);
}
