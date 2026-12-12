//! The frame around the screens: header tabs, footer clock, help overlay, boot animation. `view` is a pure function
//! of `App`.

use ratatui::Frame;
use ratatui::buffer::Buffer;
use ratatui::layout::{Constraint, Layout, Rect};
use ratatui::style::{Color, Modifier, Style};
use ratatui::text::{Line, Span};
use ratatui::widgets::{Block, Clear, Paragraph, Widget, Wrap};
use tachyonfx::{Effect, Interpolation, Motion, fx};
use tui_big_text::{BigText, PixelSize};

use crate::app::{App, BOOT_SECS, Legacy, SPEEDS, Screen};
use crate::draw::{fit, panel, put, put_centered};
use crate::math::{mhz, ps, sample, utc_string};
use crate::{screens, theme};

/// The transition played over the content area when the screen changes: a short sweep in the direction of travel.
pub fn transition(forward: bool) -> Effect {
    let motion = if forward { Motion::LeftToRight } else { Motion::RightToLeft };
    fx::sweep_in(motion, 18, 0, theme::BG, (260, Interpolation::QuadOut))
}

/// The fade from the boot animation into the first screen.
pub fn boot_fade() -> Effect {
    fx::fade_from(theme::BG, theme::BG, (500, Interpolation::QuadOut))
}

/// Area of the frame the screens draw into (everything but the header and footer rows).
pub fn content(area: Rect) -> Rect {
    Rect { y: area.y + 1, height: area.height.saturating_sub(2), ..area }
}

pub fn view(app: &App, f: &mut Frame) {
    let area = f.area();
    render(app, f.buffer_mut(), area);
}

pub fn render(app: &App, buf: &mut Buffer, area: Rect) {
    Block::new().style(Style::new().bg(theme::BG).fg(theme::TEXT)).render(area, buf);
    if area.width < 40 || area.height < 10 {
        let msg = if area.width >= 25 { "crema needs 40 x 10 cells" } else { "too small" };
        put_centered(buf, area, i32::from(area.width) / 2, i32::from(area.height) / 2, msg, theme::muted());
        return;
    }
    if let Some(b) = app.boot {
        return boot(app, buf, area, b);
    }
    if let Some(e) = &app.explore {
        return crate::explore::render(app, e, buf, area);
    }
    header(app, buf, Rect { height: 1, ..area });
    footer(app, buf, Rect { y: area.bottom() - 1, height: 1, ..area });
    screens::view(app, buf, content(area));
    if app.help {
        help(app, buf, area);
    }
}

/// The badges right of the logo: what every frame must say about its numbers. Narrow terminals get short ones.
fn badges(app: &App, width: u16) -> Vec<(String, Color)> {
    let mut out = vec![];
    if app.scene.meta.synthetic {
        out.push((if width < 100 { " DEMO " } else { " DEMO synthetic " }.to_string(), theme::HOT));
    }
    // a planned observation (the notes of `doppio::library::planning_context` say so), and what it had to assume
    let notes = &app.scene.meta.notes;
    if notes.iter().any(|n| n.starts_with("EXTRAPOLATED")) {
        out.push((if width < 100 { " EXTRAP " } else { " EXTRAPOLATED " }.to_string(), theme::HOT));
    }
    if notes.iter().any(|n| n.starts_with("PLANNING GRADE")) {
        out.push((if width < 100 { " PLAN " } else { " PLANNING GRADE " }.to_string(), theme::HOT));
    } else if notes.iter().any(|n| n.starts_with("planning context")) {
        out.push((if width < 100 { " PLAN " } else { " PLANNED " }.to_string(), theme::CARAMEL));
    }
    let on = app.enabled.iter().filter(|on| **on).count();
    if on > 0 {
        out.push((if width < 100 { format!(" L{on} ") } else { format!(" LEGACY {on} ") }, theme::MARS));
    }
    out
}

/// Tab labels and their x positions from column `start` of a terminal `width` cells wide: full titles, short ones
/// or bare numbers, whatever fits. `titles`: (full, short) per tab.
pub fn lay_tabs(titles: &[(&str, &str)], start: u16, width: u16) -> Vec<(u16, String)> {
    let label = |i: usize, style: usize| match style {
        3 => format!("{} ", i + 1),
        _ => format!(" {} {} ", i + 1, [titles[i].0, titles[i].1, ""][style]).replace("  ", " "),
    };
    let fits = |style: &usize| {
        start + (0..titles.len()).map(|i| label(i, *style).chars().count() as u16).sum::<u16>() <= width
    };
    let style = (0..4).find(fits).unwrap_or(3);
    let mut x = start;
    (0..titles.len())
        .map(|i| {
            let label = label(i, style);
            let at = x;
            x += label.chars().count() as u16;
            (at, label)
        })
        .collect()
}

/// (Full, short) titles of the screens.
fn titles() -> Vec<(&'static str, &'static str)> {
    const SHORT: [&str; 9] = ["Mission", "Orrery", "Globe", "Wave", "Obs", "uv", "Bugs", "Data", "Papers"];
    Screen::ALL.iter().map(|s| (s.title(), SHORT[s.index()])).collect()
}

/// Column of the first tab: right of the logo and the badges.
fn tabs_start(badges: &[(String, Color)]) -> u16 {
    8 + badges.iter().map(|b| b.0.chars().count() as u16 + 1).sum::<u16>()
}

fn tabs(app: &App, width: u16) -> Vec<(Screen, u16, String)> {
    let laid = lay_tabs(&titles(), tabs_start(&badges(app, width)), width);
    laid.into_iter().zip(Screen::ALL).map(|((x, label), s)| (s, x, label)).collect()
}

/// Screen whose header tab covers column `col`.
pub fn tab_at(app: &App, col: u16) -> Option<Screen> {
    tabs(app, app.size.0).into_iter().find(|(_, x, l)| (*x..*x + l.chars().count() as u16).contains(&col)).map(|t| t.0)
}

fn header(app: &App, buf: &mut Buffer, area: Rect) {
    let m = &app.scene.meta;
    let tag = format!("{} · {} ", m.experiment, m.description);
    header_bar(buf, area, &badges(app, area.width), &titles(), app.screen.index(), &tag);
}

/// The header row: logo, badges, the numbered tabs with tab `current` lit, and `tag` on the right where it fits.
pub fn header_bar(
    buf: &mut Buffer,
    area: Rect,
    badges: &[(String, Color)],
    titles: &[(&str, &str)],
    current: usize,
    tag: &str,
) {
    Block::new().style(Style::new().bg(theme::PANEL)).render(area, buf);
    put(buf, area, 0, 0, " crema ", Style::new().fg(theme::BG).bg(theme::CREMA).add_modifier(Modifier::BOLD));
    let mut x = 8;
    for (text, color) in badges {
        x += put(buf, area, x, 0, text, Style::new().fg(theme::BG).bg(*color).add_modifier(Modifier::BOLD)) as i32 + 1;
    }
    let mut end = 0;
    for (i, (x, label)) in lay_tabs(titles, tabs_start(badges), area.width).into_iter().enumerate() {
        let style = if i == current {
            Style::new().fg(theme::FOAM).bg(theme::ROAST).add_modifier(Modifier::BOLD)
        } else {
            theme::muted().bg(theme::PANEL)
        };
        put(buf, area, i32::from(x), 0, &label, style);
        if i != current {
            let digit = label.find(|c: char| c.is_ascii_digit()).unwrap_or(0) as i32;
            put(buf, area, i32::from(x) + digit, 0, &format!("{}", i + 1), theme::label().bg(theme::PANEL));
        }
        end = i32::from(x) + label.chars().count() as i32;
    }
    let x = i32::from(area.width) - tag.chars().count() as i32;
    if x > end + 2 {
        put(buf, area, x, 0, tag, theme::muted().bg(theme::PANEL));
    }
}

fn footer(app: &App, buf: &mut Buffer, area: Rect) {
    let time = &app.scene.time;
    let own = app.screen.keys().iter().filter(|k| !k.1.is_empty()).take(3);
    let mut hints: Vec<(usize, &str, &str)> = own.enumerate().map(|(rank, k)| (rank + 1, k.0, k.1)).collect();
    hints.extend([(4, "space", "play"), (5, "←→", "scrub"), (0, "?", "help"), (0, "q", "quit")]);
    if app.parked.is_some() {
        hints.insert(0, (6, "⌫", "plan"));
    }
    let clock = utc_string(time.epoch_unix + app.t);
    let (at, doing) = (app.t / time.span().max(1.0), activity(app, area.width));
    footer_bar(buf, area, app.playing, SPEEDS[app.speed], &clock, hints, at, doing);
}

/// The activity area of the status bar of a terminal `width` cells wide: what a background job could not do
/// while that is news, then what one has to report, else a spinner with the first running job and the number of
/// the others.
pub fn activity(app: &App, width: u16) -> Option<(String, Style)> {
    const SPIN: [char; 10] = ['⠋', '⠙', '⠹', '⠸', '⠼', '⠴', '⠦', '⠧', '⠇', '⠏'];
    let room = usize::from(width / 3).min(52);
    if let Some(why) = app.failing() {
        return Some((fit(&format!("✗ {why}"), room), theme::fg(theme::HOT)));
    }
    if let Some(news) = app.reporting() {
        return Some((fit(&format!("✓ {news}"), room), theme::fg(theme::GOOD)));
    }
    let jobs = app.jobs();
    let more = if jobs.len() > 1 { format!(" +{}", jobs.len() - 1) } else { String::new() };
    let label = fit(jobs.first()?, room.saturating_sub(2 + more.chars().count()));
    Some((format!("{} {label}{more}", SPIN[(app.anim * 10.0) as usize % 10]), theme::fg(theme::CREMA)))
}

/// The footer row: play state, speed (with its sign: the clock can run backwards) and the clock on the left, then
/// what runs in the background ([`activity`]); key hints `(rank, key, word)` on the right, this screen's own
/// first (the highest rank goes while space is short); between them a scrub bar of at least 10 cells with its
/// knob at fraction `at`.
#[allow(clippy::too_many_arguments)]
pub fn footer_bar(
    buf: &mut Buffer,
    area: Rect,
    playing: bool,
    speed: f64,
    clock: &str,
    mut hints: Vec<(usize, &str, &str)>,
    at: f64,
    doing: Option<(String, Style)>,
) {
    Block::new().style(Style::new().bg(theme::PANEL)).render(area, buf);
    let (icon, color) = match (playing, speed) {
        (false, _) => ("‖", theme::CARAMEL),
        (true, s) if s < 0.0 => ("◂", theme::SIGNAL),
        (true, 0.0) => ("‖", theme::CARAMEL),
        _ => ("▸", theme::GOOD),
    };
    let (text, style) = match speed < 0.0 {
        true => (format!("×−{}", -speed), theme::fg(theme::SIGNAL).add_modifier(Modifier::BOLD)),
        false => (format!("×{speed}"), theme::muted()),
    };
    let mut x = 1;
    x += put(buf, area, x, 0, icon, theme::fg(color).add_modifier(Modifier::BOLD)) as i32 + 1;
    put(buf, area, x, 0, &text, style);
    x += 8;
    x += put(buf, area, x, 0, clock, theme::strong()) as i32;
    x += put(buf, area, x, 0, " UTC", theme::muted()) as i32 + 2;
    if let Some((text, style)) = doing {
        x += put(buf, area, x, 0, &text, style) as i32 + 2;
    }
    let width = |h: &[(usize, &str, &str)]| {
        h.iter().map(|h| (h.1.chars().count() + h.2.chars().count() + 3) as i32).sum::<i32>() - 1
    };
    while !hints.is_empty() && width(&hints) > i32::from(area.width) - x - 10 {
        let worst = (0..hints.len()).max_by_key(|&i| hints[i].0).unwrap_or(0);
        if hints[worst].0 == 0 {
            hints.clear();
        } else {
            hints.remove(worst);
        }
    }
    let hx = i32::from(area.width) - width(&hints);
    let mut at_x = hx;
    for (_, key, word) in &hints {
        at_x += put(buf, area, at_x, 0, key, theme::label()) as i32 + 1;
        at_x += put(buf, area, at_x, 0, word, theme::muted()) as i32 + 2;
    }
    // Scrub bar between the clock and the hints.
    let w = hx - 1 - x;
    if w >= 8 {
        let knob = (at * f64::from(w - 1)).round() as i32;
        for i in 0..w {
            let (ch, style) = match i.cmp(&knob) {
                std::cmp::Ordering::Less => ("━", theme::fg(theme::CARAMEL)),
                std::cmp::Ordering::Equal => ("●", theme::fg(theme::FOAM)),
                std::cmp::Ordering::Greater => ("─", theme::fg(theme::BORDER)),
            };
            put(buf, area, x + i, 0, ch, style);
        }
    }
}

/// The help overlay: what the current screen is for and what its own keys do, then the keys that work everywhere.
fn help(app: &App, buf: &mut Buffer, area: Rect) {
    const EVERYWHERE: [(&str, &str); 10] = [
        ("1-9  Tab", "switch screen (Shift-Tab: back)"),
        ("space", "play / pause the simulated clock"),
        ("[  ]", "slower / faster: ×14400 down through ×0 to ×−14400"),
        ("←  →", "scrub time (Shift: ×10; Home / End: the ends; 0: now)"),
        ("↑  ↓", "select a station, defect or row"),
        ("r", "swap the selected and the reference station"),
        ("enter", "maximise the main view, esc to restore"),
        ("mouse", "wheel scrubs, click a tab"),
        ("?", "this help; any key closes it"),
        ("q", "quit"),
    ];
    let mut own: Vec<(&str, &str)> = app.screen.keys().iter().map(|k| (k.0, k.2)).collect();
    if app.parked.is_some() {
        own.push(("backspace", "back to the Plan tab this observation was planned on"));
    }
    help_panel(buf, area, &format!("this screen · {}", app.screen.title()), app.screen.about(), &own, &EVERYWHERE);
}

/// A help overlay: `about` (one sentence, on top when it fits), the keys of the current screen under `title`, then
/// the keys that work everywhere; each key is (key, what it does).
pub fn help_panel(
    buf: &mut Buffer,
    area: Rect,
    title: &str,
    about: &str,
    own: &[(&str, &str)],
    everywhere: &[(&str, &str)],
) {
    let w = 72.min(area.width.saturating_sub(2));
    let key = |k: &str, what: &str| {
        Line::from(vec![
            Span::styled(format!("  {k:<10}"), theme::fg(theme::CREMA)),
            Span::styled(what.to_string(), theme::text()),
        ])
    };
    let head = |text: &str| Line::styled(format!("  {text}"), theme::label());
    let mut lines = vec![Line::raw(""), head(title)];
    lines.extend(own.iter().map(|(k, what)| key(k, what)));
    lines.extend([Line::raw(""), head("everywhere")]);
    lines.extend(everywhere.iter().map(|(k, what)| key(k, what)));
    // The sentence about the screen goes on top when it fits on the rows that are left.
    // (Word wrap loses at most one long word per row.)
    let about_rows = (about.len() / usize::from(w.saturating_sub(18).max(1)) + 1) as u16;
    let about = Paragraph::new(about).style(theme::muted()).wrap(Wrap { trim: true });
    let spare = area.height.saturating_sub(lines.len() as u16 + 4);
    let top = if spare > about_rows { about_rows + 1 } else { 0 };
    let h = (lines.len() as u16 + 2 + top).min(area.height.saturating_sub(2));
    let rect = Rect { x: area.x + (area.width - w) / 2, y: area.y + (area.height - h) / 2, width: w, height: h };
    Clear.render(rect, buf);
    let inner = panel(buf, rect, " help ");
    if top > 0 {
        about.render(
            Rect { x: inner.x + 2, y: inner.y + 1, width: inner.width.saturating_sub(4), height: about_rows },
            buf,
        );
    }
    Paragraph::new(lines).render(Rect { y: inner.y + top, height: inner.height.saturating_sub(top), ..inner }, buf);
}

/// The loader's lines for the boot screen: every step, and of a run of indented detail lines only the last.
fn progress_lines(app: &App) -> Vec<&str> {
    let p = &app.progress;
    let detail = |l: &String| l.starts_with(' ');
    (0..p.len())
        .filter(|&i| !detail(&p[i]) || p.get(i + 1).is_none_or(|next| !detail(next)))
        .map(|i| p[i].as_str())
        .collect()
}

/// The boot animation: the title is poured like an espresso shot while the scene is built; underneath, what the
/// loader is doing. `b` is seconds since start.
fn boot(app: &App, buf: &mut Buffer, area: Rect, b: f64) {
    let lines = progress_lines(app);
    let full = area.width >= 50 && area.height >= 16;
    let (bw, bh) = if full { (40, 8) } else { (20, 4) };
    // rows under the title: tagline, hint, and up to eight loader lines
    let shown = lines.len().min(8).min(area.height.saturating_sub(bh + 7) as usize);
    let x0 = area.x + area.width.saturating_sub(bw) / 2;
    let y0 = area.y + area.height.saturating_sub(bh + 5 + shown as u16 + u16::from(shown > 0)) / 2;
    let rect = Rect { x: x0, y: y0, width: bw.min(area.width), height: bh.min(area.height) };
    BigText::builder()
        .pixel_size(if full { PixelSize::Full } else { PixelSize::Quadrant })
        .lines(vec![Line::raw("crema")])
        .build()
        .render(rect, buf);

    // The liquid level rises (ease-out) while the stream runs.
    let ease = |x: f64| 1.0 - (1.0 - x.clamp(0.0, 1.0)).powi(2);
    let level = ease((b - 0.25) / 1.5);
    let ghost = theme::lerp(theme::BG, theme::BORDER, 0.55);
    for r in 0..rect.height {
        let from_bottom = (f64::from(rect.height - 1 - r) + 0.5) / f64::from(rect.height);
        let color = if from_bottom <= level { theme::coffee(1.0 - 0.8 * (level - from_bottom)) } else { ghost };
        for c in 0..rect.width {
            if let Some(cell) = buf.cell_mut((rect.x + c, rect.y + r))
                && cell.symbol() != " "
            {
                cell.set_fg(color);
            }
        }
    }
    // The stream: falls from the top edge to the surface, then runs dry from the top.
    let surface = f64::from(rect.bottom() - area.y) - level * f64::from(rect.height);
    let head = (b / 0.25).min(1.0) * surface;
    let tail = ((b - 1.6) / 0.35).clamp(0.0, 1.0) * surface;
    let sx = i32::from(area.width) / 2;
    for y in tail.round() as i32..head.round() as i32 {
        put(buf, area, sx - 1, y, "▐", theme::fg(theme::CARAMEL));
        put(buf, area, sx, y, "▌", theme::fg(theme::CREMA));
    }
    // Tagline fades in.
    let fade = |from: f64, c| theme::fg(theme::lerp(theme::BG, c, (b - from) / 0.6));
    let (cx, ty) = (i32::from(area.width) / 2, i32::from(rect.bottom() - area.y) + 1);
    put_centered(buf, area, cx, ty, "the layer on top of doppio", fade(1.2, theme::CREMA));
    put_centered(buf, area, cx, ty + 1, "delays · Doppler · pointings for PRIDE", fade(1.5, theme::MUTED));

    // What the loader has done (✓) and is doing (▸), as a left-aligned block under the tagline.
    let first = lines.len() - shown;
    let width =
        lines[first..].iter().map(|l| l.chars().count()).max().unwrap_or(0).min(area.width.saturating_sub(6) as usize);
    let left = (i32::from(area.width) - width as i32) / 2 - 2;
    for (row, line) in lines[first..].iter().enumerate() {
        let busy = app.loading && app.failed.is_none() && first + row == lines.len() - 1;
        let (mark, color) = if busy { ("▸", theme::CREMA) } else { ("✓", theme::GOOD) };
        let y = ty + 3 + row as i32;
        put(buf, area, left, y, mark, theme::fg(color));
        put(buf, area, left + 2, y, &fit(line.trim_start(), width), if busy { theme::text() } else { theme::muted() });
    }
    let y = ty + 3 + shown as i32 + i32::from(shown > 0);
    let m = &app.scene.meta;
    if let Some((error, hint)) = &app.failed {
        let room = area.width.saturating_sub(4);
        let text = Rect {
            x: area.x + 2,
            y: area.y + (y.max(0) as u16).min(area.height),
            width: room,
            height: area.height.saturating_sub(y.max(0) as u16 + 1),
        };
        let mut wrapped = vec![Line::styled(format!("error: {error}"), theme::fg(theme::HOT))];
        wrapped.extend(hint.iter().map(|h| Line::styled(format!("hint: {h}"), theme::fg(theme::CREMA))));
        wrapped.push(Line::styled("any key leaves", theme::muted()));
        Paragraph::new(wrapped).wrap(Wrap { trim: true }).render(text, buf);
    } else if app.loading {
        let dots = ".".repeat(1 + (app.anim * 3.0) as usize % 3);
        put_centered(buf, area, cx, y, &format!("building the scene{dots:<3}"), theme::fg(theme::BORDER));
    } else if m.synthetic {
        let style = Style::new().fg(theme::BG).bg(theme::lerp(theme::BG, theme::HOT, (b - 1.2) / 0.6));
        put_centered(
            buf,
            area,
            cx,
            y,
            " DEMO · synthetic scene, not the pipeline · crema <VEX> runs on real data ",
            style,
        );
        put_centered(buf, area, cx, y + 2, "press any key", fade(BOOT_SECS - 0.9, theme::BORDER));
    } else {
        let text = match &app.explore {
            Some(e) => {
                format!("explore · {} spacecraft · {} stations · press any key", e.library.len(), e.sites.len())
            }
            None => format!("{} · {} · press any key", m.experiment, m.source),
        };
        put_centered(buf, area, cx, y, &text, fade(BOOT_SECS - 0.9, theme::BORDER));
    }
}

/// One line on what the enabled legacy defects do to the selected baseline and station right now; `None` while
/// no defect is switched on.
pub fn legacy_line(app: &App, label_width: usize) -> Option<Line<'static>> {
    let label = Span::styled(format!(" {:<label_width$}", "legacy Δ"), theme::fg(theme::MARS));
    let rest = match &app.legacy {
        Legacy::Off => return None,
        Legacy::Computing => Span::styled("recomputing with the enabled defects…", theme::muted()),
        Legacy::Failed(why) => Span::styled(fit(why, 80), theme::fg(theme::HOT)),
        Legacy::Ready(change) => {
            let (x, codes) = (app.idx(), &app.scene.stations);
            let tau = sample(&change.baseline(app.reference, app.sel), x);
            let mut text = format!("{}→{} {}", codes[app.reference].code, codes[app.sel].code, ps(tau));
            if let Some(d) = change.doppler.get(app.sel).filter(|d| !d.is_empty()) {
                text += &format!(" · {} {}", codes[app.sel].code, mhz(sample(d, x)));
            }
            Span::styled(text, theme::fg(theme::MARS).add_modifier(Modifier::BOLD))
        }
    };
    Some(Line::from(vec![label, rest]))
}

/// Splits `area` into a main part and a side panel of `side` columns, unless the app is in focus mode or the main
/// part would be narrower than `min_main`, in which case the side panel is empty.
pub fn with_side(app: &App, area: Rect, side: u16, min_main: u16) -> (Rect, Rect) {
    if app.focus || area.width < side + min_main {
        return (area, Rect { width: 0, ..area });
    }
    let [main, panel] = Layout::horizontal([Constraint::Fill(1), Constraint::Length(side)]).areas(area);
    (main, panel)
}

/// Who has the target up right now (scheduled on it or not), as elevation bars, highest first: at most `rows`
/// lines for a panel `width` wide.
pub fn target_up(app: &App, width: u16, rows: usize) -> Vec<Line<'static>> {
    let (s, i, x) = (&app.scene, app.i(), app.idx());
    let mut up: Vec<usize> = (0..s.n_rx()).filter(|&j| s.station_series[j].visible[i]).collect();
    up.sort_by(|&a, &b| s.station_series[b].el[i].total_cmp(&s.station_series[a].el[i]));
    let room = f64::from(width.saturating_sub(10));
    up.into_iter()
        .take(rows)
        .map(|j| {
            let el = crate::math::sample(&s.station_series[j].el, x);
            let n = ((el / std::f64::consts::FRAC_PI_2).clamp(0.0, 1.0) * room).round() as usize;
            let style = if j == app.sel { theme::strong() } else { theme::text() };
            Line::from(vec![
                Span::styled(format!(" {:<3}", s.stations[j].code), style),
                Span::styled("▆".repeat(n), theme::fg(theme::coffee(0.12 + 0.88 * el / 80_f64.to_radians()))),
                Span::styled(format!(" {:.0}°", el.to_degrees()), theme::muted()),
            ])
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scene::Scene;

    /// The effects must start from a visibly different frame and end on exactly the frame they were given.
    #[test]
    fn transitions_settle_on_the_frame() {
        let mut app = App::new(Scene::demo());
        app.still("mission", 0.5).unwrap();
        let area = Rect::new(0, 0, 100, 30);
        let clean = crate::export::frame(&app, area.width, area.height);
        for mut effect in [transition(true), transition(false), boot_fade()] {
            let mut buf = clean.clone();
            effect.process(tachyonfx::Duration::from_millis(40), &mut buf, content(area));
            assert!(effect.running() && buf != clean, "mid-flight frame differs");
            assert_eq!(buf.content[..100], clean.content[..100], "the header row is outside the effect");
            let mut buf = clean.clone();
            effect.process(tachyonfx::Duration::from_millis(2000), &mut buf, content(area));
            assert!(effect.done() && buf == clean, "finished effect leaves the frame untouched");
        }
        app.size = (140, 40);
        // " crema " and the DEMO badge come first
        assert_eq!(tab_at(&app, 26), Some(Screen::Mission));
        assert_eq!(tab_at(&app, 0), None);
        assert_eq!(tab_at(&app, 139), None);
        // every tab is on screen at every width that gets a layout, badges and all
        app.toggle(0);
        for width in [40, 80, 100, 120, 200] {
            let last = tabs(&app, width).pop().unwrap();
            assert!(last.1 + last.2.chars().count() as u16 <= width, "tabs overflow {width} columns");
        }
    }
}
