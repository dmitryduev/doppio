//! Headless rendering: one frame of any screen to a `Buffer`, and that buffer to plain text, ANSI or SVG.

use std::fmt::Write;

use ratatui::buffer::{Buffer, Cell};
use ratatui::layout::Rect;
use ratatui::style::{Color, Modifier};

use crate::app::App;
use crate::{theme, ui};

/// Renders the current state of `app` into a fresh `w` x `h` buffer (no effects, no wall clock).
pub fn frame(app: &App, w: u16, h: u16) -> Buffer {
    let area = Rect::new(0, 0, w, h);
    let mut buf = Buffer::empty(area);
    ui::render(app, &mut buf, area);
    buf
}

fn rows(buf: &Buffer) -> impl Iterator<Item = &[Cell]> {
    buf.content.chunks(buf.area.width.max(1) as usize)
}

/// Symbols only, trailing blanks trimmed.
pub fn text(buf: &Buffer) -> String {
    let mut out = String::new();
    for row in rows(buf) {
        let line: String = row.iter().map(Cell::symbol).collect();
        out.push_str(line.trim_end());
        out.push('\n');
    }
    out
}

/// RGB of a cell colour: as it is, or what the fallback palette shows, or `default` for a colour left unset.
fn rgb(c: Color, default: Color) -> (u8, u8, u8) {
    match (c, default) {
        (Color::Rgb(r, g, b), _) => (r, g, b),
        (Color::Indexed(i), _) => theme::xterm_rgb(i),
        (_, Color::Rgb(r, g, b)) => (r, g, b),
        _ => (0, 0, 0),
    }
}

/// 24-bit ANSI escape sequences, one line per row.
pub fn ansi(buf: &Buffer) -> String {
    let mut out = String::new();
    for row in rows(buf) {
        let mut last = None;
        for cell in row {
            let (f, b) = (rgb(cell.fg, theme::TEXT), rgb(cell.bg, theme::BG));
            let bold = cell.modifier.contains(Modifier::BOLD);
            if last != Some((f, b, bold)) {
                let weight = if bold { 1 } else { 22 };
                let _ = write!(out, "\x1b[{weight};38;2;{};{};{};48;2;{};{};{}m", f.0, f.1, f.2, b.0, b.1, b.2);
                last = Some((f, b, bold));
            }
            out.push_str(cell.symbol());
        }
        out.push_str("\x1b[0m\n");
    }
    out
}

/// The frame as a standalone SVG. Braille dots, block elements and box-drawing lines are drawn as geometry so the
/// picture does not depend on the viewer's fonts; everything else is monospace text placed cell by cell.
pub fn svg(buf: &Buffer) -> String {
    const CW: f64 = 8.0;
    const CH: f64 = 16.0;
    let (w, h) = (f64::from(buf.area.width) * CW, f64::from(buf.area.height) * CH);
    let hex = |c: (u8, u8, u8)| format!("#{:02x}{:02x}{:02x}", c.0, c.1, c.2);
    let mut out = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {w} {h}\" width=\"{w}\" height=\"{h}\" \
         font-family=\"'JetBrains Mono','SF Mono',Menlo,Consolas,'DejaVu Sans Mono',monospace\" font-size=\"13\">\n\
         <rect width=\"{w}\" height=\"{h}\" fill=\"{}\"/>\n",
        hex(rgb(theme::BG, theme::BG))
    );
    for (y, row) in rows(buf).enumerate() {
        let top = y as f64 * CH;
        // Backgrounds, run-length merged.
        let mut x = 0;
        while x < row.len() {
            let bg = rgb(row[x].bg, theme::BG);
            let start = x;
            while x < row.len() && rgb(row[x].bg, theme::BG) == bg {
                x += 1;
            }
            if bg != rgb(theme::BG, theme::BG) {
                let (rx, rw) = (start as f64 * CW, (x - start) as f64 * CW);
                let _ =
                    writeln!(out, "<rect x=\"{rx}\" y=\"{top}\" width=\"{rw}\" height=\"{CH}\" fill=\"{}\"/>", hex(bg));
            }
        }
        // Foregrounds: geometry per colour run, text for the rest.
        let mut x = 0;
        while x < row.len() {
            let fg = rgb(row[x].fg, theme::TEXT);
            let bold = row[x].modifier.contains(Modifier::BOLD);
            let (mut path, mut chars, mut xs) = (String::new(), String::new(), String::new());
            while x < row.len() && rgb(row[x].fg, theme::TEXT) == fg && row[x].modifier.contains(Modifier::BOLD) == bold
            {
                let ch = row[x].symbol().chars().next().unwrap_or(' ');
                let left = x as f64 * CW;
                if !glyph(&mut path, ch, left, top, CW, CH) && ch != ' ' {
                    match ch {
                        '<' => chars.push_str("&lt;"),
                        '>' => chars.push_str("&gt;"),
                        '&' => chars.push_str("&amp;"),
                        c => chars.push(c),
                    }
                    let _ = write!(xs, "{left} ");
                }
                x += 1;
            }
            if !path.is_empty() {
                let _ = writeln!(out, "<path fill=\"{}\" d=\"{path}\"/>", hex(fg));
            }
            if !chars.is_empty() {
                let weight = if bold { " font-weight=\"bold\"" } else { "" };
                let (xs, base) = (xs.trim_end(), top + CH * 0.76);
                let _ = writeln!(out, "<text x=\"{xs}\" y=\"{base}\" fill=\"{}\"{weight}>{chars}</text>", hex(fg));
            }
        }
    }
    out.push_str("</svg>\n");
    out
}

/// Appends filled rectangles for characters that are pure geometry. Returns false for ordinary text.
fn glyph(path: &mut String, ch: char, x: f64, y: f64, cw: f64, ch_: f64) -> bool {
    let mut rect = |rx: f64, ry: f64, rw: f64, rh: f64| {
        let _ = write!(path, "M{:.2} {:.2}h{:.2}v{:.2}h{:.2}z", x + rx, y + ry, rw, rh, -rw);
    };
    let (mx, my, t) = (cw / 2.0, ch_ / 2.0, 1.0);
    match ch {
        '\u{2801}'..='\u{28ff}' => {
            let bits = ch as u32 - 0x2800;
            for (bit, (dx, dy)) in
                [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (0, 3), (1, 3)].into_iter().enumerate()
            {
                if bits >> bit & 1 == 1 {
                    let (s, px, py) =
                        (cw * 0.26, cw / 4.0 + f64::from(dx) * cw / 2.0, ch_ / 8.0 + f64::from(dy) * ch_ / 4.0);
                    rect(px - s / 2.0, py - s / 2.0, s, s);
                }
            }
        }
        '█' => rect(0.0, 0.0, cw, ch_),
        '▀' => rect(0.0, 0.0, cw, my),
        '▄' => rect(0.0, my, cw, my),
        '▌' => rect(0.0, 0.0, mx, ch_),
        '▐' => rect(mx, 0.0, mx, ch_),
        '▁'..='▇' => {
            let f = f64::from(ch as u32 - 0x2580) / 8.0;
            rect(0.0, ch_ * (1.0 - f), cw, ch_ * f);
        }
        '▘' => rect(0.0, 0.0, mx, my),
        '▝' => rect(mx, 0.0, mx, my),
        '▖' => rect(0.0, my, mx, my),
        '▗' => rect(mx, my, mx, my),
        '▚' | '▞' | '▙' | '▛' | '▜' | '▟' => {
            let q: [bool; 4] = match ch {
                '▚' => [true, false, false, true],
                '▞' => [false, true, true, false],
                '▙' => [true, false, true, true],
                '▛' => [true, true, true, false],
                '▜' => [true, true, false, true],
                _ => [false, true, true, true],
            };
            for (i, on) in q.into_iter().enumerate() {
                if on {
                    rect((i % 2) as f64 * mx, (i / 2) as f64 * my, mx, my);
                }
            }
        }
        '─' | '━' | '│' | '┃' | '╭' | '╮' | '╰' | '╯' | '├' | '┤' | '┬' | '┴' | '┼' => {
            let t = if matches!(ch, '━' | '┃') { 2.2 } else { t };
            let (left, right, up, down) = match ch {
                '─' | '━' => (true, true, false, false),
                '│' | '┃' => (false, false, true, true),
                '╭' => (false, true, false, true),
                '╮' => (true, false, false, true),
                '╰' => (false, true, true, false),
                '╯' => (true, false, true, false),
                '├' => (false, true, true, true),
                '┤' => (true, false, true, true),
                '┬' => (true, true, false, true),
                '┴' => (true, true, true, false),
                _ => (true, true, true, true),
            };
            let (hx0, hx1) = (if left { 0.0 } else { mx - t / 2.0 }, if right { cw } else { mx + t / 2.0 });
            if left || right {
                rect(hx0, my - t / 2.0, hx1 - hx0, t);
            }
            let (vy0, vy1) = (if up { 0.0 } else { my - t / 2.0 }, if down { ch_ } else { my + t / 2.0 });
            if up || down {
                rect(mx - t / 2.0, vy0, t, vy1 - vy0);
            }
        }
        _ => return false,
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use ratatui::style::Style;

    #[test]
    fn exports_are_well_formed() {
        let mut buf = Buffer::empty(Rect::new(0, 0, 6, 2));
        buf.set_string(0, 0, "a<b ⣿█", Style::new().fg(Color::Rgb(1, 2, 3)));
        assert_eq!(text(&buf), "a<b ⣿█\n\n");
        let a = ansi(&buf);
        assert!(a.starts_with("\x1b[22;38;2;1;2;3;") && a.matches('\n').count() == 2);
        let s = svg(&buf);
        assert!(s.starts_with("<svg") && s.trim_end().ends_with("</svg>"));
        assert!(s.contains("a&lt;b") && !s.contains('⣿') && !s.contains('█'));
        assert_eq!(s.matches("<path").count(), 1);
    }
}
