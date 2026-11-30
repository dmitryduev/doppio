//! Drawing primitives shared by the screens: a Braille dot canvas with per-cell colour priority, a half-block heat
//! map, clipped text, panels and a small time-series chart. Everything clips; nothing here can panic on tiny areas.

use ratatui::buffer::Buffer;
use ratatui::layout::Rect;
use ratatui::style::{Color, Style};
use ratatui::text::Line;
use ratatui::widgets::{Block, BorderType, Widget};

use crate::math::{eng, hhmm, min_max, sample};
use crate::scene::TimeGrid;
use crate::theme;

/// A grid of Braille dots (2 x 4 per cell) over `area`. Dots of all colours merge within a cell; the cell takes the
/// colour of the highest-priority dot. Dot coordinates are (x right, y down), origin top-left.
pub struct Braille {
    pub area: Rect,
    w: usize,
    h: usize,
    bits: Vec<u8>,
    color: Vec<(u8, Color)>,
}

impl Braille {
    pub fn new(area: Rect) -> Self {
        let (w, h) = (area.width as usize, area.height as usize);
        Braille { area, w, h, bits: vec![0; w * h], color: vec![(0, Color::Reset); w * h] }
    }
    /// Size in dots.
    pub fn size(&self) -> (f64, f64) {
        ((self.w * 2) as f64, (self.h * 4) as f64)
    }
    pub fn dot(&mut self, x: f64, y: f64, color: Color, prio: u8) {
        if !(x >= 0.0 && y >= 0.0 && x < (self.w * 2) as f64 && y < (self.h * 4) as f64) {
            return;
        }
        const BIT: [[u8; 2]; 4] = [[0x01, 0x08], [0x02, 0x10], [0x04, 0x20], [0x40, 0x80]];
        let (xi, yi) = (x as usize, y as usize);
        let i = yi / 4 * self.w + xi / 2;
        self.bits[i] |= BIT[yi % 4][xi % 2];
        if prio >= self.color[i].0 {
            self.color[i] = (prio, color);
        }
    }
    /// Straight line; `dash` > 1 draws only every `dash`-th dot.
    #[allow(clippy::too_many_arguments)]
    pub fn line(&mut self, x0: f64, y0: f64, x1: f64, y1: f64, color: Color, prio: u8, dash: usize) {
        let (w, h) = self.size();
        // Skip segments that cannot touch the canvas; clamp the step count for the rest.
        if !(x0.is_finite() && y0.is_finite() && x1.is_finite() && y1.is_finite())
            || (x0 < 0.0 && x1 < 0.0)
            || (y0 < 0.0 && y1 < 0.0)
            || (x0 > w && x1 > w)
            || (y0 > h && y1 > h)
        {
            return;
        }
        let steps = ((x1 - x0).abs().max((y1 - y0).abs()).ceil() as usize).clamp(1, 4000);
        for k in (0..=steps).step_by(dash.max(1)) {
            let f = k as f64 / steps as f64;
            self.dot(x0 + (x1 - x0) * f, y0 + (y1 - y0) * f, color, prio);
        }
    }
    /// Circle outline of radius `r` dots; `dash` as for `line`.
    pub fn circle(&mut self, cx: f64, cy: f64, r: f64, color: Color, prio: u8, dash: usize) {
        if !(r.is_finite() && r > 0.0) {
            return;
        }
        let n = ((r * 6.3).ceil() as usize).clamp(8, 4000);
        for k in (0..n).step_by(dash.max(1)) {
            let a = k as f64 / n as f64 * std::f64::consts::TAU;
            self.dot(cx + r * a.cos(), cy + r * a.sin(), color, prio);
        }
    }
    /// Filled disc of radius `r` dots; `keep(dx, dy)` decides which dots of the disc are set.
    pub fn disc(&mut self, cx: f64, cy: f64, r: f64, color: Color, prio: u8, keep: impl Fn(f64, f64) -> bool) {
        self.shade(cx, cy, r, prio, |dx, dy| keep(dx, dy).then_some(color));
    }
    /// Shaded disc of radius `r` dots: `f(dx, dy)` gives the colour of a dot, or `None` to leave it unset.
    pub fn shade(&mut self, cx: f64, cy: f64, r: f64, prio: u8, f: impl Fn(f64, f64) -> Option<Color>) {
        if !(r.is_finite() && cx.is_finite() && cy.is_finite()) {
            return;
        }
        let (w, h) = self.size();
        let (x0, x1) = ((cx - r).floor().max(0.0) as i64, (cx + r).ceil().min(w) as i64);
        let (y0, y1) = ((cy - r).floor().max(0.0) as i64, (cy + r).ceil().min(h) as i64);
        for y in y0..=y1 {
            for x in x0..=x1 {
                let (dx, dy) = (x as f64 + 0.5 - cx, y as f64 + 0.5 - cy);
                if dx * dx + dy * dy <= r * r
                    && let Some(color) = f(dx, dy)
                {
                    self.dot(x as f64, y as f64, color, prio);
                }
            }
        }
    }
    /// Writes the non-empty cells, leaving whatever was drawn underneath elsewhere.
    pub fn render(&self, buf: &mut Buffer) {
        for (i, &bits) in self.bits.iter().enumerate().filter(|(_, b)| **b != 0) {
            let pos = (self.area.x + (i % self.w) as u16, self.area.y + (i / self.w) as u16);
            if let Some(cell) = buf.cell_mut(pos) {
                cell.set_char(char::from_u32(0x2800 + u32::from(bits)).unwrap_or(' ')).set_fg(self.color[i].1);
            }
        }
    }
}

/// Ordered-dither threshold in (0, 1) of dot (x, y), from the 4 x 4 Bayer matrix: keeping the dots where
/// `level > bayer(x, y)` shades an area to that level.
pub fn bayer(x: i64, y: i64) -> f64 {
    const M: [[u8; 4]; 4] = [[0, 8, 2, 10], [12, 4, 14, 6], [3, 11, 1, 9], [15, 7, 13, 5]];
    (f64::from(M[y.rem_euclid(4) as usize][x.rem_euclid(4) as usize]) + 0.5) / 16.0
}

/// Maps world coordinates (x right, y up) to Braille dots with square pixels.
#[derive(Clone, Copy)]
pub struct Frame2 {
    pub cx: f64,
    pub cy: f64,
    /// Dots per world unit.
    pub scale: f64,
    ox: f64,
    oy: f64,
}

impl Frame2 {
    /// Centres world point (cx, cy) on the canvas with `half` world units fitting in the smaller dimension.
    pub fn fit(canvas: &Braille, cx: f64, cy: f64, half: f64) -> Self {
        let (w, h) = canvas.size();
        Frame2 { cx, cy, scale: (w.min(h) / 2.0 - 1.0).max(1.0) / half, ox: w / 2.0, oy: h / 2.0 }
    }
    pub fn to(&self, x: f64, y: f64) -> (f64, f64) {
        (self.ox + (x - self.cx) * self.scale, self.oy - (y - self.cy) * self.scale)
    }
    /// Cell position (relative to the canvas area) of a world point.
    pub fn cell(&self, x: f64, y: f64) -> (i32, i32) {
        let (px, py) = self.to(x, y);
        ((px / 2.0).floor() as i32, (py / 4.0).floor() as i32)
    }
}

/// A sparse, deterministic star field behind a canvas; `anim` [s] makes a few stars twinkle.
pub fn stars(buf: &mut Buffer, area: Rect, anim: f64) {
    for y in 0..area.height {
        for x in 0..area.width {
            let h = (u32::from(x).wrapping_mul(73_856_093) ^ u32::from(y).wrapping_mul(19_349_663))
                .wrapping_mul(2_654_435_761);
            if h % 23 != 11 {
                continue;
            }
            let (kind, phase) = (h >> 8 & 15, f64::from(h >> 12 & 255) / 40.0);
            let twinkle = if kind < 4 { 0.5 + 0.5 * (anim * 1.7 + phase).sin() } else { 1.0 };
            let (ch, level) = match kind {
                0 => ('✦', 0.75),
                1..=3 => ('∙', 0.6),
                4..=9 => ('·', 0.45),
                _ => ('.', 0.3),
            };
            put(
                buf,
                area,
                i32::from(x),
                i32::from(y),
                &ch.to_string(),
                theme::fg(theme::lerp(theme::PANEL, theme::MUTED, level * twinkle)),
            );
        }
    }
}

/// Clipped text at cell (x, y) relative to `area`. Returns the number of cells written.
pub fn put(buf: &mut Buffer, area: Rect, x: i32, y: i32, s: &str, style: Style) -> usize {
    if y < 0 || y >= i32::from(area.height) {
        return 0;
    }
    let mut n = 0;
    for (i, ch) in s.chars().enumerate() {
        let cx = x + i as i32;
        if cx < 0 || cx >= i32::from(area.width) {
            continue;
        }
        if let Some(cell) = buf.cell_mut((area.x + cx as u16, area.y + y as u16)) {
            cell.set_char(ch).set_style(style);
            n += 1;
        }
    }
    n
}

/// `s` cut to `width` cells, with an ellipsis when something had to go.
pub fn fit(s: &str, width: usize) -> String {
    if s.chars().count() <= width {
        return s.into();
    }
    s.chars().take(width.saturating_sub(1)).chain(std::iter::once('…')).collect()
}

/// Places point markers with optional labels on an area, skipping labels that would collide with earlier ones.
/// Call in order of importance.
pub struct Marks {
    area: Rect,
    taken: Vec<bool>,
}

impl Marks {
    pub fn new(area: Rect) -> Self {
        Marks { area, taken: vec![false; area.width as usize * area.height as usize] }
    }
    /// Is there room for a label of `len` cells right of cell (x, y)?
    pub fn fits(&self, x: i32, y: i32, len: usize) -> bool {
        let (cols, rows) = (i32::from(self.area.width), i32::from(self.area.height));
        let span = x + 1..x + 1 + len as i32;
        y >= 0
            && y < rows
            && span.start >= 0
            && span.end <= cols
            && span.into_iter().all(|x| !self.taken[(y * cols + x) as usize])
    }
    pub fn mark(&mut self, buf: &mut Buffer, x: i32, y: i32, glyph: &str, style: Style, label: Option<(&str, Style)>) {
        let (cols, rows) = (i32::from(self.area.width), i32::from(self.area.height));
        if x < 0 || y < 0 || x >= cols || y >= rows {
            return;
        }
        let at = |x: i32| (y * cols + x) as usize;
        if !glyph.is_empty() {
            if std::mem::replace(&mut self.taken[at(x)], true) {
                return; // the cell belongs to an earlier, more important mark or label
            }
            put(buf, self.area, x, y, glyph, style);
        }
        if let Some((text, style)) = label {
            let span = x + 1..x + 1 + text.chars().count() as i32;
            if span.end <= cols && span.clone().all(|x| !self.taken[at(x)]) {
                span.for_each(|x| self.taken[at(x)] = true);
                put(buf, self.area, x + 1, y, text, style);
            }
        }
    }
}

/// Text centred on cell x.
pub fn put_centered(buf: &mut Buffer, area: Rect, x: i32, y: i32, s: &str, style: Style) {
    put(buf, area, x - s.chars().count() as i32 / 2, y, s, style);
}

/// Half-block image: every cell shows two square pixels. `f(px, py, nx, ny)` returns the pixel colour.
pub fn heatmap(buf: &mut Buffer, area: Rect, f: impl Fn(usize, usize, usize, usize) -> Color) {
    let (nx, ny) = (area.width as usize, area.height as usize * 2);
    for y in 0..area.height {
        for x in 0..area.width {
            if let Some(cell) = buf.cell_mut((area.x + x, area.y + y)) {
                let (px, py) = (x as usize, y as usize * 2);
                cell.set_char('▀').set_fg(f(px, py, nx, ny)).set_bg(f(px, py + 1, nx, ny));
            }
        }
    }
}

/// Rounded panel with a caramel title; returns the inner area after rendering the frame.
pub fn panel<'a>(buf: &mut Buffer, area: Rect, title: impl Into<Line<'a>>) -> Rect {
    let block = Block::bordered()
        .border_type(BorderType::Rounded)
        .border_style(theme::fg(theme::BORDER))
        .title(title.into().style(theme::label()))
        .style(Style::new().bg(theme::PANEL));
    let inner = block.inner(area);
    block.render(area, buf);
    inner
}

/// One curve of a [`chart`].
pub struct Curve<'a> {
    pub y: &'a [f64],
    /// Samples where the curve is "live" (drawn in `color`); elsewhere it is drawn dimmed. `None`: all live.
    pub live: Option<&'a [bool]>,
    pub color: Color,
}

/// Plots `curves` over the fractional sample window `win` with a cursor at sample `cursor`, filling `area`.
/// Returns the value range shown (without the padding), or `None` if there is nothing finite to show.
pub fn plot(buf: &mut Buffer, area: Rect, curves: &[Curve], win: (f64, f64), cursor: f64) -> Option<(f64, f64)> {
    let mut c = Braille::new(area);
    let (w, h) = c.size();
    if w < 2.0 || h < 2.0 {
        return None;
    }
    let (i0, i1) = win;
    let idx = |x: f64| i0 + (i1 - i0) * x / (w - 1.0);
    let is_live =
        |cv: &Curve, x: usize| cv.live.is_none_or(|l| l.get(idx(x as f64).round() as usize).copied().unwrap_or(false));
    // (min, max) of a curve over the samples one dot column covers, so that narrow features are not stepped over.
    let column = |cv: &Curve, x: usize| {
        let (a, b) = (idx(x as f64 - 0.5), idx(x as f64 + 0.5));
        let inside = cv.y.get(a.ceil() as usize..=(b.floor() as usize).min(cv.y.len().saturating_sub(1)));
        min_max([sample(cv.y, a), sample(cv.y, b)].into_iter().chain(inside.unwrap_or(&[]).iter().copied()))
    };
    let values = |only_live: bool| {
        let columns = curves.iter().flat_map(|cv| (0..w as usize).map(move |x| (cv, x)));
        min_max(
            columns
                .filter(|(cv, x)| !only_live || is_live(cv, *x))
                .filter_map(|(cv, x)| column(cv, x))
                .flat_map(<[f64; 2]>::from),
        )
    };
    // The whole curve is shown unless its dead parts would squeeze the live ones to under a third of the plot.
    let all = values(false)?;
    let (lo, hi) = values(true).filter(|live| all.1 - all.0 > 3.0 * (live.1 - live.0)).unwrap_or(all);
    let pad = if hi - lo < 1e-30 { lo.abs().max(1e-18) * 0.5 } else { (hi - lo) * 0.06 };
    let (lo, hi) = (lo - pad, hi + pad);
    let ypix = |v: f64| ((hi - v) / (hi - lo) * (h - 1.0)).clamp(-1.0, h);
    if lo < 0.0 && hi > 0.0 {
        c.line(0.0, ypix(0.0), w, ypix(0.0), theme::BORDER, 1, 3);
    }
    let cx = (cursor - i0) / (i1 - i0).max(1e-9) * (w - 1.0);
    c.line(cx, 0.0, cx, h, theme::MUTED, 2, 2);
    for cv in curves {
        for x in 0..w as usize {
            if let Some((v0, v1)) = column(cv, x) {
                let (color, prio) =
                    if is_live(cv, x) { (cv.color, 4) } else { (theme::lerp(cv.color, theme::PANEL, 0.72), 3) };
                c.line(x as f64, ypix(v1), x as f64, ypix(v0), color, prio, 1);
            }
        }
    }
    c.render(buf);
    Some((lo + pad, hi - pad))
}

/// [`plot`] with a left gutter of value labels (top, bottom, and the first curve's value at the cursor) and a UTC
/// axis underneath.
pub fn chart(
    buf: &mut Buffer,
    area: Rect,
    time: &TimeGrid,
    curves: &[Curve],
    win: (f64, f64),
    cursor: f64,
    unit: &str,
) {
    const GUTTER: u16 = 10;
    if area.width < GUTTER + 6 || area.height < 2 {
        return;
    }
    let rect = Rect { x: area.x + GUTTER, y: area.y, width: area.width - GUTTER, height: area.height - 1 };
    time_axis(buf, Rect { y: area.y + area.height - 1, height: 1, ..rect }, time, win);
    let Some((lo, hi)) = plot(buf, rect, curves, win, cursor) else { return };
    put(buf, area, 0, 0, &format!("{:>9}", eng(hi, unit)), theme::muted());
    put(buf, area, 0, i32::from(rect.height) - 1, &format!("{:>9}", eng(lo, unit)), theme::muted());
    if let Some(cv) = curves.first() {
        let v = sample(cv.y, cursor);
        // Same mapping as in `plot`: 6 % padding on both sides.
        let pad = (hi - lo) * 0.06;
        let row = ((hi + pad - v) / (hi - lo + 2.0 * pad).max(1e-300) * f64::from(rect.height)).floor() as i32;
        if v.is_finite() && row > 0 && row < i32::from(rect.height) - 1 {
            put(buf, area, 0, row, &format!("{:>9}", eng(v, unit)), theme::fg(cv.color));
        }
    }
}

/// One row of UTC tick labels for the fractional sample window `win`.
pub fn time_axis(buf: &mut Buffer, area: Rect, time: &TimeGrid, win: (f64, f64)) {
    let (t0, t1) = (win.0 * time.step, win.1 * time.step);
    let span = (t1 - t0).max(1.0);
    let want = (f64::from(area.width) / 12.0).max(1.0);
    let step = [60.0, 120.0, 300.0, 600.0, 900.0, 1800.0, 3600.0, 7200.0, 10_800.0, 21_600.0, 43_200.0]
        .into_iter()
        .find(|s| span / s <= want)
        .unwrap_or(86_400.0);
    // Ticks on round UTC times.
    let first = ((time.epoch_unix + t0) / step).ceil() * step - time.epoch_unix;
    let mut t = first;
    while t <= t1 {
        let x = ((t - t0) / span * f64::from(area.width.saturating_sub(1))).round() as i32;
        let s = hhmm(time.epoch_unix + t);
        if x >= 2 && x + 3 < i32::from(area.width) {
            put(buf, area, x - 2, 0, &s, theme::muted());
        }
        t += step;
    }
}
