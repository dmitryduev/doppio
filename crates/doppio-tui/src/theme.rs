//! The espresso theme: deep-roast background, crema / caramel / foam accents, a cool cyan-blue for signal and light
//! rays, one hot accent for warnings. Everything is truecolor; [`downgrade`] maps a finished frame to the xterm
//! 256-colour palette for terminals without 24-bit colour.

use ratatui::buffer::Buffer;
use ratatui::style::{Color, Modifier, Style};

pub const BG: Color = Color::Rgb(0x16, 0x0f, 0x0c);
pub const PANEL: Color = Color::Rgb(0x1d, 0x15, 0x11);
pub const BORDER: Color = Color::Rgb(0x5a, 0x43, 0x35);
pub const MUTED: Color = Color::Rgb(0x8c, 0x76, 0x66);
pub const TEXT: Color = Color::Rgb(0xe6, 0xd8, 0xc6);
pub const FOAM: Color = Color::Rgb(0xfc, 0xf4, 0xe6);
pub const CREMA: Color = Color::Rgb(0xe5, 0xb9, 0x7d);
pub const CARAMEL: Color = Color::Rgb(0xc8, 0x8a, 0x3c);
pub const ROAST: Color = Color::Rgb(0x6f, 0x42, 0x26);
pub const SIGNAL: Color = Color::Rgb(0x5a, 0xd2, 0xf6);
pub const SIGNAL_DIM: Color = Color::Rgb(0x27, 0x66, 0x86);
pub const HOT: Color = Color::Rgb(0xff, 0x5e, 0x4d);
pub const GOOD: Color = Color::Rgb(0x9f, 0xc9, 0x7c);
pub const MARS: Color = Color::Rgb(0xd9, 0x6a, 0x3a);

pub fn text() -> Style {
    Style::new().fg(TEXT)
}
pub fn muted() -> Style {
    Style::new().fg(MUTED)
}
pub fn label() -> Style {
    Style::new().fg(CARAMEL)
}
pub fn strong() -> Style {
    Style::new().fg(FOAM).add_modifier(Modifier::BOLD)
}
pub fn fg(c: Color) -> Style {
    Style::new().fg(c)
}

fn rgb(c: Color) -> (f64, f64, f64) {
    match c {
        Color::Rgb(r, g, b) => (f64::from(r), f64::from(g), f64::from(b)),
        _ => (128.0, 128.0, 128.0),
    }
}

/// Linear blend of two RGB colours, `t` in [0, 1].
pub fn lerp(a: Color, b: Color, t: f64) -> Color {
    let (t, a, b) = (t.clamp(0.0, 1.0), rgb(a), rgb(b));
    let m = |x: f64, y: f64| (x + (y - x) * t).round() as u8;
    Color::Rgb(m(a.0, b.0), m(a.1, b.1), m(a.2, b.2))
}

/// Piecewise-linear gradient through `stops`, `t` in [0, 1].
pub fn ramp(stops: &[Color], t: f64) -> Color {
    let x = t.clamp(0.0, 1.0) * (stops.len() - 1) as f64;
    let i = (x as usize).min(stops.len() - 2);
    lerp(stops[i], stops[i + 1], x - i as f64)
}

/// The coffee ramp: roast, caramel, crema, foam. Used for elevation and intensity.
pub fn coffee(t: f64) -> Color {
    ramp(&[ROAST, CARAMEL, CREMA, FOAM], t)
}

/// Dirty-beam pixel for `v` in [-1, 1] (peak 1): positive lobes rise from the background through colorous
/// yellow-orange-brown, reversed, to milk foam; negative lobes sink into signal blue.
pub fn beam(v: f64) -> Color {
    if v < 0.0 {
        return lerp(BG, SIGNAL_DIM, -v / 0.4);
    }
    let v = v.min(1.0);
    let c = colorous::YELLOW_ORANGE_BROWN.eval_continuous(1.0 - v.powf(0.8));
    lerp(BG, Color::Rgb(c.r, c.g, c.b), v / 0.25)
}

/// Fringe colour for `v` in [-1, 1]: troughs sink into the background, crests are signal blue.
pub fn fringe(v: f64) -> Color {
    ramp(&[BG, SIGNAL_DIM, SIGNAL, FOAM], ((v + 1.0) / 2.0).powf(1.6) * 0.9)
}

/// Nearest xterm-256 index of an RGB colour: the best of the eight cube colours around it and the grey ramp, by a
/// distance that also counts the differences between the channels, so that browns stay brown, not olive.
fn xterm(r: u8, g: u8, b: u8) -> u8 {
    const LEVELS: [i32; 6] = [0, 95, 135, 175, 215, 255];
    let (r, g, b) = (i32::from(r), i32::from(g), i32::from(b));
    let below = |v: i32| LEVELS.iter().rposition(|l| *l <= v).unwrap_or(0).min(4);
    let distance = |i: &u8| {
        let c = xterm_rgb(*i);
        let (dr, dg, db) = (i32::from(c.0) - r, i32::from(c.1) - g, i32::from(c.2) - b);
        dr * dr + dg * dg + db * db + (dr - dg).pow(2) + (dg - db).pow(2)
    };
    let grey = 232 + (((r + g + b) / 3 - 8).clamp(0, 230) / 10) as u8;
    let (ri, gi, bi) = (below(r), below(g), below(b));
    let cube = (0..8).map(|k| (16 + 36 * (ri + (k & 1)) + 6 * (gi + (k >> 1 & 1)) + bi + (k >> 2)) as u8);
    cube.chain([grey]).min_by_key(distance).unwrap_or(grey)
}

/// RGB of an xterm-256 colour of the cube or the grey ramp (what [`downgrade`] produces).
pub fn xterm_rgb(i: u8) -> (u8, u8, u8) {
    const LEVELS: [u8; 6] = [0, 95, 135, 175, 215, 255];
    match i {
        232.. => (8 + 10 * (i - 232), 8 + 10 * (i - 232), 8 + 10 * (i - 232)),
        16.. => (
            LEVELS[usize::from((i - 16) / 36)],
            LEVELS[usize::from((i - 16) / 6 % 6)],
            LEVELS[usize::from((i - 16) % 6)],
        ),
        _ => (128, 128, 128),
    }
}

/// Fallback palette: rewrite every RGB colour of a finished frame as an indexed xterm-256 colour.
pub fn downgrade(buf: &mut Buffer) {
    let conv = |c: Color| match c {
        Color::Rgb(r, g, b) => Color::Indexed(xterm(r, g, b)),
        other => other,
    };
    for cell in &mut buf.content {
        cell.fg = conv(cell.fg);
        cell.bg = conv(cell.bg);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn palette_fallback() {
        assert_eq!(xterm(0, 0, 0), 16);
        assert_eq!(xterm(255, 255, 255), 231);
        assert_eq!(xterm(128, 128, 128), 244);
        assert_eq!(xterm_rgb(xterm(95, 215, 255)), (95, 215, 255));
        assert_eq!(xterm_rgb(244), (128, 128, 128));
        assert_eq!(lerp(Color::Rgb(0, 0, 0), Color::Rgb(200, 100, 50), 0.5), Color::Rgb(100, 50, 25));
        assert_eq!(coffee(0.0), ROAST);
        assert_eq!(coffee(1.0), FOAM);
    }
}
