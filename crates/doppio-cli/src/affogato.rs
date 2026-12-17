//! Affogato. Inline FX monitor on stderr. No raw mode, alternate screen or
//! cursor hiding, so an interrupted correlation leaves the terminal usable.
use doppio_fringe::sfxc_lag;
use serde::Deserialize;
use serde_json::Value;
use std::{
    collections::VecDeque,
    io::{IsTerminal, Write, stderr},
    time::{Duration, Instant},
};

const CREMA: u8 = 222;
const SIGNAL: u8 = 81;
const MUTED: u8 = 245;
const GOOD: u8 = 150;

pub struct Live(Option<Monitor>);

impl Live {
    pub fn new(enabled: bool, header: &Value, total: usize, seconds: f64, started: Instant) -> Self {
        let active = enabled && stderr().is_terminal() && std::env::var("TERM").as_deref() != Ok("dumb");
        let mut live = Self(active.then(|| Monitor::new(header, total, seconds, started)));
        live.progress(0.);
        live
    }

    /// Fraction of the full observation processed, including partial integrations.
    pub fn progress(&mut self, fraction: f64) {
        if let Some(m) = &mut self.0 {
            if m.drawn.is_some_and(|t| t.elapsed() < Duration::from_millis(100)) {
                return;
            }
            m.draw(fraction.clamp(0., 1.));
        }
    }

    /// One completed FX row. Always render the last row, even on a very fast scan.
    pub fn integration(&mut self, row: &Value) {
        if let Some(m) = &mut self.0 {
            m.observe(row);
            if m.completed == m.total || m.drawn.is_none_or(|t| t.elapsed() >= Duration::from_millis(100)) {
                m.draw(m.completed as f64 / m.total as f64);
            }
        }
    }
}

// VEX and user strings are untrusted. Keep cell counts predictable and never
// pass terminal controls, escape sequences or bidi controls through.
fn text(v: &Value) -> String {
    v.as_str().unwrap_or("").chars().filter(char::is_ascii_graphic).take(64).collect()
}

fn join(width: usize, left: &str, right: &str) -> String {
    let n = right.chars().count();
    if n >= width {
        return right.chars().take(width).collect();
    }
    let space = width - n;
    format!("{left:<space$.limit$}{right}", limit = space - 1)
}

struct Monitor {
    title: String,
    stations: String,
    band: String,
    low: f64,
    high: f64,
    lower: bool,
    total: usize,
    seconds: f64,
    completed: usize,
    started: Instant,
    drawn: Option<Instant>,
    previous: Option<((u16, u16), usize)>,
    color: bool,
    history: VecDeque<(String, String)>,
    spectrum: Vec<f64>,
    lags: Vec<f64>,
    peak: i64,
}

impl Monitor {
    fn new(h: &Value, total: usize, seconds: f64, started: Instant) -> Self {
        let lower = h["sideband"] == "L";
        let edge = h["edge_hz"].as_f64().unwrap_or_default() / 1e6;
        let width = h["bandwidth_hz"].as_f64().unwrap_or_default() / 1e6;
        let low = if lower { edge - width } else { edge };
        let title = ["experiment", "scan", "source"].map(|k| text(&h[k])).join("  /  ");
        let codes = h["station_codes"].as_array().into_iter().flatten().map(text).collect::<Vec<_>>();
        let pol = h["polarizations"].as_array().into_iter().flatten().map(text).collect::<Vec<_>>();
        let stations = if codes.len() > 4 { format!("{} stations", codes.len()) } else { codes.join(" · ") };
        let band = format!(
            "{}   {:.2} MHz {}SB   {}",
            pol[pol.len().saturating_sub(2)..].join(""),
            width,
            text(&h["sideband"]),
            text(&h["backend"]).to_ascii_uppercase()
        );
        Self {
            title,
            stations,
            band,
            low,
            high: low + width,
            lower,
            total,
            seconds,
            completed: 0,
            started,
            drawn: None,
            previous: None,
            color: std::env::var_os("NO_COLOR").is_none(),
            history: VecDeque::new(),
            spectrum: vec![],
            lags: vec![],
            peak: 0,
        }
    }

    fn observe(&mut self, row: &Value) {
        self.completed += 1;
        let Some(b) = row["baselines"].as_array().and_then(|bs| bs.last()) else { return };
        let Ok(mut data) = Vec::<[f32; 2]>::deserialize(&b["spectrum"]) else { return };
        let Ok(lags) = sfxc_lag::profile(&data) else { return };
        let (Some(peak), Some(snr), Some(windows), Some(total)) =
            (b["lag"].as_i64(), b["snr"].as_f64(), b["windows"].as_u64(), b["total_windows"].as_u64())
        else {
            return;
        };
        self.peak = peak;
        self.lags = lags;
        if self.lower {
            data.reverse();
        }
        self.spectrum = data.iter().map(|&[r, i]| f64::from(r).hypot(f64::from(i))).collect();
        let pair = format!("{}–{}", text(&b["stations"][0]), text(&b["stations"][1]));
        let stamp = text(&row["start"]);
        let utc = stamp.get(11..23).unwrap_or(&stamp);
        self.history.push_front((
            format!("{:>4}   {utc:<12}   {pair:<9.9}  {snr:>7.2}   {peak:+6}   {windows}/{total}", self.completed),
            format!("{utc:<8.8} {pair:<6.6} {snr:>7.2} {peak:+6}"),
        ));
        self.history.truncate(4);
    }

    fn paint(&self, color: u8, s: &str) -> String {
        if self.color { format!("\x1b[38;5;{color}m{s}\x1b[0m") } else { s.to_owned() }
    }

    fn lines(&self, width: usize, height: usize, fraction: f64, elapsed: f64) -> Vec<String> {
        let complete = self.completed == self.total;
        let percent = if complete { 100 } else { ((100. * fraction) as usize).min(99) };
        let status = if complete { "DONE" } else { "LIVE" };
        let speed = if elapsed > 0. && fraction > 0. {
            format!("{:.2}× RT", self.seconds * self.total as f64 * fraction / elapsed)
        } else {
            "— RT".to_owned()
        };
        let compact = width < 65;
        let name = if compact { "AFFOGATO" } else { "AFFOGATO   /   DOPPIO FX" };
        let tenths = (elapsed * 10.) as u64;
        let clock = format!(
            "{status}   {:02}:{:02}:{:02}.{}",
            tenths / 36000,
            tenths / 600 % 60,
            tenths / 10 % 60,
            tenths % 10
        );
        let seconds =
            if compact { format!("{:.2}s", self.seconds) } else { format!("{:.3} s per integration", self.seconds) };
        let mut lines = vec![
            self.paint(CREMA, &join(width, name, &clock)),
            join(width, &self.title, &self.stations),
            self.paint(MUTED, &join(width, &seconds, &self.band)),
        ];
        let suffix = format!("  {}/{}   {speed}", self.completed, self.total);
        let span = width.saturating_sub(6 + suffix.chars().count());
        let filled = (fraction * span as f64).floor() as usize;
        let bar = format!("{percent:>3}%  {}{}{}", "█".repeat(filled), "░".repeat(span - filled), suffix);
        lines.push(self.paint(GOOD, &bar.chars().take(width).collect::<String>()));
        if !compact && height >= 17 {
            lines.push(String::new());
            let w = (width - 3) / 2;
            let rows = (height - 13).clamp(4, 9);
            let cols = w - 2;
            let used = cols.min(self.lags.len());
            let start = (self.peak + self.lags.len() as i64 / 2 - used as i64 / 2)
                .clamp(0, (self.lags.len() - used) as i64) as usize;
            let left = start as i64 - self.lags.len() as i64 / 2;
            let mag = chart(&self.spectrum, cols, rows);
            let corr = chart(&self.lags[start..start + used], cols, rows);
            let lag_title =
                if used == 0 { "ABS REAL LAG".to_owned() } else { format!("ABS REAL LAG   {:+}", self.peak) };
            lines.push(format!(
                "{}   {}",
                self.paint(SIGNAL, &join(w, "SPECTRUM   RMS |V|", &mag.1)),
                self.paint(CREMA, &join(w, &lag_title, &corr.1))
            ));
            for (i, (a, b)) in mag.0.iter().zip(&corr.0).enumerate() {
                let shade = i * 3 / rows;
                lines.push(format!(
                    "{}   {}",
                    self.paint([SIGNAL, 74, 67][shade], &format!("│{a}│")),
                    self.paint([CREMA, 215, 173][shade], &format!("│{b}│"))
                ));
            }
            let freq = join(cols, &format!("{:.2}", self.low), &format!("{:.2} MHz", self.high));
            let lag = if used == 0 {
                " ".repeat(cols)
            } else {
                join(cols, &format!("{left:+}"), &format!("{:+} samples", left + used as i64 - 1))
            };
            lines.push(self.paint(MUTED, &format!("╰{freq}╯   ╰{lag}╯")));
            lines.push(String::new());
        }
        let header = if compact {
            "UTC      PAIR       SNR    LAG"
        } else {
            "   #   UTC START      BASELINE       SNR      LAG   VALID / TOTAL"
        };
        lines.push(self.paint(MUTED, &header.chars().take(width).collect::<String>()));
        if self.history.is_empty() {
            lines.push("Waiting for first integration".into());
        }
        for (full, short) in &self.history {
            let entry = if compact { short } else { full };
            lines.push(entry.chars().take(width).collect());
        }
        lines.truncate(height);
        lines
    }

    fn draw(&mut self, fraction: f64) {
        let Ok(size @ (cols, rows)) = crossterm::terminal::size() else { return };
        if cols < 34 || rows < 7 {
            self.previous = None;
            return;
        }
        let width = usize::from(cols - 3).min(134);
        let lines = self.lines(width, usize::from(rows - 1), fraction, self.started.elapsed().as_secs_f64());
        let mut frame = String::new();
        if let Some((before, count)) = self.previous
            && before == size
        {
            frame.push_str(&format!("\x1b[{count}A"));
        }
        for line in &lines {
            frame.push_str(&format!("\r\x1b[2K {line}\r\n"));
        }
        if stderr().lock().write_all(frame.as_bytes()).is_ok() {
            self.previous = Some((size, lines.len()));
            self.drawn = Some(Instant::now());
        }
    }
}

/// RMS within each frequency pixel. Lag cells contain one sample each.
fn chart(values: &[f64], width: usize, height: usize) -> (Vec<String>, String) {
    if values.is_empty() {
        let mut rows = vec![" ".repeat(width); height];
        rows[height / 2] = format!("{:^width$}", "Awaiting data");
        return (rows, String::new());
    }
    let levels: Vec<f64> = (0..width)
        .map(|i| {
            let left = i * values.len() / width;
            let right = ((i + 1) * values.len() / width).max(left + 1);
            (values[left..right].iter().map(|v| v * v).sum::<f64>() / (right - left) as f64).sqrt()
        })
        .collect();
    let max = levels.iter().copied().fold(0., f64::max);
    let glyphs = [' ', '▁', '▂', '▃', '▄', '▅', '▆', '▇', '█'];
    let rows = (0..height)
        .rev()
        .map(|i| {
            levels
                .iter()
                .map(|v| {
                    let level = (v / max.max(f64::MIN_POSITIVE) * (height * 8) as f64).round() as usize;
                    glyphs[level.saturating_sub(i * 8).min(8)]
                })
                .collect()
        })
        .collect();
    (rows, format!("{max:.2e}"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn screen_uses_measured_rows_and_escapes_untrusted_labels() {
        let mut live = Monitor::new(
            &json!({
                "experiment":"X\u{1b}[1J\nY","scan":"N0002","source":"Q","backend":"cpu",
                "edge_hz":1032000000,"bandwidth_hz":32000000,"sideband":"L",
                "station_codes":["Aa","Bb"],"polarizations":["R","R"]
            }),
            2,
            1.,
            Instant::now(),
        );
        live.color = false;
        let waiting = live.lines(77, 23, 0., 0.).join("\n");
        assert!(waiting.contains("Awaiting data"));
        assert!(!waiting.contains("× RT"));
        let mut spec = [[1., 0.]; 33];
        spec[0] = [5., 0.];
        live.observe(&json!({
            "start":"2024-01-01T00:00:01.000000000Z",
            "baselines":[{"stations":["Aa","Bb"],"spectrum":spec.to_vec(),
                "lag":0,"snr":21.25,"windows":98,"total_windows":100}]
        }));
        assert_eq!(live.spectrum.last(), Some(&5.));
        let full = live.lines(77, 23, 0.5, 0.5).join("\n");
        for label in ["50%", "2.00× RT", "Aa–Bb", "21.25", "98/100", "1000.00", "1032.00 MHz", "00:00:01.000"] {
            assert!(full.contains(label), "{label} missing from\n{full}");
        }
        for (w, h) in [(31, 6), (58, 12), (65, 17), (77, 23), (134, 42)] {
            let frame = live.lines(w, h, 0.5, 0.5);
            assert!(frame.len() <= h);
            assert!(frame.iter().all(|s| s.chars().count() <= w && !s.chars().any(char::is_control)));
        }
    }

    #[test]
    fn disabled_never_reads_a_row() {
        let mut live = Live::new(false, &Value::Null, 1, 1., Instant::now());
        live.progress(0.7);
        live.integration(&Value::Null);
        assert!(live.0.is_none());
    }

    #[test]
    fn empty_bins_and_narrow_channels() {
        assert_eq!(chart(&[0.; 8], 4, 2).0, ["    ", "    "]);
        assert_eq!(chart(&[0., 1.], 4, 1).0, ["  ██"]);
        assert_eq!(chart(&[3., 4., 0., 0.], 2, 1).1, "3.54e0");
    }
}
