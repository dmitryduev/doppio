//! What the commands print: aligned text tables for people, JSON for machines, and progress on
//! stderr that moves only when stderr is a terminal.

use std::io::{BufWriter, IsTerminal, StdoutLock, Write};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

use arrow_array::{Array, BooleanArray, Float64Array, Int32Array, RecordBatch, StringArray};
use doppio::doppio_core::{Epoch, Utc};
use doppio::doppio_data::{Transfer, host};

/// Buffered stdout. Write errors are returned (`main` treats a closed pipe as success).
pub fn stdout() -> BufWriter<StdoutLock<'static>> {
    BufWriter::new(std::io::stdout().lock())
}

/// An aligned text table: numeric columns to the right, text to the left.
// ponytail: "numeric" = every cell starts like a number (or is `-`); a source column of B1950
// names (`1226+023`) is right-aligned too. Pass the alignment per column if that ever matters.
pub fn table(out: &mut impl Write, header: &[&str], rows: &[Vec<String>]) -> std::io::Result<()> {
    let numeric = |c: &str| c == "-" || c.trim_start_matches(['+', '-']).starts_with(|ch: char| ch.is_ascii_digit());
    let columns: Vec<(usize, bool)> = (0..header.len())
        .map(|k| {
            let width = rows.iter().map(|r| r[k].chars().count()).chain([header[k].chars().count()]).max().unwrap();
            (width, !rows.is_empty() && rows.iter().all(|r| numeric(&r[k])))
        })
        .collect();
    let mut line = |cells: &mut dyn Iterator<Item = &str>| -> std::io::Result<()> {
        let mut text = String::new();
        for (cell, &(width, right)) in cells.zip(&columns) {
            let pad = " ".repeat(width - cell.chars().count());
            text += &if right { format!("{pad}{cell}  ") } else { format!("{cell}{pad}  ") };
        }
        writeln!(out, "{}", text.trim_end())
    };
    line(&mut header.iter().copied())?;
    rows.iter().try_for_each(|r| line(&mut r.iter().map(String::as_str)))
}

/// Bytes as a person reads them.
pub fn size(bytes: u64) -> String {
    match bytes {
        0..1_000 => format!("{bytes} B"),
        1_000..1_000_000 => format!("{:.1} kB", bytes as f64 / 1e3),
        _ => format!("{:.1} MB", bytes as f64 / 1e6),
    }
}

/// `2013-12-29T02:00:00.000`: an epoch without its scale label.
pub fn stamp(t: Epoch<Utc>) -> String {
    t.to_string().trim_end_matches(" UTC").to_string()
}

/// A Float64 column as shown to a person: (column, header with its unit, factor, decimals).
pub type Show = (&'static str, &'static str, f64, usize);

fn column<'a, T: Array + 'static>(table: &'a RecordBatch, name: &str) -> anyhow::Result<&'a T> {
    table
        .column_by_name(name)
        .and_then(|c| c.as_any().downcast_ref::<T>())
        .ok_or_else(|| anyhow::anyhow!("column {name:?} is not in the table"))
}

/// All values of a Float64 column (null = None).
pub fn floats(table: &RecordBatch, name: &str) -> anyhow::Result<Vec<Option<f64>>> {
    Ok(column::<Float64Array>(table, name)?.iter().collect())
}

pub fn bools(table: &RecordBatch, name: &str) -> anyhow::Result<Vec<bool>> {
    Ok(column::<BooleanArray>(table, name)?.iter().map(|b| b == Some(true)).collect())
}

/// A product table for people: epoch, the text columns, then `show`; the first `limit` rows
/// (0 = all). Returns the number of rows printed.
pub fn human(out: &mut impl Write, batch: &RecordBatch, show: &[Show], limit: usize) -> anyhow::Result<usize> {
    let n = if limit == 0 { batch.num_rows() } else { limit.min(batch.num_rows()) };
    let (mjd, sec) = (column::<Int32Array>(batch, "mjd")?, column::<Float64Array>(batch, "sec")?);
    let texts: Vec<(&str, &StringArray)> = batch
        .schema_ref()
        .fields()
        .iter()
        .filter_map(|f| Some((f.name().as_str(), batch.column_by_name(f.name())?.as_any().downcast_ref()?)))
        .collect();
    let values: Vec<&Float64Array> = show.iter().map(|s| column(batch, s.0)).collect::<anyhow::Result<_>>()?;
    let header: Vec<&str> =
        ["utc"].into_iter().chain(texts.iter().map(|t| t.0)).chain(show.iter().map(|s| s.1)).collect();
    let rows: Vec<Vec<String>> = (0..n)
        .map(|i| {
            let mut row = vec![stamp(Epoch::new(mjd.value(i), sec.value(i)))];
            row.extend(texts.iter().map(|(_, c)| if c.is_null(i) { "-".into() } else { c.value(i).to_string() }));
            row.extend(values.iter().zip(show).map(|(c, &(_, _, factor, decimals))| match c.is_null(i) {
                true => "-".to_string(),
                false => format!("{:.decimals$}", c.value(i) * factor),
            }));
            row
        })
        .collect();
    table(out, &header, &rows)?;
    Ok(n)
}

/// A product table as JSON Lines: one object per row, every column under its name, SI units;
/// null and non-finite values are `null`.
pub fn json_lines(out: &mut impl Write, batch: &RecordBatch) -> anyhow::Result<()> {
    type Cell<'a> = Box<dyn Fn(usize) -> serde_json::Value + 'a>;
    let mut cells: Vec<(String, Cell)> = Vec::new();
    for (field, array) in batch.schema_ref().fields().iter().zip(batch.columns()) {
        let any = array.as_any();
        let cell: Cell = if let Some(c) = any.downcast_ref::<Float64Array>() {
            Box::new(move |i| if c.is_null(i) { serde_json::Value::Null } else { c.value(i).into() })
        } else if let Some(c) = any.downcast_ref::<Int32Array>() {
            Box::new(move |i| c.value(i).into())
        } else if let Some(c) = any.downcast_ref::<StringArray>() {
            Box::new(move |i| if c.is_null(i) { serde_json::Value::Null } else { c.value(i).into() })
        } else if let Some(c) = any.downcast_ref::<BooleanArray>() {
            Box::new(move |i| c.value(i).into())
        } else {
            anyhow::bail!("column {:?} has a type this command does not print", field.name());
        };
        cells.push((serde_json::to_string(field.name())?, cell));
    }
    for i in 0..batch.num_rows() {
        let row: Vec<String> = cells.iter().map(|(name, cell)| format!("{name}:{}", cell(i))).collect();
        writeln!(out, "{{{}}}", row.join(","))?;
    }
    Ok(())
}

/// One line on stderr saying what is going on and for how long, erased when dropped. It exists
/// only when stderr is a terminal and `quiet` is not set.
// ponytail: elapsed seconds, not a fraction done: the pipeline computes a table in one call. A
// real bar needs a progress callback in `doppio::delays` and friends.
pub struct Progress {
    done: Arc<AtomicBool>,
    thread: Option<JoinHandle<()>>,
}

impl Progress {
    pub fn start(quiet: bool, what: String) -> Progress {
        let done = Arc::new(AtomicBool::new(false));
        let thread = (!quiet && std::io::stderr().is_terminal()).then(|| {
            let done = done.clone();
            std::thread::spawn(move || {
                let started = Instant::now();
                while !done.load(Ordering::Relaxed) {
                    eprint!("\r\x1b[2K{what} ... {:.0} s", started.elapsed().as_secs_f64());
                    std::thread::park_timeout(Duration::from_millis(250));
                }
                eprint!("\r\x1b[2K");
            })
        });
        Progress { done, thread }
    }
}

impl Drop for Progress {
    fn drop(&mut self) {
        self.done.store(true, Ordering::Relaxed);
        if let Some(thread) = self.thread.take() {
            thread.thread().unpark();
            let _ = thread.join();
        }
    }
}

/// The downloads of a command on stderr. On a terminal, with neither `--quiet` nor `--json`: one
/// line per transfer in flight (bytes so far of the size the server announced, mean rate, file,
/// host) above one line for the whole, redrawn in place and gone after [`Downloads::close`].
/// Otherwise nothing moves: [`Downloads::finished`] prints one line per file, or with `--quiet`
/// nothing at all. A stderr that takes no output, or is gone, costs the lines and nothing else.
// ponytail: ANSI by hand, not the `indicatif` crate (the pull request that added this says why).
// What that leaves out: the width of the terminal is not known, so auto-wrap is switched off while
// a frame is drawn and an overlong line is cut at the edge, which is why the numbers come first
// (DECAWM: xterm, iTerm2, Terminal.app, tmux, Windows Terminal; elsewhere such a line wraps and
// leaves a stray copy behind); the rate is the mean since the transfer began; there is no time
// left. Upgrade: `indicatif::MultiProgress` behind these methods.
pub struct Downloads {
    bars: Arc<Mutex<Bars>>,
    /// One line per finished file, where nothing is drawn.
    lines: bool,
    /// What draws, where something is.
    thread: Mutex<Option<JoinHandle<()>>>,
}

/// A transfer in flight.
struct Flying {
    path: String,
    host: String,
    /// Bytes so far, and the size the server announced.
    done: u64,
    total: Option<u64>,
    began: Instant,
}

/// What [`Downloads`] shows.
struct Bars {
    flying: Vec<Flying>,
    /// Files finished, and files to fetch in all.
    files: (usize, usize),
    /// What else is going on (`JUICE (1 of 3): asking upstream`), and since when.
    stage: String,
    since: Instant,
    /// Lines on the screen now.
    drawn: usize,
    closed: bool,
}

impl Bars {
    fn new(now: Instant) -> Bars {
        Bars { flying: Vec::new(), files: (0, 0), stage: String::new(), since: now, drawn: 0, closed: false }
    }

    /// The lines to show at `now`: the transfers, then the whole. Nothing while nothing is going on.
    fn frame(&self, now: Instant) -> Vec<String> {
        let mut lines: Vec<String> = Vec::new();
        for f in &self.flying {
            let bytes = f.total.map_or(size(f.done), |total| format!("{} of {}", size(f.done), size(total)));
            // (a rate once there are bytes, and half a second to divide them by)
            let seconds = now.duration_since(f.began).as_secs_f64();
            let rate = match f.done {
                bytes if bytes > 0 && seconds >= 0.5 => format!("{}/s", size((bytes as f64 / seconds) as u64)),
                _ => String::new(),
            };
            // the numbers first: where a line is too long for the terminal, the tail of a name goes
            lines.push(format!("{bytes:>22}  {rate:>10}  {}  {}", printable(&f.path), printable(&f.host)));
        }
        let seconds = now.duration_since(self.since).as_secs_f64();
        match (self.stage.is_empty(), self.files) {
            (false, _) => lines.push(format!("{} ... {seconds:.0} s", self.stage)),
            // (no count where no file was announced: a transfer the library made in passing)
            (true, (_, 0)) => {}
            (true, (done, of)) => lines.push(format!("{done} of {of} files ... {seconds:.0} s")),
        }
        lines
    }

    /// What to write to put `lines` where the last frame was (none: only erase it).
    fn draw(&mut self, lines: &[String]) -> String {
        if self.drawn == 0 && lines.is_empty() {
            return String::new();
        }
        // up to the first line of the last frame, auto-wrap off, each line over its old self,
        // whatever is left of the old frame erased, auto-wrap on
        let mut text = String::from("\r\x1b[?7l");
        if self.drawn > 0 {
            text += &format!("\x1b[{}A", self.drawn);
        }
        lines.iter().for_each(|line| text += &format!("\x1b[2K{line}\n"));
        self.drawn = lines.len();
        text + "\x1b[J\x1b[?7h"
    }
}

/// Text from a server (a file name of a listing, a host) as it may go to a terminal: without its
/// control characters.
fn printable(text: &str) -> String {
    text.replace(char::is_control, "?")
}

impl Downloads {
    pub fn start(quiet: bool, json: bool) -> Downloads {
        Downloads::on(quiet, json, std::io::stderr().is_terminal())
    }

    /// [`Downloads::start`], told whether stderr is a terminal.
    fn on(quiet: bool, json: bool, terminal: bool) -> Downloads {
        let bars = Arc::new(Mutex::new(Bars::new(Instant::now())));
        let thread = (!quiet && !json && terminal).then(|| {
            let bars = bars.clone();
            std::thread::spawn(move || {
                loop {
                    // A frame is made under the lock and written without it, in one piece. The
                    // transfers report under the same lock: a terminal that takes no output
                    // (Ctrl-S, a stalled link) must not stop them, and one that is gone is no
                    // reason to panic.
                    let (text, closed) = {
                        let mut bars = bars.lock().unwrap();
                        let lines = if bars.closed { Vec::new() } else { bars.frame(Instant::now()) };
                        (bars.draw(&lines), bars.closed)
                    };
                    let _ = std::io::stderr().write_all(text.as_bytes());
                    if closed {
                        return;
                    }
                    std::thread::park_timeout(Duration::from_millis(200));
                }
            })
        });
        Downloads { bars, lines: !quiet && thread.is_none(), thread: Mutex::new(thread) }
    }

    /// What a store says about a download ([`doppio::doppio_data::Store::progress`]).
    pub fn watch(&self, t: &Transfer) {
        let mut bars = self.bars.lock().unwrap();
        let at = bars.flying.iter().position(|f| f.path == t.path);
        match (at, t.over) {
            (Some(at), true) => drop(bars.flying.remove(at)),
            (Some(at), false) => (bars.flying[at].done, bars.flying[at].total) = (t.done, t.total),
            (None, false) => {
                let (path, host) = (t.path.to_string(), host(t.url).to_string());
                bars.flying.push(Flying { path, host, done: t.done, total: t.total, began: Instant::now() });
            }
            (None, true) => {}
        }
    }

    /// `n` more files are going to be fetched.
    pub fn expect(&self, n: usize) {
        self.bars.lock().unwrap().files.1 += n;
    }

    /// One of the expected files is done: `line` says which and how it went.
    pub fn finished(&self, line: &str) {
        self.bars.lock().unwrap().files.0 += 1;
        if self.lines {
            // (not `eprintln!`, which panics when the reader of stderr has gone)
            let _ = writeln!(std::io::stderr(), "{}", printable(line));
        }
    }

    /// What is going on besides the transfers, from now.
    pub fn stage(&self, what: String) {
        let mut bars = self.bars.lock().unwrap();
        (bars.stage, bars.since) = (what, Instant::now());
    }

    /// Stop drawing and erase what was drawn: before anything else is printed.
    pub fn close(&self) {
        self.bars.lock().unwrap().closed = true;
        if let Some(thread) = self.thread.lock().unwrap().take() {
            thread.thread().unpark();
            let _ = thread.join();
        }
    }
}

impl Drop for Downloads {
    fn drop(&mut self) {
        self.close();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn download_lines() {
        let now = Instant::now();
        let later = now + Duration::from_secs(4);
        let mut bars = Bars::new(now);
        // nothing going on: nothing shown
        assert!(bars.frame(later).is_empty());
        bars.files = (1, 3);
        let flying = |path: &str, host: &str, done, total, began| Flying {
            path: path.into(),
            host: host.into(),
            done,
            total,
            began,
        };
        bars.flying.push(flying("kernels/de440s.bsp", "ssd.jpl.nasa.gov", 8_000_000, Some(32_726_016), now));
        bars.flying.push(flying("ionex/a.Z", "127.0.0.1:2121", 1_500, None, later));
        assert_eq!(
            bars.frame(later),
            [
                "     8.0 MB of 32.7 MB    2.0 MB/s  kernels/de440s.bsp  ssd.jpl.nasa.gov",
                "                1.5 kB              ionex/a.Z  127.0.0.1:2121",
                "1 of 3 files ... 4 s",
            ]
        );
        // on 80 columns the numbers of a long name are all there: what is cut is its tail
        bars.flying[1].path = "pds/mexmrs_3619/level02/closed_loop/ifms/dp1/m32icl1l02_d1x_133621819_00.tab".into();
        assert_eq!(&bars.frame(later)[1][..36], "                1.5 kB              ");
        // a stage takes the last line, with or without files and transfers
        bars.stage = "JUICE (1 of 3): asking upstream".into();
        assert_eq!(bars.frame(later)[2], "JUICE (1 of 3): asking upstream ... 4 s");
        (bars.flying, bars.files) = (Vec::new(), (0, 0));
        assert_eq!(bars.frame(later), ["JUICE (1 of 3): asking upstream ... 4 s"]);
        // a transfer that no command announced has no count of files under it, and the control
        // characters of a name from a server do not reach the terminal
        bars.stage.clear();
        bars.flying.push(flying("spk/a\x1b[31mb\n.bsp", "h\r", 0, None, later));
        assert_eq!(bars.frame(later), [format!("{:>22}  {:>10}  spk/a?[31mb?.bsp  h?", "0 B", "")]);
        // a frame is one piece of text, auto-wrap off at its start and on again at its end
        assert_eq!(bars.draw(&["one".into(), "two".into()]), "\r\x1b[?7l\x1b[2Kone\n\x1b[2Ktwo\n\x1b[J\x1b[?7h");
        assert_eq!(bars.draw(&[]), "\r\x1b[?7l\x1b[2A\x1b[J\x1b[?7h");
        assert_eq!((bars.draw(&[]), bars.drawn), (String::new(), 0));
    }

    /// What a pipe sees of the downloads: one line per finished file, nothing drawn; with
    /// `--quiet` nothing; `--json` on a terminal is a pipe in this respect.
    #[test]
    fn downloads_off_a_terminal_only_count() {
        let downloads = Downloads::on(false, false, false);
        assert!(downloads.lines && downloads.thread.lock().unwrap().is_none());
        assert!(!Downloads::on(true, false, false).lines && !Downloads::on(true, false, true).lines);
        let json = Downloads::on(false, true, true);
        assert!(json.lines && json.thread.lock().unwrap().is_none());
        downloads.expect(2);
        let t = Transfer { path: "a/b.txt", url: "https://example.org/b.txt", done: 0, total: None, over: false };
        downloads.watch(&t);
        downloads.watch(&Transfer { done: 10, total: Some(20), ..t });
        let line = downloads.bars.lock().unwrap().frame(Instant::now())[0].clone();
        assert_eq!(line, "          10 B of 20 B              a/b.txt  example.org");
        downloads.watch(&Transfer { over: true, ..t });
        downloads.finished("a/b.txt: fetched, 20 B");
        let bars = downloads.bars.lock().unwrap();
        assert!(bars.flying.is_empty() && bars.files == (1, 2) && bars.drawn == 0);
    }

    #[test]
    fn tables_align() {
        let mut out = Vec::new();
        let rows =
            vec![vec!["Ef".to_string(), "-1.50".into(), "-".into()], vec!["Hh".into(), "12.25".into(), "3".into()]];
        table(&mut out, &["station", "delay[s]", "n"], &rows).unwrap();
        assert_eq!(
            String::from_utf8(out).unwrap(),
            "station  delay[s]  n\nEf          -1.50  -\nHh          12.25  3\n"
        );
        assert_eq!((size(999), size(1_500), size(32_000_000)), ("999 B".into(), "1.5 kB".into(), "32.0 MB".into()));
        assert_eq!(stamp(Epoch::from_ymd_hms(2013, 12, 29, 2, 0, 0.0)), "2013-12-29T02:00:00.000");
    }
}
