//! What the commands print: aligned text tables for people, JSON for machines, and a progress
//! line on stderr that exists only when stderr is a terminal.

use std::io::{BufWriter, IsTerminal, StdoutLock, Write};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

use arrow_array::{Array, BooleanArray, Float64Array, Int32Array, RecordBatch, StringArray};
use doppio::doppio_core::{Epoch, Utc};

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

#[cfg(test)]
mod tests {
    use super::*;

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
