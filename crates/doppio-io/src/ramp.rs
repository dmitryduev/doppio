//! Legacy pypride transmitter-frequency tables (`cats/ramp.<sc>`, `cats/ramp1w.<sc>`, `cats/sc.freq`).
//!
//! `ramp.<sc>` (3-way / 2-way uplink history), one segment per line, `#` comments:
//!
//! ```text
//! 2013-12-29 03:21:27.000000  2013-12-29 03:21:37.000000   7.1665434266206827e+09  -1.0000000000000000e+03  DSS63
//! |-- start, station UTC --|  |-- stop, station UTC ---|   f0 at start [Hz]         df/dt [Hz/s]             uplink station
//! ```
//!
//! `ramp1w.<sc>` (1-way, on-board transmitter) has the same columns without the station, and its
//! time tags are **TDB** at the spacecraft (legacy convention, nothing in the file says so).
//! `sc.freq`: `name  frequency[Hz]  proper|gc`.
//!
//! The DSS-63 rows of `ramp.mex` for 2013-12-29 are a copy of the ramp group of the DSN ODF of that
//! pass (see the `odf` tests), i.e. the times are station UTC and the frequencies are sky level.

use doppio_core::{Epoch, Error, Ramp, RampSegment, Result, Tdb, Utc};

use crate::text::{epoch_ymd_hms, float};

/// One line of a `ramp.<sc>` table.
#[derive(Clone, Debug, PartialEq)]
pub struct UplinkRow {
    /// `f(t) = f0 + rate * (t - start)` for station UTC `start <= t <= end`.
    pub segment: RampSegment,
    /// Uplink station as named in the file (`"NWNORCIA"`, `"DSS63"`).
    pub station: String,
}

/// A `ramp.<sc>` table: the uplink frequency history of all stations, rows in file order.
#[derive(Clone, Debug, PartialEq)]
pub struct UplinkTable {
    pub rows: Vec<UplinkRow>,
}

/// Data lines of a legacy table: not a comment and longer than 10 characters (the legacy filter).
fn data_lines(text: &str) -> impl Iterator<Item = (usize, &str)> {
    text.lines().enumerate().map(|(i, l)| (i + 1, l.trim())).filter(|(_, l)| !l.starts_with('#') && l.len() > 10)
}

fn row<S: doppio_core::time::Scale>(
    line: usize,
    tokens: &[&str],
    what: &str,
) -> Result<(Epoch<S>, Epoch<S>, f64, f64)> {
    let bad = |detail: &str| Error::parse(what, format!("line {line}: {detail}"));
    let start = epoch_ymd_hms(tokens[0], tokens[1], what)?;
    let end = epoch_ymd_hms(tokens[2], tokens[3], what)?;
    let (f0, rate) = (float(tokens[4], what)?, float(tokens[5], what)?);
    if end < start {
        return Err(bad("segment ends before it starts"));
    }
    if f0 <= 0.0 {
        return Err(bad("non-positive frequency"));
    }
    Ok((start, end, f0, rate))
}

impl UplinkTable {
    /// Parse a `ramp.<sc>` table (station UTC).
    pub fn parse(text: &str) -> Result<UplinkTable> {
        let what = "uplink ramp table";
        let mut rows = Vec::new();
        for (line, l) in data_lines(text) {
            let tokens: Vec<&str> = l.split_whitespace().collect();
            if tokens.len() != 7 {
                return Err(Error::parse(what, format!("line {line}: expected 7 columns, found {}", tokens.len())));
            }
            let (start, end, f0, rate) = row::<Utc>(line, &tokens, what)?;
            rows.push(UplinkRow { segment: RampSegment { start, end, f0, rate }, station: tokens[6].to_string() });
        }
        if rows.is_empty() {
            return Err(Error::parse(what, "no data rows"));
        }
        Ok(UplinkTable { rows })
    }

    /// Distinct uplink stations in order of first appearance.
    pub fn stations(&self) -> Vec<&str> {
        let mut out: Vec<&str> = Vec::new();
        for r in &self.rows {
            if !out.contains(&r.station.as_str()) {
                out.push(&r.station);
            }
        }
        out
    }

    /// The frequency history of one uplink station as a [`Ramp`] (segments sorted by start time).
    /// Overlapping segments of the same station are an error.
    pub fn ramp(&self, station: &str) -> Result<Ramp> {
        let mut segments: Vec<RampSegment> =
            self.rows.iter().filter(|r| r.station == station).map(|r| r.segment).collect();
        if segments.is_empty() {
            return Err(Error::Missing(format!("uplink station {station:?} in ramp table")));
        }
        segments.sort_by(|a, b| a.start.partial_cmp(&b.start).unwrap());
        Ramp::new(segments)
    }

    /// The row in force at station UTC `t`, i.e. who was uplinking and with what frequency law.
    ///
    /// Default: the row with `start <= t < end` (or `t == end` if nothing follows); it is an error if
    /// no row covers `t` or if rows of *different* stations do (`ramp.mex` lines 75-76 overlap from
    /// 2014-07-21 23:00:06 to 2014-07-22 17:00:00: the table cannot say who was transmitting).
    ///
    /// `legacy_first_match` reproduces pypride (`vintlib.py:12319-12362`, defect B14): the first row in
    /// file order with `start <= t <= end` wins, silently. In the overlap above (64794 s) that is
    /// NWNORCIA, with nothing to say that CEBREROS claims the same interval at the same frequency:
    /// a possibly wrong uplink station, 12700 km away. At a boundary between rows the legacy rule
    /// returns the row that ends there, the default the one that starts (they differ by the
    /// frequency step, e.g. 43.78 kHz at 2013-12-29 07:04:00).
    pub fn row_at(&self, t: Epoch<Utc>, legacy_first_match: bool) -> Result<&UplinkRow> {
        let none = || Error::out_of_range("ramp table", format!("no uplink at {t}"));
        let mut covering = self.rows.iter().filter(|r| r.segment.start <= t && t <= r.segment.end);
        if legacy_first_match {
            return covering.next().ok_or_else(none);
        }
        let all: Vec<&UplinkRow> = covering.collect();
        // prefer the segment that starts at t over the one that ends there
        let inside: Vec<&UplinkRow> = all.iter().copied().filter(|r| t < r.segment.end).collect();
        let candidates = if inside.is_empty() { all } else { inside };
        match candidates.split_first() {
            None => Err(none()),
            Some((first, rest)) => match rest.iter().find(|r| r.station != first.station) {
                None => Ok(first),
                Some(other) => Err(Error::out_of_range(
                    "ramp table",
                    format!("ambiguous uplink at {t}: both {} and {} are listed", first.station, other.station),
                )),
            },
        }
    }
}

/// A `ramp1w.<sc>` table: on-board (1-way) transmit frequency, tagged in TDB at the spacecraft.
/// Struct-of-arrays, rows sorted and non-overlapping (checked at parse).
#[derive(Clone, Debug, PartialEq)]
pub struct OnboardRamp {
    /// Start and end of each row (TDB at the spacecraft).
    pub start: Vec<Epoch<Tdb>>,
    pub end: Vec<Epoch<Tdb>>,
    /// Frequency at `start` [Hz].
    pub f0: Vec<f64>,
    /// Rate column [Hz/s] as written. In `ramp1w.vex` it is 10x smaller than the slope of the `f0`
    /// series (4.7e-5 vs 4.7e-4 Hz/s): a 42 uHz saw-tooth, harmless, but do not trust it as a rate.
    pub rate: Vec<f64>,
}

impl OnboardRamp {
    /// Parse a `ramp1w.<sc>` table (TDB).
    // ponytail: doppio_core::Ramp is typed in UTC, so the 1-way table gets its own small TDB type
    // with `freq` only; fold into `Ramp<S>` once core makes it generic over the time scale.
    pub fn parse(text: &str) -> Result<OnboardRamp> {
        let what = "1-way ramp table";
        let mut out = OnboardRamp { start: Vec::new(), end: Vec::new(), f0: Vec::new(), rate: Vec::new() };
        for (line, l) in data_lines(text) {
            let tokens: Vec<&str> = l.split_whitespace().collect();
            if tokens.len() != 6 {
                return Err(Error::parse(what, format!("line {line}: expected 6 columns, found {}", tokens.len())));
            }
            let (start, end, f0, rate) = row::<Tdb>(line, &tokens, what)?;
            if out.end.last().is_some_and(|&prev| start < prev) {
                return Err(Error::parse(what, format!("line {line}: rows unsorted or overlapping")));
            }
            out.start.push(start);
            out.end.push(end);
            out.f0.push(f0);
            out.rate.push(rate);
        }
        if out.start.is_empty() {
            return Err(Error::parse(what, "no data rows"));
        }
        Ok(out)
    }

    pub fn len(&self) -> usize {
        self.start.len()
    }
    pub fn is_empty(&self) -> bool {
        self.start.is_empty()
    }

    /// Transmitted frequency [Hz] at spacecraft TDB `t`: `f0 + rate * (t - start)` of the row
    /// containing `t`.
    pub fn freq(&self, t: Epoch<Tdb>) -> Result<f64> {
        let i = self.start.partition_point(|&s| s <= t);
        match i.checked_sub(1) {
            Some(i) if t <= self.end[i] => Ok(self.f0[i] + self.rate[i] * (t - self.start[i])),
            _ => Err(Error::out_of_range("1-way ramp table", format!("no transmit frequency at {t}"))),
        }
    }
}

/// How a constant carrier frequency of `sc.freq` is defined.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CarrierKind {
    /// `proper`: frequency in the spacecraft's proper time.
    Proper,
    /// `gc`: frequency as seen by an observer on the geoid (GNSS convention).
    Geocentric,
}

/// One line of `sc.freq`: the constant transmit frequency of a 1-way source.
#[derive(Clone, Debug, PartialEq)]
pub struct Carrier {
    pub name: String,
    /// [Hz]
    pub freq: f64,
    pub kind: CarrierKind,
}

/// Parse `sc.freq` (`name  frequency[Hz]  proper|gc`, `#` comments).
pub fn parse_sc_freq(text: &str) -> Result<Vec<Carrier>> {
    let what = "sc.freq";
    let mut out = Vec::new();
    for (i, l) in
        text.lines().enumerate().map(|(i, l)| (i + 1, l.trim())).filter(|(_, l)| !l.is_empty() && !l.starts_with('#'))
    {
        let tokens: Vec<&str> = l.split_whitespace().collect();
        let kind = match tokens[..] {
            [_, _, "proper"] => CarrierKind::Proper,
            [_, _, "gc"] => CarrierKind::Geocentric,
            _ => return Err(Error::parse(what, format!("line {i}: expected 'name frequency proper|gc', got {l:?}"))),
        };
        out.push(Carrier { name: tokens[0].to_string(), freq: float(tokens[1], what)?, kind });
    }
    Ok(out)
}
