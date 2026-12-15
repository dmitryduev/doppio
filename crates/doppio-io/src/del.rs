//! SFXC correlator delay tables (`<EXP>_<St>.del`): bit-compatible reader and writer.
//!
//! Layout (little-endian, no alignment padding; from SFXC `delay_table_akima.cc` /
//! `generate_delay_model_calc.c`, pypride `classes.py:2337-2522` and a real `pride` file):
//!
//! ```text
//! int32  header_size                      3 (legacy) or 11
//! header (header_size bytes)
//!   legacy:  char[2] station, NUL
//!   v0, v1:  int32 version (0 | 1), int32 n_padding_seconds, char[2] station, NUL
//! per scan and phase centre:
//!   v0, v1:  char[81] scan name   (80 chars NUL padded + NUL)
//!   all:     char[81] source name (80 chars padded with blanks, or NULs, + NUL)
//!            int32 MJD of the UTC day the scan block starts in
//!   rows:    7 x float64  t, u, v, w, delay, phase, amplitude
//!   end:     7 x float64  0.0        (a row with t == 0 and delay == 0 terminates the scan)
//! ```
//!
//! * `t`: seconds since 0h UTC of the scan's MJD (keeps growing past 86400 across midnight);
//!   the time tag is the arrival of the wavefront at the geocentre (the correlator's phase centre).
//! * `delay = t_station - t_geocentre` [s]: positive when the wavefront reaches the station after
//!   the geocentre. SFXC adds the station clock model on top of it.
//! * `u, v, w` [m] in the far field: the station-to-geocentre vector projected on east (increasing
//!   right ascension), north and the source direction, so `w = c * delay` to the size of the
//!   aberration (1e-4). That is what SFXC's own generator writes: Calc's `UVW/m` is its baseline
//!   `site 1 - site 2` projected (`cuvm.f`, `csitu.f`), and the generator makes the geocentre site 1
//!   and the station site 2 (`generate_delay_model_calc.c`). The correlator interpolates the three
//!   columns and writes them per station into its output; it applies no sign of its own
//!   (`uvw_model.cc`, `correlation_core.cc`). pypride wrote the same: `c * (dtau/dRA / cos Dec,
//!   dtau/dDec, tau)`. Checked on a table SFXC's generator wrote: docs/VERIFICATION.md.
//!   In the near field doppio uses these derivatives and `w = c * tau` with the geometric delay.
//! * `phase` [rad] is added to the fringe-stopping phase `2 pi f delay` of the station, and
//!   `amplitude` scales its signal (`delay_correction.cc`); 0 and 1 from SFXC's generator.
//! * Version 1 tables carry `n_padding_seconds` extra rows before and after each scan.

use doppio_core::{Epoch, Error, Result, Utc};

const NAME_LEN: usize = 80;
const ROW_BYTES: usize = 56;

/// Header flavour of a `.del` file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DelFormat {
    /// 3-byte header, no scan names: what legacy pypride writes (`struct '<i2sx'`).
    Legacy,
    /// 11-byte header with version 0: scan names, no padding rows (written by the `pride` successor).
    V0,
    /// 11-byte header with version 1 (current SFXC): scan names and `n_padding` padding seconds
    /// before and after every scan.
    V1 { n_padding: i32 },
}

/// One scan block (one phase centre of one scan), struct-of-arrays.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct DelScan {
    /// Scan name (`"No0001"`); empty in [`DelFormat::Legacy`] files, which have no such field.
    pub scan: String,
    /// Source (phase centre) name, at most 80 bytes.
    pub source: String,
    /// MJD of the UTC day that `time` counts from.
    pub mjd: i32,
    /// Seconds since 0h UTC of `mjd`.
    pub time: Vec<f64>,
    /// Components of the vector station -> geocentre [m] (see the module documentation).
    pub u: Vec<f64>,
    pub v: Vec<f64>,
    pub w: Vec<f64>,
    /// `t_station - t_geocentre` [s].
    pub delay: Vec<f64>,
    /// Extra phase [rad].
    pub phase: Vec<f64>,
    /// Amplitude factor.
    pub amplitude: Vec<f64>,
}

impl DelScan {
    pub fn len(&self) -> usize {
        self.time.len()
    }
    pub fn is_empty(&self) -> bool {
        self.time.is_empty()
    }
    /// UTC epoch of row `i`.
    pub fn epoch(&self, i: usize) -> Epoch<Utc> {
        Epoch::new(self.mjd, self.time[i])
    }
    /// Every time tag has six finite values. The correlator interpolates each column on a
    /// strictly increasing grid, the same order used to compare two tables.
    pub fn validate_rows(&self) -> Result<()> {
        let bad = |reason: &str| {
            Error::parse("SFXC delay table", format!("scan {:?}/{:?}: {reason}", self.scan, self.source))
        };
        let columns = self.columns();
        if columns.iter().any(|c| c.len() != self.len()) {
            return Err(bad("columns of unequal length"));
        }
        if columns.into_iter().flatten().any(|v| !v.is_finite()) {
            return Err(bad("non-finite value"));
        }
        if self.time.windows(2).any(|pair| pair[1] <= pair[0]) {
            return Err(bad("time does not increase"));
        }
        Ok(())
    }
    fn columns(&self) -> [&Vec<f64>; 7] {
        [&self.time, &self.u, &self.v, &self.w, &self.delay, &self.phase, &self.amplitude]
    }
}

/// A complete delay table of one station.
#[derive(Clone, Debug, PartialEq)]
pub struct DelTable {
    pub format: DelFormat,
    /// Two-character station code (`"Ef"`).
    pub station: String,
    /// Byte that pads the source-name field: `b' '` (SFXC, pypride) or `0` (`pride`). Kept so that a
    /// file read and written back is identical.
    // ponytail: one padding byte per table, taken from the first scan; a file mixing both paddings
    // would read correctly but not round-trip byte for byte (no writer produces that).
    pub source_pad: u8,
    pub scans: Vec<DelScan>,
}

fn i32_at(b: &[u8], at: usize) -> Result<i32> {
    let bytes = b.get(at..at + 4).ok_or_else(|| truncated(at))?;
    Ok(i32::from_le_bytes(bytes.try_into().unwrap()))
}

fn truncated(at: usize) -> Error {
    Error::parse("SFXC delay table", format!("truncated at byte {at}"))
}

/// A NUL-terminated, blank- or NUL-padded 81-byte name field: (name, padding byte).
fn name_at(b: &[u8], at: usize) -> Result<(String, Option<u8>)> {
    let raw = b.get(at..at + NAME_LEN + 1).ok_or_else(|| truncated(at))?;
    let text = &raw[..raw.iter().position(|&c| c == 0).unwrap_or(NAME_LEN).min(NAME_LEN)];
    let name = std::str::from_utf8(text)
        .map_err(|_| Error::parse("SFXC delay table", format!("name at byte {at} is not text")))?;
    let pad = raw[..NAME_LEN].last().copied().filter(|_| name.trim_end().len() < NAME_LEN);
    Ok((name.trim_end().to_string(), pad))
}

impl DelTable {
    /// Read a `.del` file. Truncated or inconsistent input is an error (legacy readers stop silently).
    /// Values must be finite and each block's time tags strictly increasing, as required for
    /// interpolation in the correlator.
    pub fn parse(bytes: &[u8]) -> Result<DelTable> {
        let header_size = i32_at(bytes, 0)?;
        let (format, station_at) = match header_size {
            3 => (DelFormat::Legacy, 4),
            11 => match (i32_at(bytes, 4)?, i32_at(bytes, 8)?) {
                (0, _) => (DelFormat::V0, 12),
                (1, n_padding) if n_padding >= 0 => (DelFormat::V1 { n_padding }, 12),
                (v, n) => {
                    return Err(Error::parse("SFXC delay table", format!("unsupported version {v} / padding {n}")));
                }
            },
            n => return Err(Error::parse("SFXC delay table", format!("unsupported header size {n}"))),
        };
        let code = bytes.get(station_at..station_at + 3).ok_or_else(|| truncated(station_at))?;
        if !code[..2].iter().all(u8::is_ascii_graphic) {
            return Err(Error::parse("SFXC delay table", "station code is not two printable characters"));
        }
        let mut table = DelTable {
            format,
            station: String::from_utf8_lossy(&code[..2]).into_owned(),
            source_pad: b' ',
            scans: Vec::new(),
        };
        let mut pad_seen = false;
        let mut at = station_at + 3;
        while at < bytes.len() {
            let mut scan = DelScan::default();
            if format != DelFormat::Legacy {
                scan.scan = name_at(bytes, at)?.0;
                at += NAME_LEN + 1;
            }
            let (source, pad) = name_at(bytes, at)?;
            scan.source = source;
            if let (Some(pad), false) = (pad, pad_seen) {
                (table.source_pad, pad_seen) = (pad, true);
            }
            scan.mjd = i32_at(bytes, at + NAME_LEN + 1)?;
            at += NAME_LEN + 5;
            loop {
                let raw = bytes.get(at..at + ROW_BYTES).ok_or_else(|| truncated(at))?;
                at += ROW_BYTES;
                let row: [f64; 7] =
                    std::array::from_fn(|k| f64::from_le_bytes(raw[8 * k..8 * k + 8].try_into().unwrap()));
                // the SFXC reader's own test for the terminator
                if row[0] == 0.0 && row[4] == 0.0 {
                    break;
                }
                scan.time.push(row[0]);
                scan.u.push(row[1]);
                scan.v.push(row[2]);
                scan.w.push(row[3]);
                scan.delay.push(row[4]);
                scan.phase.push(row[5]);
                scan.amplitude.push(row[6]);
            }
            scan.validate_rows()?;
            table.scans.push(scan);
        }
        Ok(table)
    }

    /// Serialise the table. Fails if it cannot be represented: station code not two ASCII
    /// characters, a name longer than 80 bytes, invalid rows (see [`DelScan::validate_rows`]), a scan name in a legacy
    /// table, negative padding, or a data row with `t == 0` and `delay == 0` (the reader would take
    /// it for the end of the scan: shift the scan's `mjd` back by one day or drop the row).
    ///
    /// `legacy_negate_phase` reproduces LEGACY defect B29 (pypride `classes.py:2488-2495`,
    /// `bindel.dump`): the phase column is written with the opposite sign, so a read/write round trip
    /// through pypride flips the Doppler / ionospheric phase correction (error = 2 x phase).
    pub fn to_bytes(&self, legacy_negate_phase: bool) -> Result<Vec<u8>> {
        let bad = |detail: String| Error::parse("SFXC delay table", detail);
        if self.station.len() != 2 || !self.station.bytes().all(|c| c.is_ascii_graphic()) {
            return Err(bad(format!("station code {:?} is not two ASCII characters", self.station)));
        }
        let mut out = Vec::new();
        match self.format {
            DelFormat::Legacy => out.extend_from_slice(&3i32.to_le_bytes()),
            DelFormat::V0 => {
                out.extend_from_slice(&[11i32.to_le_bytes(), 0i32.to_le_bytes(), 0i32.to_le_bytes()].concat())
            }
            // (the reader refuses such a header too)
            DelFormat::V1 { n_padding } if n_padding < 0 => {
                return Err(bad(format!("{n_padding} s of padding: a version-1 table has 0 or more")));
            }
            DelFormat::V1 { n_padding } => {
                out.extend_from_slice(&[11i32.to_le_bytes(), 1i32.to_le_bytes(), n_padding.to_le_bytes()].concat())
            }
        }
        out.extend_from_slice(self.station.as_bytes());
        out.push(0);
        let name = |out: &mut Vec<u8>, text: &str, pad: u8| -> Result<()> {
            if text.len() > NAME_LEN || text.bytes().any(|c| c == 0) {
                return Err(bad(format!("name {text:?} does not fit an 80-byte field")));
            }
            out.extend_from_slice(text.as_bytes());
            out.resize(out.len() + NAME_LEN - text.len(), pad);
            out.push(0);
            Ok(())
        };
        for scan in &self.scans {
            scan.validate_rows()?;
            let columns = scan.columns();
            match self.format {
                DelFormat::Legacy if !scan.scan.is_empty() => {
                    return Err(bad(format!("legacy tables have no scan-name field (scan {:?})", scan.scan)));
                }
                DelFormat::Legacy => {}
                _ => name(&mut out, &scan.scan, 0)?,
            }
            name(&mut out, &scan.source, self.source_pad)?;
            out.extend_from_slice(&scan.mjd.to_le_bytes());
            for i in 0..scan.len() {
                if scan.time[i] == 0.0 && scan.delay[i] == 0.0 {
                    return Err(bad(format!(
                        "scan {:?}/{:?}: row {i} has t = 0 and delay = 0, the end-of-scan marker",
                        scan.scan, scan.source
                    )));
                }
                for (k, column) in columns.iter().enumerate() {
                    let value = if k == 5 && legacy_negate_phase { -column[i] } else { column[i] };
                    out.extend_from_slice(&value.to_le_bytes());
                }
            }
            out.extend_from_slice(&[0u8; ROW_BYTES]);
        }
        Ok(out)
    }
}
