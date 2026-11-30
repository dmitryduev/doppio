//! ESA MaRS (Mars Express) / VeRa (Venus Express) level-2 closed-loop Doppler tables
//! (`m32icl1l02_d1x_*.tab` from IFMS, `m63odfxl02_dpx_*.tab` from DSN ODFs; PDS3, 268-byte records).
//!
//! 17 blank-separated columns (MaRS file-naming / archive ICD `MEX-MRS-IGM-IS-3016` and the `.lbl`):
//!
//! | # | content | unit |
//! |---|---|---|
//! | 1 | sample number | |
//! | 2 | UTC receive time `t_r` (mid-point of the count interval) | |
//! | 3 | fractional day of year | d |
//! | 4 | ephemeris seconds past J2000 of `t_r` | s (TDB) |
//! | 5 | distance (gravity passes: spacecraft - body centre at transmit time) | km |
//! | 6 | transmit-frequency reference time `t0` (2-way: uplink transmit time `t_r - RTLT`) | UTC |
//! | 7 | transmit frequency `f0` at `t0` (uplink for 2-way, on-board for 1-way) | Hz |
//! | 8 | transmit frequency rate | Hz/s |
//! | 9 | observed X-band sky frequency at the antenna | Hz |
//! | 10 | predicted sky frequency (orbit + light time + neutral atmosphere) | Hz |
//! | 11 | Earth-atmosphere correction contained in the prediction | Hz |
//! | 12 | residual = column 9 - column 10 | Hz |
//! | 13 | signal level (AGC) | dB |
//! | 14 | differential Doppler `f_S - (3/11) f_X` | Hz |
//! | 15-17 | open-loop quantities, not read | |
//!
//! Flagged values (`-999999999.999999`, `-99999.999999`, `-9.999999`, `-999.9`) become NaN.
//!
//! DATA DEFECT: the DSN-derived product `m63odfxl02_dpx_133630348_00.tab` (GR035, DSS-63) carries UTC
//! and ET tags 1 s later than the ODF it was made from (row tagged `t + 1 s` holds the ODF record
//! tagged `t`; see the `odf_l2` test). This reader returns the tags as written: subtract 1 s before
//! comparing such a file with a model. The IFMS (New Norcia) products do not show it.

use doppio_core::{Epoch, Error, Result, Tdb, Utc};

use crate::text::{epoch_iso, float};

/// A level-2 Doppler table, struct-of-arrays in file order. Missing values are NaN.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MarsL2 {
    /// Receive time `t_r` (UTC, mid-point of the count interval).
    pub utc: Vec<Epoch<Utc>>,
    /// The file's own TDB of `t_r` (ephemeris seconds past J2000, microsecond resolution).
    pub tdb: Vec<Epoch<Tdb>>,
    /// Distance column [m].
    pub distance: Vec<f64>,
    /// Transmit reference time `t0` (UTC); `None` when the file gives `0000-00-00T00:00:00.000`.
    pub tx_time: Vec<Option<Epoch<Utc>>>,
    /// Transmit frequency at `t0` [Hz] and its rate [Hz/s] (rate NaN in IFMS products).
    pub tx_freq: Vec<f64>,
    pub tx_rate: Vec<f64>,
    /// Observed sky frequency [Hz].
    pub observed: Vec<f64>,
    /// MaRS prediction [Hz] and the atmosphere term it contains [Hz].
    pub predicted: Vec<f64>,
    pub atmosphere: Vec<f64>,
    /// `observed - predicted` [Hz] as tabulated.
    pub residual: Vec<f64>,
    /// AGC signal level [dB].
    pub signal_level: Vec<f64>,
    /// Differential Doppler `f_S - (3/11) f_X` [Hz].
    pub diff_doppler: Vec<f64>,
}

impl MarsL2 {
    /// Parse the text of a `.tab` file (CRLF or LF records).
    pub fn parse(text: &str) -> Result<MarsL2> {
        let what = "MaRS level-2 table";
        let mut t = MarsL2::default();
        for (n, line) in text.lines().enumerate().filter(|(_, l)| !l.trim().is_empty()) {
            // ponytail: split on blanks instead of the label's byte columns (no field of this table
            // can contain a blank); switch to START_BYTE/BYTES if a product with empty fields appears
            let c: Vec<&str> = line.split_whitespace().collect();
            if c.len() != 17 {
                return Err(Error::parse(what, format!("line {}: expected 17 columns, found {}", n + 1, c.len())));
            }
            let value = |i: usize, flag: f64| -> Result<f64> {
                let v = float(c[i], what)?;
                Ok(if v == flag { f64::NAN } else { v })
            };
            t.utc.push(epoch_iso(c[1], what)?);
            // J2000 = MJD 51544 12h; whole and fractional seconds separately keep the microseconds
            let et = float(c[3], what)?;
            if et.abs() > 1e10 {
                return Err(Error::parse(what, format!("line {}: ephemeris time {et} out of range", n + 1)));
            }
            t.tdb.push(Epoch::new(51_544, 43_200.0 + et.floor()) + (et - et.floor()));
            t.distance.push(float(c[4], what)? * 1e3);
            t.tx_time.push(match c[5] {
                "0000-00-00T00:00:00.000" => None,
                text => Some(epoch_iso(text, what)?),
            });
            t.tx_freq.push(value(6, -999_999_999.999_999)?);
            t.tx_rate.push(value(7, -99_999.999_999)?);
            t.observed.push(value(8, -999_999_999.999_999)?);
            t.predicted.push(value(9, -999_999_999.999_999)?);
            t.atmosphere.push(value(10, -9.999_999)?);
            t.residual.push(float(c[11], what)?);
            t.signal_level.push(value(12, -999.9)?);
            t.diff_doppler.push(value(13, -999_999_999.999_999)?);
        }
        if t.utc.is_empty() {
            return Err(Error::parse(what, "no rows"));
        }
        Ok(t)
    }

    pub fn len(&self) -> usize {
        self.utc.len()
    }
    pub fn is_empty(&self) -> bool {
        self.utc.is_empty()
    }
}
