//! Daily Earth-orientation-parameter series: parsers (IERS C04, finals2000A), merging and
//! interpolation.
//!
//! Everything is stored in SI units and UT1 is stored as **UT1 - TAI**, which is continuous across
//! leap seconds (UT1 - UTC is not and must never be interpolated). Interpolation follows IERS
//! practice: zonal tides are removed from UT1 before and restored after a 4-point Lagrange
//! interpolation, whose abscissa is elapsed SI time (so a 86401 s day is handled exactly).

use doppio_core::constants::{ARCSEC, DAY, MAS};
use doppio_core::interp::lagrange;
use doppio_core::time::{mjd_from_ymd, tai_minus_utc};
use doppio_core::{Epoch, Error, Result, Utc};

use crate::zonal::zonal_tides;

/// First UTC day with integral TAI-UTC (1972-01-01); earlier "rubber second" UTC is not supported.
const MJD_1972: i32 = 41_317;
/// 1984-01-01: before this date C04 carries no observed celestial pole offsets (dX = dY = 0).
const MJD_1984: i32 = 45_700;
/// Nodes of the Lagrange interpolation (cubic, as IERS `interp.f` and pypride).
// ponytail: fixed 4-point Lagrange, no spline or order option. A validation target that used another
// interpolator (Calc: cubic splines) is reproduced by injecting its EOP into `rotation_from`.
const NODES: usize = 4;

/// Provenance class of an EOP record.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum EopKind {
    /// Combined final values (IERS C04).
    Final,
    /// Rapid-service values (finals2000A flag `I`; C04 tail rows without celestial pole offsets).
    Rapid,
    /// Predictions (finals2000A flag `P`; C04 tail rows with formal errors of 0.999).
    Predicted,
}

/// One daily EOP record at 0h UTC of `mjd`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EopRow {
    /// UTC day (MJD).
    pub mjd: i32,
    /// Polar motion [rad].
    pub xp: f64,
    pub yp: f64,
    /// UT1 - TAI [s].
    pub ut1_tai: f64,
    /// Excess length of day [s]; NaN if the source gives none (finals2000A predictions).
    pub lod: f64,
    /// Celestial pole offsets [rad] with respect to IAU 2006/2000A; NaN if the source gives none.
    pub dx: f64,
    pub dy: f64,
    pub kind: EopKind,
}

/// EOP interpolated to an epoch (daily series only: no sub-daily terms), with rates per SI second.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Eop {
    /// Polar motion [rad] and its rate [rad/s].
    pub xp: f64,
    pub yp: f64,
    pub xp_rate: f64,
    pub yp_rate: f64,
    /// UT1 - TAI [s] and its rate [s/s] (derivative of the interpolant; `-LOD/86400` physically).
    pub ut1_tai: f64,
    pub ut1_rate: f64,
    /// Tabulated excess length of day [s], interpolated; NaN if not tabulated. Informative only:
    /// the rotation rate uses `ut1_rate`, which is consistent with `ut1_tai` by construction.
    pub lod: f64,
    /// Celestial pole offsets [rad] and their rates [rad/s].
    pub dx: f64,
    pub dy: f64,
    pub dx_rate: f64,
    pub dy_rate: f64,
    /// Worst provenance class among the nodes used.
    pub kind: EopKind,
}

/// A gap-free daily EOP series (struct of arrays, SI units, one record per UTC day at 0h).
#[derive(Clone, Debug, PartialEq)]
pub struct EopSeries {
    mjd: Vec<i32>,
    xp: Vec<f64>,
    yp: Vec<f64>,
    ut1_tai: Vec<f64>,
    lod: Vec<f64>,
    dx: Vec<f64>,
    dy: Vec<f64>,
    kind: Vec<EopKind>,
    /// UT1R - TAI: `ut1_tai` with the zonal tides removed (derived, what is interpolated).
    ut1r_tai: Vec<f64>,
}

impl EopSeries {
    /// Build a series from records. Fails unless the records are consecutive UTC days from
    /// 1972-01-01 on, at least four of them, with finite polar motion and UT1 and a UT1 - TAI free
    /// of second-sized steps.
    pub fn from_rows(rows: &[EopRow]) -> Result<EopSeries> {
        let what = "EOP series";
        if rows.len() < NODES {
            return Err(Error::parse(what, format!("{} records, need at least {NODES}", rows.len())));
        }
        if rows[0].mjd < MJD_1972 {
            return Err(Error::out_of_range(what, format!("MJD {} is before 1972-01-01", rows[0].mjd)));
        }
        if let Some(w) = rows.windows(2).find(|w| w[1].mjd != w[0].mjd + 1) {
            return Err(Error::parse(what, format!("not consecutive days: MJD {} follows {}", w[1].mjd, w[0].mjd)));
        }
        if let Some(r) = rows.iter().find(|r| !(r.xp.is_finite() && r.yp.is_finite() && r.ut1_tai.is_finite())) {
            return Err(Error::Missing(format!("polar motion / UT1 at MJD {}", r.mjd)));
        }
        // UT1 - TAI changes by a few ms per day; a step of about a second means that UT1 - UTC was
        // converted with a leap-second table that does not know a leap second present in the data
        if let Some(w) = rows.windows(2).find(|w| (w[1].ut1_tai - w[0].ut1_tai).abs() > 0.5) {
            return Err(Error::parse(
                what,
                format!(
                    "UT1-TAI steps by {:.3} s at MJD {}: leap-second table out of date?",
                    w[1].ut1_tai - w[0].ut1_tai,
                    w[1].mjd
                ),
            ));
        }
        let col = |f: fn(&EopRow) -> f64| rows.iter().map(f).collect::<Vec<f64>>();
        Ok(EopSeries {
            mjd: rows.iter().map(|r| r.mjd).collect(),
            xp: col(|r| r.xp),
            yp: col(|r| r.yp),
            ut1_tai: col(|r| r.ut1_tai),
            lod: col(|r| r.lod),
            dx: col(|r| r.dx),
            dy: col(|r| r.dy),
            kind: rows.iter().map(|r| r.kind).collect(),
            ut1r_tai: rows
                .iter()
                .map(|r| r.ut1_tai - zonal_tides(Epoch::<Utc>::new(r.mjd, 0.0).to_tt()).dut1)
                .collect(),
        })
    }

    /// A planning-grade stand-in for dates no IERS product reaches: UT1 = UTC, no polar motion, no
    /// celestial pole offsets, for the UTC days `first..=last` (at least four), every record
    /// flagged [`EopKind::Predicted`]. Never used unless asked for.
    ///
    /// What it costs: |UT1 - UTC| stays below 0.9 s by the definition of UTC, i.e. the Earth is
    /// turned by up to 13.5 arcsec about its axis (420 m at the equator); polar motion is up to
    /// 0.6 arcsec (18 m). Against 20 C04 on 2026-10-21 (UT1 - UTC = -41.4 ms, pole at 0.150,
    /// 0.318 arcsec): 0.62 arcsec in rotation and 0.35 arcsec in the pole. Good for visibility,
    /// elevations and uv coverage; not for delays or Doppler meant for correlation.
    /// Should a leap second fall inside the span, UT1 - TAI of the first day is kept throughout.
    pub fn planning(first: i32, last: i32) -> Result<EopSeries> {
        let ut1_tai = -tai_minus_utc(first);
        let row = |mjd| EopRow { mjd, xp: 0.0, yp: 0.0, ut1_tai, lod: 0.0, dx: 0.0, dy: 0.0, kind: EopKind::Predicted };
        EopSeries::from_rows(&(first..=last).map(row).collect::<Vec<_>>())
    }

    /// Parse an IERS C04 file. Two layouts are recognised by their column count: the "14 C04" one
    /// (`Y M D MJD x y UT1-UTC LOD dX dY` + 6 errors; also pypride's `eopc04.cat`) and the "20 C04"
    /// one (`Y M D H MJD x y UT1-UTC dX dY xrt yrt LOD` + 8 errors). Anything else is an error.
    /// Units in the file: arcsec and seconds. Records before 1972-01-01 are dropped (see
    /// [`EopSeries::from_rows`]).
    ///
    /// Records are flagged [`EopKind::Predicted`] if their formal errors are the 0.999 sentinel and
    /// [`EopKind::Rapid`] if dX = dY = 0 exactly after 1984 — the unflagged tail of the OPA series
    /// that pypride used silently (vintlib.py:12992-13004).
    // ponytail: the flags are inferred from sentinels because C04 has no flag column; if IERS ever
    // adds one, read it instead.
    pub fn parse_c04(text: &str) -> Result<EopSeries> {
        let what = "IERS C04";
        let mut rows = Vec::new();
        let mut layout = 0;
        for (no, line) in text.lines().enumerate() {
            let f: Vec<&str> = line.split_whitespace().collect();
            if line.starts_with('#') || f.is_empty() {
                continue;
            }
            let bad = |why: &str| Error::parse(what, format!("line {}: {why}: {line:?}", no + 1));
            let Some(year) = f[0].parse::<i32>().ok().filter(|_| f[0].len() == 4) else {
                if layout == 0 {
                    continue; // free-text header of the 14 C04 files
                }
                return Err(bad("not a data record"));
            };
            if layout == 0 {
                layout = f.len();
            }
            if f.len() != layout || !(layout == 16 || layout == 21) {
                return Err(bad("neither the 14 C04 (16 columns) nor the 20 C04 (21 columns) layout"));
            }
            let num = |i: usize| f[i].parse::<f64>().map_err(|_| bad("bad number"));
            // column indices of: MJD, x, y, UT1-UTC, LOD, dX, dY, x error
            let c: [usize; 8] = if layout == 16 { [3, 4, 5, 6, 7, 8, 9, 10] } else { [4, 5, 6, 7, 12, 8, 9, 13] };
            let mjd_f = num(c[0])?;
            let mjd = mjd_f as i32;
            let (month, day) = (num(1)? as u32, num(2)? as u32);
            if mjd_f.fract() != 0.0 || (layout == 21 && num(3)? != 0.0) {
                return Err(bad("record is not at 0h UTC"));
            }
            if mjd_from_ymd(year, month, day) != mjd {
                return Err(bad("calendar date and MJD disagree"));
            }
            if mjd < MJD_1972 {
                continue;
            }
            let (dx, dy) = (num(c[5])?, num(c[6])?);
            let kind = if num(c[7])? >= 0.999 {
                EopKind::Predicted
            } else if dx == 0.0 && dy == 0.0 && mjd >= MJD_1984 {
                EopKind::Rapid
            } else {
                EopKind::Final
            };
            rows.push(EopRow {
                mjd,
                xp: num(c[1])? * ARCSEC,
                yp: num(c[2])? * ARCSEC,
                ut1_tai: num(c[3])? - tai_minus_utc(mjd),
                lod: num(c[4])?,
                dx: dx * ARCSEC,
                dy: dy * ARCSEC,
                kind,
            });
        }
        EopSeries::from_rows(&rows)
    }

    /// Parse an IERS Bulletin A `finals2000A` file (`.all`, `.daily`, `.data`; 185 fixed columns).
    /// The Bulletin A values are taken (flag `I` -> [`EopKind::Rapid`], any `P` flag ->
    /// [`EopKind::Predicted`]); the Bulletin B columns are ignored (use C04 for final values).
    /// Units in the file: arcsec, seconds, LOD in ms, dX/dY in mas. Blank LOD or dX/dY fields become
    /// NaN (see [`EopSeries::at`]); the series ends at the first record without polar motion and UT1.
    pub fn parse_finals(text: &str) -> Result<EopSeries> {
        let what = "IERS finals2000A";
        let mut rows = Vec::new();
        let mut ended = false;
        for (no, line) in text.lines().enumerate() {
            if line.trim().is_empty() {
                continue;
            }
            let bad = |why: &str| Error::parse(what, format!("line {}: {why}: {line:?}", no + 1));
            // 1-based inclusive byte columns of the format description; a short line reads as blank
            let field = |a: usize, b: usize| line.get(a - 1..b.min(line.len())).unwrap_or("").trim();
            let num = |a: usize, b: usize| field(a, b).parse::<f64>().map_err(|_| bad("bad number"));
            let opt = |a: usize, b: usize| if field(a, b).is_empty() { Ok(f64::NAN) } else { num(a, b) };
            let mjd_f = num(8, 15)?;
            if mjd_f.fract() != 0.0 {
                return Err(bad("record is not at 0h UTC"));
            }
            let mjd = mjd_f as i32;
            let year = num(1, 2)? as i32 + if mjd <= 51_543 { 1900 } else { 2000 };
            if mjd_from_ymd(year, num(3, 4)? as u32, num(5, 6)? as u32) != mjd {
                return Err(bad("calendar date and MJD disagree"));
            }
            if field(19, 27).is_empty() && field(59, 68).is_empty() {
                ended = true; // trailing date-only records
                continue;
            }
            if ended {
                return Err(bad("data after an empty record"));
            }
            if mjd < MJD_1972 {
                continue;
            }
            let flags = [field(17, 17), field(58, 58), field(96, 96)];
            let kind = if flags[..2].iter().all(|f| *f == "I") && matches!(flags[2], "I" | "") {
                EopKind::Rapid
            } else if flags.iter().all(|f| matches!(*f, "I" | "P" | "")) && flags[..2].iter().all(|f| !f.is_empty()) {
                EopKind::Predicted
            } else {
                return Err(bad("unknown I/P flags"));
            };
            rows.push(EopRow {
                mjd,
                xp: num(19, 27)? * ARCSEC,
                yp: num(38, 46)? * ARCSEC,
                ut1_tai: num(59, 68)? - tai_minus_utc(mjd),
                lod: opt(80, 86)? * 1e-3,
                dx: opt(98, 106)? * MAS,
                dy: opt(117, 125)? * MAS,
                kind,
            });
        }
        EopSeries::from_rows(&rows)
    }

    /// Extend this series with the days of `other` that lie before its first or after its last
    /// record; records of `self` take precedence. `c04.merge(&finals)` gives final values where
    /// they exist and rapid values plus predictions beyond. Fails if the result would have a gap.
    pub fn merge(&self, other: &EopSeries) -> Result<EopSeries> {
        let (first, last) = (self.mjd[0], self.mjd[self.len() - 1]);
        let mut rows: Vec<EopRow> = (0..other.len()).filter(|&i| other.mjd[i] < first).map(|i| other.row(i)).collect();
        rows.extend((0..self.len()).map(|i| self.row(i)));
        rows.extend((0..other.len()).filter(|&i| other.mjd[i] > last).map(|i| other.row(i)));
        EopSeries::from_rows(&rows)
    }

    /// Replace missing celestial pole offsets (NaN: finals2000A predictions beyond the nutation
    /// forecast) by zero, i.e. accept the bare IAU 2006/2000A model there (error <~ 0.3 mas, the
    /// free core nutation). Returns the number of records changed. Never done implicitly.
    pub fn zero_missing_pole_offsets(&mut self) -> usize {
        let mut n = 0;
        for (dx, dy) in self.dx.iter_mut().zip(&mut self.dy) {
            if dx.is_nan() || dy.is_nan() {
                (*dx, *dy) = (0.0, 0.0);
                n += 1;
            }
        }
        n
    }

    /// Number of daily records.
    pub fn len(&self) -> usize {
        self.mjd.len()
    }

    /// Never true: a series has at least four records.
    pub fn is_empty(&self) -> bool {
        self.mjd.is_empty()
    }

    /// Record `i`.
    pub fn row(&self, i: usize) -> EopRow {
        EopRow {
            mjd: self.mjd[i],
            xp: self.xp[i],
            yp: self.yp[i],
            ut1_tai: self.ut1_tai[i],
            lod: self.lod[i],
            dx: self.dx[i],
            dy: self.dy[i],
            kind: self.kind[i],
        }
    }

    /// UTC days (MJD) of the records.
    pub fn mjd(&self) -> &[i32] {
        &self.mjd
    }
    /// Polar motion x [rad].
    pub fn xp(&self) -> &[f64] {
        &self.xp
    }
    /// Polar motion y [rad].
    pub fn yp(&self) -> &[f64] {
        &self.yp
    }
    /// UT1 - TAI [s].
    pub fn ut1_tai(&self) -> &[f64] {
        &self.ut1_tai
    }
    /// Excess length of day [s] (NaN where not tabulated).
    pub fn lod(&self) -> &[f64] {
        &self.lod
    }
    /// Celestial pole offset dX [rad] (NaN where not tabulated).
    pub fn dx(&self) -> &[f64] {
        &self.dx
    }
    /// Celestial pole offset dY [rad] (NaN where not tabulated).
    pub fn dy(&self) -> &[f64] {
        &self.dy
    }
    /// Provenance class of each record.
    pub fn kind(&self) -> &[EopKind] {
        &self.kind
    }

    /// EOP at `utc` from the daily series (no sub-daily terms): 4-point Lagrange interpolation of
    /// x, y, dX, dY, LOD and of UT1R - TAI (zonal tides removed at the nodes, restored at the epoch),
    /// over elapsed SI seconds. Fails outside the table and where celestial pole offsets are missing.
    pub fn at(&self, utc: Epoch<Utc>) -> Result<Eop> {
        self.interpolate(utc, false)
    }

    /// As [`EopSeries::at`], but reproducing pypride's `eop_iers` (vintlib.py:2612, 2628): the
    /// interpolated quantity is **UT1 - UTC**, straight across leap seconds, over the UTC MJD and
    /// without zonal-tide regularisation. Measured: on a leap-second day the UT1 error grows from 0
    /// through 0.766 s at 18h UTC (11.5 arcsec, 356 m at the equator) to 1 s just before midnight,
    /// with -/+0.0625 s at noon of the neighbouring days; ~1 us (0.5 mm) on ordinary days.
    pub fn at_legacy_ut1_utc(&self, utc: Epoch<Utc>) -> Result<Eop> {
        self.interpolate(utc, true)
    }

    fn interpolate(&self, utc: Epoch<Utc>, legacy: bool) -> Result<Eop> {
        let (day, sec) = (utc.day(), utc.sec());
        let (first, last) = (self.mjd[0], self.mjd[self.len() - 1]);
        if day < first || day > last || (day == last && sec > 0.0) {
            return Err(Error::out_of_range("EOP epoch", format!("{utc} is outside the table (MJD {first}..{last})")));
        }
        // nodes: the two days on either side of the epoch, shifted (not truncated) at the ends
        let i0 = ((day - first) as usize).saturating_sub(1).min(self.len() - NODES);
        let nodes = i0..i0 + NODES;
        let dat = tai_minus_utc(day);
        // abscissa of the nodes relative to the epoch [s]
        let mut t = [0.0; NODES];
        for (t, &m) in t.iter_mut().zip(&self.mjd[nodes.clone()]) {
            *t = f64::from(m - day) * DAY - sec;
            if !legacy {
                *t += tai_minus_utc(m) - dat; // elapsed SI seconds: a leap-second day is 86401 s long
            }
        }
        // Lagrange basis and its derivative at the epoch
        let mut w = [(0.0, 0.0); NODES];
        for (i, w) in w.iter_mut().enumerate() {
            let mut e = [0.0; NODES];
            e[i] = 1.0;
            *w = lagrange(&t, &e, 0.0);
        }
        let ip =
            |y: &[f64]| y[nodes.clone()].iter().zip(&w).fold((0.0, 0.0), |a, (y, w)| (a.0 + y * w.0, a.1 + y * w.1));

        let (dx, dx_rate) = ip(&self.dx);
        let (dy, dy_rate) = ip(&self.dy);
        if dx.is_nan() || dy.is_nan() {
            return Err(Error::Missing(format!(
                "celestial pole offsets dX, dY near MJD {day} (predictions carry none: `[eop] \
                 allow_missing_pole_offsets = true` accepts the bare model)"
            )));
        }
        let (ut1_tai, ut1_rate) = if legacy {
            let ut1_utc: Vec<f64> = nodes.clone().map(|i| self.ut1_tai[i] + tai_minus_utc(self.mjd[i])).collect();
            let (v, dv) = w.iter().zip(&ut1_utc).fold((0.0, 0.0), |a, (w, y)| (a.0 + y * w.0, a.1 + y * w.1));
            (v - dat, dv)
        } else {
            let (v, dv) = ip(&self.ut1r_tai);
            let z = zonal_tides(utc.to_tt());
            (v + z.dut1, dv + z.dut1_rate)
        };
        let (xp, xp_rate) = ip(&self.xp);
        let (yp, yp_rate) = ip(&self.yp);
        Ok(Eop {
            xp,
            yp,
            xp_rate,
            yp_rate,
            ut1_tai,
            ut1_rate,
            // ponytail: LOD is interpolated as tabulated (no LODR regularisation): < 1 us/day error
            // on a quantity that is informative only. Regularise like UT1 if LOD is ever used.
            lod: ip(&self.lod).0,
            dx,
            dy,
            dx_rate,
            dy_rate,
            kind: self.kind[nodes].iter().copied().max().unwrap_or(EopKind::Predicted),
        })
    }
}
