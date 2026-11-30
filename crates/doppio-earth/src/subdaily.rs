//! Diurnal and semidiurnal variations of polar motion and UT1: ocean tides and libration,
//! each with analytic rates.
//!
//! * Ocean tides, [`OceanTideModel::DesaiSibois2016`] (default): Desai & Sibois (2016, JGR Solid
//!   Earth 121, doi:10.1002/2016JB013125), 159 terms, the model adopted by the IERS HF-EOP working
//!   group and the IVS for ITRF2020. The table (`data/desai_sibois_2016_xyu.txt`, "IERS format") is
//!   the supporting data set of the paper as distributed by the working group.
//! * Ocean tides, [`OceanTideModel::Iers2010`]: Ray et al. (1994) in the ortho-weight formulation of
//!   the IERS Conventions (2010) routines ORTHO_EOP.F / CNMTX.F (71 tidal lines).
//! * Libration (the effect of the lunisolar torque on the triaxial Earth): diurnal terms in polar
//!   motion (IERS 2010 Table 5.1a, routine PMSDNUT2.F) and semidiurnal terms in UT1 (Table 5.1b,
//!   routine UTLIBR.F). Not contained in either ocean-tide model.
//!
//! The IERS-derived parts ((C) IERS Conventions Center, see `LICENSE-IERS-CONVENTIONS` and
//! `REFERENCES.md` at the root of the repository) take over
//! the coefficient tables unchanged (`tables.rs`); the evaluators are re-implementations that differ
//! from the originals by (i) analytic time derivatives, (ii) the sidereal argument computed from UT1
//! and the Delaunay arguments from TT instead of one untyped MJD, (iii) SI units. They are not IERS
//! software and are not endorsed by the IERS.

use std::ops::Add;
use std::sync::LazyLock;

use doppio_core::constants::{ARCSEC, DAY};
use doppio_core::{Error, Result};

use crate::fundarg::TideArgs;
use crate::tables::{ORTHO_LINES, ORTHO_SP, ORTHO_WEIGHTS, PM_LIBRATION, UT1_LIBRATION};

const UAS: f64 = ARCSEC * 1e-6;

/// Sub-daily corrections to the daily EOP and their time derivatives (per SI second).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SubDaily {
    /// Polar motion [rad].
    pub dxp: f64,
    pub dyp: f64,
    /// UT1 [s].
    pub dut1: f64,
    /// Excess length of day [s] (informative; `-86400 * dut1_rate` up to table rounding).
    pub dlod: f64,
    /// Polar motion rates [rad/s].
    pub dxp_rate: f64,
    pub dyp_rate: f64,
    /// d(dUT1)/dt [s/s].
    pub dut1_rate: f64,
}

impl Add for SubDaily {
    type Output = SubDaily;
    fn add(self, o: SubDaily) -> SubDaily {
        SubDaily {
            dxp: self.dxp + o.dxp,
            dyp: self.dyp + o.dyp,
            dut1: self.dut1 + o.dut1,
            dlod: self.dlod + o.dlod,
            dxp_rate: self.dxp_rate + o.dxp_rate,
            dyp_rate: self.dyp_rate + o.dyp_rate,
            dut1_rate: self.dut1_rate + o.dut1_rate,
        }
    }
}

/// Diurnal/semidiurnal ocean-tide model for polar motion and UT1.
// ponytail: no variant for a user-supplied table. Any model in the IERS HF-EOP format can already be
// evaluated with `HfTable::parse(..)?.eval(..)`; add `Custom(Arc<HfTable>)` when the pipeline needs it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum OceanTideModel {
    /// Desai & Sibois (2016), 159 terms.
    #[default]
    DesaiSibois2016,
    /// IERS Conventions (2010): Ray et al. (1994) ortho-weights, 71 lines. This is the model pypride
    /// used, there in the 71-term harmonic form of IERS `interp.f` (`PMUT1_OCEANS`, vintlib.py:2692)
    /// and with all arguments taken from UTC; the two forms agree to 0.5 uas / 0.03 us and the
    /// argument time scale matters at 0.05 uas, so neither is reproduced separately.
    Iers2010,
    /// No ocean-tide terms.
    None,
}

/// Ocean-tide terms of `model` and their rates.
pub fn ocean_tides(model: OceanTideModel, args: &TideArgs) -> SubDaily {
    match model {
        OceanTideModel::DesaiSibois2016 => desai_sibois_2016().eval(args),
        OceanTideModel::Iers2010 => ortho_tides(args.ut1_mjd),
        OceanTideModel::None => SubDaily::default(),
    }
}

// ---------------------------------------------------------------------------------------------
// harmonic tables in the "IERS format" of the HF-EOP working group

/// A harmonic sub-daily EOP model: one row per tide with integer multipliers of
/// (GMST + pi, l, l', F, D, Omega) and sin/cos coefficients for x, y [uas], UT1 [us], LOD [us].
#[derive(Clone, Debug, PartialEq)]
pub struct HfTable {
    args: Vec<[i8; 6]>,
    /// x sin, x cos, y sin, y cos, UT1 sin, UT1 cos, LOD sin, LOD cos.
    coef: Vec<[f64; 8]>,
}

impl HfTable {
    /// Parse a table in the IERS HF-EOP working-group format: `#` comments, then per tide
    /// `name, 6 multipliers, Doodson number, period [d], 8 coefficients` separated by blanks or tabs.
    pub fn parse(text: &str) -> Result<HfTable> {
        let what = "HF-EOP table";
        let mut t = HfTable { args: Vec::new(), coef: Vec::new() };
        for (no, line) in text.lines().enumerate() {
            if line.trim().is_empty() || line.starts_with('#') {
                continue;
            }
            let f: Vec<&str> = line.split_whitespace().collect();
            let bad = || Error::parse(what, format!("line {}: {line:?}", no + 1));
            if f.len() != 17 {
                return Err(bad());
            }
            let mut a = [0i8; 6];
            for (v, s) in a.iter_mut().zip(&f[1..7]) {
                *v = s.parse().map_err(|_| bad())?;
            }
            let mut c = [0.0; 8];
            for (v, s) in c.iter_mut().zip(&f[9..17]) {
                *v = s.parse().map_err(|_| bad())?;
            }
            // a sub-daily model has only diurnal and semidiurnal (and higher) sidereal multipliers
            if a[0] < 1 {
                return Err(bad());
            }
            t.args.push(a);
            t.coef.push(c);
        }
        if t.args.is_empty() {
            return Err(Error::parse(what, "no terms"));
        }
        Ok(t)
    }

    /// Number of tidal terms.
    pub fn len(&self) -> usize {
        self.args.len()
    }

    /// Never true: `parse` rejects an empty table.
    pub fn is_empty(&self) -> bool {
        self.args.is_empty()
    }

    /// Evaluate the model and its analytic rates.
    pub fn eval(&self, args: &TideArgs) -> SubDaily {
        let mut v = [0.0; 4];
        let mut dv = [0.0; 3];
        for (n, c) in self.args.iter().zip(&self.coef) {
            let (p, dp) = args.phase(n);
            let (s, co) = p.sin_cos();
            for k in 0..4 {
                v[k] += c[2 * k] * s + c[2 * k + 1] * co;
            }
            for k in 0..3 {
                dv[k] += dp * (c[2 * k] * co - c[2 * k + 1] * s);
            }
        }
        SubDaily {
            dxp: v[0] * UAS,
            dyp: v[1] * UAS,
            dut1: v[2] * 1e-6,
            dlod: v[3] * 1e-6,
            dxp_rate: dv[0] * UAS,
            dyp_rate: dv[1] * UAS,
            dut1_rate: dv[2] * 1e-6,
        }
    }
}

/// The embedded Desai & Sibois (2016) table: the supporting data set of the paper (J. Geophys. Res.
/// Solid Earth 121, 5237, doi:10.1002/2016JB013125), unchanged, as distributed by the IERS working
/// group on high-frequency EOP (`ivscc.gsfc.nasa.gov/hfeop_wg/models`). Origin and terms:
/// `REFERENCES.md` at the root of the repository.
pub fn desai_sibois_2016() -> &'static HfTable {
    static TABLE: LazyLock<HfTable> = LazyLock::new(|| {
        HfTable::parse(include_str!("../data/desai_sibois_2016_xyu.txt")).expect("embedded Desai-Sibois table")
    });
    &TABLE
}

// ---------------------------------------------------------------------------------------------
// IERS 2010 ortho-weight model

/// MJD of the phase origin of the tidal lines.
const ORTHO_EPOCH: f64 = 37_076.5;

/// The 12 ortho-tide partials `h` and their derivatives [1/day] at MJD `mjd` (IERS: CNMTX).
///
/// The argument of every line is `phase + freq * (mjd - 37076.5)`; the lines are dominated by the
/// Earth's rotation, so `mjd` is to be read on UT1 (the IERS routine takes an untyped MJD).
pub fn ortho_partials(mjd: f64) -> ([f64; 12], [f64; 12]) {
    use std::f64::consts::{FRAC_PI_2, TAU};
    // a[m][k], b[m][k]: potential of order m = 1, 2 evaluated at t - 2k days for k = -1, 0, +1
    // (array index 0, 1, 2); da, db are their derivatives with respect to `mjd`.
    let mut a = [[0.0; 3]; 2];
    let mut b = [[0.0; 3]; 2];
    let mut da = [[0.0; 3]; 2];
    let mut db = [[0.0; 3]; 2];
    for (ik, k) in [-1.0, 0.0, 1.0].into_iter().enumerate() {
        let dt = mjd - k * 2.0 - ORTHO_EPOCH;
        for &(m, hs, phase, freq) in &ORTHO_LINES {
            let im = usize::from(m) - 1;
            // (n + m) odd for the diurnal band of degree 2: quarter-turn phase shift
            let pinm = if m == 1 { FRAC_PI_2 } else { 0.0 };
            let alpha = (phase - pinm) % TAU + (freq * dt) % TAU;
            let (s, c) = alpha.sin_cos();
            a[im][ik] += hs * c;
            b[im][ik] -= hs * s;
            da[im][ik] -= hs * s * freq;
            db[im][ik] -= hs * c * freq;
        }
    }
    // orthogonalise the response terms (linear, so the same map applies to the derivatives)
    let ortho = |a: &[[f64; 3]; 2], b: &[[f64; 3]; 2]| {
        let mut h = [0.0; 12];
        for m in 0..2 {
            let sp = &ORTHO_SP[m];
            let (am1, a0, ap1) = (a[m][0], a[m][1], a[m][2]);
            let (bm1, b0, bp1) = (b[m][0], b[m][1], b[m][2]);
            let (ap, am, bp, bm) = (ap1 + am1, ap1 - am1, bp1 + bm1, bp1 - bm1);
            let o = 6 * m;
            h[o] = sp[0] * a0;
            h[o + 1] = sp[0] * b0;
            h[o + 2] = sp[1] * a0 - sp[2] * ap;
            h[o + 3] = sp[1] * b0 - sp[2] * bp;
            h[o + 4] = sp[3] * a0 - sp[4] * ap + sp[5] * bm;
            h[o + 5] = sp[3] * b0 - sp[4] * bp - sp[5] * am;
        }
        h
    };
    (ortho(&a, &b), ortho(&da, &db))
}

/// IERS 2010 diurnal/semidiurnal ocean-tide terms (Ray et al. 1994 ortho-weights; IERS: ORTHO_EOP)
/// at MJD `mjd`, to be read on UT1 (see [`ortho_partials`]).
pub fn ortho_tides(mjd: f64) -> SubDaily {
    let (h, dh) = ortho_partials(mjd);
    let dot = |w: &[f64; 12], h: &[f64; 12]| w.iter().zip(h).map(|(w, h)| w * h).sum::<f64>();
    let dut1_rate = dot(&ORTHO_WEIGHTS[2], &dh) * 1e-6 / DAY;
    SubDaily {
        dxp: dot(&ORTHO_WEIGHTS[0], &h) * UAS,
        dyp: dot(&ORTHO_WEIGHTS[1], &h) * UAS,
        dut1: dot(&ORTHO_WEIGHTS[2], &h) * 1e-6,
        dlod: -dut1_rate * DAY,
        dxp_rate: dot(&ORTHO_WEIGHTS[0], &dh) * UAS / DAY,
        dyp_rate: dot(&ORTHO_WEIGHTS[1], &dh) * UAS / DAY,
        dut1_rate,
    }
}

// ---------------------------------------------------------------------------------------------
// libration

/// Diurnal libration in polar motion (IERS 2010 Table 5.1a; IERS: PMSDNUT2 with IBAND = 1, i.e.
/// without the long-period terms, which are already part of the observed pole). Up to ~25 uas.
pub fn libration_pm(args: &TideArgs) -> SubDaily {
    let mut r = SubDaily::default();
    for (n, c) in &PM_LIBRATION {
        let (p, dp) = args.phase(n);
        let (s, co) = p.sin_cos();
        r.dxp += c[0] * s + c[1] * co;
        r.dyp += c[2] * s + c[3] * co;
        r.dxp_rate += dp * (c[0] * co - c[1] * s);
        r.dyp_rate += dp * (c[2] * co - c[3] * s);
    }
    SubDaily { dxp: r.dxp * UAS, dyp: r.dyp * UAS, dxp_rate: r.dxp_rate * UAS, dyp_rate: r.dyp_rate * UAS, ..r }
}

/// Semidiurnal libration in UT1 and LOD (IERS 2010 Table 5.1b; IERS: UTLIBR). Up to ~3 us.
pub fn libration_ut1(args: &TideArgs) -> SubDaily {
    let mut r = SubDaily::default();
    for (n, c) in &UT1_LIBRATION {
        let (p, dp) = args.phase(n);
        let (s, co) = p.sin_cos();
        r.dut1 += c[0] * s + c[1] * co;
        r.dlod += c[2] * s + c[3] * co;
        r.dut1_rate += dp * (c[0] * co - c[1] * s);
    }
    SubDaily { dut1: r.dut1 * 1e-6, dlod: r.dlod * 1e-6, dut1_rate: r.dut1_rate * 1e-6, ..r }
}
