//! Fundamental arguments of the tidal Earth-rotation models and their rates.
//!
//! The Delaunay polynomials are those of Simon et al. (1994) as used by the IERS Conventions (2010)
//! routine FUNDARG.F and by SOFA `fal03`..`faom03`; the sidereal argument is `GMST + pi` with the
//! GMST polynomial of the IERS routines PMSDNUT2.F / UTLIBR.F (IAU 1982). Re-implemented here (not
//! the IERS software) because the analytic *rates* of the arguments are needed for the exact
//! derivative of the Earth rotation matrix. The notice of the IERS software ((C) IERS Conventions
//! Center) is reproduced in `LICENSE-IERS-CONVENTIONS` at the root of the repository; `REFERENCES.md`
//! there lists the routines.
//!
//! FUNDARG.F as distributed carries two constants rounded in the last digits (l': 1287104.79305,
//! D: 1072260.70369 arcsec) while its own published test values correspond to the unrounded
//! Simon et al. constants (...793048, ...703692) used by SOFA; the unrounded ones are used here.
//! The difference is 1e-11 rad.

use doppio_core::constants::{ARCSEC, DAY, JULIAN_CENTURY};
use doppio_core::{Epoch, Tt, Ut1};

const TURN_AS: f64 = 1_296_000.0;
/// Seconds per Julian century.
const CENTURY_S: f64 = JULIAN_CENTURY * DAY;

/// Polynomial coefficients [arcsec, arcsec/cy, ...] of l, l', F, D, Omega.
const DELAUNAY: [[f64; 5]; 5] = [
    [485_868.249_036, 1_717_915_923.217_8, 31.879_2, 0.051_635, -0.000_244_70],
    [1_287_104.793_048, 129_596_581.048_1, -0.553_2, 0.000_136, -0.000_011_49],
    [335_779.526_232, 1_739_527_262.847_8, -12.751_2, -0.001_037, 0.000_004_17],
    [1_072_260.703_692, 1_602_961_601.209_0, -6.370_6, 0.006_593, -0.000_031_69],
    [450_160.398_036, -6_962_890.543_1, 7.472_2, 0.007_702, -0.000_059_39],
];

/// Delaunay arguments (l, l', F, D, Omega) [rad, reduced to (-2pi, 2pi)] and their rates [rad/s]
/// at `t` Julian centuries of TT since J2000.0.
pub fn delaunay(t: f64) -> ([f64; 5], [f64; 5]) {
    let mut arg = [0.0; 5];
    let mut rate = [0.0; 5];
    for (i, c) in DELAUNAY.iter().enumerate() {
        let v = c[0] + t * (c[1] + t * (c[2] + t * (c[3] + t * c[4])));
        let dv = c[1] + t * (2.0 * c[2] + t * (3.0 * c[3] + t * 4.0 * c[4]));
        arg[i] = (v % TURN_AS) * ARCSEC;
        rate[i] = dv * ARCSEC / CENTURY_S;
    }
    (arg, rate)
}

/// The six arguments (GMST + pi, l, l', F, D, Omega) [rad] of the diurnal/semidiurnal EOP models
/// and their rates [rad/s].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TideArgs {
    pub arg: [f64; 6],
    pub rate: [f64; 6],
    /// UT1 as an MJD: the time argument of the ortho-weight ocean-tide model.
    pub ut1_mjd: f64,
}

impl TideArgs {
    /// Delaunay arguments from TT, sidereal argument from UT1.
    ///
    /// The rate of the sidereal argument is per UT1 second; UT1 and TT seconds differ by ~1e-8,
    /// which changes the sub-daily EOP rates by 1e-8 of themselves (< 1e-20 rad/s): ignored.
    pub fn new(tt: Epoch<Tt>, ut1: Epoch<Ut1>) -> Self {
        let (d, dd) = delaunay(tt.centuries());
        let t = ut1.centuries();
        // GMST [s] = 67310.54841 + (876600 h + 8640184.812866) T + 0.093104 T^2 - 6.2e-6 T^3; the
        // 876600 h term is one turn per UT1 day, i.e. (seconds of day - 12 h) modulo 86400.
        let gmst = 67_310.548_41 + (ut1.sec() - 43_200.0) + t * (8_640_184.812_866 + t * (0.093_104 - t * 6.2e-6));
        let dgmst = 1.0 + (8_640_184.812_866 + t * (2.0 * 0.093_104 - t * 3.0 * 6.2e-6)) / CENTURY_S;
        let turn = std::f64::consts::TAU;
        TideArgs {
            arg: [(gmst.rem_euclid(DAY) / DAY + 0.5) * turn, d[0], d[1], d[2], d[3], d[4]],
            rate: [dgmst * turn / DAY, dd[0], dd[1], dd[2], dd[3], dd[4]],
            ut1_mjd: ut1.mjd(),
        }
    }

    /// Phase [rad] and phase rate [rad/s] of the term with integer multipliers `n`.
    pub fn phase(&self, n: &[i8; 6]) -> (f64, f64) {
        let mut p = 0.0;
        let mut dp = 0.0;
        for ((n, a), r) in n.iter().zip(&self.arg).zip(&self.rate) {
            p += f64::from(*n) * a;
            dp += f64::from(*n) * r;
        }
        (p, dp)
    }
}
