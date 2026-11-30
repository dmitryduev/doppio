//! Ocean tide loading: BLQ coefficients (Scherneck/Bos loading provider format) and their
//! evaluation with 342 tidal constituents whose admittances are spline-interpolated from the 11
//! BLQ tides (IERS Conventions 2010, section 7.1.2).
//!
//! Derived from the IERS Conventions software collection (HARDISP.F, ADMINT.F, TDFRPH.F, SPLINE.F,
//! EVAL.F by D. Agnew; revision with the 2015 fix of the 84600 s/day typo in TDFRPH). This is an
//! independent Rust rewrite in double precision: it is not IERS software and is not endorsed by
//! the IERS Conventions Center. (C) IERS Conventions Center; its notice is reproduced in
//! `LICENSE-IERS-CONVENTIONS` at the root of the repository; `REFERENCES.md` there lists the routines.

use doppio_core::constants::{DAY, DEG, TAU};
use doppio_core::{Epoch, Error, Mat3, Result, State, Tt, Vec3};

use crate::otl_table::CONSTITUENTS;

/// Doodson numbers of the BLQ columns: M2 S2 N2 K2 K1 O1 P1 Q1 Mf Mm Ssa.
const BLQ_TIDES: [[i8; 6]; 11] = [
    [2, 0, 0, 0, 0, 0],
    [2, 2, -2, 0, 0, 0],
    [2, -1, 0, 1, 0, 0],
    [2, 2, 0, 0, 0, 0],
    [1, 1, 0, 0, 0, 0],
    [1, -1, 0, 0, 0, 0],
    [1, 1, -2, 0, 0, 0],
    [1, -2, 0, 1, 0, 0],
    [0, 2, 0, 0, 0, 0],
    [0, 1, 0, -1, 0, 0],
    [0, 0, 2, 0, 0, 0],
];

/// Ocean-loading coefficients of one station, as in a BLQ file. Rows: radial (positive up),
/// tangential east-west (positive WEST), tangential north-south (positive SOUTH); columns:
/// M2 S2 N2 K2 K1 O1 P1 Q1 Mf Mm Ssa. Amplitudes [m]; Greenwich phase lags [rad], lags positive.
#[derive(Clone, Debug, PartialEq)]
pub struct Blq {
    pub amp: [[f64; 11]; 3],
    pub phase: [[f64; 11]; 3],
}

/// Parse a BLQ file: per station a name line, `$$` comment lines, three amplitude rows [m] and
/// three phase rows [deg]. Returns (station name as written, coefficients) in file order.
pub fn parse_blq(text: &str) -> Result<Vec<(String, Blq)>> {
    let mut out = Vec::new();
    let mut lines = text.lines().filter(|l| !l.trim_start().starts_with("$$") && !l.trim().is_empty());
    while let Some(name) = lines.next() {
        let name = name.trim();
        let mut rows = [[0.0; 11]; 6];
        for row in &mut rows {
            let line = lines.next().ok_or_else(|| Error::parse("BLQ", format!("{name}: truncated block")))?;
            let vals: Vec<f64> = line.split_whitespace().map_while(|t| t.parse().ok()).collect();
            *row =
                vals.try_into().map_err(|_| Error::parse("BLQ", format!("{name}: expected 11 numbers in '{line}'")))?;
        }
        let amp = [rows[0], rows[1], rows[2]];
        let phase = [rows[3], rows[4], rows[5]].map(|r| r.map(|p| p * DEG));
        out.push((name.to_string(), Blq { amp, phase }));
    }
    Ok(out)
}

/// Doodson arguments (tau, s, h, p, N', ps) [deg] and their rates [cycles/day] at `tt`.
fn doodson_args(tt: Epoch<Tt>) -> ([f64; 6], [f64; 6]) {
    let t = tt.centuries();
    let dayfr = tt.to_utc().sec() / DAY;
    // Delaunay arguments [deg] (IERS)
    let f1 =
        134.963_402_51 + t * (477_198.867_560_5 + t * (0.008_855_333_3 + t * (0.000_014_343_1 + t * -0.000_000_068_0)));
    let f2 = 357.529_109_180_6
        + t * (35_999.050_291_138_9 + t * (-0.000_153_666_7 + t * (0.000_000_037_8 + t * -0.000_000_003_2)));
    let f3 =
        93.272_090_62 + t * (483_202.017_457_722_2 + t * (-0.003_542 + t * (-0.000_000_288_1 + t * 0.000_000_001_2)));
    let f4 = 297.850_195_469_4
        + t * (445_267.111_446_944_5 + t * (-0.001_769_611_1 + t * (0.000_001_831_4 + t * -0.000_000_008_8)));
    let f5 = 125.044_555_01
        + t * (-1_934.136_261_972_2 + t * (0.002_075_611_1 + t * (0.000_002_139_4 + t * -0.000_000_016_5)));
    let d2 = f3 + f5;
    let d = [360.0 * dayfr - f4, d2, d2 - f4, d2 - f1, -f5, d2 - f4 - f2];
    let fd1 = 0.036_291_647_1 + 0.000_000_001_3 * t;
    let fd2 = 0.002_737_778_6;
    let fd3 = 0.036_748_195_1 - 0.000_000_000_5 * t;
    let fd4 = 0.033_863_192_0 - 0.000_000_000_3 * t;
    let fd5 = -0.000_147_093_8 + 0.000_000_000_3 * t;
    let dd2 = fd3 + fd5;
    (d, [1.0 - fd4, dd2, dd2 - fd4, dd2 - fd1, -fd5, dd2 - fd4 - fd2])
}

fn combine(k: &[i8; 6], args: &[f64; 6]) -> f64 {
    k.iter().zip(args).map(|(&k, a)| k as f64 * a).sum()
}

/// Second derivatives of the interpolating cubic spline through (x, u) with end slopes taken from
/// the parabola through the three outermost points; all zero (piecewise linear) for <= 3 points.
fn spline(x: &[f64], u: &[f64]) -> Vec<f64> {
    let n = x.len();
    let mut s = vec![0.0; n];
    if n <= 3 {
        return s;
    }
    let q = |u1: f64, x1: f64, u2: f64, x2: f64| (u1 / (x1 * x1) - u2 / (x2 * x2)) / (1.0 / x1 - 1.0 / x2);
    let q1 = q(u[1] - u[0], x[1] - x[0], u[2] - u[0], x[2] - x[0]);
    let qn = q(u[n - 2] - u[n - 1], x[n - 2] - x[n - 1], u[n - 3] - u[n - 1], x[n - 3] - x[n - 1]);
    s[0] = 6.0 * ((u[1] - u[0]) / (x[1] - x[0]) - q1);
    for i in 1..n - 1 {
        let (h0, h1) = (x[i] - x[i - 1], x[i + 1] - x[i]);
        s[i] = 6.0 * (u[i - 1] / h0 - u[i] * (1.0 / h0 + 1.0 / h1) + u[i + 1] / h1);
    }
    s[n - 1] = 6.0 * (qn + (u[n - 2] - u[n - 1]) / (x[n - 1] - x[n - 2]));
    // tridiagonal elimination
    let mut a = vec![0.0; n];
    a[0] = 2.0 * (x[1] - x[0]);
    a[1] = 1.5 * (x[1] - x[0]) + 2.0 * (x[2] - x[1]);
    s[1] -= 0.5 * s[0];
    for i in 2..n - 1 {
        let c = (x[i] - x[i - 1]) / a[i - 1];
        a[i] = 2.0 * (x[i + 1] - x[i - 1]) - c * (x[i] - x[i - 1]);
        s[i] -= c * s[i - 1];
    }
    let c = (x[n - 1] - x[n - 2]) / a[n - 2];
    a[n - 1] = (2.0 - c) * (x[n - 1] - x[n - 2]);
    s[n - 1] = (s[n - 1] - c * s[n - 2]) / a[n - 1];
    for i in (0..n - 1).rev() {
        s[i] = (s[i] - (x[i + 1] - x[i]) * s[i + 1]) / a[i];
    }
    s
}

/// Evaluate the spline at `y`; constant extrapolation outside the nodes.
fn spline_eval(y: f64, x: &[f64], u: &[f64], s: &[f64]) -> f64 {
    let n = x.len();
    if y <= x[0] {
        return u[0];
    }
    if y >= x[n - 1] {
        return u[n - 1];
    }
    let k2 = x.partition_point(|&v| v < y);
    let k1 = k2 - 1;
    let (dy, dy1, dk) = (x[k2] - y, y - x[k1], x[k2] - x[k1]);
    (s[k1] * dy.powi(3) + s[k2] * dy1.powi(3)) / (6.0 * dk)
        + dy1 * (u[k2] / dk - s[k2] * dk / 6.0)
        + dy * (u[k1] / dk - s[k1] * dk / 6.0)
}

/// Harmonic expansion of the ocean-loading displacement of one station over the 342 constituents:
/// `x_k(t) = sum_j c_kj cos(theta_j(t)) - s_kj sin(theta_j(t))` for k = up, west, south.
/// Build once per station ([`OtlModel::new`]), evaluate per epoch (342 sin/cos pairs).
#[derive(Clone, Debug)]
pub struct OtlModel {
    /// In-phase and quadrature coefficients [m]: `c[k][j]`, `s[k][j]`; k = (up, west, south).
    c: [Vec<f64>; 3],
    s: [Vec<f64>; 3],
}

impl OtlModel {
    pub fn new(blq: &Blq) -> Self {
        // ponytail: the admittance is interpolated in frequency once, with the J2000 constituent
        // frequencies (they drift by < 1e-9 cycles/day per century); rebuild per epoch never.
        let (_, dd) = doodson_args(Epoch::new(51_544, 43_200.0));
        let tide = |k: &[i8; 6]| CONSTITUENTS.iter().find(|c| &c.1 == k).expect("BLQ tide is in the table");
        let mut order: Vec<usize> = (0..11).collect();
        order.sort_by(|&a, &b| combine(&BLQ_TIDES[a], &dd).total_cmp(&combine(&BLQ_TIDES[b], &dd)));
        let freq: Vec<f64> = order.iter().map(|&i| combine(&BLQ_TIDES[i], &dd)).collect();
        // band limits in the sorted list: long period < 0.5 < diurnal < 1.5 < semidiurnal [cycles/day]
        let (lo, hi) = (freq.partition_point(|&f| f < 0.5), freq.partition_point(|&f| f < 1.5));
        let bands = [hi..11, lo..hi, 0..lo]; // indexed by species 2, 1, 0 -> see `band` below

        let mut c: [Vec<f64>; 3] = Default::default();
        let mut s: [Vec<f64>; 3] = Default::default();
        for k in 0..3 {
            // real and imaginary admittance at the BLQ tides (phases negative for lags)
            let adm = |f: fn(f64) -> f64| -> Vec<f64> {
                order.iter().map(|&i| blq.amp[k][i] * f(-blq.phase[k][i]) / tide(&BLQ_TIDES[i]).0.abs()).collect()
            };
            let (re, im) = (adm(f64::cos), adm(f64::sin));
            let fit = |u: &[f64]| bands.clone().map(|b| spline(&freq[b.clone()], &u[b]));
            let (sre, sim) = (fit(&re), fit(&im));
            for (amp, idd) in &CONSTITUENTS {
                let band = 2 - idd[0] as usize;
                let b = bands[band].clone();
                let f = combine(idd, &dd);
                let r = spline_eval(f, &freq[b.clone()], &re[b.clone()], &sre[band]);
                let i = spline_eval(f, &freq[b.clone()], &im[b], &sim[band]);
                // equilibrium-tide phase convention: +180 deg long period, +90 deg diurnal
                let phi = i.atan2(r) + [0.0, 90.0, 180.0][band] * DEG;
                let a = amp * r.hypot(i);
                c[k].push(a * phi.cos());
                s[k].push(a * phi.sin());
            }
        }
        OtlModel { c, s }
    }

    /// Displacement [m] and its rate [m/s] at `tt` as (up, west, south) triples - the BLQ sign
    /// convention. Use [`otl_enu`] to map to East-North-Up.
    pub fn displacement(&self, tt: Epoch<Tt>) -> ([f64; 3], [f64; 3]) {
        let (d, dd) = doodson_args(tt);
        let (mut x, mut v) = ([0.0; 3], [0.0; 3]);
        for (j, (_, idd)) in CONSTITUENTS.iter().enumerate() {
            let (sin, cos) = (combine(idd, &d) % 360.0 * DEG).sin_cos();
            let omega = combine(idd, &dd) * TAU / DAY;
            for k in 0..3 {
                let (c, s) = (self.c[k][j], self.s[k][j]);
                x[k] += c * cos - s * sin;
                v[k] -= omega * (c * sin + s * cos);
            }
        }
        (x, v)
    }
}

/// (up, west, south) -> local (East, North, Up) vector.
///
/// `legacy_en_swap` reproduces pypride (vintlib.py:14728): `[dU, -dS, -dW]` was fed into
/// (Up, East, North) slots, i.e. the north value landed in the east slot and vice versa
/// (0.9-8.4 mm rms horizontal error depending on the site, up to 17 mm).
pub fn otl_enu(uws: [f64; 3], legacy_en_swap: bool) -> Vec3 {
    let [u, w, s] = uws;
    if legacy_en_swap { Vec3::new(-s, -w, u) } else { Vec3::new(-w, -s, u) }
}

/// Ocean-loading displacement [m] and rate [m/s] in the ITRS at `tt`; `enu` is
/// [`crate::geodesy::enu_basis`] at the station.
pub fn otl_itrs(model: &OtlModel, enu: Mat3, tt: Epoch<Tt>, legacy_en_swap: bool) -> State {
    let (x, v) = model.displacement(tt);
    let to_itrs = enu.transpose();
    State { pos: to_itrs * otl_enu(x, legacy_en_swap), vel: to_itrs * otl_enu(v, legacy_en_swap) }
}

#[cfg(test)]
mod tests {
    use super::*;
    use doppio_core::Utc;
    use serde_json::Value;

    fn cases(name: &str) -> Vec<Value> {
        let all: Value = serde_json::from_str(include_str!("../tests/fixtures/iers_testcases.json")).unwrap();
        all[name]["cases"].as_array().unwrap().clone()
    }
    fn floats(v: &Value) -> Vec<f64> {
        v.as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect()
    }
    fn blq(case: &Value) -> Blq {
        let rows = |k: &str, scale: f64| -> [[f64; 11]; 3] {
            std::array::from_fn(|r| {
                let v = floats(&case["in"][k][r]);
                std::array::from_fn(|i| v[i] * scale)
            })
        };
        Blq { amp: rows("blq_amp_m", 1.0), phase: rows("blq_phase_deg", DEG) }
    }

    /// IERS TDFRPH cases (M2 at 2009 day 176, 0h and 12:01:45 UTC). The frequency uses the same
    /// rounded IERS rate constants, so it must match to round-off (1e-14 cycles/day); the phase is
    /// a ~1e7 deg accumulated angle reduced mod 360, so 1e-8 deg (4e-11 of a cycle) is round-off.
    #[test]
    fn iers_tdfrph() {
        for c in cases("TDFRPH") {
            let itm: Vec<i64> = c["in"]["ITM"].as_array().unwrap().iter().map(|x| x.as_i64().unwrap()).collect();
            let idd: Vec<i8> = c["in"]["IDOOD"].as_array().unwrap().iter().map(|x| x.as_i64().unwrap() as i8).collect();
            let sod = (itm[2] * 3600 + itm[3] * 60 + itm[4]) as f64;
            let tt = Epoch::<Utc>::from_yday(itm[0] as i32, itm[1] as u32, sod).to_tt();
            let (d, dd) = doodson_args(tt);
            let idd: [i8; 6] = idd.try_into().unwrap();
            let freq = combine(&idd, &dd);
            let phase = combine(&idd, &d).rem_euclid(360.0);
            assert!((freq - c["out"]["FREQ_cpd"].as_f64().unwrap()).abs() < 1e-14, "freq {freq}");
            assert!((phase - c["out"]["PHASE_deg"].as_f64().unwrap()).abs() < 1e-8, "phase {phase}");
        }
    }

    /// IERS HARDISP cases: Onsala and Reykjavik, 24 hourly samples from 2009-06-25T01:10:45 UTC,
    /// (dU, dS, dW) printed with 6 decimals. Tolerance 6e-7 m = half a unit of the last printed
    /// digit plus 1e-7 m for the single-precision arithmetic of the reference program. Measured
    /// maximum deviation over the 144 values: 4.98e-7 m, i.e. every value rounds to the IERS one.
    #[test]
    fn iers_hardisp() {
        let mut worst: f64 = 0.0;
        for c in cases("HARDISP") {
            let model = OtlModel::new(&blq(&c));
            let start = Epoch::<Utc>::parse(c["in"]["start_utc"].as_str().unwrap()).unwrap();
            let step = c["in"]["step_s"].as_f64().unwrap();
            let expect = c["out"]["dU_dS_dW_m"].as_array().unwrap();
            assert_eq!(expect.len(), 24);
            for (i, e) in expect.iter().enumerate() {
                let e = floats(e);
                let ([u, w, s], _) = model.displacement(start.shift(i as f64 * step).to_tt());
                for (got, want) in [(u, e[0]), (s, e[1]), (w, e[2])] {
                    worst = worst.max((got - want).abs());
                }
            }
        }
        eprintln!("HARDISP: max |doppio - IERS| = {worst:.2e} m over 144 values");
        assert!(worst < 6e-7, "{worst:e}");
    }

    /// The analytic rate is the derivative of the displacement (central difference over +-10 s:
    /// truncation ~ omega^2 h^2 / 6 = 3e-7 relative, so 1e-10 m/s on a 4e-6 m/s signal).
    #[test]
    fn rate_is_derivative() {
        let model = OtlModel::new(&blq(&cases("HARDISP")[1]));
        let tt = Epoch::<Tt>::from_ymd(2013, 12, 29, 12_345.0);
        let (_, v) = model.displacement(tt);
        let (p, _) = model.displacement(tt + 10.0);
        let (m, _) = model.displacement(tt - 10.0);
        for (v, (p, m)) in v.iter().zip(p.iter().zip(&m)) {
            assert!(v.abs() > 1e-8);
            assert!((v - (p - m) / 20.0).abs() < 1e-10, "{v} vs {}", (p - m) / 20.0);
        }
    }

    /// Independent convention check against the classic 11-term formula of the IERS Conventions,
    /// `sum_j A_j cos(arg_j(t) - phase_j)`, with the astronomical arguments of the IERS routine
    /// ARG2 (Schwiderski convention; test-only port, itself checked on the IERS ARG2 case).
    /// The 11-term sum lacks the nodal modulation and the 331 minor constituents, so agreement
    /// is only expected at the ~15 % level of the rms signal - enough to catch any sign, phase-lag
    /// or component-order error, which would give >100 %.
    #[test]
    fn eleven_term_cross_check() {
        fn arg2(year: i32, day: f64) -> [f64; 11] {
            const SPEED: [f64; 11] = [
                1.40519e-4,
                1.45444e-4,
                1.37880e-4,
                1.45842e-4,
                0.72921e-4,
                0.67598e-4,
                0.72523e-4,
                0.64959e-4,
                0.053234e-4,
                0.026392e-4,
                0.003982e-4,
            ];
            #[rustfmt::skip]
            const ANGFAC: [[f64; 4]; 11] = [
                [2.0, -2.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0], [2.0, -3.0, 1.0, 0.0], [2.0, 0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0, 0.25], [1.0, -2.0, 0.0, -0.25], [-1.0, 0.0, 0.0, -0.25], [1.0, -3.0, 1.0, -0.25],
                [0.0, 2.0, 0.0, 0.0], [0.0, 1.0, -1.0, 0.0], [2.0, 0.0, 0.0, 0.0],
            ];
            let id = day.floor();
            let fday = (day - id) * 86_400.0;
            let icapd = id + (365 * (year - 1975) + (year - 1973) / 4) as f64;
            let capt = (27_392.500_528 + 1.000_000_035 * icapd) / 36_525.0;
            let dtr = 0.174_532_925_199e-1;
            let h0 = (279.696_68 + (36_000.768_930_485 + 3.03e-4 * capt) * capt) * dtr;
            let s0 = (((1.9e-6 * capt - 0.001_133) * capt + 481_267.883_141_37) * capt + 270.434_358) * dtr;
            let p0 = (((-1.2e-5 * capt - 0.010_325) * capt + 4_069.034_032_957_7) * capt + 334.329_653) * dtr;
            std::array::from_fn(|i| {
                let f = ANGFAC[i];
                (SPEED[i] * fday + f[0] * h0 + f[1] * s0 + f[2] * p0 + f[3] * TAU).rem_euclid(TAU)
            })
        }
        // the IERS ARG2 case, 1e-12 rad (expected values are 16-digit doubles)
        let c = &cases("ARG2")[0];
        let got = arg2(c["in"]["IYEAR"].as_i64().unwrap() as i32, c["in"]["DAY"].as_f64().unwrap());
        for (g, w) in got.iter().zip(floats(&c["out"]["ANGLE_rad"])) {
            assert!((g - w).abs() < 1e-12, "ARG2 {g} vs {w}");
        }

        for case in cases("HARDISP") {
            let b = blq(&case);
            let model = OtlModel::new(&b);
            let (mut err2, mut sig2) = (0.0, 0.0);
            for hour in 0..48 {
                let day = 311.0 + hour as f64 / 24.0;
                let tt = Epoch::<Utc>::from_yday(2008, 311, hour as f64 * 3600.0).to_tt();
                let (x, _) = model.displacement(tt);
                let ang = arg2(2008, day);
                for (k, x) in x.iter().enumerate() {
                    let simple: f64 = (0..11).map(|j| b.amp[k][j] * (ang[j] - b.phase[k][j]).cos()).sum();
                    err2 += (x - simple).powi(2);
                    sig2 += simple * simple;
                }
            }
            let ratio = (err2 / sig2).sqrt();
            eprintln!("{}: 342-term vs 11-term rms ratio {ratio:.3}", case["in"]["station"]);
            assert!(ratio < 0.15, "{ratio}");
        }
    }

    #[test]
    fn blq_text() {
        let text = "$$ header\n  ONSALA60\n$$ Complete TPXO\n$$ ONSALA60, RADI TANG lon/lat: 11.9264 57.3958\n\
  .00384 .00091 .00084 .00019 .00224 .00120 .00071 .00003 .00084 .00063 .00057\n\
  .00124 .00034 .00031 .00009 .00042 .00041 .00015 .00006 .00018 .00010 .00010\n\
  .00058 .00027 .00021 .00008 .00032 .00017 .00009 .00004 .00007 .00001 .00020\n\
   -56.0  -46.1  -90.7  -34.4  -44.5 -123.2  -49.6  155.1   14.7   37.7  -43.2\n\
    75.4   97.6   40.8   94.8  111.0   61.6  105.7  -17.6 -167.1 -170.1 -159.9\n\
    84.2  131.3   72.6  117.8   21.1  -97.5   12.2  146.7   -2.4  -37.0 -179.6\n";
        let v = parse_blq(text).unwrap();
        assert_eq!(v.len(), 1);
        assert_eq!(v[0].0, "ONSALA60");
        assert_eq!(v[0].1.amp[2][10], 0.00020);
        assert!((v[0].1.phase[0][0] + 56.0 * DEG).abs() < 1e-15);
        assert!(parse_blq("  X\n 1 2 3\n").is_err());
        assert_eq!(otl_enu([1.0, 2.0, 3.0], false), Vec3::new(-2.0, -3.0, 1.0));
        assert_eq!(otl_enu([1.0, 2.0, 3.0], true), Vec3::new(-3.0, -2.0, 1.0));
    }
}
