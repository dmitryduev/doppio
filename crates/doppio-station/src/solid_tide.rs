//! Solid Earth tide displacement of a station, IERS Conventions (2010) section 7.1.1
//! (Mathews, Dehant & Gipson 1997), "conventional tide free" (the permanent tide is NOT restored,
//! consistent with ITRF coordinates).
//!
//! Derived from the IERS Conventions software collection (DEHANTTIDEINEL.F, ST1IDIU.F, ST1ISEM.F,
//! ST1L1.F, STEP2DIU.F, STEP2LON.F; IERS Conventions Center, revision of 2016-12-19, which
//! includes the 2007 STEP2DIU east-component fix and the 2013 fix of the hour-of-day argument).
//! This is an independent Rust rewrite: it is not IERS software and is not endorsed by the IERS
//! Conventions Center. (C) IERS Conventions Center; its notice is reproduced in
//! `LICENSE-IERS-CONVENTIONS` at the root of the repository; `REFERENCES.md` there lists the routines.

use doppio_core::constants::DEG;
use doppio_core::{Epoch, State, Tt, Vec3};

const H20: f64 = 0.6078;
const L20: f64 = 0.0847;
const H3: f64 = 0.292;
const L3: f64 = 0.015;
/// Sun/Earth and Moon/Earth mass ratios and equatorial radius [m] adopted by the IERS routine.
const MASS_RATIO_SUN: f64 = 332_946.048_2;
const MASS_RATIO_MOON: f64 = 0.012_300_037_1;
const RE: f64 = 6_378_136.6;

/// Geocentric (spherical) direction cosines of the station.
struct Local {
    sinphi: f64,
    cosphi: f64,
    sinla: f64,
    cosla: f64,
}

impl Local {
    fn new(x: Vec3) -> Self {
        let r = x.norm();
        let cosphi = x.x.hypot(x.y) / r;
        Local { sinphi: x.z / r, cosphi, sinla: x.y / cosphi / r, cosla: x.x / cosphi / r }
    }
    /// (radial, north, east) -> ITRS.
    fn xyz(&self, dr: f64, dn: f64, de: f64) -> Vec3 {
        let Local { sinphi, cosphi, sinla, cosla } = *self;
        Vec3::new(
            dr * cosla * cosphi - de * sinla - dn * sinphi * cosla,
            dr * sinla * cosphi + de * cosla - dn * sinphi * sinla,
            dr * sinphi + dn * cosphi,
        )
    }
}

/// Degree-2 scale factor `(M_body/M_earth) RE (RE/r)^3` [m] for a body at distance `r` [m].
fn fac2(mass_ratio: f64, r: f64) -> f64 {
    mass_ratio * RE * (RE / r).powi(3)
}

/// Geometry factors of one body shared by the out-of-phase and latitude-dependence terms:
/// the diurnal pair (sin-like, cos-like) and the semidiurnal pair, each already divided by r^2.
fn band_factors(l: &Local, xb: Vec3) -> [f64; 4] {
    let r2 = xb.norm2();
    let cos2la = l.cosla * l.cosla - l.sinla * l.sinla;
    let sin2la = 2.0 * l.cosla * l.sinla;
    let d = xb.x * xb.x - xb.y * xb.y;
    [
        xb.z * (xb.x * l.sinla - xb.y * l.cosla) / r2,
        xb.z * (xb.x * l.cosla + xb.y * l.sinla) / r2,
        (d * sin2la - 2.0 * xb.x * xb.y * cos2la) / r2,
        (d * cos2la + 2.0 * xb.x * xb.y * sin2la) / r2,
    ]
}

/// Out-of-phase (mantle anelasticity) correction, diurnal band. `bodies` = (ITRS position, fac2).
fn out_of_phase_diurnal(xsta: Vec3, bodies: &[(Vec3, f64)]) -> Vec3 {
    const DHI: f64 = -0.0025;
    const DLI: f64 = -0.0007;
    let l = Local::new(xsta);
    let cos2phi = l.cosphi * l.cosphi - l.sinphi * l.sinphi;
    let (mut dr, mut dn, mut de) = (0.0, 0.0, 0.0);
    for &(xb, f) in bodies {
        let [q, q2, _, _] = band_factors(&l, xb);
        dr += -3.0 * DHI * l.sinphi * l.cosphi * f * q;
        dn += -3.0 * DLI * cos2phi * f * q;
        de += -3.0 * DLI * l.sinphi * f * q2;
    }
    l.xyz(dr, dn, de)
}

/// Out-of-phase correction, semidiurnal band.
fn out_of_phase_semidiurnal(xsta: Vec3, bodies: &[(Vec3, f64)]) -> Vec3 {
    const DHI: f64 = -0.0022;
    const DLI: f64 = -0.0007;
    let l = Local::new(xsta);
    let (mut dr, mut dn, mut de) = (0.0, 0.0, 0.0);
    for &(xb, f) in bodies {
        let [_, _, a, b] = band_factors(&l, xb);
        dr += -0.75 * DHI * l.cosphi * l.cosphi * f * a;
        dn += 1.5 * DLI * l.sinphi * l.cosphi * f * a;
        de += -1.5 * DLI * l.cosphi * f * b;
    }
    l.xyz(dr, dn, de)
}

/// Latitude dependence of the Shida number (the l^(1) term), diurnal + semidiurnal bands.
fn latitude_dependence(xsta: Vec3, bodies: &[(Vec3, f64)]) -> Vec3 {
    const L1D: f64 = 0.0012;
    const L1SD: f64 = 0.0024;
    let l = Local::new(xsta);
    let (s, c) = (l.sinphi, l.cosphi);
    let (mut dn, mut de) = (0.0, 0.0);
    for &(xb, f) in bodies {
        let [q, q2, a, b] = band_factors(&l, xb);
        dn += -L1D * s * s * f * q2 - 0.5 * L1SD * s * c * f * b;
        de += L1D * s * (c * c - s * s) * f * q - 0.5 * L1SD * s * s * c * f * a;
    }
    l.xyz(0.0, 3.0 * dn, 3.0 * de)
}

/// Fundamental arguments (s, h, p, N', ps) [deg] of the step-2 tables at `t` Julian centuries TT.
fn step2_args(t: f64) -> [f64; 5] {
    let s = 218.316_645_63 + (481_267.881_94 + (-0.001_466_388_9 + 0.000_001_851_39 * t) * t) * t;
    let pr = (1.396_971_278 + (0.000_308_889 + (0.000_000_021 + 0.000_000_007 * t) * t) * t) * t;
    let h = 280.466_45 + (36_000.769_748_9 + (0.000_303_222_22 + (0.000_000_020 - 0.000_000_006_54 * t) * t) * t) * t;
    let p = 83.353_243_12
        + (4_069.013_635_25 + (-0.010_321_722_22 + (-0.000_012_499_1 + 0.000_000_052_63 * t) * t) * t) * t;
    let zns = 234.955_444_99
        + (1_934.136_261_97 + (-0.002_075_611_11 + (-0.000_002_139_44 + 0.000_000_016_50 * t) * t) * t) * t;
    let ps = 282.937_340_98
        + (1.719_457_666_67 + (0.000_456_888_89 + (-0.000_000_017_78 - 0.000_000_003_34 * t) * t) * t) * t;
    [(s + pr) % 360.0, h % 360.0, p % 360.0, zns % 360.0, ps % 360.0]
}

/// Step-2 diurnal table: multipliers of (s, h, p, N', ps), then in-phase and out-of-phase radial,
/// in-phase and out-of-phase transverse amplitudes [mm].
#[rustfmt::skip]
const DIURNAL: [[f64; 9]; 31] = [
    [-3.0, 0.0, 2.0, 0.0, 0.0, -0.01, 0.0, 0.0, 0.0],
    [-3.0, 2.0, 0.0, 0.0, 0.0, -0.01, 0.0, 0.0, 0.0],
    [-2.0, 0.0, 1.0, -1.0, 0.0, -0.02, 0.0, 0.0, 0.0],
    [-2.0, 0.0, 1.0, 0.0, 0.0, -0.08, 0.0, -0.01, 0.01],
    [-2.0, 2.0, -1.0, 0.0, 0.0, -0.02, 0.0, 0.0, 0.0],
    [-1.0, 0.0, 0.0, -1.0, 0.0, -0.10, 0.0, 0.0, 0.0],
    [-1.0, 0.0, 0.0, 0.0, 0.0, -0.51, 0.0, -0.02, 0.03],
    [-1.0, 2.0, 0.0, 0.0, 0.0, 0.01, 0.0, 0.0, 0.0],
    [0.0, -2.0, 1.0, 0.0, 0.0, 0.01, 0.0, 0.0, 0.0],
    [0.0, 0.0, -1.0, 0.0, 0.0, 0.02, 0.0, 0.0, 0.0],
    [0.0, 0.0, 1.0, 0.0, 0.0, 0.06, 0.0, 0.0, 0.0],
    [0.0, 0.0, 1.0, 1.0, 0.0, 0.01, 0.0, 0.0, 0.0],
    [0.0, 2.0, -1.0, 0.0, 0.0, 0.01, 0.0, 0.0, 0.0],
    [1.0, -3.0, 0.0, 0.0, 1.0, -0.06, 0.0, 0.0, 0.0],
    [1.0, -2.0, 0.0, -1.0, 0.0, 0.01, 0.0, 0.0, 0.0],
    [1.0, -2.0, 0.0, 0.0, 0.0, -1.23, -0.07, 0.06, 0.01],
    [1.0, -1.0, 0.0, 0.0, -1.0, 0.02, 0.0, 0.0, 0.0],
    [1.0, -1.0, 0.0, 0.0, 1.0, 0.04, 0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0, -1.0, 0.0, -0.22, 0.01, 0.01, 0.0],
    [1.0, 0.0, 0.0, 0.0, 0.0, 12.00, -0.80, -0.67, -0.03],
    [1.0, 0.0, 0.0, 1.0, 0.0, 1.73, -0.12, -0.10, 0.0],
    [1.0, 0.0, 0.0, 2.0, 0.0, -0.04, 0.0, 0.0, 0.0],
    [1.0, 1.0, 0.0, 0.0, -1.0, -0.50, -0.01, 0.03, 0.0],
    [1.0, 1.0, 0.0, 0.0, 1.0, 0.01, 0.0, 0.0, 0.0],
    [0.0, 1.0, 0.0, 1.0, -1.0, -0.01, 0.0, 0.0, 0.0],
    [1.0, 2.0, -2.0, 0.0, 0.0, -0.01, 0.0, 0.0, 0.0],
    [1.0, 2.0, 0.0, 0.0, 0.0, -0.11, 0.01, 0.01, 0.0],
    [2.0, -2.0, 1.0, 0.0, 0.0, -0.01, 0.0, 0.0, 0.0],
    [2.0, 0.0, -1.0, 0.0, 0.0, -0.02, 0.0, 0.0, 0.0],
    [3.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [3.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
];

/// Step-2 long-period table: multipliers of (s, h, p, N', ps), then in-phase radial, in-phase
/// transverse, out-of-phase radial, out-of-phase transverse amplitudes [mm].
#[rustfmt::skip]
const LONG_PERIOD: [[f64; 9]; 5] = [
    [0.0, 0.0, 0.0, 1.0, 0.0, 0.47, 0.23, 0.16, 0.07],
    [0.0, 2.0, 0.0, 0.0, 0.0, -0.20, -0.12, -0.11, -0.05],
    [1.0, 0.0, -1.0, 0.0, 0.0, -0.11, -0.08, -0.09, -0.04],
    [2.0, 0.0, 0.0, 0.0, 0.0, -0.13, -0.11, -0.15, -0.07],
    [2.0, 0.0, 0.0, 1.0, 0.0, -0.05, -0.05, -0.06, -0.03],
];

/// Step 2, diurnal band: frequency dependence of the Love numbers (in phase and out of phase).
/// `fhr` = UTC hours of day, `t` = Julian centuries TT since J2000.
fn step2_diurnal(xsta: Vec3, fhr: f64, t: f64) -> Vec3 {
    let args = step2_args(t);
    // the lunar mean longitude without the precession term enters tau
    let s0 = 218.316_645_63 + (481_267.881_94 + (-0.001_466_388_9 + 0.000_001_851_39 * t) * t) * t;
    let tau =
        (fhr * 15.0 + 280.460_618_4 + (36_000.770_053_6 + (0.000_387_93 - 0.000_000_025_8 * t) * t) * t - s0) % 360.0;
    let l = Local::new(xsta);
    let zla = xsta.y.atan2(xsta.x);
    let (s, c) = (l.sinphi, l.cosphi);
    let (mut dr, mut dn, mut de) = (0.0, 0.0, 0.0);
    for row in &DIURNAL {
        let thetaf = (tau + (0..5).map(|k| row[k] * args[k]).sum::<f64>()) * DEG;
        let (st, ct) = (thetaf + zla).sin_cos();
        dr += 2.0 * s * c * (row[5] * st + row[6] * ct);
        dn += (c * c - s * s) * (row[7] * st + row[8] * ct);
        de += s * (row[7] * ct - row[8] * st);
    }
    l.xyz(dr, dn, de) * 1e-3
}

/// Step 2, long-period band.
fn step2_long_period(xsta: Vec3, t: f64) -> Vec3 {
    let args = step2_args(t);
    let l = Local::new(xsta);
    let (s, c) = (l.sinphi, l.cosphi);
    let (mut dr, mut dn) = (0.0, 0.0);
    for row in &LONG_PERIOD {
        let (st, ct) = ((0..5).map(|k| row[k] * args[k]).sum::<f64>() * DEG).sin_cos();
        dr += (3.0 * s * s - 1.0) / 2.0 * (row[5] * ct + row[7] * st);
        dn += 2.0 * c * s * (row[6] * ct + row[8] * st);
    }
    l.xyz(dr, dn, 0.0) * 1e-3
}

/// Step 1 (degree 2 and 3 in-phase terms with latitude-dependent h2/l2, the out-of-phase terms and
/// the l^(1) term): a function of the instantaneous Sun/Moon geometry only.
fn step1(xsta: Vec3, xsun: Vec3, xmoon: Vec3) -> Vec3 {
    let rsta = xsta.norm();
    let cosphi = xsta.x.hypot(xsta.y) / rsta;
    let h2 = H20 - 0.0006 * (1.0 - 1.5 * cosphi * cosphi);
    let l2 = L20 + 0.0002 * (1.0 - 1.5 * cosphi * cosphi);
    let bodies = [(xsun, fac2(MASS_RATIO_SUN, xsun.norm())), (xmoon, fac2(MASS_RATIO_MOON, xmoon.norm()))];
    let mut dx = Vec3::ZERO;
    for (xb, f2) in bodies {
        let rb = xb.norm();
        let sc = xsta.dot(xb) / (rsta * rb);
        let p2 = 3.0 * (h2 / 2.0 - l2) * sc * sc - h2 / 2.0;
        let p3 = 2.5 * (H3 - 3.0 * L3) * sc.powi(3) + 1.5 * (L3 - H3) * sc;
        let x2 = 3.0 * l2 * sc;
        let x3 = 1.5 * L3 * (5.0 * sc * sc - 1.0);
        let f3 = f2 * (RE / rb);
        dx += (xb / rb) * (f2 * x2 + f3 * x3) + (xsta / rsta) * (f2 * p2 + f3 * p3);
    }
    dx + out_of_phase_diurnal(xsta, &bodies)
        + out_of_phase_semidiurnal(xsta, &bodies)
        + latitude_dependence(xsta, &bodies)
}

/// Solid Earth tide displacement [m, ITRS] of a station at ITRS position `xsta` [m], for geocentric
/// Sun and Moon positions `xsun`, `xmoon` [m] expressed in the ITRS at the same instant `tt`.
///
/// Conventional tide free: add it to ITRF coordinates as is. Radial amplitude up to ~0.4 m.
/// The hour angle of the step-2 diurnal terms uses UTC hours as in the IERS routine (the
/// UT1-UTC < 0.9 s difference changes mm-level terms by < 1e-7 m).
pub fn solid_tide(xsta: Vec3, xsun: Vec3, xmoon: Vec3, tt: Epoch<Tt>) -> Vec3 {
    let fhr = tt.to_utc().sec() / 3600.0;
    let t = tt.centuries();
    step1(xsta, xsun, xmoon) + step2_diurnal(xsta, fhr, t) + step2_long_period(xsta, t)
}

/// Time derivative [m/s, ITRS] of [`solid_tide`]. `sun` and `moon` are geocentric ITRS states:
/// positions [m] and velocities [m/s] as seen in the rotating frame
/// (`m^T v_gcrs + dm^T r_gcrs`), so the diurnal sweep of the bodies is in the velocity.
///
/// Central difference of the full model over +-5 s with linearly extrapolated bodies: the
/// neglected curvature of the body paths is even in the step and cancels, leaving a truncation
/// error below 1e-11 m/s (the rate itself reaches 3e-5 m/s, i.e. 0.85 mHz of X-band Doppler).
///
/// `legacy_frozen_bodies` reproduces pypride (vintlib.py:13795-13796, 13851-13885): the step-1
/// displacement is frozen and only the step-2 terms are differenced, which drops essentially the
/// whole Earth-fixed tidal rate.
// ponytail: numerical derivative (two extra evaluations of a cheap closed form, no extra
// ephemeris or rotation calls); differentiate the formulas analytically if 1e-11 m/s ever matters.
pub fn solid_tide_rate(xsta: Vec3, sun: State, moon: State, tt: Epoch<Tt>, legacy_frozen_bodies: bool) -> Vec3 {
    const H: f64 = 5.0;
    let k = if legacy_frozen_bodies { 0.0 } else { H };
    let plus = solid_tide(xsta, sun.pos + sun.vel * k, moon.pos + moon.vel * k, tt + H);
    let minus = solid_tide(xsta, sun.pos - sun.vel * k, moon.pos - moon.vel * k, tt - H);
    (plus - minus) / (2.0 * H)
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
    fn vec3(v: &Value) -> Vec3 {
        Vec3::new(v[0].as_f64().unwrap(), v[1].as_f64().unwrap(), v[2].as_f64().unwrap())
    }

    /// IERS reference cases of the building blocks. Expected values are printed to 19 digits from
    /// a double-precision run of the Fortran; a faithful port must agree to round-off, so the
    /// tolerance is 1e-15 m (the terms are <= 5 mm, i.e. ~2e-13 relative).
    #[test]
    fn iers_building_blocks() {
        type Block = fn(Vec3, &[(Vec3, f64)]) -> Vec3;
        let blocks: [(&str, Block); 3] =
            [("ST1IDIU", out_of_phase_diurnal), ("ST1ISEM", out_of_phase_semidiurnal), ("ST1L1", latitude_dependence)];
        for (name, f) in blocks {
            for c in cases(name) {
                let i = &c["in"];
                let bodies = [
                    (vec3(&i["XSUN_m"]), i["FAC2SUN"].as_f64().unwrap()),
                    (vec3(&i["XMON_m"]), i["FAC2MON"].as_f64().unwrap()),
                ];
                let err = (f(vec3(&i["XSTA_m"]), &bodies) - vec3(&c["out"]["XCORSTA_m"])).norm();
                eprintln!("{name}: |doppio - IERS| = {err:.1e} m");
                assert!(err < 1e-15, "{name}: {err:e}");
            }
        }
        for c in cases("STEP2DIU") {
            let i = &c["in"];
            let got = step2_diurnal(vec3(&i["XSTA_m"]), i["FHR_hours"].as_f64().unwrap(), i["T_jc"].as_f64().unwrap());
            let err = (got - vec3(&c["out"]["XCORSTA_m"])).norm();
            assert!(err < 1e-15, "STEP2DIU: {err:e}");
        }
        for c in cases("STEP2LON") {
            let i = &c["in"];
            let err = (step2_long_period(vec3(&i["XSTA_m"]), i["T_jc"].as_f64().unwrap())
                - vec3(&c["out"]["XCORSTA_m"]))
            .norm();
            assert!(err < 1e-15, "STEP2LON: {err:e}");
        }
    }

    /// The three valid end-to-end IERS cases (2009, 2012, 2015; the 2017 case of the Fortran header
    /// repeats the 2015 output for different inputs and is excluded). Tolerance 1e-15 m: the
    /// displacement is ~0.1 m and the only non-identical operation is the UTC -> TT -> UTC round
    /// trip of the epoch (1e-11 s), so round-off level agreement is required (measured 3-6e-17 m).
    #[test]
    fn iers_end_to_end() {
        let mut n = 0;
        for c in cases("DEHANTTIDEINEL") {
            if c.get("warning").is_some() {
                continue;
            }
            let i = &c["in"];
            let ymd = |k: &str| i[k].as_i64().unwrap();
            let fhr = i["FHR"].as_f64().unwrap();
            let tt =
                Epoch::<Utc>::from_ymd(ymd("YR") as i32, ymd("MONTH") as u32, ymd("DAY") as u32, fhr * 3600.0).to_tt();
            let got = solid_tide(vec3(&i["XSTA_m"]), vec3(&i["XSUN_m"]), vec3(&i["XMON_m"]), tt);
            let err = (got - vec3(&c["out"]["DXTIDE_m"])).norm();
            eprintln!("DEHANTTIDEINEL {}-{:02}: |doppio - IERS| = {err:.1e} m", ymd("YR"), ymd("MONTH"));
            assert!(err < 1e-15, "DEHANTTIDEINEL: {err:e}");
            n += 1;
        }
        assert_eq!(n, 3);
    }
}
