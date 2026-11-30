//! Rotational deformation due to polar motion ("pole tide"): IERS Conventions (2010) section
//! 7.1.4 in its 2018-02-01 revision (secular pole, eqs. 7.21-7.27).

use doppio_core::constants::{ARCSEC, MAS};
use doppio_core::{Epoch, Tt, Vec3};

use crate::geodesy::geodetic_from_itrs;

/// Julian years since J2000.0.
fn years(tt: Epoch<Tt>) -> f64 {
    tt.centuries() * 100.0
}

/// IERS (2018) secular pole (xs, ys) [rad] at `tt`.
pub fn secular_pole(tt: Epoch<Tt>) -> (f64, f64) {
    let dt = years(tt);
    ((55.0 + 1.677 * dt) * MAS, (320.5 + 3.460 * dt) * MAS)
}

/// IERS (2010) "conventional mean pole" (Table 7.7: cubic until 2010.0, linear after) [rad].
/// Superseded by [`secular_pole`]; kept because pypride used it (vintlib.py:14876-14885).
pub fn mean_pole_2010(tt: Epoch<Tt>) -> (f64, f64) {
    let dt = years(tt);
    let (x, y) = if dt < 10.0 {
        (
            55.974 + dt * (1.8243 + dt * (0.18413 + dt * 0.007024)),
            346.346 + dt * (1.7896 + dt * (-0.10729 + dt * -0.000908)),
        )
    } else {
        (23.513 + 7.6141 * dt, 358.891 - 0.6287 * dt)
    };
    (x * MAS, y * MAS)
}

/// IERS eqs. (7.26)-(7.27) for wobble parameters `m1`, `m2` [arcsec], angle `theta` from the pole
/// and east longitude `lon` [rad]: displacement [m] in the ITRS.
fn deformation(theta: f64, lon: f64, m1: f64, m2: f64) -> Vec3 {
    let (st, ct) = theta.sin_cos();
    let (sl, cl) = lon.sin_cos();
    let a = m1 * cl + m2 * sl;
    // [mm], positive up / south / east
    let s_r = -33.0 * (2.0 * theta).sin() * a;
    let s_theta = -9.0 * (2.0 * theta).cos() * a;
    let s_lambda = 9.0 * ct * (m1 * sl - m2 * cl);
    let south = Vec3::new(ct * cl, ct * sl, -st);
    let east = Vec3::new(-sl, cl, 0.0);
    let up = Vec3::new(st * cl, st * sl, ct);
    (south * s_theta + east * s_lambda + up * s_r) * 1e-3
}

/// Pole tide displacement [m, ITRS] of a station at ITRS position `r` [m] for polar motion
/// (`xp`, `yp`) [rad] (without sub-daily terms) at `tt`: `m1 = xp - xs`, `m2 = -(yp - ys)` with
/// the 2018 secular pole, co-latitude and longitude of the geocentric direction of the station
/// (the model is spherical). Up to ~25 mm radial and ~7 mm horizontal.
///
/// The rate is not provided: polar motion moves by a few mas/day, i.e. the Earth-fixed
/// displacement changes by ~1e-12 m/s.
// ponytail: zero pole-tide rate; needs d(xp, yp)/dt from the EarthOrientation trait to do better.
pub fn pole_tide(r: Vec3, xp: f64, yp: f64, tt: Epoch<Tt>) -> Vec3 {
    let (xs, ys) = secular_pole(tt);
    let (lon, lat) = r.to_lon_lat();
    deformation(std::f64::consts::FRAC_PI_2 - lat, lon, (xp - xs) / ARCSEC, -(yp - ys) / ARCSEC)
}

/// The pole tide as pypride computed it (vintlib.py:14863-14912), for re-deriving its residuals:
/// three deviations from the IERS model at once -
/// (1) geodetic LATITUDE inserted where the formulas and the rotation matrix need co-latitude,
/// (2) `m2 = +(yp - ybar)` (wrong sign),
/// (3) the IERS-2010 mean pole instead of the 2018 secular pole.
/// With the real polar motion of 2011-03-28 and 2013-12-29 (test `legacy_pole_tide_size`):
/// (1)+(2) give 0.5-8 mm, (3) alone 0.3-1.8 mm, together 1.4-6.9 mm (5-23 ps) per station -
/// as large as the pole tide itself (0.4-4.4 mm on those days).
pub fn pole_tide_legacy(r: Vec3, xp: f64, yp: f64, tt: Epoch<Tt>) -> Vec3 {
    let (xm, ym) = mean_pole_2010(tt);
    let g = geodetic_from_itrs(r);
    deformation(g.lat, g.lon, (xp - xm) / ARCSEC, (yp - ym) / ARCSEC)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The sign convention m2 = -(yp - ybar), checked on the first row of the IERS ocean-pole-tide
    /// test series (opoleloadcmcor.test), which tabulates xp, yp, the mean pole and m1, m2
    /// (7 significant digits -> 1e-6 arcsec).
    #[test]
    fn m2_sign_convention() {
        let all: serde_json::Value =
            serde_json::from_str(include_str!("../tests/fixtures/iers_testcases.json")).unwrap();
        for row in all["OPOLELOAD"]["rows_first_5"].as_array().unwrap() {
            let v: Vec<f64> = row.as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect();
            let (xbar, ybar, xp, yp, m1, m2) = (v[1], v[2], v[3], v[4], v[5], v[6]);
            assert!((xp - xbar - m1).abs() < 1e-6 && (-(yp - ybar) - m2).abs() < 1e-6);
        }
    }

    #[test]
    fn secular_pole_values() {
        let (xs, ys) = secular_pole(Epoch::new(51_544, 43_200.0));
        assert!((xs / MAS - 55.0).abs() < 1e-12 && (ys / MAS - 320.5).abs() < 1e-12);
        // the two branches of the 2010 mean pole are continuous to 0.1 mas at 2010.0
        let before = mean_pole_2010(Epoch::new(51_544 + 3652, 0.0));
        let after = mean_pole_2010(Epoch::new(51_544 + 3653, 43_200.0));
        assert!((before.0 - after.0).abs() < 0.2 * MAS && (before.1 - after.1).abs() < 0.2 * MAS);
    }
}
