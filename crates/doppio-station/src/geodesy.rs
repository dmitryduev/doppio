//! Geodetic coordinates on the GRS80 ellipsoid (the ITRF reference ellipsoid), the local
//! East-North-Up basis and geometric azimuth/elevation. Refraction is `doppio-media`'s job.

use doppio_core::constants::{GRS80_A, GRS80_INV_F};
use doppio_core::{Mat3, Vec3};

/// Geodetic coordinates on GRS80: east longitude in (-pi, pi], latitude [rad], ellipsoidal height [m].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Geodetic {
    pub lon: f64,
    pub lat: f64,
    pub height: f64,
}

/// First eccentricity squared of GRS80.
const E2: f64 = (2.0 - 1.0 / GRS80_INV_F) / GRS80_INV_F;

/// ITRS Cartesian position [m] -> geodetic coordinates (GRS80).
///
/// Fixed-point iteration `lat = atan2(z + e^2 N sin(lat), p)`: the contraction factor is
/// `e^2 N/(N+h)` < 0.007, so 12 passes are exact to f64 for any height above -6000 km. The poles
/// (p = 0) and the geocentre (lat = lon = 0, h = -a) need no special casing.
pub fn geodetic_from_itrs(r: Vec3) -> Geodetic {
    let p = r.x.hypot(r.y);
    let mut lat = r.z.atan2(p * (1.0 - E2));
    for _ in 0..12 {
        let s = lat.sin();
        let n = GRS80_A / (1.0 - E2 * s * s).sqrt();
        lat = (r.z + E2 * n * s).atan2(p);
    }
    let (s, c) = lat.sin_cos();
    Geodetic { lon: r.y.atan2(r.x), lat, height: p * c + r.z * s - GRS80_A * (1.0 - E2 * s * s).sqrt() }
}

/// Geodetic coordinates (GRS80) -> ITRS Cartesian position [m].
pub fn itrs_from_geodetic(g: Geodetic) -> Vec3 {
    let (s, c) = g.lat.sin_cos();
    let n = GRS80_A / (1.0 - E2 * s * s).sqrt();
    let (sl, cl) = g.lon.sin_cos();
    Vec3::new((n + g.height) * c * cl, (n + g.height) * c * sl, (n * (1.0 - E2) + g.height) * s)
}

/// ITRS -> local topocentric rotation at geodetic (`lon`, `lat`) [rad]: the rows are the East,
/// North and Up unit vectors in the ITRS, so `enu = m * v_itrs` and `v_itrs = m.transpose() * enu`.
pub fn enu_basis(lon: f64, lat: f64) -> Mat3 {
    let (sl, cl) = lon.sin_cos();
    let (sp, cp) = lat.sin_cos();
    Mat3([[-sl, cl, 0.0], [-sp * cl, -sp * sl, cp], [cp * cl, cp * sl, sp]])
}

/// Unit vector in the local (East, North, Up) frame for azimuth (from North through East) and
/// elevation [rad].
pub fn enu_from_az_el(az: f64, el: f64) -> Vec3 {
    let (sa, ca) = az.sin_cos();
    let (se, ce) = el.sin_cos();
    Vec3::new(ce * sa, ce * ca, se)
}

/// Geometric (azimuth in [0, 2pi) from North through East, elevation) [rad] of a direction given
/// in the ITRS; `enu` is [`enu_basis`] at the site. The direction need not be normalised.
pub fn az_el_itrs(enu: Mat3, dir_itrs: Vec3) -> (f64, f64) {
    let v = enu * dir_itrs;
    (v.x.atan2(v.y).rem_euclid(std::f64::consts::TAU), v.z.atan2(v.x.hypot(v.y)))
}

/// Geometric (azimuth, elevation) [rad] of a GCRS direction; `itrs_to_gcrs` is `Rotation::m` at
/// the epoch. Aberration, if wanted, must already be applied to `dir_gcrs`.
pub fn az_el_gcrs(enu: Mat3, itrs_to_gcrs: Mat3, dir_gcrs: Vec3) -> (f64, f64) {
    az_el_itrs(enu, itrs_to_gcrs.transpose() * dir_gcrs)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip_and_basis() {
        for &(lon, lat, h) in &[(0.3, 1.0, 120.0), (-2.9, -0.45, 4200.0), (1.0, 1.55, -30.0), (2.0, 0.0, 2.0e7)] {
            let g = geodetic_from_itrs(itrs_from_geodetic(Geodetic { lon, lat, height: h }));
            assert!((g.lon - lon).abs() < 1e-15 && (g.lat - lat).abs() < 1e-14 && (g.height - h).abs() < 1e-8);
        }
        let pole = geodetic_from_itrs(Vec3::new(0.0, 0.0, -6_356_800.0));
        assert!((pole.lat + std::f64::consts::FRAC_PI_2).abs() < 1e-15 && pole.height.is_finite());
        let m = enu_basis(0.7, -0.4);
        assert!(((m.row(0).cross(m.row(1))) - m.row(2)).norm() < 1e-15);
        let (az, el) = az_el_itrs(m, m.transpose() * enu_from_az_el(4.0, 0.3));
        assert!((az - 4.0).abs() < 1e-14 && (el - 0.3).abs() < 1e-14);
    }
}
