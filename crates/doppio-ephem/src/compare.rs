//! Comparing ephemerides on the sky: how far the geocentric direction of a body moves when the
//! planetary ephemeris (or only part of the chain) is exchanged.

use doppio_core::{Body, Epoch, Result, Tdb, Vec3};

use crate::kernels::Kernels;

/// Geometric (no light time, no aberration) ICRF unit vector from the geocenter to `body` at `tdb`,
/// with the body's barycentric position taken from `body_eph` and the Earth's from `earth_eph`.
/// Passing two different pools reproduces a mixed-ephemeris a priori (e.g. an SSB-centered
/// spacecraft orbit built on DE405 combined with the Earth of DE421).
pub fn geocentric_direction(body: Body, body_eph: &Kernels, earth_eph: &Kernels, tdb: Epoch<Tdb>) -> Result<Vec3> {
    let b = body_eph.state(body, Body::SSB, tdb)?.pos;
    let e = earth_eph.state(Body::EARTH, Body::SSB, tdb)?.pos;
    Ok((b - e).unit())
}

/// Offset of direction `a` from direction `b` as (dRA*cos(dec), dDec) (rad), i.e. the tangent-plane
/// components (east, north) of `a - b` at `b`. First order in the offset: the error is of the order
/// of the offset squared (2.5e-13 rad for a 100 mas offset); f64 round-off of the unit vectors
/// limits it to ~2e-16 rad (4e-8 mas).
pub fn sky_offset(a: Vec3, b: Vec3) -> (f64, f64) {
    let (a, b) = (a.unit(), b.unit());
    let (ra, dec) = b.to_lon_lat();
    let east = Vec3::new(-ra.sin(), ra.cos(), 0.0);
    let north = Vec3::new(-dec.sin() * ra.cos(), -dec.sin() * ra.sin(), dec.cos());
    let d = a - b;
    (d.dot(east), d.dot(north))
}

/// (dRA*cos(dec), dDec) (rad) of the geocentric direction of `body` in kernel set `a` minus that in
/// kernel set `b`: what a phase-referenced VLBI position shows relative to an a priori built on `b`
/// if `a` is the truth.
pub fn direction_offset(body: Body, a: &Kernels, b: &Kernels, tdb: Epoch<Tdb>) -> Result<(f64, f64)> {
    Ok(sky_offset(geocentric_direction(body, a, a, tdb)?, geocentric_direction(body, b, b, tdb)?))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tangent_plane_offsets() {
        let (ra, dec) = (4.1, -0.6);
        let b = Vec3::from_lon_lat(ra, dec);
        let (dra, ddec) = (3e-9, -2e-9);
        let (x, y) = sky_offset(Vec3::from_lon_lat(ra + dra, dec + ddec), b * 7.0);
        assert!((x - dra * dec.cos()).abs() < 1e-15 && (y - ddec).abs() < 1e-15, "{x} {y}");
        // continuous across RA = 0
        let (x, _) = sky_offset(Vec3::from_lon_lat(1e-9, 0.2), Vec3::from_lon_lat(-1e-9, 0.2));
        assert!((x - 2e-9 * 0.2f64.cos()).abs() < 1e-15);
    }
}
