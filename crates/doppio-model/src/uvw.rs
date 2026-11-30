//! Baseline projections: far-field (u, v, w) and the near-field Jacobian of the delay with respect
//! to the target's plane-of-sky position (the "uv" of Duev et al. 2012, eq. 25-26), analytic.

use doppio_core::Vec3;
use doppio_core::constants::C;

use crate::nearfield::NearFieldDelay;

/// Unit vectors (east = increasing RA, north = increasing Dec, radial) at direction `p`.
pub fn sky_basis(p: Vec3) -> (Vec3, Vec3, Vec3) {
    let p = p.unit();
    let (ra, dec) = p.to_lon_lat();
    let (sa, ca) = ra.sin_cos();
    let (sd, cd) = dec.sin_cos();
    (Vec3::new(-sa, ca, 0.0), Vec3::new(-sd * ca, -sd * sa, cd), p)
}

/// Far-field (u, v, w) [m] of the baseline `b = x2 - x1` (GCRS) for a source in direction `k`:
/// `u = b.east`, `v = b.north`, `w = b.k`. The geometric delay is `-w/c`, so
/// `d(c tau)/d(RA cos Dec) = -u` and `d(c tau)/d(Dec) = -v`.
pub fn uvw(b: Vec3, k: Vec3) -> Vec3 {
    let (e, n, r) = sky_basis(k);
    Vec3::new(b.dot(e), b.dot(n), b.dot(r))
}

/// Partial derivatives of `c * tau` of a near-field delay with respect to a displacement of the
/// target.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DelayPartials {
    /// `d(c tau)/d(xi)` [m/m] for a displacement `xi` of the target in the BCRS.
    pub gradient: Vec3,
    /// `d(c tau)/d(RA cos Dec)` [m/rad]: the target moved east on the sky as seen from the geocentre.
    pub d_ra_cosdec: f64,
    /// `d(c tau)/d(Dec)` [m/rad].
    pub d_dec: f64,
    /// `d(c tau)/d(range)` [m/m].
    pub d_range: f64,
}

/// Near-field Jacobian for position corrections. Angles and range are the spherical coordinates
/// of the vector geocentre (at the arrival at station 1) -> target (at emission); `geocentre` is
/// the Earth's BCRS position at that arrival (`StationEvent::earth.pos`).
///
/// Derivation: displacing the target by `xi` changes leg 1 by `-n1.xi/c / (1 - n1.V0/c)` (the
/// emission epoch shifts), and leg 2 follows with station 2 moving during the change:
/// `c dD = [-n2 + n1 (1 - n2.V0/c)/(1 - n1.V0/c)] . xi / (1 - n2.V2/c)`, `n_i` = unit vector
/// target -> station i; `tau` follows `D` at the rate of station 2's clock. The dependence of
/// the gravitational terms on the target position (1e-8 relative) is neglected.
/// In the far-field limit `d_ra_cosdec -> -u` and `d_dec -> -v` of [`uvw`].
pub fn delay_partials(nf: &NearFieldDelay, geocentre: Vec3) -> DelayPartials {
    let x0 = nf.leg1.emitter.pos;
    let v0 = nf.leg1.emitter.vel / C;
    // n2 - n1 from the small baseline (the difference of two unit vectors is lost in rounding
    // for a distant target): n2 - n1 = B/|D2| - D1 (|D2| - |D1|)/(|D1| |D2|)
    let d1 = nf.leg1.receiver.pos - x0;
    let b = nf.station2.pos - nf.leg1.receiver.pos;
    let d2 = d1 + b;
    let (r1, r2) = (d1.norm(), d2.norm());
    let dn = b / r2 - d1 * (b.dot(d1 * 2.0 + b) / ((r1 + r2) * r1 * r2));
    let n1 = d1 / r1;
    // n1 (1 - n2.v0)/(1 - n1.v0) - n2 = -(dn + n1 (dn.v0)/(1 - n1.v0))
    let gradient = (dn + n1 * (dn.dot(v0) / (1.0 - n1.dot(v0))))
        * (-(1.0 + nf.tt_rate2_m1) / (1.0 - d2.dot(nf.station2.vel) / (r2 * C)));
    let from_gc = x0 - geocentre;
    let (east, north, radial) = sky_basis(from_gc);
    let rho = from_gc.norm();
    DelayPartials {
        gradient,
        d_ra_cosdec: rho * gradient.dot(east),
        d_dec: rho * gradient.dot(north),
        d_range: gradient.dot(radial),
    }
}
