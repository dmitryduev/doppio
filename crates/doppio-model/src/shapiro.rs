//! Relativistic (Shapiro) light-time term of one gravitating body and its time derivatives.
//!
//! Form: Moyer (2000) eq. 8-55,
//! `RLT = (1+gamma) GM/c^3 ln[(r_e + r_r + rho + eps)/(r_e + r_r - rho + eps)]`,
//! with `r_e` the emitter's distance from the body at the emission epoch, `r_r` the receiver's
//! distance from the body at the reception epoch (each end relative to the body at its own
//! epoch) and `rho` the length of the difference of these two body-centered vectors.
//! `eps = (1+gamma) GM/c^2` for the Sun (bending of the path), zero for the other bodies.

use doppio_core::constants::{C, R_EARTH};
use doppio_core::{Body, Ephemeris, Epoch, Result, State, Tdb, Vec3};

use crate::ModelOptions;

/// An end closer than this to a body's center [m] is "at the center" (the geocenter as a station,
/// a planet center as a target): the exterior formula is singular there.
pub(crate) const CENTER: f64 = 1.0;

/// `(1+gamma) GM / c^3` [s].
pub(crate) fn factor(gm: f64, gamma: f64) -> f64 {
    (1.0 + gamma) * gm / (C * C * C)
}

/// `(r_e + r_r + rho, r_e + r_r - rho)`, the second without cancellation:
/// `r_e + r_r - rho = 2 (r_e r_r + re.rr) / (r_e + r_r + rho)`. The naive difference loses all
/// digits for a distant emitter (0 at 1e9 AU in f64).
fn sums(re: Vec3, rr: Vec3) -> (f64, f64) {
    let (a, b) = (re.norm(), rr.norm());
    let sp = a + b + (rr - re).norm();
    (sp, 2.0 * (a * b + re.dot(rr)) / sp)
}

/// One-body relativistic light-time term [s]. `k = (1+gamma) GM/c^3` [s], `eps` [m];
/// `re`, `rr` [m]: emitter and receiver relative to the body, each at its own epoch.
///
/// An end at the body's center: the denominator is replaced by the Earth's equatorial radius.
/// For the Earth this is the convention that makes geocenter-referenced delays close exactly
/// (delay(gc->2) - delay(gc->1) = delay(1->2)); for another body it is an arbitrary constant that
/// cancels in delays. With `legacy_skip` the term is dropped instead (pypride).
pub fn shapiro_delay(k: f64, eps: f64, re: Vec3, rr: Vec3, legacy_skip: bool) -> f64 {
    let (sp, sm) = sums(re, rr);
    if re.norm() < CENTER || rr.norm() < CENTER {
        return if legacy_skip { 0.0 } else { k * ((sp + eps) / R_EARTH).ln() };
    }
    k * ((sp + eps) / (sm + eps)).ln()
}

/// Partial derivatives `(d RLT/d t_e, d RLT/d t_r)` of the one-body term with respect to the
/// emission and reception epochs [s/s]. `ve`, `vr`: velocities of the two ends relative to the
/// body (body velocity at the respective epoch), so that a moving body is handled exactly.
/// Zero for an end at the body's center (the regularized term varies by < 1e-17).
pub fn shapiro_rates(k: f64, eps: f64, re: Vec3, ve: Vec3, rr: Vec3, vr: Vec3) -> (f64, f64) {
    let (a, b) = (re.norm(), rr.norm());
    if a < CENTER || b < CENTER {
        return (0.0, 0.0);
    }
    let d = rr - re;
    let rho = d.norm();
    let (sp, sm) = sums(re, rr);
    // RLT = k ln[(S + rho)/(S - rho)], S = r_e + r_r + eps:  dRLT = 2k (S d(rho) - rho dS)/(S^2 - rho^2)
    let s = a + b + eps;
    let den = (sp + eps) * (sm + eps);
    let (ds_e, ds_r) = (re.dot(ve) / a, rr.dot(vr) / b);
    let (drho_e, drho_r) = (-d.dot(ve) / rho, d.dot(vr) / rho);
    (2.0 * k * (s * drho_e - rho * ds_e) / den, 2.0 * k * (s * drho_r - rho * ds_r) / den)
}

/// pypride's `z_sh` of one body (vintlib.py:17320-17324): the total derivative of RLT assuming
/// `dt_e/dt_r = 1`, with `2GM/c^2` added to the range rates [m/s] instead of the distances [m].
pub(crate) fn legacy_z_sh(k: f64, re: Vec3, ve: Vec3, rr: Vec3, vr: Vec3) -> f64 {
    let (a, b) = (re.norm(), rr.norm());
    if a < CENTER || b < CENTER {
        return 0.0;
    }
    let eps = k * C; // 2GM/c^2 for every body
    let d = rr - re;
    let rho = d.norm();
    let (sp, sm) = sums(re, rr);
    let num = (a + b) * d.dot(vr - ve) / rho - rho * (rr.dot(vr) / b + re.dot(ve) / a + eps);
    -2.0 * k * num / ((sp + eps) * (sm + eps))
}

/// `eps` of Moyer's eq. 8-55: `(1+gamma) GM/c^2` for the Sun, zero otherwise.
pub(crate) fn eps_of(body: Body, k: f64) -> f64 {
    if body == Body::SUN { k * C } else { 0.0 }
}

/// Per-body relativistic light-time terms of one leg [s]: emitter position `emit` at `t_emit`,
/// receiver position `recv` at `t_recv` (BCRS). Every body is evaluated at both epochs.
pub fn shapiro_terms(
    eph: &dyn Ephemeris,
    opts: &ModelOptions,
    emit: Vec3,
    t_emit: Epoch<Tdb>,
    recv: Vec3,
    t_recv: Epoch<Tdb>,
) -> Result<Vec<(Body, f64)>> {
    opts.bodies
        .iter()
        .map(|&b| {
            let k = factor(eph.gm(b)?, opts.gamma);
            let (re, rr) = (emit - eph.state(b, t_emit)?.pos, recv - eph.state(b, t_recv)?.pos);
            Ok((b, shapiro_delay(k, eps_of(b, k), re, rr, opts.legacy_earth_shapiro)))
        })
        .collect()
}

/// Sum of the partials of the relativistic light time of one leg over all bodies:
/// `(d RLT/d t_e, d RLT/d t_r)`, or, for the legacy switch, `(0, -z_sh)`-like terms are handled by
/// the caller through [`legacy_z_sh_sum`].
pub(crate) fn shapiro_rates_sum(
    eph: &dyn Ephemeris,
    opts: &ModelOptions,
    emit: &State,
    t_emit: Epoch<Tdb>,
    recv: &State,
    t_recv: Epoch<Tdb>,
) -> Result<(f64, f64)> {
    let mut sum = (0.0, 0.0);
    for &b in &opts.bodies {
        let k = factor(eph.gm(b)?, opts.gamma);
        let (be, br) = (eph.state(b, t_emit)?, eph.state(b, t_recv)?);
        let (e, r) =
            shapiro_rates(k, eps_of(b, k), emit.pos - be.pos, emit.vel - be.vel, recv.pos - br.pos, recv.vel - br.vel);
        sum = (sum.0 + e, sum.1 + r);
    }
    Ok(sum)
}

/// pypride's `z_sh` summed over the bodies.
pub(crate) fn legacy_z_sh_sum(
    eph: &dyn Ephemeris,
    opts: &ModelOptions,
    emit: &State,
    t_emit: Epoch<Tdb>,
    recv: &State,
    t_recv: Epoch<Tdb>,
) -> Result<f64> {
    let mut z = 0.0;
    for &b in &opts.bodies {
        let k = factor(eph.gm(b)?, opts.gamma);
        let (be, br) = (eph.state(b, t_emit)?, eph.state(b, t_recv)?);
        z += legacy_z_sh(k, emit.pos - be.pos, emit.vel - be.vel, recv.pos - br.pos, recv.vel - br.vel);
    }
    Ok(z)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rates_are_the_derivatives() {
        // two ends moving on straight lines past a body at the origin
        let k = factor(1.327e20, 1.0);
        let eps = k * C;
        let (e0, ve) = (Vec3::new(2.1e11, 3.0e10, -1.0e10), Vec3::new(-2.0e4, 1.1e4, 3.0e3));
        let (r0, vr) = (Vec3::new(-1.0e11, 1.1e11, 2.0e9), Vec3::new(1.5e4, 2.6e4, -1.0e3));
        let f = |te: f64, tr: f64| shapiro_delay(k, eps, e0 + ve * te, r0 + vr * tr, false);
        let h = 1.0e3;
        let (de, dr) = shapiro_rates(k, eps, e0, ve, r0, vr);
        let fd_e = (f(h, 0.0) - f(-h, 0.0)) / (2.0 * h);
        let fd_r = (f(0.0, h) - f(0.0, -h)) / (2.0 * h);
        // RLT ~ 1e-4 s carries 1e-20 s of rounding: 1e-23 s/s on the difference quotient;
        // truncation (h/r)^2 ~ 1e-16 relative of rates ~1e-12
        assert!((de - fd_e).abs() < 1e-19 && (dr - fd_r).abs() < 1e-19, "{de} {fd_e} {dr} {fd_r}");
        assert!(de.abs() > 1e-13 && dr.abs() > 1e-13);
    }

    #[test]
    fn stable_for_a_distant_emitter() {
        // emitter at 1e9 AU: ln[(a + b + rho)/(a + b - rho)] -> ln[2a/(b + k.rr)] with k the
        // unit vector receiver -> emitter
        let k = 1.0;
        let dir = Vec3::new(0.6, 0.0, 0.8);
        let rr = Vec3::new(1.2e11, 0.9e11, -0.2e11);
        let a = 1.5e20;
        let got = shapiro_delay(k, 0.0, dir * a, rr, false);
        let want = (2.0 * a / (rr.norm() + dir.dot(rr))).ln();
        assert!((got - want).abs() < 1e-9, "{got} {want}"); // finite-distance terms are O(b/a) = 1e-9
    }
}
