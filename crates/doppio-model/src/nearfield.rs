//! Near-field VLBI delay: the wavefront of a source at finite distance.
//!
//! Primary model ([`near_field_delay`]): two down-leg light-time solutions that share ONE emission
//! event. The wavefront arrives at station 1 when its clock reads `tt1`; leg 1 gives the emission
//! epoch `t0`; leg 2 is solved for the arrival at station 2, and the delay is the difference of
//! the two TT clock readings. Gravity enters only through the relativistic light-time terms of
//! the two legs; nothing is added outside the light-time equation.
//!
//! Numerics: the unknown is the TDB interval `D = t2 - t1` (not an absolute epoch), and
//! `|X2 - X0| - |X1 - X0| = B.(2 D1 + B)/(|D1 + B| + |D1|)` with the small BCRS baseline
//! `B = [X_E(t2) - X_E(t1)] + (offset_2 - offset_1)`, the Earth's displacement coming from its
//! velocity. Nothing is obtained by subtracting 1e11-m coordinates or 700-s light times, so the
//! round-off is ~1e-17 s for deep-space targets.
//!
//! Cross-check model ([`sekido_fukushima_delay`]): the closed form of Sekido & Fukushima (2006).

use doppio_core::constants::C;
use doppio_core::{Body, Epoch, Error, Result, State, Tt, Vec3, Worldline};

use crate::lighttime::{LightTime, solve_emission};
use crate::shapiro::{factor, shapiro_delay, shapiro_terms};
use crate::terrestrial::{Terrestrial, geocenter, lift};

const MAX_ITER: usize = 10;
/// Convergence of the Newton iteration on the TDB delay [s] (the rounding floor is ~1e-17 s).
const TOL: f64 = 1e-16;

/// Near-field delay and its anatomy. `total = tdb_delay + time_scales (+ legacy_double_shapiro)`,
/// `tdb_delay = geometric + sum(shapiro)`.
#[derive(Clone, Debug)]
pub struct NearFieldDelay {
    /// Delay [s]: station-2 TT clock reading minus station-1 TT clock reading for the same wavefront.
    pub total: f64,
    /// `t2 - t1` in TDB [s].
    pub tdb_delay: f64,
    /// `(|X2 - X0| - |X1 - X0|)/c` [s].
    pub geometric: f64,
    /// Per body: relativistic light-time term of leg 2 minus that of leg 1 [s].
    pub shapiro: Vec<(Body, f64)>,
    /// TDB interval -> TT interval at the two stations (rate and simultaneity terms) [s].
    pub time_scales: f64,
    /// The spurious `T_g_21` term added by `ModelOptions::legacy_double_shapiro` [s] (0 by default).
    pub legacy_double_shapiro: f64,
    /// Leg 1: target (emission) -> station 1.
    pub leg1: LightTime,
    /// BCRS state of station 2 at the arrival of the wavefront.
    pub station2: State,
    /// `dTT/dTDB - 1` of station 2 at that event.
    pub tt_rate2_m1: f64,
}

/// Primary near-field delay [s] for the wavefront that reaches station 1 at its clock reading
/// `tt1` (TT). Both stations must share one ephemeris and one set of options.
pub fn near_field_delay(
    target: &dyn Worldline,
    sta1: &Terrestrial,
    sta2: &Terrestrial,
    tt1: Epoch<Tt>,
) -> Result<NearFieldDelay> {
    let (eph, opts) = (sta1.eph, sta1.opts);
    let e1 = sta1.at_tt(tt1)?;
    let x1 = e1.state();
    let leg1 = solve_emission(target, x1, e1.tdb, eph, opts)?;
    let x0 = leg1.emitter.pos;
    // emitter -> station 1, the Earth-sized parts subtracted first
    // ponytail: x0 comes from a `Worldline` in f64 barycentric metres (3e-5 m granularity), which
    // enters the delay scaled by baseline/distance: 1e-17 s in deep space, 5e-16 s at the Moon,
    // 3e-14 s at GNSS altitude. Earth orbiters need a geocentric worldline interface in doppio-core.
    let d1 = (e1.earth.pos - x0) + e1.offset;
    let rlt1 = leg1.relativistic();

    let mut delta = 0.0; // t2 - t1 [s, TDB]
    for _ in 0..MAX_ITER {
        let g2 = geocenter(eph, opts, e1.tdb + delta)?;
        // TT elapsed at the geocentre over [t1, t2] (trapezoid on the rate, error 1e-20 s)
        let dtt_gc = delta * (1.0 + 0.5 * (e1.earth.tt_rate_m1() + g2.tt_rate_m1()));
        // station 2's clock: tau = dtt_gc + d1 - d2(tau), d = simultaneity terms
        let (tau, s2, l2) = if opts.legacy_no_simultaneity {
            // pypride: station 2 at the GCRS epoch of station 1 (plus the elapsed time)
            let s2 = sta2.site.gcrs_state(tt1 + dtt_gc)?;
            let l2 = lift(&g2, &s2);
            (dtt_gc + e1.simult - l2.simult, s2, l2)
        } else {
            let guess = sta2.site.gcrs_state(tt1 + (dtt_gc + e1.simult))?;
            let d2 = lift(&g2, &guess).simult / (1.0 + g2.vel.dot(guess.vel) / (C * C));
            let s2 = sta2.site.gcrs_state(tt1 + (dtt_gc + e1.simult - d2))?;
            let l2 = lift(&g2, &s2);
            (dtt_gc + e1.simult - l2.simult, s2, l2)
        };
        // BCRS baseline; Earth displacement from velocities
        // ponytail: trapezoid, error J D^3/12 = 1e-15 m at D = 21 ms; Simpson if delays ever reach seconds
        let b = (e1.earth.vel + g2.vel) * (0.5 * delta) + (l2.offset - e1.offset);
        let d2 = d1 + b;
        let geometric = b.dot(d1 * 2.0 + b) / (d2.norm() + d1.norm()) / C;
        let station2 = State { pos: x1.pos + b, vel: g2.vel + l2.vel_offset };
        // each term carries ~1e-20 s of rounding, so the difference of the two legs is safe
        let sh2 = shapiro_terms(eph, opts, x0, leg1.t_emit, station2.pos, e1.tdb + delta)?;
        let rlt2: f64 = sh2.iter().map(|&(_, x)| x).sum();
        let step = (delta - geometric - (rlt2 - rlt1)) / (1.0 - d2.dot(station2.vel) / (d2.norm() * C));
        delta -= step;
        if step.abs() > TOL {
            continue;
        }
        let tau = tau - step * (1.0 + l2.rate_m1);
        let shapiro: Vec<(Body, f64)> =
            sh2.iter().zip(&leg1.shapiro).map(|(&(b, x2), &(_, x1))| (b, x2 - x1)).collect();
        let legacy_double_shapiro = if opts.legacy_double_shapiro {
            // T_g_21 of vintlib.py:16896-16911: both legs again, without the Earth and without eps,
            // scaled like the TDB delay in the legacy TDB -> TT conversion (16923)
            let mut t_g21 = 0.0;
            for &body in opts.bodies.iter().filter(|&&b| b != Body::EARTH) {
                let k = factor(eph.gm(body)?, opts.gamma);
                let re = x0 - eph.state(body, leg1.t_emit)?.pos;
                let r1 = x1.pos - eph.state(body, e1.tdb)?.pos;
                let r2 = station2.pos - eph.state(body, e1.tdb + delta)?.pos;
                t_g21 += shapiro_delay(k, 0.0, re, r2, true) - shapiro_delay(k, 0.0, re, r1, true);
            }
            t_g21 * (1.0 + e1.earth.tt_rate_m1() - e1.earth.vel.dot(s2.vel) / (C * C))
        } else {
            0.0
        };
        return Ok(NearFieldDelay {
            total: tau + legacy_double_shapiro,
            tdb_delay: delta,
            geometric,
            shapiro,
            time_scales: tau - delta,
            legacy_double_shapiro,
            leg1,
            station2,
            tt_rate2_m1: l2.rate_m1,
        });
    }
    Err(Error::Convergence(format!("near-field delay not converged after {MAX_ITER} iterations (last {delta} s)")))
}

/// Cross-check near-field delay [s]: the closed form of Sekido & Fukushima (2006, J. Geod. 80,
/// 137), ported from the verified pypride `delay_nf_fukushima` (vintlib.py:16960-17131), with the
/// gravitational term taken over all bodies (the Earth included, same conventions as the primary
/// model; pypride excluded the Earth). Same time tag and sign as [`near_field_delay`]. pypride is the
/// predecessor of doppio by the same author (`REFERENCES.md` at the root of the repository).
/// Accuracy: ~0.1 ps for targets from GNSS altitude outwards.
pub fn sekido_fukushima_delay(
    target: &dyn Worldline,
    sta1: &Terrestrial,
    sta2: &Terrestrial,
    tt1: Epoch<Tt>,
) -> Result<f64> {
    let (eph, opts) = (sta1.eph, sta1.opts);
    let e1 = sta1.at_tt(tt1)?;
    let g = e1.earth;
    let leg1 = solve_emission(target, e1.state(), e1.tdb, eph, opts)?;
    // both stations at the same GCRS epoch (the formula carries the simultaneity terms itself)
    let s2 = sta2.site.gcrs_state(tt1)?;
    let l2 = lift(&g, &s2);
    let from_gc = leg1.emitter.pos - g.pos; // geocentre(t1) -> source(t0)
    let (r01, r02) = (from_gc - e1.offset, from_gc - l2.offset);
    let k: Vec3 = (r01 + r02) / (r01.norm() + r02.norm()); // pseudo source vector
    let r2h = r02.unit();
    let b = s2.pos - e1.gcrs.pos;
    let (ve, w2, v2) = (g.vel, s2.vel, g.vel + l2.vel_offset);
    let h = k.dot(b) / (2.0 * r02.norm()) * (v2 / C).cross(r2h).norm2();
    // gravitational delay difference of the two legs, station 2 at t1
    let x2 = g.pos + l2.offset;
    let mut t_g21 = 0.0;
    for &(body, rlt1) in &leg1.shapiro {
        if opts.legacy_earth_shapiro && body == Body::EARTH {
            continue;
        }
        let kf = factor(eph.gm(body)?, opts.gamma);
        let re = leg1.emitter.pos - eph.state(body, leg1.t_emit)?.pos;
        let rr = x2 - eph.state(body, e1.tdb)?.pos;
        t_g21 += shapiro_delay(kf, crate::shapiro::eps_of(body, kf), re, rr, false) - rlt1;
    }
    let (c2, u) = (C * C, g.pot);
    let r2v = r2h.dot(v2) / C;
    Ok((-(1.0 - 2.0 * u / c2 - (ve.norm2() + 2.0 * ve.dot(w2)) / (2.0 * c2)) * k.dot(b) / C
        - ve.dot(b) / c2 * (1.0 + r2v - (ve + w2 * 2.0).dot(k) / (2.0 * C))
        + t_g21)
        / ((1.0 + r2v) * (1.0 + h)))
}
