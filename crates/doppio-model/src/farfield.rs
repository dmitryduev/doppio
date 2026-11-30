//! Far-field VLBI delay: the consensus model of the IERS Conventions (2010), chapter 11,
//! eqs. (11.1)-(11.9), plus the three small terms it omits and the light-time model keeps.
//!
//! Sign and time tag as everywhere in doppio: `tau = t2 - t1` in TT, for the wavefront that
//! reaches station 1 at its clock reading `tt1`; `K` is the unit vector from the barycentre to
//! the source (no aberration, no bending), `b = x2(t1) - x1(t1)` the GCRS baseline.

use doppio_core::constants::{C, R_EARTH};
use doppio_core::{Body, Epoch, Result, State, Tt, Vec3};

use crate::shapiro::{CENTRE, factor};
use crate::terrestrial::{Geocenter, Terrestrial};

/// Plain-data input of the consensus model (what Calc/Solve call the "a priori" quantities).
#[derive(Clone, Debug)]
pub struct FarFieldInput {
    /// Unit vector barycentre -> source (ICRF).
    pub k: Vec3,
    /// GCRS positions of the two stations at the TT of arrival at station 1 [m].
    pub x1: Vec3,
    pub x2: Vec3,
    /// GCRS velocity of station 2 [m/s].
    pub w2: Vec3,
    /// GCRS acceleration of station 2 [m/s^2] (only for the higher-order term; zero disables it).
    pub a2: Vec3,
    /// The Earth at the TDB of arrival at station 1 (`acc` only for the higher-order terms).
    pub earth: Geocenter,
    /// Gravitating bodies: id, GM [m^3/s^2], BCRS state at the TDB of arrival at station 1.
    /// The Earth's entry (if present) switches on eq. (11.5); its state is not used.
    pub bodies: Vec<(Body, f64, State)>,
    /// PPN gamma.
    pub gamma: f64,
    /// pypride `delay_iers`: drop the Earth's term when either station is the geocentre.
    pub legacy_earth_shapiro: bool,
}

/// Far-field delay and its anatomy. `total = consensus + higher_order`,
/// `consensus = geometric + gravitational/(1 + K.(V_E + w2)/c)`.
#[derive(Clone, Debug)]
pub struct FarFieldDelay {
    /// Delay [s, TT]: consensus model plus the higher-order terms.
    pub total: f64,
    /// IERS eq. (11.9) exactly [s].
    pub consensus: f64,
    /// Eq. (11.9) without the gravitational delay [s].
    pub geometric: f64,
    /// Eq. (11.1) / (11.5) per body [s] (before the denominator of eq. 11.9).
    pub gravitational: Vec<(Body, f64)>,
    /// Terms beyond eq. (11.9) that the light-time (near-field) model contains [s], <= 0.1 ps:
    /// station 2's and the Earth's acceleration during the delay, `-(K.(a2 + A_E))(K.b/c)^2/(2c)`;
    /// the Earth's acceleration in the simultaneity term, `+(K.b/c)(A_E.x2)/c^2`; and the c^-4
    /// simultaneity term `-2U (V_E.b)/c^4`. With them the two models agree to < 1e-14 s.
    pub higher_order: f64,
}

/// `|r| + k.r` without cancellation when the source lies behind the body (`k.r -> -|r|`).
fn r_plus_kr(r: Vec3, k: Vec3) -> f64 {
    let (n, kr) = (r.norm(), k.dot(r));
    if kr < 0.0 { k.cross(r).norm2() / (n - kr) } else { n + kr }
}

/// IERS Conventions (2010) consensus delay from plain data.
// ponytail: the second-order solar term (11.14) is not included: < 1 ps beyond ~2 deg from the Sun,
// up to 307 ps at the limb; add it before observing inside the corona. The atmospheric term of
// (11.10) belongs to the pipeline (it needs the tropospheric delays).
pub fn consensus_delay(inp: &FarFieldInput) -> FarFieldDelay {
    let (k, e) = (inp.k, &inp.earth);
    let b = inp.x2 - inp.x1;
    let (kb, c2) = (k.dot(b), C * C);
    let geocentric = inp.x1.norm() < CENTRE || inp.x2.norm() < CENTRE;
    let gravitational: Vec<(Body, f64)> = inp
        .bodies
        .iter()
        .map(|&(body, gm, s)| {
            let f = factor(gm, inp.gamma);
            if body == Body::EARTH {
                // eq. (11.5); a station at the geocentre counts as |x| + K.x = R_EARTH (see shapiro.rs)
                let arg = |x: Vec3| if x.norm() < CENTRE { R_EARTH } else { r_plus_kr(x, k) };
                let t = if inp.legacy_earth_shapiro && geocentric { 0.0 } else { f * (arg(inp.x1) / arg(inp.x2)).ln() };
                return (body, t);
            }
            // eq. (11.2): body at the epoch of closest approach of the ray, never later than t1
            // ponytail: linear extrapolation of the body over the retardation (<= hours); the
            // neglected curvature moves it by < 1e4 m, i.e. < 1e-18 s
            let from_sta = s.pos - (e.pos + inp.x1);
            let dt = (-k.dot(from_sta) / C).min(0.0);
            let rel = (s.pos + s.vel * dt) - e.pos; // body(t_1J) - geocentre(t1)
            let r1 = inp.x1 - rel; // (11.3)
            let r2 = inp.x2 - e.vel * (kb / C) - rel; // (11.4)
            (body, f * (r_plus_kr(r1, k) / r_plus_kr(r2, k)).ln())
        })
        .collect();
    let t_grav: f64 = gravitational.iter().map(|&(_, t)| t).sum();
    let u = e.pot / c2;
    let den = 1.0 + k.dot(e.vel + inp.w2) / C;
    let geometric = (-(kb / C) * (1.0 - (1.0 + inp.gamma) * u - e.vel.norm2() / (2.0 * c2) - e.vel.dot(inp.w2) / c2)
        - e.vel.dot(b) / c2 * (1.0 + k.dot(e.vel) / (2.0 * C)))
        / den;
    let consensus = geometric + t_grav / den;
    let higher_order = (-k.dot(inp.a2 + e.acc) * (kb / C).powi(2) / (2.0 * C) + (kb / C) * e.acc.dot(inp.x2) / c2
        - 2.0 * u * e.vel.dot(b) / c2)
        / den;
    FarFieldDelay { total: consensus + higher_order, consensus, geometric, gravitational, higher_order }
}

/// Far-field delay between two stations for a source in direction `k` (unit vector barycentre ->
/// source), wavefront arriving at station 1 at its clock reading `tt1` (TT).
pub fn far_field_delay(k: Vec3, sta1: &Terrestrial, sta2: &Terrestrial, tt1: Epoch<Tt>) -> Result<FarFieldDelay> {
    let (eph, opts) = (sta1.eph, sta1.opts);
    let e1 = sta1.at_tt(tt1)?;
    let s2 = sta2.site.gcrs_state(tt1)?;
    // station 2's acceleration from its velocity (h = 1 s: truncation 1e-10, rounding 1e-13 m/s^2)
    let a2 = (sta2.site.gcrs_state(tt1 + 1.0)?.vel - sta2.site.gcrs_state(tt1 - 1.0)?.vel) / 2.0;
    let bodies = opts.bodies.iter().map(|&b| Ok((b, eph.gm(b)?, eph.state(b, e1.tdb)?))).collect::<Result<_>>()?;
    Ok(consensus_delay(&FarFieldInput {
        k,
        x1: e1.gcrs.pos,
        x2: s2.pos,
        w2: s2.vel,
        a2,
        earth: e1.earth,
        bodies,
        gamma: opts.gamma,
        legacy_earth_shapiro: opts.legacy_earth_shapiro,
    }))
}
