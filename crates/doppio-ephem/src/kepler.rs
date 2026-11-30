//! Two-body (Keplerian) orbit about a centre body: for offline demos and tests.

use std::sync::Arc;

use doppio_core::{Body, Ephemeris, Epoch, Error, Mat3, Result, State, Tdb, Vec3, Worldline};

/// Classical elements of an elliptic orbit (ICRF axes): semi-major axis (m), eccentricity,
/// inclination, longitude of the ascending node, argument of pericentre, mean anomaly at epoch (rad).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KeplerElements {
    pub a: f64,
    pub e: f64,
    pub i: f64,
    pub raan: f64,
    pub argp: f64,
    pub mean_anomaly: f64,
}

/// A conic orbit about `center` defined by a state at `epoch` and the gravitational parameter
/// `mu` [m^3/s^2], propagated analytically (universal variables: ellipses and hyperbolae alike).
pub struct KeplerOrbit {
    pub center: Body,
    pub mu: f64,
    /// Epoch (TDB) of `state0`.
    pub epoch: Epoch<Tdb>,
    /// State relative to `center` at `epoch`, ICRF axes [m, m/s].
    pub state0: State,
    eph: Arc<dyn Ephemeris>,
}

impl KeplerOrbit {
    /// From a state vector relative to `center` at `epoch`; `eph` supplies the centre's barycentric
    /// state for the [`Worldline`] (an empty [`crate::Kernels`] is enough for `Body::SSB`).
    pub fn from_state(
        center: Body,
        mu: f64,
        epoch: Epoch<Tdb>,
        state0: State,
        eph: Arc<dyn Ephemeris>,
    ) -> Result<Self> {
        if mu.is_nan() || mu <= 0.0 || state0.pos.norm2() == 0.0 {
            return Err(Error::Other("Kepler orbit needs mu > 0 and a non-zero position".into()));
        }
        Ok(KeplerOrbit { center, mu, epoch, state0, eph })
    }

    /// From classical elements at `epoch` (elliptic orbits only).
    // ponytail: no hyperbolic/parabolic elements; build those with `from_state`.
    pub fn from_elements(
        center: Body,
        mu: f64,
        epoch: Epoch<Tdb>,
        el: KeplerElements,
        eph: Arc<dyn Ephemeris>,
    ) -> Result<Self> {
        if !(el.a > 0.0 && (0.0..1.0).contains(&el.e)) {
            return Err(Error::Other(format!(
                "elliptic elements need a > 0 and 0 <= e < 1 (a = {}, e = {})",
                el.a, el.e
            )));
        }
        // Kepler's equation E - e sin E = M by Newton (quadratic convergence for e < 1 from E = M + e sin M)
        let m = el.mean_anomaly;
        let mut ea = m + el.e * m.sin();
        for _ in 0..50 {
            let d = (ea - el.e * ea.sin() - m) / (1.0 - el.e * ea.cos());
            ea -= d;
            if d.abs() < 1e-15 * ea.abs().max(1.0) {
                break;
            }
        }
        let (se, ce) = ea.sin_cos();
        let b = (1.0 - el.e * el.e).sqrt();
        let r = el.a * (1.0 - el.e * ce);
        let n_a = (mu * el.a).sqrt() / r; // a * dE/dt
        let perifocal_to_icrf = Mat3::rot_z(-el.raan) * Mat3::rot_x(-el.i) * Mat3::rot_z(-el.argp);
        let state0 = State {
            pos: perifocal_to_icrf * Vec3::new(el.a * (ce - el.e), el.a * b * se, 0.0),
            vel: perifocal_to_icrf * Vec3::new(-n_a * se, n_a * b * ce, 0.0),
        };
        Self::from_state(center, mu, epoch, state0, eph)
    }

    /// State relative to `center` at `tdb`, ICRF axes [m, m/s].
    pub fn relative_state(&self, tdb: Epoch<Tdb>) -> Result<State> {
        propagate(self.mu, self.state0, tdb - self.epoch)
    }
}

impl Worldline for KeplerOrbit {
    fn state(&self, tdb: Epoch<Tdb>) -> Result<State> {
        let rel = self.relative_state(tdb)?;
        let c = self.eph.state(self.center, tdb)?;
        Ok(State { pos: c.pos + rel.pos, vel: c.vel + rel.vel })
    }
}

/// Stumpff functions C(z) = (1 - cos sqrt z)/z and S(z) = (sqrt z - sin sqrt z)/z^1.5, continued to z <= 0.
fn stumpff(z: f64) -> (f64, f64) {
    if z.abs() < 1e-2 {
        // series: the closed forms cancel near z = 0 (truncation < 3e-15 here)
        (
            0.5 - z / 24.0 + z * z / 720.0 - z * z * z / 40_320.0,
            1.0 / 6.0 - z / 120.0 + z * z / 5_040.0 - z * z * z / 362_880.0,
        )
    } else if z > 0.0 {
        let s = z.sqrt();
        ((1.0 - s.cos()) / z, (s - s.sin()) / (z * s))
    } else {
        let s = (-z).sqrt();
        ((s.cosh() - 1.0) / -z, (s.sinh() - s) / (-z * s))
    }
}

/// Two-body propagation of `s0` (relative to a mass of gravitational parameter `mu` [m^3/s^2])
/// over `dt` seconds, forward or back, with the universal-variable formulation (Lagrange f and g
/// functions; Bate, Mueller & White 1971, ch. 4).
pub fn propagate(mu: f64, s0: State, dt: f64) -> Result<State> {
    let r0 = s0.pos.norm();
    let sqrt_mu = mu.sqrt();
    let sigma0 = s0.pos.dot(s0.vel) / sqrt_mu;
    let alpha = 2.0 / r0 - s0.vel.norm2() / mu; // 1/a: > 0 ellipse, < 0 hyperbola
    // Universal Kepler equation F(chi) = sqrt(mu) dt, with dF/dchi = r > 0: Newton from the
    // circular-orbit guess (ellipse) or the asymptotic guess (hyperbola; Vallado 2013, alg. 8).
    let mut chi = if alpha > 0.0 {
        sqrt_mu * dt * alpha
    } else if alpha < 0.0 && dt != 0.0 {
        let a = 1.0 / alpha;
        let sign = dt.signum();
        sign * (-a).sqrt()
            * ((-2.0 * mu * alpha * dt) / (s0.pos.dot(s0.vel) + sign * (-mu * a).sqrt() * (1.0 - r0 * alpha))).ln()
    } else {
        sqrt_mu * dt / r0
    };
    let mut converged = false;
    for _ in 0..100 {
        let z = alpha * chi * chi;
        let (c, s) = stumpff(z);
        let f = sigma0 * chi * chi * c + (1.0 - alpha * r0) * chi * chi * chi * s + r0 * chi - sqrt_mu * dt;
        let df = sigma0 * chi * (1.0 - z * s) + (1.0 - alpha * r0) * chi * chi * c + r0;
        let step = f / df;
        chi -= step;
        if converged {
            // Lagrange coefficients
            let z = alpha * chi * chi;
            let (c, s) = stumpff(z);
            let f = 1.0 - chi * chi / r0 * c;
            let g = dt - chi * chi * chi * s / sqrt_mu;
            let pos = s0.pos * f + s0.vel * g;
            let r = pos.norm();
            let fdot = sqrt_mu / (r * r0) * (z * s - 1.0) * chi;
            let gdot = 1.0 - chi * chi / r * c;
            return Ok(State { pos, vel: s0.pos * fdot + s0.vel * gdot });
        }
        // quadratic convergence: once a step is below 1e-9 of chi, one more lands on the rounding floor
        converged = step.abs() <= 1e-9 * chi.abs().max(f64::MIN_POSITIVE);
    }
    Err(Error::Convergence(format!("universal Kepler equation (dt = {dt} s)")))
}
