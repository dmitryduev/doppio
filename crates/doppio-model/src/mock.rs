//! Analytic mock providers for tests (this crate's and downstream crates'): bodies on circular
//! orbits, a time ephemeris that is the exact integral of the 1PN rate of the same bodies, and
//! stations on a uniformly rotating spherical Earth. Everything is a closed form of a handful of
//! f64 parameters, so `tools/oracle/model_*.py` reproduces the same scenario in 40-digit arithmetic.

use doppio_core::constants::{AU, C, DAY, L_C};
use doppio_core::time::Scale;
use doppio_core::{Body, Ephemeris, Epoch, Error, GroundSite, Result, State, Tdb, Tt, Vec3, Worldline};

use crate::quad::gauss_legendre;

/// Seconds from `t0` to `t`, safe for the absurd epochs of far-field limit tests.
fn secs<S: Scale>(t: Epoch<S>, t0: Epoch<S>) -> f64 {
    (t.day() as f64 - t0.day() as f64) * DAY + (t.sec() - t0.sec())
}

/// A body on a circle of `radius` [m] about its parent (or the SSB), angular rate `rate` [rad/s],
/// phase `phase` [rad] at the reference epoch, in a plane of inclination `incl` [rad] to the ICRF
/// equator with ascending node at longitude `node` [rad].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MockBody {
    pub body: Body,
    pub gm: f64,
    pub parent: Option<Body>,
    pub radius: f64,
    pub rate: f64,
    pub phase: f64,
    pub incl: f64,
    pub node: f64,
}

impl MockBody {
    /// State relative to the parent, `dt` seconds after the reference epoch.
    fn relative(&self, dt: f64) -> State {
        let (s, c) = (self.phase + self.rate * dt).sin_cos();
        let (sn, cn) = self.node.sin_cos();
        let (si, ci) = self.incl.sin_cos();
        let (e1, e2) = (Vec3::new(cn, sn, 0.0), Vec3::new(-ci * sn, ci * cn, si));
        State { pos: (e1 * c + e2 * s) * self.radius, vel: (e2 * c - e1 * s) * (self.radius * self.rate) }
    }
}

/// Analytic solar system. `TDB - TT` at the geocentre is `p0` at the reference epoch plus the
/// integral of `[(V_E^2/2 + U_E)/c^2 - L_C]/(1 - L_C)` (U_E from all bodies with GM > 0 but the
/// Earth), i.e. exactly consistent with the states at 1PN.
#[derive(Clone, Debug)]
pub struct MockEphemeris {
    pub bodies: Vec<MockBody>,
    /// Reference epoch of the phases and of `p0`.
    pub epoch: Epoch<Tdb>,
    /// Geocentric TDB - TT at `epoch` [s].
    pub p0: f64,
    gl: Vec<(f64, f64)>,
}

impl MockEphemeris {
    pub fn new(bodies: Vec<MockBody>, epoch: Epoch<Tdb>, p0: f64) -> Self {
        MockEphemeris { bodies, epoch, p0, gl: gauss_legendre(16) }
    }

    /// A solar system resembling the real one on 2013-12-29 (GR035, Mars Express): Sun on a small
    /// circle about the SSB, Venus, Earth (0.983 AU), Mars (1.66 AU, 1.39 AU from the Earth at
    /// 87 deg elongation), Jupiter, the Moon about the Earth, and two massless spacecraft:
    /// `Body::MEX` (7-h circular orbit about Mars) and `Body::VEX` (24-h orbit about Venus).
    /// `psi_mars`, `psi_venus`: Earth-Sun-planet angles at the epoch [rad].
    pub fn solar_system(epoch: Epoch<Tdb>, r_earth: f64, psi_mars: f64, psi_venus: f64) -> Self {
        let gm_sun = 1.327_124_400_41e20;
        let incl = 0.409_092_6; // obliquity: the orbits lie in the ecliptic
        let planet = |body, gm, a: f64, phase| MockBody {
            body,
            gm,
            parent: None,
            radius: a,
            rate: (gm_sun / (a * a * a)).sqrt(),
            phase,
            incl,
            node: 0.0,
        };
        let moon_of = |body, gm, parent, radius: f64, gm_parent: f64, phase, incl| MockBody {
            body,
            gm,
            parent: Some(parent),
            radius,
            rate: (gm_parent / (radius * radius * radius)).sqrt(),
            phase,
            incl,
            node: 0.3,
        };
        let earth_phase = 1.7;
        let bodies = vec![
            MockBody { rate: 1.678e-8, ..planet(Body::SUN, gm_sun, 7.0e8, 4.0) },
            planet(Body::VENUS_BARYCENTER, 3.248_585_9e14, 0.7233 * AU, earth_phase + psi_venus),
            planet(Body::EARTH, 3.986_004_356e14, r_earth, earth_phase),
            planet(Body::MARS_BARYCENTER, 4.282_837_5e13, 1.66 * AU, earth_phase + psi_mars),
            planet(Body::JUPITER_BARYCENTER, 1.267_127_64e17, 5.2 * AU, 0.6),
            moon_of(Body::MOON, 4.902_800e12, Body::EARTH, 3.844e8, 4.035e14, 2.2, 0.45),
            moon_of(Body::MEX, 0.0, Body::MARS_BARYCENTER, 8.84e6, 4.282_837_5e13, 0.9, 1.3),
            moon_of(Body::VEX, 0.0, Body::VENUS_BARYCENTER, 3.95e7, 3.248_585_9e14, 5.1, 1.5),
        ];
        MockEphemeris::new(bodies, epoch, -1.3e-4)
    }

    /// The gravitating bodies (GM > 0): what `ModelOptions::bodies` must be for this ephemeris.
    pub fn gravitating(&self) -> Vec<Body> {
        self.bodies.iter().filter(|b| b.gm > 0.0).map(|b| b.body).collect()
    }

    fn body(&self, body: Body) -> Result<&MockBody> {
        self.bodies
            .iter()
            .find(|b| b.body == body)
            .ok_or_else(|| Error::Missing(format!("{body} in the mock ephemeris")))
    }

    fn state_at(&self, body: Body, dt: f64) -> Result<State> {
        let b = self.body(body)?;
        let s = b.relative(dt);
        Ok(match b.parent {
            Some(p) => {
                let ps = self.state_at(p, dt)?;
                State { pos: ps.pos + s.pos, vel: ps.vel + s.vel }
            }
            None => s,
        })
    }

    /// d(TDB - TT)/dTDB at the geocentre, `dt` seconds after the reference epoch.
    fn p_rate(&self, dt: f64) -> f64 {
        let e = self.state_at(Body::EARTH, dt).expect("the mock ephemeris needs the Earth");
        let mut pot = 0.0;
        for b in self.bodies.iter().filter(|b| b.gm > 0.0 && b.body != Body::EARTH) {
            pot += b.gm / (self.state_at(b.body, dt).expect("parent chain").pos - e.pos).norm();
        }
        ((0.5 * e.vel.norm2() + pot) / (C * C) - L_C) / (1.0 - L_C)
    }

    /// Geocentric TDB - TT as a function of TDB: 16-point Gauss-Legendre over [epoch, tdb] (the
    /// integrand varies over months, so this is exact to rounding for spans of days).
    fn p_of_tdb(&self, dt: f64) -> f64 {
        let h = 0.5 * dt;
        self.p0 + h * self.gl.iter().map(|&(x, w)| w * self.p_rate(h * (1.0 + x))).sum::<f64>()
    }
}

impl Ephemeris for MockEphemeris {
    fn state(&self, body: Body, tdb: Epoch<Tdb>) -> Result<State> {
        self.state_at(body, secs(tdb, self.epoch))
    }
    fn gm(&self, body: Body) -> Result<f64> {
        Ok(self.body(body)?.gm)
    }
    fn tdb_minus_tt(&self, tt: Epoch<Tt>) -> f64 {
        // TDB = TT + P(TDB): two passes reach 1e-19 s (the rate is 1e-8 at most)
        let dt = secs(tt, Epoch::<Tt>::new(self.epoch.day(), self.epoch.sec()));
        let p = self.p_of_tdb(dt);
        self.p_of_tdb(dt + p)
    }
}

/// A station on a spherical Earth rotating uniformly about the GCRS z axis.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MockSite {
    /// Geocentric distance [m].
    pub radius: f64,
    /// Geocentric latitude [rad].
    pub lat: f64,
    /// Right ascension of the station at `epoch` [rad].
    pub lon: f64,
    /// Rotation rate [rad per TT second].
    pub omega: f64,
    pub epoch: Epoch<Tt>,
}

impl GroundSite for MockSite {
    fn gcrs_state(&self, tt: Epoch<Tt>) -> Result<State> {
        let (s, c) = (self.lon + self.omega * secs(tt, self.epoch)).sin_cos();
        let (sl, cl) = self.lat.sin_cos();
        Ok(State {
            pos: Vec3::new(cl * c, cl * s, sl) * self.radius,
            vel: Vec3::new(-cl * s, cl * c, 0.0) * (self.radius * self.omega),
        })
    }
}

/// A point at rest in the BCRS (a source "at infinity" placed at a finite distance).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MockFixed(pub Vec3);

impl Worldline for MockFixed {
    fn state(&self, _tdb: Epoch<Tdb>) -> Result<State> {
        Ok(State { pos: self.0, vel: Vec3::ZERO })
    }
}
