//! Pointing: where a station sees a target, as unit vectors on the ICRF axes (GCRS orientation).
//!
//! * astrometric: the light-time corrected direction station(t_r) -> target(t_e), as in a star
//!   catalogue;
//! * apparent: the same after stellar aberration by the station's BCRS velocity (annual + diurnal).
//!
//! Az/el and refraction live in `doppio-station`.
// ponytail: no gravitational light deflection (4 mas at 90 deg from the Sun, 1.75" at the limb):
// irrelevant for pointing a dish; add it if this is ever used for astrometry.

use doppio_core::constants::C;
use doppio_core::{Epoch, Result, Tt, Vec3, Worldline};

use crate::lighttime::{LightTime, solve_emission};
use crate::terrestrial::Terrestrial;

/// A direction seen from a station at one reception event.
#[derive(Clone, Debug)]
pub struct Pointing {
    /// Astrometric (light-time corrected) unit vector station -> target.
    pub astrometric: Vec3,
    /// Apparent unit vector (astrometric + aberration by the station's BCRS velocity).
    pub apparent: Vec3,
    /// The down-leg light-time solution (`None` for a far-field source).
    pub leg: Option<LightTime>,
}

impl Pointing {
    /// Astrometric (right ascension in [0, 2pi), declination) [rad].
    pub fn astrometric_radec(&self) -> (f64, f64) {
        self.astrometric.to_lon_lat()
    }
    /// Apparent (right ascension, declination) on the GCRS axes [rad].
    pub fn apparent_radec(&self) -> (f64, f64) {
        self.apparent.to_lon_lat()
    }
}

/// Relativistic stellar aberration: the unit vector `p` towards a source for an observer at rest
/// becomes this for an observer moving with velocity `v` [m/s] in the same frame.
pub fn aberrate(p: Vec3, v: Vec3) -> Vec3 {
    let beta = v / C;
    let pb = p.dot(beta);
    let inv_gamma = (1.0 - beta.norm2()).sqrt();
    ((p * inv_gamma + beta * (1.0 + pb / (1.0 + inv_gamma))) / (1.0 + pb)).unit()
}

/// Direction of a target with a BCRS worldline as seen from `station` when its clock reads `tt`.
pub fn point_at(target: &dyn Worldline, station: &Terrestrial, tt: Epoch<Tt>) -> Result<Pointing> {
    let ev = station.at_tt(tt)?;
    let rx = ev.state();
    let leg = solve_emission(target, rx, ev.tdb, station.eph, station.opts)?;
    // subtract the Earth-sized parts first (matters for Earth orbiters)
    let astrometric = ((leg.emitter.pos - ev.earth.pos) - ev.offset).unit();
    Ok(Pointing { astrometric, apparent: aberrate(astrometric, rx.vel), leg: Some(leg) })
}

/// Direction of a far-field source (`k`: unit vector barycentre -> source) as seen from `station`
/// when its clock reads `tt`.
pub fn point_at_source(k: Vec3, station: &Terrestrial, tt: Epoch<Tt>) -> Result<Pointing> {
    let rx = station.at_tt(tt)?.state();
    Ok(Pointing { astrometric: k, apparent: aberrate(k, rx.vel), leg: None })
}
