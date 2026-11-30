//! Foundation shared by every doppio crate: constants, 3-vectors, typed two-part epochs,
//! NAIF body ids and the handful of traits that decouple the physics from its data providers.
//!
//! Conventions (binding for the whole workspace):
//! * SI everywhere: metres, seconds, radians, hertz. No km, no days, no arcsec inside the core.
//! * BCRS quantities are TDB-compatible; GCRS/ITRS station coordinates are TT-compatible (ITRF scale).
//! * A delay is `tau = t2 - t1` (arrival at station 2 minus arrival at station 1), in seconds.
//! * Epochs are two-part and typed by time scale ([`Epoch<Tt>`], [`Epoch<Tdb>`], ...): mixing scales
//!   does not compile.

pub mod constants;
pub mod interp;
pub mod math;
pub mod ramp;
pub mod time;

mod body;
mod error;

pub use body::Body;
pub use error::{Error, Result};
pub use math::{Mat3, Vec3};
pub use ramp::{Ramp, RampSegment};
pub use time::{Epoch, Tai, Tdb, Tt, Ut1, Utc};

/// Position [m] and velocity [m/s] in some frame (documented at the use site).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct State {
    pub pos: Vec3,
    pub vel: Vec3,
}

impl std::ops::Add for State {
    type Output = State;
    fn add(self, o: State) -> State {
        State { pos: self.pos + o.pos, vel: self.vel + o.vel }
    }
}
impl std::ops::Sub for State {
    type Output = State;
    fn sub(self, o: State) -> State {
        State { pos: self.pos - o.pos, vel: self.vel - o.vel }
    }
}

/// ITRS -> GCRS rotation and its time derivative: `r_gcrs = m * r_itrs`,
/// `v_gcrs = dm * r_itrs + m * v_itrs`; `dm` is per SI second of TT [1/s].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rotation {
    pub m: Mat3,
    pub dm: Mat3,
}

/// Solar-system context: barycentric states, GMs and the time ephemeris, all from ONE
/// self-consistent ephemeris (never mix barycentres of different DE versions).
pub trait Ephemeris: Send + Sync {
    /// BCRS state of `body` relative to the solar-system barycentre, ICRF axes, at TDB.
    fn state(&self, body: Body, tdb: Epoch<Tdb>) -> Result<State>;
    /// GM [m^3/s^2], TDB-compatible.
    fn gm(&self, body: Body) -> Result<f64>;
    /// Geocentric TDB - TT [s] (periodic terms, ~1.7 ms amplitude) at the given TT.
    fn tdb_minus_tt(&self, tt: Epoch<Tt>) -> f64;

    /// Geocentric TT -> TDB.
    fn tdb(&self, tt: Epoch<Tt>) -> Epoch<Tdb> {
        tt.to_tdb(self.tdb_minus_tt(tt))
    }
    /// Geocentric TDB -> TT (fixed-point inversion; the rate is ~1.7e-8 so two passes reach 1e-18 s).
    fn tt(&self, tdb: Epoch<Tdb>) -> Epoch<Tt> {
        let guess = tdb.to_tt(self.tdb_minus_tt(tdb.to_tt(0.0)));
        tdb.to_tt(self.tdb_minus_tt(guess))
    }
}

/// Earth orientation as a function of TT (implementations convert to UTC/UT1 internally).
pub trait EarthOrientation: Send + Sync {
    fn rotation(&self, tt: Epoch<Tt>) -> Result<Rotation>;
    /// Polar motion (xp, yp) [rad] without sub-daily terms (as needed by the pole tide).
    fn polar_motion(&self, tt: Epoch<Tt>) -> Result<(f64, f64)>;
}

/// A ground antenna: GCRS state of its reference point at geocentric TT, with all
/// displacements (plate motion, tides, loading) and their rates already applied.
pub trait GroundSite: Send + Sync {
    fn gcrs_state(&self, tt: Epoch<Tt>) -> Result<State>;
}

/// Anything with a BCRS worldline (spacecraft, planet centre, a station lifted to the BCRS).
pub trait Worldline: Send + Sync {
    /// BCRS state relative to the solar-system barycentre at TDB.
    fn state(&self, tdb: Epoch<Tdb>) -> Result<State>;
}
