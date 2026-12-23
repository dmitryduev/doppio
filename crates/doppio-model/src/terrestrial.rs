//! A ground station lifted to the BCRS: the relativistic GCRS <-> BCRS event transformation.
//!
//! A station event is (clock reading TT, GCRS position `r(TT)`), TT-compatible. With the Earth's
//! BCRS state `X_E, V_E, A_E` and the external potential `U_E` at the geocenter (all at the
//! event's TDB `t`), the TDB-compatible BCRS event is
//!
//! ```text
//! t = TT + P(TT + d) + d,     d = (V_E . r / c^2) (1 + 2 U_E / c^2)
//! X = X_E(t) + r (1 - U_E/c^2 - L_C) - (V_E . r) V_E / (2 c^2)
//! ```
//!
//! `P` is the geocentric TDB - TT of the ephemeris and `d` the relativity-of-simultaneity term:
//! the geocentric clock that is BCRS-simultaneous with the station event reads `TT + d`. (The
//! `2U/c^2` factor is the position-dependent c^-4 term of IAU 2000 B1.5 written in TT/TDB-compatible
//! quantities; it is 4e-14 s for a ground station.) Velocities and the clock rate `dTT/dTDB` are
//! the exact time derivatives of these two relations.

use doppio_core::constants::{C, L_C};
use doppio_core::{Body, Ephemeris, Epoch, GroundSite, Result, State, Tdb, Tt, Vec3, Worldline};

use crate::ModelOptions;
use crate::clock::Clock;

/// The Earth at a BCRS epoch: everything the GCRS <-> BCRS transformation needs.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Geocenter {
    /// BCRS position of the geocenter [m].
    pub pos: Vec3,
    /// BCRS velocity [m/s].
    pub vel: Vec3,
    /// BCRS acceleration [m/s^2]: the time derivative of the ephemeris velocity itself (central
    /// difference over +-60 s, good to 1e-12 m/s^2), not a Newtonian point-mass model, so that the
    /// clock rate is the exact derivative of the time transformation whatever the ephemeris.
    pub acc: Vec3,
    /// External potential `U_E = sum GM_b / |X_E - X_b|` over all bodies but the Earth [m^2/s^2].
    pub pot: f64,
    /// d(`pot`)/dTDB [m^2/s^3].
    pub pot_rate: f64,
}

impl Geocenter {
    /// `dTT/dTDB - 1` of a clock at the geocenter: `(L_C - (V_E^2/2 + U_E)/c^2) / (1 - L_C)`.
    /// Equals `-d(TDB-TT)/dTDB` of a time ephemeris consistent with the planetary ephemeris.
    pub fn tt_rate_m1(&self) -> f64 {
        (L_C - (0.5 * self.vel.norm2() + self.pot) / (C * C)) / (1.0 - L_C)
    }
}

/// Earth state, acceleration and external potential at TDB, from ONE ephemeris.
pub fn geocenter(eph: &dyn Ephemeris, opts: &ModelOptions, tdb: Epoch<Tdb>) -> Result<Geocenter> {
    const H: f64 = 60.0; // truncation 1e-13 m/s^2, rounding of a 30 km/s velocity 3e-14 m/s^2
    let e = eph.state(Body::EARTH, tdb)?;
    let acc = (eph.state(Body::EARTH, tdb + H)?.vel - eph.state(Body::EARTH, tdb - H)?.vel) / (2.0 * H);
    let (mut pot, mut pot_rate) = (0.0, 0.0);
    for &b in opts.bodies.iter().filter(|&&b| b != Body::EARTH) {
        let (s, gm) = (eph.state(b, tdb)?, eph.gm(b)?);
        let d = s.pos - e.pos;
        let r = d.norm();
        pot += gm / r;
        pot_rate -= gm * d.dot(s.vel - e.vel) / (r * r * r);
    }
    Ok(Geocenter { pos: e.pos, vel: e.vel, acc, pot, pot_rate })
}

/// The small, geocentric part of a station's BCRS event.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Lift {
    /// BCRS position minus the geocenter [m].
    pub offset: Vec3,
    /// BCRS velocity minus the Earth's [m/s].
    pub vel_offset: Vec3,
    /// Simultaneity term `d` [s].
    pub simult: f64,
    /// `dTT_station/dTDB - 1`.
    pub rate_m1: f64,
}

/// GCRS state (TT-compatible) -> geocentric part of the BCRS state (TDB-compatible).
// ponytail: the spatial acceleration terms of IAU 2000 B1.3, -(A.r) r/c^2 + A r^2/(2c^2), are left
// out: 3e-6 m (0.01 ps) for a ground station; add them for space-borne stations (they grow as r^2).
pub(crate) fn lift(g: &Geocenter, s: &State) -> Lift {
    let c2 = C * C;
    let (r, v) = (s.pos, s.vel);
    let u = g.pot / c2;
    let scale = 1.0 - u - L_C;
    let s4 = 1.0 + 2.0 * u;
    let (vr, vv) = (g.vel.dot(r), g.vel.dot(v) * s4 / c2);
    // TT = G(t) - d(t, TT)  =>  dTT/dt = [dG/dt - (A.r) s4/c^2] / [1 + (V.v) s4/c^2]
    let rate_m1 = (g.tt_rate_m1() - g.acc.dot(r) * s4 / c2 - vv) / (1.0 + vv);
    let offset = r * scale - g.vel * (vr / (2.0 * c2));
    let vel_offset = (v * scale - g.vel * (g.vel.dot(v) / (2.0 * c2))) * (1.0 + rate_m1)
        - r * (g.pot_rate / c2)
        - (g.acc * vr + g.vel * g.acc.dot(r)) / (2.0 * c2);
    Lift { offset, vel_offset, simult: vr / c2 * s4, rate_m1 }
}

/// One event on a station's worldline, in both frames. The BCRS state is kept as
/// (Earth part) + (small geocentric part) so that differences between stations or epochs can be
/// formed without the 3e-5 m granularity of f64 barycentric coordinates.
#[derive(Clone, Copy, Debug)]
pub struct StationEvent {
    /// Reading of a TT-realizing clock at the station.
    pub tt: Epoch<Tt>,
    /// TDB of the event (rounded to the 1.5e-11 s resolution of an `Epoch`).
    pub tdb: Epoch<Tdb>,
    /// TDB - TT of the event [s], exact to f64 (geocentric term + simultaneity term).
    pub tdb_minus_tt: f64,
    /// The Earth at `tdb`.
    pub earth: Geocenter,
    /// GCRS state of the station at `tt` (TT-compatible).
    pub gcrs: State,
    /// BCRS position minus the geocenter's [m] (TDB-compatible).
    pub offset: Vec3,
    /// BCRS velocity minus the Earth's [m/s].
    pub vel_offset: Vec3,
    /// Simultaneity term `(V_E . r / c^2)(1 + 2U_E/c^2)` [s]: geocentric TT simultaneous in the BCRS
    /// minus `tt`.
    pub simult: f64,
    /// `dTT/dTDB - 1` of a TT-realizing clock at the station.
    pub tt_rate_m1: f64,
}

impl StationEvent {
    /// BCRS state of the station (SSB origin, TDB-compatible).
    pub fn state(&self) -> State {
        State { pos: self.earth.pos + self.offset, vel: self.earth.vel + self.vel_offset }
    }
    /// True for the fictitious station at the geocenter (the usual correlator phase center).
    pub fn is_geocenter(&self) -> bool {
        self.gcrs.pos.norm() < crate::shapiro::CENTER
    }
}

/// A `GroundSite` lifted to the BCRS with one ephemeris and one set of options.
#[derive(Clone, Copy)]
pub struct Terrestrial<'a> {
    pub site: &'a dyn GroundSite,
    pub eph: &'a dyn Ephemeris,
    pub opts: &'a ModelOptions,
    /// The station's frequency standard (only Doppler uses it; delays are TT intervals).
    pub clock: Clock,
}

impl<'a> Terrestrial<'a> {
    /// A station whose clock realizes TT.
    pub fn new(site: &'a dyn GroundSite, eph: &'a dyn Ephemeris, opts: &'a ModelOptions) -> Self {
        Terrestrial { site, eph, opts, clock: Clock::default() }
    }
    pub fn with_clock(self, clock: Clock) -> Self {
        Terrestrial { clock, ..self }
    }

    /// Station clock reading (TT) -> BCRS event.
    pub fn at_tt(&self, tt: Epoch<Tt>) -> Result<StationEvent> {
        let gcrs = self.site.gcrs_state(tt)?;
        // first pass with the Earth at the geocentric TDB of `tt`: the event is ~2 us away, over
        // which the Earth's velocity changes by 1e-8 m/s (7e-19 s on the simultaneity term)
        let guess = geocenter(self.eph, self.opts, self.eph.tdb(tt))?;
        let d = lift(&guess, &gcrs).simult;
        let p = self.eph.tdb_minus_tt(tt + d);
        let earth = geocenter(self.eph, self.opts, tt.to_tdb(p + d))?;
        let tdb_minus_tt = p + lift(&earth, &gcrs).simult;
        Ok(self.event(tt, tt.to_tdb(tdb_minus_tt), tdb_minus_tt, earth, gcrs))
    }

    /// BCRS coordinate time (TDB) -> the station event at that time.
    pub fn at_tdb(&self, tdb: Epoch<Tdb>) -> Result<StationEvent> {
        let earth = geocenter(self.eph, self.opts, tdb)?;
        let tt_gc = self.eph.tt(tdb);
        // tt = tt_gc - d(tt): first-order solve, then the site at the solved epoch
        let s = self.site.gcrs_state(tt_gc)?;
        let d = lift(&earth, &s).simult / (1.0 + earth.vel.dot(s.vel) / (C * C));
        let tt = tt_gc - d;
        let gcrs = self.site.gcrs_state(tt)?;
        let ev = self.event(tt, tdb, 0.0, earth, gcrs);
        Ok(StationEvent { tdb_minus_tt: self.eph.tdb_minus_tt(tt + ev.simult) + ev.simult, ..ev })
    }

    fn event(&self, tt: Epoch<Tt>, tdb: Epoch<Tdb>, tdb_minus_tt: f64, earth: Geocenter, gcrs: State) -> StationEvent {
        let l = lift(&earth, &gcrs);
        StationEvent {
            tt,
            tdb,
            tdb_minus_tt,
            earth,
            gcrs,
            offset: l.offset,
            vel_offset: l.vel_offset,
            simult: l.simult,
            tt_rate_m1: l.rate_m1,
        }
    }
}

impl Worldline for Terrestrial<'_> {
    fn state(&self, tdb: Epoch<Tdb>) -> Result<State> {
        Ok(self.at_tdb(tdb)?.state())
    }
}

/// The fictitious station at the geocenter (zero GCRS state): the default phase center of SFXC
/// delay models.
#[derive(Clone, Copy, Debug, Default)]
pub struct GeocenterSite;

impl GroundSite for GeocenterSite {
    fn gcrs_state(&self, _tt: Epoch<Tt>) -> Result<State> {
        Ok(State::default())
    }
}

/// A body of the ephemeris (planet center, spacecraft with an SPK segment) as a `Worldline`.
#[derive(Clone, Copy)]
pub struct EphemerisBody<'a> {
    pub eph: &'a dyn Ephemeris,
    pub body: Body,
}

impl Worldline for EphemerisBody<'_> {
    fn state(&self, tdb: Epoch<Tdb>) -> Result<State> {
        self.eph.state(self.body, tdb)
    }
}
