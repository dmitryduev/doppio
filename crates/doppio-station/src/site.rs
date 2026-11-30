//! A station bound to Earth orientation and an ephemeris: its GCRS state with all site
//! displacements and their rates.

use std::sync::Arc;

use doppio_core::{
    Body, EarthOrientation, Ephemeris, Epoch, Error, GroundSite, Mat3, Result, Rotation, State, Tt, Vec3,
};

use crate::geodesy::{Geodetic, enu_basis, geodetic_from_itrs};
use crate::ocean_loading::{OtlModel, otl_itrs};
use crate::pole_tide::{pole_tide, pole_tide_legacy};
use crate::solid_tide::{solid_tide, solid_tide_rate};
use crate::station::Station;

/// Which site displacements are applied, and the opt-in switches that reproduce pypride defects.
/// The default is the correct model: all three displacements, no legacy switch.
///
/// Not modelled (yet): ocean pole tide loading (<= 2 mm), S1/S2 atmospheric tidal loading
/// (<= 1.5 mm), non-tidal loading. pypride had none of them either. Not reproduced: pypride also
/// dropped the `dm * d` term of the ocean-loading and pole-tide velocities (<= 4e-6 m/s).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DisplacementOptions {
    /// Solid Earth tides (IERS 2010, conventional tide free): up to ~0.4 m.
    pub solid_tide: bool,
    /// Pole tide (IERS 2018 secular pole): up to ~25 mm.
    pub pole_tide: bool,
    /// Ocean tide loading from the station's BLQ coefficients: mm to cm. Building a [`Site`]
    /// with this switch on fails when the station has no coefficients.
    pub ocean_loading: bool,
    /// pypride pole tide (vintlib.py:14863-14912): latitude used as co-latitude, wrong sign of
    /// m2, IERS-2010 mean pole. Error 1.4-6.9 mm (5-23 ps) per station at the epochs of the two
    /// PRIDE papers, quasi-constant over an experiment.
    pub legacy_pole_tide: bool,
    /// pypride ocean loading (vintlib.py:14728): east and north components swapped.
    /// Horizontal error 0.9-8.4 mm rms, up to 17 mm (55 ps, Sheshan), at tidal periods.
    pub legacy_otl_en_swap: bool,
    /// pypride tidal velocity (vintlib.py:13795-13796, 13851-13885): the step-1 solid tide is
    /// frozen in the numerical derivative, so the Earth-fixed tidal rate (1.7-2.9e-5 m/s on
    /// 2013-12-29, i.e. 0.5-0.8 mHz of one-way X-band Doppler per station, almost purely radial)
    /// is missing from the station velocity.
    pub legacy_frozen_tide_rate: bool,
}

impl Default for DisplacementOptions {
    fn default() -> Self {
        DisplacementOptions {
            solid_tide: true,
            pole_tide: true,
            ocean_loading: true,
            legacy_pole_tide: false,
            legacy_otl_en_swap: false,
            legacy_frozen_tide_rate: false,
        }
    }
}

/// The individual site displacements at one epoch: position [m] and rate [m/s] in the ITRS.
/// Terms that are switched off are zero.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Displacements {
    pub solid_tide: State,
    /// The rate of the pole tide is ~1e-12 m/s and is reported as zero.
    pub pole_tide: State,
    pub ocean_loading: State,
}

impl Displacements {
    /// Sum of all terms.
    pub fn total(&self) -> State {
        State {
            pos: self.solid_tide.pos + self.pole_tide.pos + self.ocean_loading.pos,
            vel: self.solid_tide.vel + self.pole_tide.vel + self.ocean_loading.vel,
        }
    }
}

/// A ground station with everything needed to place it in the GCRS at any epoch.
#[derive(Clone)]
pub struct Site {
    station: Station,
    options: DisplacementOptions,
    eop: Arc<dyn EarthOrientation>,
    eph: Arc<dyn Ephemeris>,
    otl: Option<OtlModel>,
    geodetic: Geodetic,
    enu: Mat3,
}

impl Site {
    /// Bind a station to Earth orientation and an ephemeris (used for the Sun and the Moon).
    /// Fails if the station has no position, or if ocean loading is requested but the station
    /// carries no BLQ coefficients (attach them with `StationCatalog::apply_blq`, or switch the
    /// term off explicitly).
    pub fn new(
        station: Station,
        eop: Arc<dyn EarthOrientation>,
        eph: Arc<dyn Ephemeris>,
        options: DisplacementOptions,
    ) -> Result<Self> {
        let otl = match (&station.ocean_loading, options.ocean_loading) {
            (Some(blq), true) => Some(OtlModel::new(blq)),
            (None, true) => {
                return Err(Error::Missing(format!("ocean-loading (BLQ) coefficients of {}", station.name)));
            }
            _ => None,
        };
        // ponytail: the local frame is frozen at the first catalogue position; plate motion and
        // earthquakes move a station by metres at most (1e-7 rad in latitude/longitude).
        let first = station.solutions.first().ok_or_else(|| Error::Missing(format!("position of {}", station.name)))?;
        let geodetic = geodetic_from_itrs(first.pos);
        Ok(Site { enu: enu_basis(geodetic.lon, geodetic.lat), geodetic, station, options, eop, eph, otl })
    }

    /// The catalogue entry this site was built from.
    pub fn station(&self) -> &Station {
        &self.station
    }
    /// The displacement switches in force.
    pub fn options(&self) -> DisplacementOptions {
        self.options
    }
    /// GRS80 geodetic coordinates of the catalogue position (constant to ~1e-7 rad).
    pub fn geodetic(&self) -> Geodetic {
        self.geodetic
    }
    /// ITRS -> local (East, North, Up) rotation at the station (see [`crate::geodesy::enu_basis`]).
    pub fn enu(&self) -> Mat3 {
        self.enu
    }

    /// Geocentric states of the Sun and the Moon in the ITRS; the velocities are those seen in
    /// the rotating frame.
    // ponytail: BCRS differences stand in for GCRS vectors (the 1e-8 relativistic scale changes
    // the tide by < 1e-9 m); transform properly only if sub-nm tides are ever wanted.
    fn sun_moon_itrs(&self, tt: Epoch<Tt>, rot: &Rotation) -> Result<(State, State)> {
        let tdb = self.eph.tdb(tt);
        let earth = self.eph.state(Body::EARTH, tdb)?;
        let (mt, dmt) = (rot.m.transpose(), rot.dm.transpose());
        let geocentric = |body: Body| -> Result<State> {
            let b = self.eph.state(body, tdb)?;
            let (r, v) = (b.pos - earth.pos, b.vel - earth.vel);
            Ok(State { pos: mt * r, vel: mt * v + dmt * r })
        };
        Ok((geocentric(Body::SUN)?, geocentric(Body::MOON)?))
    }

    fn displacements_at(&self, tt: Epoch<Tt>, rot: &Rotation, r0: Vec3) -> Result<Displacements> {
        let mut d = Displacements::default();
        let o = self.options;
        if o.solid_tide {
            let (sun, moon) = self.sun_moon_itrs(tt, rot)?;
            d.solid_tide = State {
                pos: solid_tide(r0, sun.pos, moon.pos, tt),
                vel: solid_tide_rate(r0, sun, moon, tt, o.legacy_frozen_tide_rate),
            };
        }
        if o.pole_tide {
            let (xp, yp) = self.eop.polar_motion(tt)?;
            d.pole_tide.pos =
                if o.legacy_pole_tide { pole_tide_legacy(r0, xp, yp, tt) } else { pole_tide(r0, xp, yp, tt) };
        }
        if let Some(otl) = &self.otl {
            d.ocean_loading = otl_itrs(otl, self.enu, tt, o.legacy_otl_en_swap);
        }
        Ok(d)
    }

    /// The individual displacement terms at `tt` (for reporting; `gcrs_state` applies their sum).
    pub fn displacements(&self, tt: Epoch<Tt>) -> Result<Displacements> {
        self.displacements_at(tt, &self.eop.rotation(tt)?, self.station.itrs_position(tt)?)
    }

    /// ITRS state at `tt` with all displacements (position [m], velocity [m/s] = plate motion +
    /// displacement rates) and the ITRS -> GCRS rotation used.
    pub fn itrs_state(&self, tt: Epoch<Tt>) -> Result<(State, Rotation)> {
        let rot = self.eop.rotation(tt)?;
        let cat = self.station.itrs_state(tt)?;
        let d = self.displacements_at(tt, &rot, cat.pos)?.total();
        Ok((State { pos: cat.pos + d.pos, vel: cat.vel + d.vel }, rot))
    }
}

impl GroundSite for Site {
    /// `r = m (r0 + d)`, `v = dm (r0 + d) + m (v0 + d_dot)`: catalogue position `r0` and plate
    /// velocity `v0`, displacements `d` and their rates `d_dot`, rotation `m` and its rate `dm`.
    fn gcrs_state(&self, tt: Epoch<Tt>) -> Result<State> {
        let (itrs, rot) = self.itrs_state(tt)?;
        Ok(State { pos: rot.m * itrs.pos, vel: rot.dm * itrs.pos + rot.m * itrs.vel })
    }
}

/// The geocentre as a "station": zero GCRS state at all epochs (reference point of geocentric
/// delays and of pypride's `GEOCENTR`).
#[derive(Clone, Copy, Debug, Default)]
pub struct Geocentre;

impl GroundSite for Geocentre {
    fn gcrs_state(&self, _tt: Epoch<Tt>) -> Result<State> {
        Ok(State::default())
    }
}
