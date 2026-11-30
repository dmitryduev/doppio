//! Station frequency standards and proper-time rates.
//!
//! Default: a station clock realises TT (masers are steered/calibrated against UTC), so its rate
//! against TDB is the derivative of the time transformation,
//! `dTT/dTDB = [1 - (U_E + V_E^2/2)/c^2]/(1 - L_C) - (A_E . r + V_E . v)/c^2` at 1PN.
//! Options: a measured fractional rate offset (VEX `$CLOCK`), and ideal free-running proper-time
//! clocks (geopotential with J2 + centrifugal term, or a height above the geoid).

use doppio_core::constants::{C, J2_EARTH, L_B, L_G, OMEGA_EARTH, R_EARTH};
use doppio_core::{Body, Ephemeris, Epoch, Result, State, Tdb};

use crate::ModelOptions;
use crate::shapiro::CENTRE;
use crate::terrestrial::StationEvent;

/// What the station's frequency standard realises.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum ClockModel {
    /// TT (a standard syntonised to UTC): the default.
    #[default]
    Tt,
    /// Ideal proper-time clock; geopotential from GM, J2 and the station's GCRS velocity at the
    /// antenna position: `dtau/dTT = 1 + L_G - W/c^2`. Good to ~1e-14 (the geoid undulates by
    /// +-100 m about the J2 figure); prefer `ProperHeight` when the orthometric height is known.
    ProperJ2,
    /// Ideal proper-time clock at the given height above the geoid [m]: `dtau/dTT = 1 + g H/c^2`.
    ProperHeight(f64),
}

/// A station frequency standard: model plus measured fractional rate offset.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Clock {
    pub model: ClockModel,
    /// Fractional frequency offset `y` of the standard against its model (d(clock)/d(model) = 1 + y),
    /// e.g. the rate of the VEX `$CLOCK` block. 1e-12 is 8.4 mHz at X band.
    pub rate_offset: f64,
}

/// `dtau/dTT - 1` of an ideal clock at rest on the Earth at GCRS state `s` (TT-compatible),
/// from the geopotential with J2 and the kinetic (centrifugal) term. `gm_earth` [m^3/s^2].
/// The latitude comes from the state itself (`|v| = omega * distance from the spin axis`), so no
/// Earth-orientation input is needed. Neglected: tidal potentials (4e-17), J4 and geoid
/// undulations (up to 1e-14).
pub fn proper_rate_j2_m1(s: &State, gm_earth: f64) -> f64 {
    let r = s.pos.norm();
    let v2 = s.vel.norm2();
    let sin2 = (1.0 - v2 / (OMEGA_EARTH * r).powi(2)).max(0.0);
    let p2 = 1.5 * sin2 - 0.5;
    let w = gm_earth / r * (1.0 - J2_EARTH * (R_EARTH / r).powi(2) * p2) + 0.5 * v2;
    L_G - w / (C * C)
}

/// `dtau/dTT - 1` of an ideal clock `height` metres above the geoid: `g H / c^2` with normal
/// gravity (Somigliana, GRS80) at the latitude of the GCRS state and the free-air gradient.
pub fn proper_rate_height_m1(s: &State, height: f64) -> f64 {
    let sin2 = (1.0 - s.vel.norm2() / (OMEGA_EARTH * s.pos.norm()).powi(2)).max(0.0);
    let g0 = 9.780_326_771_5 * (1.0 + 0.001_931_851_353 * sin2) / (1.0 - 0.006_694_380_022_9 * sin2).sqrt();
    // mean gravity over the column: free-air gradient 3.086e-6 s^-2
    (g0 - 1.543e-6 * height) * height / (C * C)
}

/// `dtau/dTDB` of a freely moving ideal clock (a spacecraft oscillator) with BCRS state `s` at
/// `tdb`: `[1 - (sum_b GM_b/r_b + v^2/2)/c^2] / (1 - L_B)`, all bodies of `opts.bodies` as point
/// masses (the central body included). A body within 1 m of the clock is skipped.
pub fn proper_time_rate(s: &State, tdb: Epoch<Tdb>, eph: &dyn Ephemeris, opts: &ModelOptions) -> Result<f64> {
    let mut pot = 0.0;
    for &b in &opts.bodies {
        let r = (s.pos - eph.state(b, tdb)?.pos).norm();
        if r >= CENTRE {
            pot += eph.gm(b)? / r;
        }
    }
    Ok((1.0 - (pot + 0.5 * s.vel.norm2()) / (C * C)) / (1.0 - L_B))
}

/// d(clock reading)/dTDB of a station frequency standard at a station event.
pub fn clock_rate(ev: &StationEvent, clock: &Clock, eph: &dyn Ephemeris, opts: &ModelOptions) -> Result<f64> {
    let tt_rate = 1.0 + ev.tt_rate_m1;
    let model = if ev.is_geocentre() {
        // no physical clock there: TT is the only meaningful reading (and r = 0 has no geopotential)
        tt_rate
    } else if opts.legacy_point_mass_earth_clock {
        // pypride: proper time in the field of point masses (Earth without J2) at the station
        proper_time_rate(&ev.state(), ev.tdb, eph, opts)?
    } else {
        match clock.model {
            ClockModel::Tt => tt_rate,
            ClockModel::ProperJ2 => tt_rate * (1.0 + proper_rate_j2_m1(&ev.gcrs, eph.gm(Body::EARTH)?)),
            ClockModel::ProperHeight(h) => tt_rate * (1.0 + proper_rate_height_m1(&ev.gcrs, h)),
        }
    };
    Ok(model * (1.0 + clock.rate_offset))
}
