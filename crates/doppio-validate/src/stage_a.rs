//! Stage A of the Calc comparison: reproduce `DelayTheoretical` of a vgosDB session from nothing
//! but the quantities stored in that vgosDB (Calc's own rotation matrices, ephemeris vectors and
//! a-priori coordinates) and the IERS Conventions (2010) consensus model. This pins down the
//! reading of the files (transpose, signs, time tags, baseline orientation) and is the reference
//! for the later stage B, where the stored inputs are replaced one by one by doppio's own models.
//!
//! What Calc's theoretical delay contains (established numerically on five sessions, Calc 10.02 to
//! 11.02, 6344 observations):
//!
//! ```text
//! DelayTheoretical = vacuum delay, IERS (2010) eq. 11.9 without its gravitational term
//!                  + dt_atm1 * K.(w2 - w1)/c          (eq. 11.10: site-1 troposphere, geometric part)
//!                  + Cal-Bend                         (Calc's total gravitational delay)
//!                  + Cal-EarthTide + Cal-PoleTide
//!                  + axis offset (station 2 - station 1)
//! ```
//!
//! with station vectors `M x_itrf` built from the a-priori coordinates (no displacements; the
//! tides enter through the stored contributions) and `w = dM x_itrf`. **Not** included: ocean
//! loading, ocean pole tide, troposphere proper (`dt_atm2 - dt_atm1`), ionosphere, cable,
//! sub-daily ERP and libration contributions.
//!
//! The eq. 11.10 term is taken with the stored NMF slant delays (hydrostatic + wet) of station 1.
//! It is a 1e-14 .. 4e-14 s rms effect that lowers the residual of every session; what remains
//! (about 1e-14 .. 4e-14 s rms, 0.2 ps at most) is partly the stored `Cal-Bend`: it is the
//! gravitational delay before the division by `1 + K.(V + w2)/c`, while Calc's theoretical holds it
//! divided. Applying the denominator leaves 0.015 .. 0.029 ps rms (0.09 ps at most).

use doppio_core::Vec3;
use doppio_core::constants::{C, GM_SUN};

use crate::vgosdb::Session;

/// Vacuum delay `t2 - t1` [s] of the IERS (2010) consensus model, eq. 11.9 with gamma = 1 and
/// without the gravitational delay.
///
/// * `k`: unit vector from the barycentre to the source (no aberration);
/// * `x1`, `x2`: geocentric (GCRS) station positions [m] at the arrival at station 1;
/// * `w2`: geocentric velocity of station 2 [m/s];
/// * `v_earth`: barycentric velocity of the geocentre [m/s];
/// * `u`: gravitational potential at the geocentre without the Earth's own, `GM_sun / |r_sun|` [m^2/s^2].
pub fn vacuum_delay(k: Vec3, x1: Vec3, x2: Vec3, w2: Vec3, v_earth: Vec3, u: f64) -> f64 {
    let b = x2 - x1;
    let c2 = C * C;
    let geometric = -k.dot(b) / C * (1.0 - 2.0 * u / c2 - v_earth.norm2() / (2.0 * c2) - v_earth.dot(w2) / c2);
    let simultaneity = -v_earth.dot(b) / c2 * (1.0 + k.dot(v_earth) / (2.0 * C));
    (geometric + simultaneity) / (1.0 + k.dot(v_earth + w2) / C)
}

/// The stage-A model of every observation of a session, term by term [s].
#[derive(Clone, Debug, PartialEq)]
pub struct StageA {
    /// Eq. 11.9 vacuum delay from the stored rotation matrix, ephemeris and a-priori coordinates.
    pub vacuum: Vec<f64>,
    /// Eq. 11.10 term `dt_atm1 * K.(w2 - w1)/c` (zeros when switched off).
    pub atm1: Vec<f64>,
    /// Axis-offset contribution, station 2 minus station 1.
    pub axis: Vec<f64>,
    /// `vacuum + atm1 + Cal-Bend + Cal-EarthTide + Cal-PoleTide + axis`.
    pub model: Vec<f64>,
    /// `DelayTheoretical - model`.
    pub residual: Vec<f64>,
}

/// Evaluate the stage-A model. `atmosphere_term = false` drops the eq. 11.10 term (the model of
/// `.notes/oracles/oracle_calc.py`).
pub fn stage_a(s: &Session, atmosphere_term: bool) -> StageA {
    let n = s.obs.len();
    let mut out = StageA {
        vacuum: Vec::with_capacity(n),
        atm1: Vec::with_capacity(n),
        axis: Vec::with_capacity(n),
        model: Vec::with_capacity(n),
        residual: Vec::with_capacity(n),
    };
    for i in 0..n {
        let scan = s.obs_scan[i];
        let ((sta1, row1), (sta2, row2)) = (s.station_row(i, 0), s.station_row(i, 1));
        let (st1, st2) = (&s.stations[sta1], &s.stations[sta2]);
        let rot = s.scans.rot[scan];
        let (x1, x2) = (rot.m * st1.xyz, rot.m * st2.xyz);
        let (w1, w2) = (rot.dm * st1.xyz, rot.dm * st2.xyz);
        let k = s.sources[s.obs.src[i]].unit();
        let u = GM_SUN / s.scans.sun[scan].pos.norm();
        let vacuum = vacuum_delay(k, x1, x2, w2, s.scans.earth[scan].vel, u);
        let atm1 = if atmosphere_term {
            (st1.trop_dry.value[row1] + st1.trop_wet.value[row1]) * k.dot(w2 - w1) / C
        } else {
            0.0
        };
        let axis = st2.axis_delay.value[row2] - st1.axis_delay.value[row1];
        let model =
            vacuum + atm1 + s.theo.bend.value[i] + s.theo.earth_tide.value[i] + s.theo.pole_tide.value[i] + axis;
        out.vacuum.push(vacuum);
        out.atm1.push(atm1);
        out.axis.push(axis);
        out.model.push(model);
        out.residual.push(s.theo.delay[i] - model);
    }
    out
}

/// Mean, standard deviation about the mean and largest absolute value of a sample.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stats {
    pub n: usize,
    pub mean: f64,
    pub rms: f64,
    pub max: f64,
}

pub fn stats(x: &[f64]) -> Stats {
    let n = x.len();
    let mean = x.iter().sum::<f64>() / n as f64;
    let var = x.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / n as f64;
    Stats { n, mean, rms: var.sqrt(), max: x.iter().fold(0.0, |m, v| m.max(v.abs())) }
}

impl std::fmt::Display for Stats {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "mean {:+.2e} rms {:.2e} max {:.2e}", self.mean, self.rms, self.max)
    }
}
