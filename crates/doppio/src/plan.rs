//! The observation planner: from a spacecraft of the [`library`], an array and a time range to
//! visibility windows, calibrators, a scan-by-scan schedule and a VEX file, all as plain data
//! ([`ObservingPlan`], serialisable to JSON).
//!
//! * Visibility: each station's own pointing ([`Context::pointing`]) is sampled every two
//!   minutes and every rise and set refined to a second. A station is "up" above the larger of
//!   the requested minimum elevation and its own lower limit, below its upper limit, above its
//!   horizon mask and, for an equatorial mount, inside its hour-angle and declination travel,
//!   where the planner station catalogue has those. Candidate windows are the stretches in which
//!   at least `min_stations` stations are up and the Sun is far enough; they are ranked by
//!   baseline-hours (see [`Window`]).
//! * Calibrators: the catalogue is searched along the track of the target during the chosen
//!   window, see [`PhaseCalibrator`] and [`FringeFinder`] for the ranking and the numbers.
//! * Schedule: a fringe-finder scan at the start and every 90 minutes, and in between the
//!   calibrator and the target in turn; a station is in a scan only if it reaches the source at
//!   its start and at its end; the gap before a scan is the longest slew of the stations in it
//!   (slew rates where known, a fixed allowance otherwise). [`Request::doppler_only`] schedules
//!   the target alone.
//! * [`ObservingPlan::vex`] writes the schedule as VEX 1.5 with a TEMPLATE frequency set-up;
//!   the target is one source per scan, as in PRIDE schedules, so that the near-field pattern
//!   of the products ([`ObservingPlan::near_field`]) maps them back to the spacecraft.
//!
//! Elevations are vacuum elevations (refraction lifts a source at 10 deg by 5 arcmin, so the
//! limits are slightly conservative). The track of the target and the positions written to the
//! schedule are geocentric.
// ponytail: geocentric pointing positions and calibrator separations. The parallax is 9 arcsec
// at 1 au and 23 arcsec at 0.38 au (Mars at opposition): fine against the 74 arcsec beam of a
// 100 m dish at 8.4 GHz, not for the Moon or an Earth orbiter. Go topocentric (one source per
// station) when a target that close is planned.

use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};

use doppio_core::constants::{C, DEG};
use doppio_core::{Epoch, Error, Result, Utc, Vec3};
use doppio_data::Store;
use doppio_io::experiment::{self as vex, AxisType, Experiment, Sideband};
use doppio_io::vex_write::format_vex_epoch;
use doppio_io::{VexAntenna, VexExtra, write_vex};
use doppio_station::station::Mount;
use rayon::prelude::*;
use serde::{Serialize, Serializer};

use crate::config::{Config, SpacecraftConfig};
use crate::context::Context;
use crate::library::{self, Band, Calibrator, Spacecraft, StationInfo, StationPlan};
use crate::observe::{Observer, Target};

/// Spacing of the visibility samples [s] (rises and sets are then refined to a second).
const GRID: f64 = 120.0;
/// Every this many samples the (u, v) of each station is computed for the window ranking.
const UV_EVERY: usize = 10;
/// Shortest gap between two scans [s]: room for acceleration and settling, which the station
/// catalogue does not give.
const MIN_GAP: f64 = 10.0;
/// A fringe finder at the start and then about this often [s].
const FRINGE_FINDER_EVERY: f64 = 5400.0;
/// Length of a fringe-finder scan [s]: that of GR035 (`doppio-io/tests/data/GR035.vix`).
const FRINGE_FINDER_SCAN: f64 = 180.0;
/// A fringe finder has at least this unresolved flux density [Jy] (the planner's choice).
const FRINGE_FINDER_FLUX: f64 = 0.5;
/// The fringe finders kept.
const FRINGE_FINDERS: usize = 5;
/// One-scan baseline SNR from which a source counts as detected (the planner's choice: the
/// customary fringe-fit threshold).
pub const DETECTION_SNR: f64 = 7.0;
/// VLBI system efficiency in the baseline sensitivity (quantisation and other losses): the value
/// of the EVN tools as quoted by the VLBA Observational Status Summary, which itself uses 0.8,
/// <https://science.nrao.edu/facilities/vlba/docs/manuals/oss/bsln-sens>.
pub const SYSTEM_EFFICIENCY: f64 = 0.7;
/// Residual delay error as a path length [m] in the rule of thumb for relative astrometry:
/// the "typical delay error of 2 cm" of Reid & Honma (2014), ARA&A 52, 339, section 4.1.
pub const DELAY_ERROR: f64 = 0.02;
/// A target scan ends before the target has drifted this fraction of lambda / D of the largest
/// dish away from the scheduled position (the planner's choice).
const DRIFT: f64 = 0.1;

fn iso<S: Serializer>(t: &Epoch<Utc>, s: S) -> std::result::Result<S::Ok, S::Error> {
    s.serialize_str(&format!("{t}").replace(" UTC", "Z"))
}
fn debug<T: std::fmt::Debug, S: Serializer>(v: &Option<T>, s: S) -> std::result::Result<S::Ok, S::Error> {
    v.as_ref().map(|v| format!("{v:?}")).serialize(s)
}

/// What to plan. Angles in rad, times in s, flux densities in Jy.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Request {
    /// Library name of the spacecraft: slug, name, Horizons alias or id.
    pub spacecraft: String,
    /// Stations by catalogue name, alias or code ...
    pub stations: Vec<String>,
    /// ... and/or every antenna of a network of the planner station catalogue (`EVN`, `VLBA`,
    /// `LBA`, ...) that has a receiver in the band.
    pub network: Option<String>,
    #[serde(serialize_with = "iso")]
    pub from: Epoch<Utc>,
    #[serde(serialize_with = "iso")]
    pub to: Epoch<Utc>,
    /// `S`, `X` or `Ka`.
    pub band: String,
    /// Lowest elevation; a station's own limit applies where it is higher. Default 10 deg.
    pub min_elevation: f64,
    /// Smallest angle between the target and the Sun. Default 10 deg.
    pub min_sun_separation: f64,
    /// Largest target-calibrator separation of the search. Default 5 deg.
    pub max_calibrator_separation: f64,
    /// Smallest unresolved flux density of a phase calibrator. Default 0.05 Jy.
    pub min_unresolved_flux: f64,
    /// Phase-referencing cycle (calibrator + target + two gaps); `None`: [`default_cycle`].
    /// The two scans share what the cycle leaves after two gaps of `slew_allowance`; where the
    /// antennas slew faster than that the cycle comes out shorter.
    pub cycle: Option<f64>,
    /// A window needs this many stations up together. Default 2.
    pub min_stations: usize,
    /// The observation to place is at most this long: a stretch that is shorter is a window as it
    /// is, and a note says so when that window is chosen. `None`: each window as long as it lasts.
    pub duration: Option<f64>,
    /// Schedule this phase calibrator (catalogue name) instead of the best-ranked one.
    pub calibrator: Option<String>,
    /// Gap for a station without known slew rates; doubled around a fringe finder. Default 30 s
    /// (GR035 left 30 s and 60 s).
    pub slew_allowance: f64,
    /// Target scans only: no calibrators, no fringe finders.
    pub doppler_only: bool,
}

impl Request {
    /// A request with the defaults; set `stations` and/or `network`.
    pub fn new(spacecraft: &str, from: Epoch<Utc>, to: Epoch<Utc>) -> Request {
        Request {
            spacecraft: spacecraft.to_string(),
            stations: Vec::new(),
            network: None,
            from,
            to,
            band: "X".into(),
            min_elevation: 10.0 * DEG,
            min_sun_separation: 10.0 * DEG,
            max_calibrator_separation: 5.0 * DEG,
            min_unresolved_flux: 0.05,
            cycle: None,
            min_stations: 2,
            duration: None,
            calibrator: None,
            slew_allowance: 30.0,
            doppler_only: false,
        }
    }
}

/// Phase-referencing cycle time [s] for a band: 300 s at X band, the cycle of GR035 (120 s on
/// the calibrator, 120 s on Mars Express, two gaps of 30 s), scaled with the wavelength (the
/// tropospheric phase grows with frequency) and kept within 120 .. 600 s.
// ponytail: a scaling of one precedent, not a coherence-time model; below 8 GHz the ionosphere
// sets the pace and the ceiling of 600 s stands in for it. Pass `Request::cycle` to override.
pub fn default_cycle(frequency: f64) -> f64 {
    ((30.0 * 8.4e9 / frequency).round() * 10.0).clamp(120.0, 600.0)
}

/// The frequency set-up of the plan: a TEMPLATE. One continuum mode, that of GR035 (eight 16 MHz
/// upper-sideband channels, right circular polarisation, 2-bit samples at 32 Ms/s), moved so
/// that the carrier of the spacecraft falls in the middle of the fifth channel. LO, IF and BBC
/// assignments differ per station and are not known here.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Setup {
    /// Name of the VEX `$MODE`.
    pub mode: String,
    pub band: String,
    /// Downlink carrier the plan is made for [Hz] ...
    pub carrier: f64,
    /// ... on record for the spacecraft (else the centre of the deep-space allocation of the band).
    pub carrier_documented: bool,
    /// Lower edge of each channel [Hz].
    pub channels: Vec<f64>,
    /// Width of a channel [Hz].
    pub bandwidth: f64,
    /// Samples per second.
    pub sample_rate: f64,
    pub bits: u32,
    pub polarisation: char,
    /// Placeholder first LO [Hz]: 252 MHz below the first channel, as at the EVN stations in GR035.
    pub lo: f64,
}

impl Setup {
    fn template(slug: &str, band: &str, carrier: f64, carrier_documented: bool) -> Setup {
        let first = ((carrier - 72e6) / 1e6).round() * 1e6;
        Setup {
            mode: format!("{}.{}", slug.trim_start_matches('-'), band.to_lowercase()),
            band: band.to_string(),
            carrier,
            carrier_documented,
            channels: (0..8).map(|k| first + 16e6 * f64::from(k)).collect(),
            bandwidth: 16e6,
            sample_rate: 32e6,
            bits: 2,
            polarisation: 'R',
            lo: first - 252e6,
        }
    }
    /// Recorded bandwidth of one polarisation [Hz].
    pub fn total_bandwidth(&self) -> f64 {
        self.bandwidth * self.channels.len() as f64
    }
}

/// A closed UTC interval.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Interval {
    #[serde(serialize_with = "iso")]
    pub start: Epoch<Utc>,
    #[serde(serialize_with = "iso")]
    pub stop: Epoch<Utc>,
}

impl Interval {
    /// Length [s].
    pub fn length(&self) -> f64 {
        self.stop.since(self.start)
    }
    pub fn contains(&self, t: Epoch<Utc>) -> bool {
        self.start <= t && t <= self.stop
    }
}

/// A station of the plan. Angles in rad, lengths in m.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct PlannedStation {
    /// Catalogue name (`EFLSBERG`).
    pub name: String,
    /// Two-letter code, unique within the plan.
    pub code: String,
    /// Geodetic east longitude, latitude and height.
    pub lon: f64,
    pub lat: f64,
    pub height: f64,
    /// ITRF position [m], velocity [m/s] and their epoch (MJD) from the station catalogue.
    pub position: [f64; 3],
    pub velocity: [f64; 3],
    pub position_epoch: f64,
    #[serde(serialize_with = "debug")]
    pub mount: Option<Mount>,
    pub axis_offset: Option<f64>,
    pub diameter: Option<f64>,
    /// SEFD [Jy] at the carrier ...
    pub sefd: Option<f64>,
    /// ... which is an estimate from the dish diameter (50 K, 50 % efficiency), not a catalogue value.
    pub sefd_estimated: bool,
    /// The lower elevation limit applied: the larger of the request's and the station's own.
    pub min_elevation: f64,
    /// The station's own upper elevation limit, if known.
    pub max_elevation: Option<f64>,
    /// The planner station catalogue has limits for this antenna (else only the request's applies).
    pub own_limits: bool,
    /// Slew rates [rad/s] of the first (azimuth or hour angle) and second axis, if known.
    pub slew: Option<(f64, f64)>,
    /// When the target is up, within the requested range.
    pub up: Vec<Interval>,
    /// Vacuum elevation of the target at the epochs of [`ObservingPlan::track`].
    pub elevation: Vec<f64>,
}

/// The target as seen from the geocentre at one epoch of the visibility grid.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct TrackPoint {
    #[serde(serialize_with = "iso")]
    pub utc: Epoch<Utc>,
    /// Astrometric ICRS position [rad].
    pub ra: f64,
    pub dec: f64,
    /// Distance [m] (light time times c).
    pub distance: Option<f64>,
    /// Angle to the Sun [rad].
    pub sun_separation: f64,
    /// Angular rate on the sky [rad/s].
    pub rate: f64,
    /// Stations that have the target up.
    pub stations_up: usize,
}

/// A candidate observing window. Windows are ranked by `baseline_hours`, the time integral of
/// the number of simultaneous baselines n (n - 1) / 2: the thermal noise of an image or of a
/// position falls with the square root of it, and more simultaneous baselines are also the
/// better instantaneous (u, v) coverage. `max_baseline` (the resolution) is given next to it
/// and breaks ties; it is not part of the rank, because a window that is long enough to matter
/// usually contains the longest baseline of the array anyway.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Window {
    #[serde(flatten)]
    pub span: Interval,
    /// Codes of the stations that are up at some time in the window.
    pub stations: Vec<String>,
    /// Fewest and most stations up together.
    pub fewest: usize,
    pub most: usize,
    pub baseline_hours: f64,
    /// Longest projected baseline [m] in the window (sampled every 20 minutes).
    pub max_baseline: f64,
    /// Smallest angle to the Sun [rad] and largest angular rate of the target [rad/s].
    pub min_sun_separation: f64,
    pub max_rate: f64,
}

/// Expected SNR of one scan on one baseline: `eta S sqrt(2 B t) / sqrt(SEFD_1 SEFD_2)` with the
/// unresolved flux density S, the recorded bandwidth B of one polarisation, the scan length t
/// and [`SYSTEM_EFFICIENCY`] (VLBA Observational Status Summary, baseline sensitivity).
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct BaselineSnr {
    /// Station codes.
    pub stations: [String; 2],
    pub snr: f64,
    /// At least one of the two SEFDs is an estimate from the dish diameter.
    pub estimated: bool,
}

/// One-scan SNR of a source over the array (stations without an SEFD, and stations that are
/// never up in the window, are left out).
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Snr {
    /// The most sensitive baseline.
    pub best: BaselineSnr,
    /// The median baseline.
    pub median: BaselineSnr,
    /// The least sensitive station against the most sensitive one: fringe fitting solves per
    /// antenna, so this is the baseline that has to detect the source.
    // ponytail: assumes the most sensitive antenna is in every scan; per-scan reference
    // antennas when a global array (no common visibility) is planned in earnest.
    pub weakest: BaselineSnr,
    /// Scan length [s] and bandwidth [Hz] the numbers are for.
    pub scan: f64,
    pub bandwidth: f64,
}

/// A phase-reference calibrator candidate. The list is ranked by `path_error`, a rule of thumb
/// that puts separation and flux density on one scale: the differential path error of the
/// separation, `separation x 2 cm` (Reid & Honma 2014, ARA&A 52, 339, eq. 8), in quadrature with
/// the path equivalent of the phase noise of one calibrator solution, `lambda / (2 pi SNR)` for
/// the SNR of [`Snr::weakest`]. Without SEFDs the separation alone ranks.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct PhaseCalibrator {
    /// J2000 name and IVS name.
    pub name: String,
    pub ivs: String,
    pub ra: f64,
    pub dec: f64,
    /// The position is the ICRF3 one (else the RFC's).
    pub icrf3: bool,
    /// Separation from the target at the start, the middle (to a minute) and the end of the
    /// window [rad] ...
    pub separation: [f64; 3],
    /// ... and at its closest.
    pub closest: f64,
    /// Comes within half of lambda / D of the largest dish of the plan: target and calibrator
    /// fit in one primary beam, at least for part of the window.
    pub in_beam: bool,
    /// Total (short baselines) and unresolved (long baselines) flux density in the band [Jy].
    pub flux_total: Option<f64>,
    pub flux_unresolved: f64,
    /// One calibrator scan.
    pub snr: Option<Snr>,
    /// `snr.weakest` reaches [`DETECTION_SNR`].
    pub detectable: bool,
    /// The ranking figure [m], see above.
    pub path_error: f64,
}

/// A fringe-finder candidate: bright ([`FRINGE_FINDER_FLUX`] unresolved or more) and up at the
/// stations that are observing. Ranked by `up` (mean over start, middle and end of the window),
/// then by flux; each fringe-finder scan takes the one of the list that most stations reach then.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct FringeFinder {
    pub name: String,
    pub ivs: String,
    pub ra: f64,
    pub dec: f64,
    pub flux_total: Option<f64>,
    pub flux_unresolved: f64,
    /// Unresolved over total flux density, where both are known.
    pub compactness: Option<f64>,
    /// Of the stations that have the target up at the start, the middle and the end of the
    /// window, the fraction that also reaches this source.
    pub up: [f64; 3],
    /// Separation from the target at the middle of the window [rad].
    pub separation: f64,
    /// One fringe-finder scan.
    pub snr: Option<Snr>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum Kind {
    FringeFinder,
    Calibrator,
    Target,
}

/// A source of the schedule; the target is one source per scan.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct PlannedSource {
    pub name: String,
    pub kind: Kind,
    /// ICRS position [rad]; for the target the geocentric astrometric position at mid-scan.
    pub ra: f64,
    pub dec: f64,
}

/// A station in a scan, with where it points at the start of the scan [rad].
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct ScanStation {
    pub code: String,
    pub az: f64,
    pub el: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct PlannedScan {
    /// `No0001`, ...
    pub name: String,
    #[serde(serialize_with = "iso")]
    pub start: Epoch<Utc>,
    /// Length [s].
    pub length: f64,
    pub source: String,
    pub kind: Kind,
    pub stations: Vec<ScanStation>,
}

/// (u, v, w) [m] of a station against the geocentre at the middle of a target scan; a baseline
/// is the difference of two stations of the same scan.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct UvPoint {
    /// Index into [`ObservingPlan::scans`].
    pub scan: usize,
    pub code: String,
    pub u: f64,
    pub v: f64,
    pub w: f64,
}

/// RULE OF THUMB for the precision of the target position relative to the calibrator, after
/// Reid & Honma (2014), "Microarcsecond Radio Astrometry", ARA&A 52, 339 (arXiv:1312.2871):
/// thermal `0.5 beam / SNR` with `beam = lambda / B` (their eq. 13), systematic
/// `separation x c dtau / B` with `c dtau` = 2 cm (their eq. 8 and its example: 10 uas for 1 deg
/// and 8000 km). Not an error budget: the paper itself notes that below 10 GHz the ionosphere
/// dominates the delay error, and the orbit, not the astrometry, may limit a spacecraft.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Precision {
    /// Longest projected baseline of the target scans [m] and `lambda / B` [rad].
    pub max_baseline: f64,
    pub beam: f64,
    /// SNR of the calibrator over all its scans and baselines. The SNR of the spacecraft signal
    /// is not known to the planner: use [`Precision::thermal_for`] with your own.
    pub snr: Option<f64>,
    /// `0.5 beam / snr` [rad].
    pub thermal: Option<f64>,
    /// Mean separation [rad] times [`DELAY_ERROR`] over `max_baseline` [rad].
    pub systematic: f64,
    /// Both in quadrature [rad].
    pub total: f64,
}

impl Precision {
    /// The thermal part [rad] for an image SNR.
    pub fn thermal_for(&self, snr: f64) -> f64 {
        0.5 * self.beam / snr
    }
}

/// The plan. Everything a front end shows is here; nothing refers back to the context.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct ObservingPlan {
    pub request: Request,
    /// Name and slug of the spacecraft; the slug is the target name for [`Context::target`].
    pub spacecraft: String,
    pub slug: String,
    /// How the orbit was obtained (`esa:MEX`, `horizons:-28`; empty if the context had it) and
    /// the `[[spacecraft]]` entry that reproduces it.
    pub orbit_source: String,
    pub orbit: Option<SpacecraftConfig>,
    pub setup: Setup,
    pub stations: Vec<PlannedStation>,
    /// The target from the geocentre over the requested range, on the visibility grid.
    pub track: Vec<TrackPoint>,
    /// Candidate windows, best first.
    pub windows: Vec<Window>,
    /// The window the rest of the plan is for: `windows[0]`.
    pub window: Option<Interval>,
    /// Phase calibrators along the track in the window, best first ...
    pub calibrators: Vec<PhaseCalibrator>,
    /// ... and the one that is scheduled.
    pub calibrator: Option<String>,
    pub fringe_finders: Vec<FringeFinder>,
    pub sources: Vec<PlannedSource>,
    pub scans: Vec<PlannedScan>,
    /// Predicted (u, v, w) of the target scans.
    pub uv: Vec<UvPoint>,
    pub precision: Option<Precision>,
    /// Which VEX sources are the spacecraft: (`MEX*`, `mex`) for `doppio::Plan::near_field`.
    pub near_field: (String, String),
    /// What was assumed, estimated or left out.
    pub notes: Vec<String>,
}

fn angle(a: Vec3, b: Vec3) -> f64 {
    a.cross(b).norm().atan2(a.dot(b))
}

/// Hour angle (west positive) and declination of the direction (az, el) at latitude `lat`.
fn ha_dec(az: f64, el: f64, lat: f64) -> (f64, f64) {
    let dec = (lat.sin() * el.sin() + lat.cos() * el.cos() * az.cos()).asin();
    (f64::atan2(-az.sin() * el.cos(), el.sin() * lat.cos() - el.cos() * lat.sin() * az.cos()), dec)
}

/// Horizon mask at `az`: linear between the listed points, flat beyond them.
fn mask(horizon: &[(f64, f64)], az: f64) -> f64 {
    let az = az.rem_euclid(TAU);
    let i = horizon.partition_point(|p| p.0 <= az);
    match (i.checked_sub(1).map(|k| horizon[k]), horizon.get(i)) {
        (Some(a), Some(b)) => a.1 + (b.1 - a.1) * (az - a.0) / (b.0 - a.0),
        (Some(p), None) | (None, Some(&p)) => p.1,
        (None, None) => 0.0,
    }
}

/// An antenna while planning.
struct Dish<'a> {
    obs: Observer,
    info: Option<&'a StationInfo>,
    lat: f64,
    min_el: f64,
}

impl Dish<'_> {
    fn equatorial(&self) -> bool {
        self.info.is_some_and(|i| i.mount == Some(Mount::Equatorial))
    }

    /// Can the antenna point at (az, el)?
    fn reaches(&self, az: f64, el: f64) -> bool {
        // NaN (no direction) is not reachable
        if el.is_nan() || el < self.min_el {
            return false;
        }
        let Some(info) = self.info else { return true };
        let inside = |limits: Option<(f64, f64)>, x: f64| limits.is_none_or(|(lo, hi)| (lo..=hi).contains(&x));
        // the horizon mask holds for every mount (Hartebeesthoek's is its only low limit)
        if !info.horizon.is_empty() && el < mask(&info.horizon, az) {
            return false;
        }
        if self.equatorial() {
            let (ha, dec) = ha_dec(az, el, self.lat);
            return inside(info.axis1_limits, ha) && inside(info.axis2_limits, dec);
        }
        info.elevation_limits().is_none_or(|(_, hi)| el <= hi)
    }

    fn rates(&self) -> Option<(f64, f64)> {
        let info = self.info.filter(|i| matches!(i.mount, Some(Mount::AzEl | Mount::Equatorial)))?;
        info.axis1_rate.zip(info.axis2_rate).filter(|r| r.0 > 0.0 && r.1 > 0.0)
    }

    /// Seconds to move between two directions (az, el): from the slew rates, else `allowance`.
    // ponytail: the shorter way round in azimuth and no acceleration; the cable wrap can force
    // the long way. Model the wrap (axis1 limits) if schedules with large slews get tight.
    fn slew(&self, from: (f64, f64), to: (f64, f64), allowance: f64) -> f64 {
        let Some((r1, r2)) = self.rates() else { return allowance };
        let (a, b) = match self.equatorial() {
            true => (ha_dec(from.0, from.1, self.lat), ha_dec(to.0, to.1, self.lat)),
            false => (from, to),
        };
        let first = (b.0 - a.0 + PI).rem_euclid(TAU) - PI;
        (first.abs() / r1).max((b.1 - a.1).abs() / r2)
    }
}

fn az_el(ctx: &Context, obs: &Observer, target: &Target, utc: Epoch<Utc>) -> Result<(f64, f64)> {
    let p = ctx.pointing(obs, target, utc, false)?;
    Ok((p.az, p.el))
}

/// The intervals in which `dish` reaches `target`, from the samples `ok` at `at(k)`: every
/// change between two samples is bisected to a second, to the side on which the target is up.
// ponytail: a rise and set between two samples (under two minutes up) is not seen.
fn up_intervals(
    ctx: &Context,
    dish: &Dish,
    target: &Target,
    ok: &[bool],
    at: impl Fn(usize) -> Epoch<Utc>,
) -> Result<Vec<Interval>> {
    let (mut out, mut start) = (Vec::new(), ok[0].then(|| at(0)));
    for k in 1..ok.len() {
        if ok[k] == ok[k - 1] {
            continue;
        }
        // `lo` keeps the state of sample k - 1
        let (mut lo, mut hi) = (at(k - 1), at(k));
        while hi.since(lo) > 1.0 {
            let mid = lo.shift(0.5 * hi.since(lo));
            let (az, el) = az_el(ctx, &dish.obs, target, mid)?;
            if dish.reaches(az, el) == ok[k - 1] { lo = mid } else { hi = mid }
        }
        match start.take() {
            Some(start) => out.push(Interval { start, stop: lo }),
            None => start = Some(hi),
        }
    }
    if let Some(start) = start {
        out.push(Interval { start, stop: at(ok.len() - 1) });
    }
    Ok(out)
}

/// Two-letter codes, unique within the plan: the planner catalogue's, else the station
/// catalogue's, else the first two letters of the name; a clash gets a letter and a digit.
fn codes(stations: &[StationPlan<'_>]) -> Vec<String> {
    let mut used: Vec<String> = Vec::new();
    for sp in stations {
        let derived = || {
            let mut c = sp.station.name.chars().filter(char::is_ascii_alphanumeric);
            let first = c.next().unwrap_or('X').to_ascii_uppercase();
            format!("{first}{}", c.next().unwrap_or('X').to_ascii_lowercase())
        };
        let wish = sp.info.map(|i| i.code.clone()).or_else(|| sp.station.code.clone());
        let mut code = wish.filter(|c| c.len() == 2 && c.is_ascii()).unwrap_or_else(derived);
        let mut n = 0;
        while used.iter().any(|u| u.eq_ignore_ascii_case(&code)) {
            code = format!("{}{n}", &code[..1]);
            n += 1;
        }
        used.push(code);
    }
    used
}

/// Baselines of the stations that have an SEFD: (a, b, 1 / sqrt(SEFD_a SEFD_b), estimated),
/// least sensitive first.
fn baselines(stations: &[PlannedStation]) -> Vec<(usize, usize, f64, bool)> {
    let mut out = Vec::new();
    for (a, x) in stations.iter().enumerate() {
        for (b, y) in stations.iter().enumerate().skip(a + 1) {
            if let (Some(p), Some(q)) = (x.sefd, y.sefd) {
                out.push((a, b, 1.0 / (p * q).sqrt(), x.sefd_estimated || y.sefd_estimated));
            }
        }
    }
    out.sort_by(|x, y| x.2.total_cmp(&y.2));
    out
}

/// One-scan SNR of a source of `flux` [Jy] on the baselines `pairs` for a scan of `scan` [s].
fn snr(
    stations: &[PlannedStation],
    pairs: &[(usize, usize, f64, bool)],
    flux: f64,
    setup: &Setup,
    scan: f64,
) -> Option<Snr> {
    let gain = SYSTEM_EFFICIENCY * flux * (2.0 * setup.total_bandwidth() * scan).sqrt();
    let on = |&(a, b, factor, estimated): &(usize, usize, f64, bool)| BaselineSnr {
        stations: [stations[a].code.clone(), stations[b].code.clone()],
        snr: gain * factor,
        estimated,
    };
    let best = pairs.last()?;
    // the most sensitive station is on the most sensitive baseline; the least sensitive one on the worst
    let sefd = |i: usize| stations[i].sefd.unwrap_or(f64::INFINITY);
    let strong = if sefd(best.0) <= sefd(best.1) { best.0 } else { best.1 };
    let weak = if sefd(pairs[0].0) >= sefd(pairs[0].1) { pairs[0].0 } else { pairs[0].1 };
    let joins = |p: &&(usize, usize, f64, bool)| (p.0 == strong && p.1 == weak) || (p.0 == weak && p.1 == strong);
    let weakest = pairs.iter().find(joins).unwrap_or(&pairs[0]);
    Some(Snr {
        best: on(best),
        median: on(&pairs[pairs.len() / 2]),
        weakest: on(weakest),
        scan,
        bandwidth: setup.total_bandwidth(),
    })
}

/// The RFC band of the flux densities for an observing band.
fn rfc_band(band: &str) -> Result<(Band, Option<String>)> {
    match band.to_ascii_lowercase().as_str() {
        "s" => Ok((Band::S, None)),
        "x" => Ok((Band::X, None)),
        "ka" => {
            Ok((Band::K, Some("Ka band: calibrator flux densities are those of the RFC at K band (22-24 GHz)".into())))
        }
        _ => Err(Error::parse("band", format!("{band:?} is not one of S, X, Ka"))),
    }
}

/// The stations of a request out of the planning view of a catalogue ([`library::plan_stations`]):
/// those named (catalogue name, alias or code; also the planner catalogue's names) and those of
/// the network that are in service and have a receiver at `frequency` [Hz]. An antenna that the
/// catalogue has under two names (latest positions within a metre, the rule of
/// `doppio_station::planning::join`) is taken once, under the name that comes first. The notes
/// say which antennas were left out.
pub fn select_stations<'a>(
    all: &[StationPlan<'a>],
    request: &Request,
    frequency: f64,
) -> Result<(Vec<StationPlan<'a>>, Vec<String>)> {
    let (mut out, mut notes): (Vec<StationPlan<'a>>, Vec<String>) = (Vec::new(), Vec::new());
    let mut add = |sp: &StationPlan<'a>| {
        // twice in the plan it would be a baseline of no length that counts in the
        // baseline-hours and in the SNR
        let here = sp.station.solutions.last().map(|s| s.pos);
        let same = |o: &&StationPlan| {
            let there = o.station.solutions.last().map(|s| s.pos);
            o.station.name == sp.station.name || matches!((here, there), (Some(a), Some(b)) if (a - b).norm() <= 1.0)
        };
        match out.iter().find(same) {
            None => out.push(*sp),
            Some(first) if first.station.name != sp.station.name => {
                let note = format!(
                    "{} lies within a metre of {}: one antenna under two names, planned once as {}",
                    sp.station.name, first.station.name, first.station.name
                );
                if !notes.contains(&note) {
                    notes.push(note);
                }
            }
            Some(_) => {}
        }
    };
    for name in &request.stations {
        let is = |s: &str| s.eq_ignore_ascii_case(name.trim());
        let named = |sp: &&StationPlan| {
            let st = sp.station;
            is(&st.name) || st.aliases.iter().any(|a| is(a)) || st.code.as_deref().is_some_and(is)
        };
        let listed = |sp: &&StationPlan| sp.info.is_some_and(|i| is(&i.code) || is(&i.name) || is(&i.sched_name));
        let found = all.iter().find(named).or_else(|| all.iter().find(listed));
        add(found.ok_or_else(|| Error::Missing(format!("station {name:?} in the station catalogue")))?);
    }
    if let Some(network) = &request.network {
        let member =
            |sp: &&StationPlan| sp.info.is_some_and(|i| i.networks.iter().any(|n| n.eq_ignore_ascii_case(network)));
        let members: Vec<&StationPlan> = all.iter().filter(member).collect();
        if members.is_empty() {
            return Err(Error::Missing(format!(
                "antennas of the network {network:?}: the planner station catalogue has no such network"
            )));
        }
        let (mut out_of_band, mut unplaced) = (Vec::new(), Vec::new());
        for sp in members {
            let info = sp.info.expect("a member has an entry");
            match (info.decommissioned, info.tabulated_sefd(frequency)) {
                (true, _) => {}
                (false, None) => out_of_band.push(sp.station.name.as_str()),
                // e.g. an antenna built after the range, or between two position solutions
                (false, Some(_)) if sp.station.itrs_state(request.from.to_tt()).is_err() => {
                    unplaced.push(sp.station.name.as_str())
                }
                (false, Some(_)) => add(sp),
            }
        }
        if !unplaced.is_empty() {
            notes.push(format!(
                "{network} antennas without a position at {}, left out: {}",
                request.from,
                unplaced.join(", ")
            ));
        }
        if !out_of_band.is_empty() {
            notes.push(format!(
                "{network} antennas without a catalogue SEFD at {:.1} GHz, left out: {}",
                frequency / 1e9,
                out_of_band.join(", ")
            ));
        }
    }
    if out.is_empty() {
        return Err(Error::parse("plan request", "no stations: name some, or a network"));
    }
    Ok((out, notes))
}

/// Builds the schedule one scan after the other.
struct Scheduler<'a> {
    ctx: &'a Context,
    dishes: &'a [Dish<'a>],
    codes: Vec<&'a str>,
    allowance: f64,
    /// Fewest stations a scan is worth: 2 for an interferometer, 1 for Doppler.
    need: usize,
    /// End of the last scan (or of the time a dropped scan would have taken).
    end: Epoch<Utc>,
    /// Where each antenna pointed at the end of the last scan, if it was in it.
    last: Vec<Option<(f64, f64)>>,
    scans: Vec<PlannedScan>,
    dropped: usize,
}

impl Scheduler<'_> {
    /// Schedule `length` seconds on `target` after the last scan. The gap is the longest slew of
    /// the stations that reach the source ([`MIN_GAP`] at least); a station is in the scan if it
    /// reaches the source at the start and at the end. With fewer than `need` stations the scan
    /// is dropped and its time passes. Returns the index of the scan.
    fn add(&mut self, source: &str, target: &Target, kind: Kind, length: f64) -> Result<Option<usize>> {
        let first = self.scans.is_empty() && self.dropped == 0;
        let around_finder =
            kind == Kind::FringeFinder || self.scans.last().is_some_and(|s| s.kind == Kind::FringeFinder);
        let allowance = self.allowance * if around_finder { 2.0 } else { 1.0 };
        let mut gap = if first { 0.0 } else { MIN_GAP };
        let mut candidates = Vec::new();
        for (i, dish) in self.dishes.iter().enumerate() {
            let to = az_el(self.ctx, &dish.obs, target, self.end.shift(gap))?;
            if dish.reaches(to.0, to.1) {
                candidates.push((i, self.last[i].map_or(0.0, |from| dish.slew(from, to, allowance))));
            }
        }
        gap = candidates.iter().fold(gap, |g, c| g.max(c.1));
        let start = self.end.shift(gap);
        let start = Epoch::<Utc>::new(start.day(), start.sec().ceil());
        let stop = start.shift(length);
        let (mut stations, mut last) = (Vec::new(), vec![None; self.dishes.len()]);
        for (i, _) in candidates {
            let dish = &self.dishes[i];
            let (a, b) = (az_el(self.ctx, &dish.obs, target, start)?, az_el(self.ctx, &dish.obs, target, stop)?);
            if dish.reaches(a.0, a.1) && dish.reaches(b.0, b.1) {
                stations.push(ScanStation { code: self.codes[i].to_string(), az: a.0, el: a.1 });
                last[i] = Some(b);
            }
        }
        self.end = stop;
        if stations.len() < self.need {
            (self.last, self.dropped) = (vec![None; self.dishes.len()], self.dropped + 1);
            return Ok(None);
        }
        self.last = last;
        let name = format!("No{:04}", self.scans.len() + 1);
        self.scans.push(PlannedScan { name, start, length, source: source.to_string(), kind, stations });
        Ok(Some(self.scans.len() - 1))
    }
}

/// Plan an observation of `craft` (found in `ctx` under its slug) with `stations` (see
/// [`select_stations`]; they must be stations of `ctx`) and the calibrator catalogue, in a
/// context that spans `request.from .. request.to`. [`plan_observation`] does all of that from a
/// data store.
pub fn plan(
    ctx: &Context,
    craft: &Spacecraft,
    stations: &[StationPlan<'_>],
    calibrators: &[Calibrator],
    request: &Request,
) -> Result<ObservingPlan> {
    let bad = |what: &str| Error::parse("plan request", what);
    let span = request.to.since(request.from);
    if span.is_nan() || span < GRID {
        return Err(bad("the time range is shorter than two minutes"));
    }
    // not a number, or under one step of the visibility grid: it would be planned as a window of
    // two minutes
    if request.duration.is_some_and(|d| d.is_nan() || d < GRID) {
        return Err(bad("the duration is not a length of two minutes or more: give one, or leave it out for each \
                        window as long as it lasts"));
    }
    if stations.is_empty() {
        return Err(bad("no stations"));
    }
    let (band, band_note) = rfc_band(&request.band)?;
    let nominal = library::band_centre(&request.band).ok_or_else(|| bad("unknown band"))?;
    let documented = craft.downlink(&request.band);
    let setup = Setup::template(&craft.slug, &request.band, documented.unwrap_or(nominal), documented.is_some());
    let (frequency, wavelength) = (setup.carrier, C / setup.carrier);
    let cycle = request.cycle.unwrap_or_else(|| default_cycle(frequency));
    // calibrator and target scans share what the cycle leaves after its two gaps
    let scan = ((cycle - 2.0 * request.slew_allowance) / 20.0).floor() * 10.0;
    if !request.doppler_only && scan < 60.0 {
        return Err(bad("the cycle leaves scans shorter than a minute: lengthen it or shorten the slew allowance"));
    }
    let mut notes: Vec<String> = band_note.into_iter().collect();
    if documented.is_none() {
        notes.push(format!(
            "no downlink carrier on record for {} at {} band: planned for the centre of the deep-space \
             allocation, {:.1} MHz",
            craft.name,
            request.band,
            nominal / 1e6
        ));
    }
    let (target, sun, geocentre) = (ctx.target(&craft.slug)?, ctx.target("sun")?, ctx.geocentre());

    // --- stations
    let codes = codes(stations);
    let mut dishes = Vec::new();
    let mut planned = Vec::new();
    for (sp, code) in stations.iter().zip(&codes) {
        let obs = ctx.observer(&sp.station.name)?;
        let solution = sp.station.solution(request.from.to_tt())?;
        let geodetic = obs.site().expect("a station").geodetic();
        let own = sp.info.and_then(|i| i.elevation_limits());
        let min_el = own.map_or(request.min_elevation, |l| l.0.max(request.min_elevation));
        let sefd = sp.sefd(frequency);
        let dish = Dish { obs, info: sp.info, lat: geodetic.lat, min_el };
        planned.push(PlannedStation {
            name: sp.station.name.clone(),
            code: code.clone(),
            lon: geodetic.lon,
            lat: geodetic.lat,
            height: geodetic.height,
            position: solution.pos.to_array(),
            velocity: solution.vel.to_array(),
            // the label of the TT epoch: 69 s of plate motion (2e-7 m) are not worth a time scale
            position_epoch: solution.epoch.mjd(),
            mount: sp.station.mount,
            axis_offset: sp.station.axis_offset,
            diameter: sp.diameter,
            sefd: sefd.map(|s| s.jy),
            sefd_estimated: sefd.is_some_and(|s| s.estimated),
            min_elevation: min_el,
            max_elevation: own.map(|l| l.1),
            own_limits: sp.info.is_some_and(|i| i.axis2_limits.is_some() || !i.horizon.is_empty()),
            slew: dish.rates(),
            up: Vec::new(),
            elevation: Vec::new(),
        });
        dishes.push(dish);
    }
    let names = |keep: &dyn Fn(&PlannedStation) -> bool| {
        planned.iter().filter(|s| keep(s)).map(|s| s.name.as_str()).collect::<Vec<_>>().join(", ")
    };
    for (what, list) in [
        (
            "SEFD estimated from the dish diameter (50 K, 50 % efficiency), not a catalogue value",
            names(&|s| s.sefd_estimated),
        ),
        ("no SEFD (dish diameter unknown): left out of the SNR", names(&|s| s.sefd.is_none())),
        ("no slew rates: the fixed allowance applies", names(&|s| s.slew.is_none())),
        ("no elevation limit of its own: only the requested minimum applies", names(&|s| !s.own_limits)),
    ] {
        if !list.is_empty() {
            notes.push(format!("{what}: {list}"));
        }
    }

    // --- visibility on the grid
    let cells = (span / GRID).ceil() as usize;
    let step = span / cells as f64;
    let at = |k: usize| request.from.shift(k as f64 * step);
    let n = cells + 1;
    type Look = (Vec<f64>, Vec<bool>, Vec<Interval>, Vec<Option<(f64, f64)>>);
    let looks: Vec<Look> = dishes
        .par_iter()
        .map(|dish| {
            let (mut el, mut ok, mut uv) = (Vec::with_capacity(n), Vec::with_capacity(n), Vec::new());
            for k in 0..n {
                let (az, e) = az_el(ctx, &dish.obs, &target, at(k))?;
                el.push(e);
                ok.push(dish.reaches(az, e));
                if k % UV_EVERY == 0 {
                    let b = ok[k].then(|| ctx.uvw(&geocentre, &dish.obs, &target, at(k))).transpose()?;
                    uv.push(b.map(|b| (b.x, b.y)));
                }
            }
            let up = up_intervals(ctx, dish, &target, &ok, at)?;
            Ok((el, ok, up, uv))
        })
        .collect::<Result<_>>()?;
    let (mut ok, mut coarse) = (Vec::new(), Vec::new());
    for (station, (el, flags, up, uv)) in planned.iter_mut().zip(looks) {
        (station.elevation, station.up) = (el, up);
        ok.push(flags);
        coarse.push(uv);
    }

    // --- the target and the Sun from the geocentre
    let sky: Vec<(f64, f64, Option<f64>, Vec3, Vec3)> = (0..n)
        .into_par_iter()
        .map(|k| {
            let (p, s) =
                (ctx.pointing(&geocentre, &target, at(k), false)?, ctx.pointing(&geocentre, &sun, at(k), false)?);
            Ok((p.ra, p.dec, p.light_time, Vec3::from_lon_lat(p.ra, p.dec), Vec3::from_lon_lat(s.ra, s.dec)))
        })
        .collect::<Result<_>>()?;
    let dir = |k: usize| sky[k].3;
    let track: Vec<TrackPoint> = (0..n)
        .map(|k| {
            let (a, b) = (k.saturating_sub(1), (k + 1).min(n - 1));
            TrackPoint {
                utc: at(k),
                ra: sky[k].0,
                dec: sky[k].1,
                distance: sky[k].2.map(|t| t * C),
                sun_separation: angle(dir(k), sky[k].4),
                rate: angle(dir(a), dir(b)) / ((b - a) as f64 * step),
                stations_up: ok.iter().filter(|flags| flags[k]).count(),
            }
        })
        .collect();

    // --- windows
    let pairs = |up: usize| (up * up.saturating_sub(1) / 2) as f64;
    let baseline_hours = |a: usize, b: usize| (a..b).map(|k| pairs(track[k].stations_up)).sum::<f64>() * step / 3600.0;
    let usable = |k: usize| {
        track[k].stations_up >= request.min_stations.max(1) && track[k].sun_separation >= request.min_sun_separation
    };
    let mut runs = Vec::new();
    let mut k = 0;
    while k < n {
        if !usable(k) {
            k += 1;
            continue;
        }
        let a = k;
        while k + 1 < n && usable(k + 1) {
            k += 1;
        }
        // a run of one sample is no window
        if k > a {
            let wanted = request.duration.map_or(k - a, |d| ((d / step).round() as usize).clamp(1, k - a));
            // the best placement of the wanted length in the run, tried every ten minutes
            let best = (a..=k - wanted)
                .step_by(5)
                .max_by(|&x, &y| baseline_hours(x, x + wanted).total_cmp(&baseline_hours(y, y + wanted)));
            let start = best.unwrap_or(a);
            runs.push((start, start + wanted));
        }
        k += 1;
    }
    let mut windows: Vec<Window> = runs
        .iter()
        .map(|&(a, b)| {
            let up_in = |i: usize| ok[i][a..=b].iter().any(|&u| u);
            let mut max_baseline = 0.0f64;
            for c in a.div_ceil(UV_EVERY)..=b / UV_EVERY {
                for (i, x) in coarse.iter().enumerate() {
                    for y in &coarse[i + 1..] {
                        if let (Some(p), Some(q)) = (x[c], y[c]) {
                            max_baseline = max_baseline.max((p.0 - q.0).hypot(p.1 - q.1));
                        }
                    }
                }
            }
            let ups = || track[a..=b].iter().map(|p| p.stations_up);
            Window {
                span: Interval { start: at(a), stop: at(b) },
                stations: (0..planned.len()).filter(|&i| up_in(i)).map(|i| codes[i].clone()).collect(),
                fewest: ups().min().unwrap_or(0),
                most: ups().max().unwrap_or(0),
                baseline_hours: baseline_hours(a, b),
                max_baseline,
                min_sun_separation: track[a..=b].iter().map(|p| p.sun_separation).fold(f64::INFINITY, f64::min),
                max_rate: track[a..=b].iter().map(|p| p.rate).fold(0.0, f64::max),
            }
        })
        .collect();
    let order = |x: &Window, y: &Window| {
        (y.baseline_hours, y.max_baseline).partial_cmp(&(x.baseline_hours, x.max_baseline)).unwrap()
    };
    runs.sort_by(|x, y| baseline_hours(y.0, y.1).total_cmp(&baseline_hours(x.0, x.1)));
    windows.sort_by(order);

    let mut out = ObservingPlan {
        request: request.clone(),
        spacecraft: craft.name.clone(),
        slug: craft.slug.clone(),
        orbit_source: String::new(),
        orbit: None,
        setup,
        stations: planned,
        track,
        window: windows.first().map(|w| w.span),
        windows,
        calibrators: Vec::new(),
        calibrator: None,
        fringe_finders: Vec::new(),
        sources: Vec::new(),
        scans: Vec::new(),
        uv: Vec::new(),
        precision: None,
        near_field: (String::new(), craft.slug.clone()),
        notes,
    };
    let Some(window) = out.window else {
        out.notes.push(format!(
            "no window: never {} stations up together with the Sun at least {:.0} deg away",
            request.min_stations,
            request.min_sun_separation / DEG
        ));
        return Ok(out);
    };
    // half a step is the rounding of the duration to the grid
    if let Some(asked) = request.duration.filter(|d| d - window.length() > 0.5 * step) {
        out.notes.push(format!(
            "the window is {:.1} h long, not the {:.1} h asked for: the duration is an upper limit, and windows are \
             ranked by baseline-hours",
            window.length() / 3600.0,
            asked / 3600.0
        ));
    }
    let (a, b) = runs.iter().map(|&(a, b)| (a, b)).find(|&(a, _)| at(a) == window.start).expect("the window of a run");
    let mid = (a + b) / 2;
    let largest = out.stations.iter().filter_map(|s| s.diameter).fold(0.0, f64::max);
    // sensitivity is that of the baselines that observe the target: a station that never has it
    // up in the window is in no target scan (the scheduler still puts it on a fringe finder or a
    // calibrator it reaches), and must not be the strong end of the baseline that has to detect
    // ponytail: up at some time in the window counts in full, also a station that sets after its
    // first minutes. Baselines per scan (see `Snr::weakest`) when such an array is planned.
    let in_window = |i: usize| out.windows[0].stations.contains(&out.stations[i].code);
    let baselines: Vec<_> = baselines(&out.stations).into_iter().filter(|p| in_window(p.0) && in_window(p.1)).collect();
    // the track, the calibrator separations and the positions in the schedule are geocentric (see
    // the module comment): say so when the stations do not share that direction
    let nearest = out.track[a..=b].iter().filter_map(|p| p.distance).fold(f64::INFINITY, f64::min);
    let parallax = doppio_core::constants::R_EARTH / nearest;
    if largest > 0.0 && parallax > 0.5 * wavelength / largest {
        out.notes.push(format!(
            "TOO CLOSE FOR THIS PLAN: at {:.0} km the stations see the target up to {:.2} deg from the geocentric \
             direction used for the track, the calibrators and the schedule positions (beam of the largest dish {:.3} deg); \
             visibility is per station and holds, pointings and calibrator choices do not",
            nearest / 1e3,
            parallax / DEG,
            wavelength / largest / DEG
        ));
    }

    // --- phase calibrators along the track
    let mut found: BTreeMap<&str, &Calibrator> = BTreeMap::new();
    for k in (a..=b).step_by(5).chain([b]) {
        let near = library::cone_search(
            calibrators,
            out.track[k].ra,
            out.track[k].dec,
            request.max_calibrator_separation,
            band,
            request.min_unresolved_flux,
        );
        found.extend(near.into_iter().map(|(c, _)| (c.name.as_str(), c)));
    }
    if let Some(name) = &request.calibrator {
        let is = |c: &&Calibrator| c.name.eq_ignore_ascii_case(name) || c.ivs.eq_ignore_ascii_case(name);
        let c = calibrators
            .iter()
            .find(is)
            .ok_or_else(|| Error::Missing(format!("source {name:?} in the calibrator catalogue")))?;
        found.insert(&c.name, c);
    }
    let separation = |c: &Calibrator, k: usize| angle(c.direction(), dir(k));
    out.calibrators = found
        .values()
        .map(|c| {
            let flux = c.flux(band);
            let unresolved = flux.unresolved.unwrap_or(0.0);
            let separation = [separation(c, a), separation(c, mid), separation(c, b)];
            let closest = (a..=b).map(|k| angle(c.direction(), dir(k))).fold(f64::INFINITY, f64::min);
            let snr = snr(&out.stations, &baselines, unresolved, &out.setup, scan);
            let weakest = snr.as_ref().map(|s| s.weakest.snr);
            let phase_noise = weakest.map_or(0.0, |s| wavelength / (TAU * s));
            PhaseCalibrator {
                name: c.name.clone(),
                ivs: c.ivs.clone(),
                ra: c.ra,
                dec: c.dec,
                icrf3: c.icrf3,
                separation,
                closest,
                in_beam: largest > 0.0 && closest < 0.5 * wavelength / largest,
                flux_total: flux.total,
                flux_unresolved: unresolved,
                detectable: weakest.is_some_and(|s| s >= DETECTION_SNR),
                snr,
                path_error: (separation.iter().sum::<f64>() / 3.0 * DELAY_ERROR).hypot(phase_noise),
            }
        })
        .collect();
    out.calibrators.sort_by(|x, y| x.path_error.total_cmp(&y.path_error));

    // --- fringe finders: bright, and up where the target is up at the start, middle and end
    let bright = |c: &&Calibrator| c.flux(band).unresolved.is_some_and(|f| f >= FRINGE_FINDER_FLUX);
    let mut finders: Vec<FringeFinder> = calibrators
        .par_iter()
        .filter(bright)
        .map(|c| {
            let source = Target::source(&c.name, c.ra, c.dec);
            let mut up = [0.0; 3];
            for (fraction, k) in up.iter_mut().zip([a, mid, b]) {
                // of the stations that are on the target then
                let observing = out.track[k].stations_up.max(1) as f64;
                for (dish, _) in dishes.iter().zip(&ok).filter(|(_, flags)| flags[k]) {
                    let (az, el) = az_el(ctx, &dish.obs, &source, at(k))?;
                    *fraction += f64::from(u8::from(dish.reaches(az, el))) / observing;
                }
            }
            let flux = c.flux(band);
            let unresolved = flux.unresolved.unwrap_or(0.0);
            Ok(FringeFinder {
                name: c.name.clone(),
                ivs: c.ivs.clone(),
                ra: c.ra,
                dec: c.dec,
                flux_total: flux.total,
                flux_unresolved: unresolved,
                compactness: flux.total.filter(|t| *t > 0.0).map(|t| unresolved / t),
                up,
                separation: angle(c.direction(), dir(mid)),
                snr: snr(&out.stations, &baselines, unresolved, &out.setup, FRINGE_FINDER_SCAN),
            })
        })
        .collect::<Result<_>>()?;
    let mean_up = |f: &FringeFinder| f.up.iter().sum::<f64>() / 3.0;
    finders.sort_by(|x, y| (mean_up(y), y.flux_unresolved).partial_cmp(&(mean_up(x), x.flux_unresolved)).unwrap());
    finders.truncate(FRINGE_FINDERS);
    out.fringe_finders = finders;

    // --- the schedule
    let prefix: String =
        craft.slug.chars().filter(char::is_ascii_alphanumeric).take(4).collect::<String>().to_uppercase();
    let prefix = if prefix.starts_with(|c: char| c.is_ascii_alphabetic()) { prefix } else { format!("SC{prefix}") };
    out.near_field.0 = format!("{prefix}*");
    let chosen = match &request.calibrator {
        Some(name) => {
            out.calibrators.iter().find(|c| c.name.eq_ignore_ascii_case(name) || c.ivs.eq_ignore_ascii_case(name))
        }
        None => out.calibrators.first(),
    };
    let calibrator = chosen.map(|c| (c.name.clone(), Target::source(&c.name, c.ra, c.dec), c.ra, c.dec));
    if !request.doppler_only && calibrator.is_none() {
        out.notes.push(format!(
            "no schedule: no calibrator of at least {} Jy within {:.1} deg of the track; widen the search or plan \
             Doppler only",
            request.min_unresolved_flux,
            request.max_calibrator_separation / DEG
        ));
        return Ok(out);
    }
    // a target scan ends before the target has left the scheduled position by DRIFT of the beam
    let max_rate = out.windows[0].max_rate;
    let hold = if largest > 0.0 && max_rate > 0.0 { DRIFT * wavelength / largest / max_rate } else { f64::INFINITY };
    let mut s = Scheduler {
        ctx,
        dishes: &dishes,
        codes: codes.iter().map(String::as_str).collect(),
        allowance: request.slew_allowance,
        need: if request.doppler_only { 1 } else { 2 },
        end: window.start,
        last: vec![None; dishes.len()],
        scans: Vec::new(),
        dropped: 0,
    };
    let mut sources: Vec<PlannedSource> = Vec::new();
    let on_target = |s: &mut Scheduler, sources: &mut Vec<PlannedSource>, length: f64| -> Result<()> {
        // the name is known only once the scan is placed
        if let Some(i) = s.add("", &target, Kind::Target, length)? {
            let scan = &mut s.scans[i];
            let p = ctx.pointing(&geocentre, &target, scan.start.shift(0.5 * length), false)?;
            let (h, m, _) = scan.start.hms();
            scan.source = format!("{prefix}{:03}-{h:02}{m:02}", scan.start.day_of_year());
            sources.push(PlannedSource { name: scan.source.clone(), kind: Kind::Target, ra: p.ra, dec: p.dec });
        }
        Ok(())
    };
    if request.doppler_only {
        let length = (hold / 10.0).floor().clamp(6.0, 120.0) * 10.0;
        while window.stop.since(s.end) >= request.slew_allowance + 60.0 {
            let room = window.stop.since(s.end) - request.slew_allowance;
            on_target(&mut s, &mut sources, length.min((room / 10.0).floor() * 10.0))?;
        }
    } else {
        let (cal_name, cal, ra, dec) = calibrator.as_ref().expect("checked above");
        sources.push(PlannedSource { name: cal_name.clone(), kind: Kind::Calibrator, ra: *ra, dec: *dec });
        let finders: Vec<(&FringeFinder, Target)> =
            out.fringe_finders.iter().map(|f| (f, Target::source(&f.name, f.ra, f.dec))).collect();
        // the fringe finder that most of the stations on the target a minute from now reach; the
        // first of the ranking in a tie
        let on_target_then: Vec<&[Interval]> = out.stations.iter().map(|st| st.up.as_slice()).collect();
        let find_fringes = |s: &mut Scheduler, sources: &mut Vec<PlannedSource>| -> Result<()> {
            let when = s.end.shift(60.0);
            let mut best: Option<(usize, usize)> = None;
            for (i, (_, source)) in finders.iter().enumerate() {
                let mut up = 0;
                for (dish, intervals) in s.dishes.iter().zip(&on_target_then) {
                    if intervals.iter().any(|x| x.contains(when)) {
                        let (az, el) = az_el(ctx, &dish.obs, source, when)?;
                        up += usize::from(dish.reaches(az, el));
                    }
                }
                if best.is_none_or(|b| up > b.1) {
                    best = Some((i, up));
                }
            }
            let Some((f, source)) = best.map(|b| &finders[b.0]) else { return Ok(()) };
            if s.add(&f.name, source, Kind::FringeFinder, FRINGE_FINDER_SCAN)?.is_some()
                && !sources.iter().any(|x| x.name == f.name)
            {
                sources.push(PlannedSource { name: f.name.clone(), kind: Kind::FringeFinder, ra: f.ra, dec: f.dec });
            }
            Ok(())
        };
        if scan > hold {
            out.notes.push(format!(
                "the target moves {:.2} of lambda/D of the largest dish during a target scan of {scan:.0} s: shorten the cycle",
                scan / hold * DRIFT
            ));
        }
        find_fringes(&mut s, &mut sources)?;
        let mut last_finder = s.end;
        s.add(cal_name, cal, Kind::Calibrator, scan)?;
        // room for target + calibrator, with their gaps
        while window.stop.since(s.end) >= 2.0 * (scan + request.slew_allowance) {
            on_target(&mut s, &mut sources, scan)?;
            s.add(cal_name, cal, Kind::Calibrator, scan)?;
            let room = window.stop.since(s.end) >= FRINGE_FINDER_SCAN + 3.0 * scan + 6.0 * request.slew_allowance;
            if room && s.end.since(last_finder) >= FRINGE_FINDER_EVERY - FRINGE_FINDER_SCAN {
                find_fringes(&mut s, &mut sources)?;
                last_finder = s.end;
                s.add(cal_name, cal, Kind::Calibrator, scan)?;
            }
        }
        // phase referencing needs both: a schedule without a scan on the calibrator, or without
        // one on the target, is none, and nothing of it is passed on
        // ponytail: one scan of each is enough to pass, so a calibrator that most cycles lose
        // still gives a schedule, with the dropped scans in a note. Try the next of the ranking,
        // or ask for a share of the cycles, when that happens in earnest.
        let kept = |kind: Kind| s.scans.iter().any(|x| x.kind == kind);
        let missing = match (kept(Kind::Calibrator), kept(Kind::Target)) {
            (false, _) => Some((cal_name.as_str(), "name another calibrator")),
            (true, false) => Some(("the target", "lengthen the range or the duration")),
            (true, true) => None,
        };
        if let Some((source, way_out)) = missing {
            let dropped = match s.dropped {
                0 => String::new(),
                n => format!(" ({n} scans dropped: fewer than 2 stations reach the source)"),
            };
            out.notes.push(format!(
                "no schedule: no scan on {source} fits the window{dropped}; {way_out}, or plan Doppler only"
            ));
            return Ok(out);
        }
        out.calibrator = Some(cal_name.clone());
    }
    if s.dropped > 0 {
        out.notes.push(format!("{} scans dropped: fewer than {} stations reach the source", s.dropped, s.need));
    }
    (out.scans, out.sources) = (s.scans, sources);

    // --- predicted (u, v) of the target scans, and the rule-of-thumb precision
    let mut max_baseline = 0.0f64;
    for (i, scan) in out.scans.iter().enumerate().filter(|(_, s)| s.kind == Kind::Target) {
        let first = out.uv.len();
        for st in &scan.stations {
            let dish = &dishes[codes.iter().position(|c| *c == st.code).expect("a station of the plan")];
            let b = ctx.uvw(&geocentre, &dish.obs, &target, scan.start.shift(0.5 * scan.length))?;
            out.uv.push(UvPoint { scan: i, code: st.code.clone(), u: b.x, v: b.y, w: b.z });
        }
        for (j, p) in out.uv[first..].iter().enumerate() {
            for q in &out.uv[first + j + 1..] {
                max_baseline = max_baseline.max((p.u - q.u).hypot(p.v - q.v));
            }
        }
    }
    if let (Some(name), true) = (&out.calibrator, max_baseline > 0.0) {
        let cal = out.calibrators.iter().find(|c| &c.name == name).expect("the scheduled calibrator");
        // all calibrator scans and baselines, added in quadrature
        let mut sum = 0.0;
        for scan in out.scans.iter().filter(|s| s.kind == Kind::Calibrator) {
            let on = |i: usize| scan.stations.iter().any(|st| st.code == out.stations[i].code);
            let gain =
                SYSTEM_EFFICIENCY * cal.flux_unresolved * (2.0 * out.setup.total_bandwidth() * scan.length).sqrt();
            sum += baselines.iter().filter(|p| on(p.0) && on(p.1)).map(|p| (gain * p.2).powi(2)).sum::<f64>();
        }
        let beam = wavelength / max_baseline;
        let snr = Some(sum.sqrt()).filter(|s| *s > 0.0);
        let thermal = snr.map(|s| 0.5 * beam / s);
        let systematic = cal.separation.iter().sum::<f64>() / 3.0 * DELAY_ERROR / max_baseline;
        out.precision = Some(Precision {
            max_baseline,
            beam,
            snr,
            thermal,
            systematic,
            total: systematic.hypot(thermal.unwrap_or(0.0)),
        });
    }
    Ok(out)
}

/// A note without the location of the reader's data store. Only an absolute root is rewritten: a
/// relative one such as `data` says nothing about the machine and would also match inside words.
fn hide_store_path(note: &str, store: &Store) -> String {
    let root = store.root();
    if root.is_absolute() { note.replace(&*root.to_string_lossy(), "the data store") } else { note.to_string() }
}

/// Plan from the data store: finds the spacecraft in the [`library`], obtains its orbit (unless
/// `config` already has a `[[spacecraft]]` of that name), builds a planning context for the
/// range (any date: what had to be assumed is in the notes of the plan), loads the calibrator
/// and the planner station catalogues, and calls [`plan`]. Returns the context too, for whoever
/// wants to compute more from it. Without the planner station catalogue in the store the plan is
/// made with dish-diameter SEFDs, the fixed slew allowance and the requested elevation limit,
/// and says so.
pub fn plan_observation(mut config: Config, store: &Store, request: &Request) -> Result<(Context, ObservingPlan)> {
    let crafts = library::all_spacecraft(store).or_else(|_| library::spacecraft())?;
    let craft = library::find_spacecraft(&crafts, &request.spacecraft)
        .ok_or_else(|| Error::Missing(format!("spacecraft {:?} in the library", request.spacecraft)))?;
    let (mut notes, mut orbit_source) = (Vec::new(), String::new());
    // first: a network is defined by this catalogue alone, so its absence ends the plan before
    // anything large is fetched
    let (infos, no_catalogue) = match (library::station_infos(store), &request.network) {
        (Ok(infos), _) => (infos, None),
        (Err(e), Some(network)) => {
            return Err(Error::Missing(format!(
                "the planner station catalogue, which says what the network {network:?} is ({e}); \
                 `doppio data fetch plan` fetches it"
            )));
        }
        (Err(e), None) => (Vec::new(), Some(e)),
    };
    if !config.spacecraft.iter().any(|s| s.name.eq_ignore_ascii_case(&craft.slug)) {
        let orbit = library::orbit(store, craft, request.from, request.to)?;
        notes.extend(orbit.notes);
        orbit_source = orbit.source;
        config.spacecraft.push(orbit.config);
    }
    let orbit = config.spacecraft.iter().find(|s| s.name.eq_ignore_ascii_case(&craft.slug)).cloned();
    let (ctx, grade) = library::planning_context(config, store, request.from, request.to)?;
    notes.extend(grade.notes);
    if let Some(e) = no_catalogue {
        notes.push(format!(
            "planner station catalogue not available ({e}): SEFDs are estimates from dish diameters, no slew \
             rates, no station elevation limits, no networks"
        ));
    }
    let calibrators = match library::calibrators(store) {
        Ok(list) => list,
        Err(e) if request.doppler_only => {
            notes.push(format!("calibrator catalogue not available ({e})"));
            Vec::new()
        }
        Err(e) => return Err(e),
    };
    let all = library::plan_stations(ctx.stations(), &infos);
    let carrier = craft.downlink(&request.band).or_else(|| library::band_centre(&request.band));
    let frequency =
        carrier.ok_or_else(|| Error::parse("band", format!("{:?} is not one of S, X, Ka", request.band)))?;
    let (stations, more) = select_stations(&all, request, frequency)?;
    notes.extend(more);
    let mut out = plan(&ctx, craft, &stations, &calibrators, request)?;
    out.notes.splice(0..0, notes);
    // the notes go into the VEX header, which is passed on: no path of someone's data store in it
    out.notes.iter_mut().for_each(|n| *n = hide_store_path(n, store));
    (out.orbit_source, out.orbit) = (orbit_source, orbit);
    Ok((ctx, out))
}

/// The target from the geocentre over a long range (weeks), before any array is chosen: where
/// it is on the sky, how far, how close to the Sun. What a search for the days worth planning
/// starts from; [`plan_observation`] is then asked about each of them.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct SkyTrack {
    /// Name and slug of the spacecraft.
    pub spacecraft: String,
    pub slug: String,
    /// As in [`ObservingPlan`]. With `orbit` in `Config::spacecraft`, plans inside the range are
    /// made on this very orbit and nothing more is fetched for it.
    pub orbit_source: String,
    pub orbit: Option<SpacecraftConfig>,
    /// From `from`, every `step` seconds; `stations_up` is 0 (no array is looked at).
    pub track: Vec<TrackPoint>,
    /// What was assumed (Earth orientation of a far date, orbit sources passed over).
    pub notes: Vec<String>,
}

/// [`SkyTrack`] of a spacecraft of the [`library`] over `from ..= to`, every `step` seconds. The
/// orbit is obtained as in [`plan_observation`], or from `source` (`esa:JUICE`, `horizons:-28`)
/// when one is named.
pub fn sky_track(
    mut config: Config,
    store: &Store,
    spacecraft: &str,
    source: Option<&str>,
    (from, to): (Epoch<Utc>, Epoch<Utc>),
    step: f64,
) -> Result<SkyTrack> {
    let span = to.since(from);
    if span.is_nan() || span <= 0.0 || step.is_nan() || step <= 0.0 {
        return Err(Error::parse("track request", "needs from < to and a step above zero"));
    }
    let crafts = library::all_spacecraft(store).or_else(|_| library::spacecraft())?;
    let craft = library::find_spacecraft(&crafts, spacecraft)
        .ok_or_else(|| Error::Missing(format!("spacecraft {spacecraft:?} in the library")))?;
    let (mut notes, mut orbit_source) = (Vec::new(), String::new());
    if let Some(token) = source {
        config.spacecraft.retain(|s| !s.name.eq_ignore_ascii_case(&craft.slug));
        config.spacecraft.push(library::orbit_from(store, craft, token, from, to)?);
        orbit_source = token.to_string();
    } else if !config.spacecraft.iter().any(|s| s.name.eq_ignore_ascii_case(&craft.slug)) {
        let orbit = library::orbit(store, craft, from, to)?;
        notes.extend(orbit.notes);
        orbit_source = orbit.source;
        config.spacecraft.push(orbit.config);
    }
    let orbit = config.spacecraft.iter().find(|s| s.name.eq_ignore_ascii_case(&craft.slug)).cloned();
    let (ctx, grade) = library::planning_context(config, store, from, to)?;
    notes.extend(grade.notes);
    let (target, sun, geocentre) = (ctx.target(&craft.slug)?, ctx.target("sun")?, ctx.geocentre());
    let n = (span / step).floor() as usize + 1;
    let at = |k: usize| from.shift(k as f64 * step);
    let sky: Vec<(crate::observe::Pointing, Vec3, Vec3)> = (0..n)
        .into_par_iter()
        .map(|k| {
            let (p, s) =
                (ctx.pointing(&geocentre, &target, at(k), false)?, ctx.pointing(&geocentre, &sun, at(k), false)?);
            let (here, sun) = (Vec3::from_lon_lat(p.ra, p.dec), Vec3::from_lon_lat(s.ra, s.dec));
            Ok((p, here, sun))
        })
        .collect::<Result<_>>()?;
    let track = (0..n)
        .map(|k| {
            let (a, b) = (k.saturating_sub(1), (k + 1).min(n - 1));
            TrackPoint {
                utc: at(k),
                ra: sky[k].0.ra,
                dec: sky[k].0.dec,
                distance: sky[k].0.light_time.map(|t| t * C),
                sun_separation: angle(sky[k].1, sky[k].2),
                rate: if b > a { angle(sky[a].1, sky[b].1) / ((b - a) as f64 * step) } else { 0.0 },
                stations_up: 0,
            }
        })
        .collect();
    notes.iter_mut().for_each(|n| *n = hide_store_path(n, store));
    Ok(SkyTrack { spacecraft: craft.name.clone(), slug: craft.slug.clone(), orbit_source, orbit, track, notes })
}

impl ObservingPlan {
    /// Projected baselines of the target scans: (scan index, station a, station b, u, v) [m].
    pub fn baselines_uv(&self) -> Vec<(usize, &str, &str, f64, f64)> {
        let mut out = Vec::new();
        for (i, p) in self.uv.iter().enumerate() {
            for q in self.uv[i + 1..].iter().take_while(|q| q.scan == p.scan) {
                out.push((p.scan, p.code.as_str(), q.code.as_str(), q.u - p.u, q.v - p.v));
            }
        }
        out
    }

    /// The schedule as a typed VEX experiment (one mode, the template [`Setup`]).
    pub fn experiment(&self) -> Experiment {
        let codes: Vec<String> = self.stations.iter().map(|s| s.code.clone()).collect();
        let stations = self.stations.iter().map(|s| vex::Station {
            code: s.code.clone(),
            site_name: s.name.clone(),
            site_id: s.code.clone(),
            position: Vec3::new(s.position[0], s.position[1], s.position[2]),
            velocity: Some(Vec3::new(s.velocity[0], s.velocity[1], s.velocity[2])),
            position_epoch: Some(Epoch::from_mjd(s.position_epoch)),
            axis_type: match s.mount {
                Some(Mount::AzEl) => AxisType::AzEl,
                Some(Mount::Equatorial | Mount::Richmond) => AxisType::HaDec,
                Some(Mount::XyNorth) => AxisType::XYNorthSouth,
                Some(Mount::XyEast) => AxisType::XYEastWest,
                None => AxisType::Other("unknown:unknown".into()),
            },
            // the VEX reader needs a number: an unknown offset is written as 0 and named in the header
            axis_offset: s.axis_offset.unwrap_or(0.0),
            clocks: Vec::new(),
        });
        let channel = |(i, &sky_freq): (usize, &f64)| vex::Channel {
            id: format!("CH{:02}", i + 1),
            sky_freq,
            sideband: Sideband::Upper,
            bandwidth: self.setup.bandwidth,
            bbc: format!("BBC{:02}", i + 1),
        };
        let (n, width) = (self.setup.channels.len(), self.setup.bandwidth / 1e6);
        let setup = vex::FreqSetup {
            name: format!("{:.2}MHz{n}x{width:.0}MHz", self.setup.channels.first().copied().unwrap_or(0.0) / 1e6),
            stations: codes,
            sample_rate: self.setup.sample_rate,
            channels: self.setup.channels.iter().enumerate().map(channel).collect(),
        };
        let kind = |k: Kind| if k == Kind::Target { "target" } else { "calibrator" };
        let source = |s: &PlannedSource| vex::Source {
            name: s.name.clone(),
            ra: s.ra,
            dec: s.dec,
            frame: "J2000".into(),
            source_type: Some(kind(s.kind).into()),
        };
        let scan = |s: &PlannedScan| vex::Scan {
            name: s.name.clone(),
            start: s.start,
            mode: self.setup.mode.clone(),
            sources: vec![s.source.clone()],
            stations: s
                .stations
                .iter()
                .map(|st| vex::ScanStation { code: st.code.clone(), data_good: 0.0, data_stop: s.length })
                .collect(),
        };
        let first = self.scans.first().map(|s| s.start);
        let prefix = self.near_field.0.trim_end_matches('*');
        Experiment {
            // like an experiment code: prefix, two-digit year, day of year
            name: first.map_or(prefix.to_string(), |t| format!("{prefix}{:02}{:03}", t.ymd().0 % 100, t.day_of_year())),
            description: Some(format!("doppio plan: {}", self.spacecraft)),
            nominal_start: first,
            nominal_stop: self.scans.last().map(|s| s.start.shift(s.length)),
            scans: self.scans.iter().map(scan).collect(),
            stations: stations.collect(),
            sources: self.sources.iter().map(source).collect(),
            modes: vec![vex::Mode { name: self.setup.mode.clone(), setups: vec![setup] }],
            eop: Vec::new(),
        }
    }

    /// The schedule as VEX 1.5 text (see `doppio_io::vex_write` for the blocks). The header says
    /// what the file is: a plan with a template frequency set-up, not validated against any
    /// station field system.
    pub fn vex(&self) -> String {
        let s = &self.setup;
        let mut header = vec![
            format!("doppio {} observation plan: {} ({})", env!("CARGO_PKG_VERSION"), self.spacecraft, self.slug),
            "NOT VALIDATED against any station field system or correlator: a plan, not a schedule to observe with."
                .into(),
            format!(
                "TEMPLATE frequency set-up: {} x {:.0} MHz upper sideband, {}CP, {}-bit, carrier {:.3} MHz{}.",
                s.channels.len(),
                s.bandwidth / 1e6,
                s.polarisation,
                s.bits,
                s.carrier / 1e6,
                if s.carrier_documented { "" } else { " (band centre: no carrier on record)" }
            ),
            "LO, IF, BBC and $DAS are placeholders; no $TRACKS/$BITSTREAMS, $PROCEDURES, $CLOCK, $EOP.".into(),
            format!(
                "Target: one source per scan ({}), the geocentric astrometric J2000 position at mid-scan.",
                self.near_field.0
            ),
            format!(
                "Products: doppio delay <this file> --near-field '{}={}' with the spacecraft:",
                self.near_field.0, self.near_field.1
            ),
        ];
        if let Some(o) = &self.orbit {
            let source = match (&o.mission, &o.horizons) {
                (Some(m), _) => format!("--spacecraft {m}"),
                (None, Some(h)) => {
                    format!("a configuration with [[spacecraft]] name = \"{}\", horizons = \"{h}\"", o.name)
                }
                (None, None) => format!("[[spacecraft]] name = \"{}\" as configured for the plan", o.name),
            };
            header.push(format!("  {source}"));
        }
        if let (Some(name), Some(w)) = (&self.calibrator, self.window) {
            header.push(format!(
                "Phase calibrator {name}; window {} .. {}.",
                format_vex_epoch(w.start),
                format_vex_epoch(w.stop)
            ));
        }
        let unknown: Vec<&str> =
            self.stations.iter().filter(|s| s.axis_offset.is_none()).map(|s| s.name.as_str()).collect();
        if !unknown.is_empty() {
            header.push(format!("Axis offset unknown, written as 0: {}.", unknown.join(", ")));
        }
        header.extend(self.notes.iter().map(|n| format!("note: {n}")));
        let antennas =
            self.stations.iter().map(|s| VexAntenna { code: s.code.clone(), rates: s.slew, diameter: s.diameter });
        let extra = VexExtra { header, antennas: antennas.collect(), lo: s.lo, polarisation: s.polarisation };
        write_vex(&self.experiment(), &extra)
    }
}
