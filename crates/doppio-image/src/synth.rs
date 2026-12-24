//! Synthetic observations, for tests and benchmarks of this crate and of what is built on it.
//!
//! Three generators. [`observe`] is a made-up array from a seed, scaled to a longest baseline: uv
//! coverage and nothing else. [`Array::track`] puts named stations on the Earth and follows a
//! source, so that every visibility knows the elevation at its two stations and its frequency:
//! on such an [`Observation`], [`StationErrors`] injects what calibration has to take out (clocks,
//! zenith delays, an ionosphere, phase slips). A source is added with [`VisSet::add_point`] and
//! noise with [`add_noise`]. [`Array::nod`] is a phase-referencing run: the array goes round a
//! calibrator, a target and a check source that are degrees apart, and what comes out
//! ([`Nodded`]) is what a correlator writes, spectra of every baseline with each source at its
//! own phase center. The same [`StationErrors`] reach each source at its own elevation, which is
//! what phase referencing does not remove.
//!
//! Signs. The baseline projection of stations 1 and 2 counts station 1 minus station 2 (the
//! negative of the `UU` of a file, as [`VisSet`] has it), so that a source `(l, m)` from the phase
//! center has the phase `-2 pi (u l + v m)`. Its wavefront reaches station 2 later than station 1
//! by `tau = (u l + v m) / nu` more than that of the phase center. A delay `tau` [s] at station 2
//! minus station 1, whatever it comes from, turns the visibility by `-2 pi nu tau`: this is how
//! [`StationErrors`] is applied and what a correlator leaves of a model that is short by `tau`.
//! `doppio fringe` reports the slope of that phase over the band, `-tau`; the station solutions of
//! `doppio_fringe::antenna` count the delay itself, `+tau` at station 2.

use std::f64::consts::PI;

use crate::rng::Rng;
use crate::{Complex, VisSet};

/// An array and how long it observes.
#[derive(Clone, Copy, Debug)]
pub struct Coverage {
    pub antennas: usize,
    /// Length of the longest baseline [wavelengths].
    pub max_baseline: f64,
    /// Declination of the source [rad].
    pub dec: f64,
    /// The scans are spread evenly over this range of hour angle [h], centered on transit.
    pub hours: f64,
    pub scans: usize,
    /// Integrations per scan, `integration` seconds apart.
    pub per_scan: usize,
    pub integration: f64,
}

impl Default for Coverage {
    /// Ten antennas out to 400 million wavelengths (8600 km at 15 GHz), 8 h on a source at +30 deg.
    fn default() -> Coverage {
        Coverage {
            antennas: 10,
            max_baseline: 4e8,
            dec: 30f64.to_radians(),
            hours: 8.0,
            scans: 24,
            per_scan: 4,
            integration: 30.0,
        }
    }
}

/// The visibility set of `c`, with zero visibilities and unit weights: every baseline at every
/// integration, scans numbered.
pub fn observe(c: &Coverage, seed: u64) -> VisSet {
    let mut rng = Rng::new(seed);
    // antennas in an equatorial frame (X toward the meridian of the array, Z north), flattened
    // like a patch of the Earth
    let mut xyz: Vec<[f64; 3]> = (0..c.antennas)
        .map(|_| [0.4 * (rng.uniform() - 0.5), rng.uniform() - 0.5, 0.7 * (rng.uniform() - 0.5)])
        .collect();
    let mut longest: f64 = 0.0;
    for a in 0..c.antennas {
        for b in a + 1..c.antennas {
            let d: f64 = (0..3).map(|k| (xyz[b][k] - xyz[a][k]).powi(2)).sum();
            longest = longest.max(d.sqrt());
        }
    }
    let scale = c.max_baseline / longest.max(f64::MIN_POSITIVE);
    xyz.iter_mut().for_each(|p| p.iter_mut().for_each(|x| *x *= scale));

    let mut set = VisSet::default();
    let (sd, cd) = c.dec.sin_cos();
    let span = c.hours * 3600.0;
    for scan in 0..c.scans {
        let start = if c.scans > 1 { span * scan as f64 / (c.scans - 1) as f64 } else { span / 2.0 };
        for i in 0..c.per_scan {
            let time = start + c.integration * i as f64;
            // 15 degrees of hour angle an hour, near enough for a synthetic sky
            let hour_angle = (time - span / 2.0) / 3600.0 * 15f64.to_radians();
            let (sh, ch) = hour_angle.sin_cos();
            for a in 0..c.antennas {
                for b in a + 1..c.antennas {
                    let [x, y, z] = [0, 1, 2].map(|k| xyz[b][k] - xyz[a][k]);
                    let u = x * sh + y * ch;
                    let v = -x * sd * ch + y * sd * sh + z * cd;
                    let w = x * cd * ch - y * cd * sh + z * sd;
                    set.push([u, v, w], Complex::default(), 1.0, time, (a as u16 + 1, b as u16 + 1), 0);
                    *set.scan.last_mut().unwrap() = scan as u32;
                }
            }
        }
    }
    set
}

/// Add Gaussian noise of `sigma` [Jy] to the real and to the imaginary part of every visibility
/// and set the weights to `1 / sigma^2`.
pub fn add_noise(set: &mut VisSet, sigma: f64, seed: u64) {
    let mut rng = Rng::new(seed);
    for (vis, weight) in set.vis.iter_mut().zip(&mut set.weight) {
        let (a, b) = rng.normal2();
        *vis += Complex::new(sigma * a, sigma * b);
        *weight = 1.0 / (sigma * sigma);
    }
}

/// `n` visibilities scattered over the uv disc of radius `max_baseline` [wavelengths], denser
/// toward the center, with unit visibilities and weights: a coverage of any size for benchmarks.
pub fn scatter(n: usize, max_baseline: f64, seed: u64) -> VisSet {
    let mut rng = Rng::new(seed);
    let mut set = VisSet::default();
    for i in 0..n {
        let (r, a) = (max_baseline * rng.uniform(), 2.0 * PI * rng.uniform());
        set.push([r * a.cos(), r * a.sin(), 0.0], Complex::new(1.0, 0.0), 1.0, i as f64, (1, 2), 0);
    }
    set
}

/// Mean radius of the Earth [m]: the stations of an [`Array`] sit on a sphere.
const EARTH_RADIUS: f64 = 6_371_000.0;
const C: f64 = 299_792_458.0;
/// Radians of hour angle per second of time.
pub const SIDEREAL_RATE: f64 = 2.0 * PI / 86164.0905;
/// Ionospheric phase delay is `-K_ION TEC / nu^2` seconds, the TEC in TEC units (1e16 / m^2).
const K_ION: f64 = 40.3e16 / C;
/// Height of the thin shell the ionosphere is mapped through [m].
const ION_HEIGHT: f64 = 450_000.0;

/// How much longer than at the zenith the path through the troposphere is at `elevation` [rad]:
/// `1 / sin(el)`, a flat slab.
pub fn troposphere_mapping(elevation: f64) -> f64 {
    1.0 / elevation.sin()
}

/// The same for the ionosphere, a thin shell 450 km up.
pub fn ionosphere_mapping(elevation: f64) -> f64 {
    let x = EARTH_RADIUS * elevation.cos() / (EARTH_RADIUS + ION_HEIGHT);
    1.0 / (1.0 - x * x).sqrt()
}

/// Stations on the Earth: geocentric positions [m], X toward the meridian of longitude 0, Y toward
/// 90 deg east, Z north.
#[derive(Clone, Debug, PartialEq)]
pub struct Array {
    pub stations: Vec<[f64; 3]>,
}

/// How an [`Array`] follows a source.
#[derive(Clone, Debug, PartialEq)]
pub struct Track {
    /// Declination of the source [rad].
    pub dec: f64,
    /// Hour angle of the source at longitude 0 when the track starts [rad].
    pub hour_angle: f64,
    pub scans: usize,
    /// From the start of one scan to the start of the next [s].
    pub scan_spacing: f64,
    /// Integrations per scan, `integration` seconds apart.
    pub per_scan: usize,
    pub integration: f64,
    /// Sky frequency of each band [Hz].
    pub freq: Vec<f64>,
    /// A station below this elevation [rad] does not observe.
    pub min_elevation: f64,
}

impl Default for Track {
    /// Eight hours about transit at longitude 0 on a source at +30 deg, a two-minute scan every
    /// twenty minutes, one band at 8.4 GHz.
    fn default() -> Track {
        Track {
            dec: 30f64.to_radians(),
            hour_angle: -4.0 * 3600.0 * SIDEREAL_RATE,
            scans: 25,
            scan_spacing: 1200.0,
            per_scan: 4,
            integration: 30.0,
            freq: vec![8.4e9],
            min_elevation: 10f64.to_radians(),
        }
    }
}

/// What an [`Array`] saw: the visibilities (zero, with unit weights) and what calibration tests
/// need to know about each of them.
#[derive(Clone, Debug, PartialEq)]
pub struct Observation {
    pub vis: VisSet,
    /// Sky frequency of each band [Hz]; `vis.band` indexes it.
    pub freq: Vec<f64>,
    /// Elevation [rad] of the source at the two stations of each visibility.
    pub elevation: Vec<[f64; 2]>,
}

/// Errors of the stations, as calibration meets them. Every list is per station, in the order of
/// the array; a list left empty is all zeros.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct StationErrors {
    /// Clock offset [s]: the same delay at every elevation and frequency.
    pub clock: Vec<f64>,
    /// Error of the zenith delay of the troposphere [s]; it reaches the source as `1 / sin(el)`.
    pub zenith_delay: Vec<f64>,
    /// Error of the ionosphere along the line of sight [TEC units], constant: a phase delay of
    /// `-40.3e16 TEC / (c nu^2)` seconds.
    pub ionosphere: Vec<f64>,
    /// Clock rate [s/s]: the clock is late by `clock + clock_rate time`.
    pub clock_rate: Vec<f64>,
    /// Error of the vertical ionosphere [TEC units]; it reaches the source through
    /// [`ionosphere_mapping`].
    pub vertical_tec: Vec<f64>,
    /// A zenith delay that wanders, on top of `zenith_delay`.
    pub wander: Option<Walk>,
    /// Phase slips: (station, time [s], turns). From that time on the phase of the station is
    /// off by so many turns. A whole number of turns changes no visibility.
    pub slips: Vec<(usize, f64, f64)>,
}

impl Array {
    /// Stations at (latitude, longitude east) [deg] on a spherical Earth.
    pub fn at(sites: &[(f64, f64)]) -> Array {
        let place = |(lat, lon): &(f64, f64)| {
            let (lat, lon) = (lat.to_radians(), lon.to_radians());
            [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()].map(|x| x * EARTH_RADIUS)
        };
        Array { stations: sites.iter().map(place).collect() }
    }

    /// Elevation [rad] of the direction (`ra`, `dec`) [rad] at `station` (from 0) when the
    /// sidereal time at longitude 0 is `sidereal_time` [rad].
    pub fn elevation(&self, station: usize, ra: f64, dec: f64, sidereal_time: f64) -> f64 {
        let ((sd, cd), (sh, ch), p) = (dec.sin_cos(), (sidereal_time - ra).sin_cos(), self.stations[station]);
        ((p[0] * cd * ch - p[1] * cd * sh + p[2] * sd) / EARTH_RADIUS).asin()
    }

    /// Follow a source: every baseline of the stations that are above `min_elevation`, in every
    /// band, at every integration. Stations are numbered from 1 in the order of the array; the
    /// projection of a baseline is station 1 minus station 2 (see the module documentation).
    pub fn track(&self, t: &Track) -> Observation {
        let mut o = Observation { vis: VisSet::default(), freq: t.freq.clone(), elevation: Vec::new() };
        let (sd, cd) = t.dec.sin_cos();
        for scan in 0..t.scans {
            for i in 0..t.per_scan {
                let time = t.scan_spacing * scan as f64 + t.integration * i as f64;
                let (sh, ch) = (t.hour_angle + SIDEREAL_RATE * time).sin_cos();
                // the unit vector to the source
                let source = [cd * ch, -cd * sh, sd];
                let elevation: Vec<f64> = self
                    .stations
                    .iter()
                    .map(|p| ((p[0] * source[0] + p[1] * source[1] + p[2] * source[2]) / EARTH_RADIUS).asin())
                    .collect();
                for a in 0..self.stations.len() {
                    for b in a + 1..self.stations.len() {
                        if elevation[a] < t.min_elevation || elevation[b] < t.min_elevation {
                            continue;
                        }
                        let [x, y, z] = [0, 1, 2].map(|k| self.stations[a][k] - self.stations[b][k]);
                        let uvw =
                            [x * sh + y * ch, -x * sd * ch + y * sd * sh + z * cd, x * cd * ch - y * cd * sh + z * sd];
                        for (band, freq) in t.freq.iter().enumerate() {
                            let pair = (a as u16 + 1, b as u16 + 1);
                            o.vis.push(uvw.map(|m| m * freq / C), Complex::default(), 1.0, time, pair, band as u16);
                            *o.vis.scan.last_mut().unwrap() = scan as u32;
                            o.elevation.push([elevation[a], elevation[b]]);
                        }
                    }
                }
            }
        }
        o
    }
}

impl StationErrors {
    /// The phase [rad] these errors add at `station` (from 0) to a signal at `freq` [Hz], at
    /// `time` [s] and `elevation` [rad]: `-2 pi nu` times the delay of the clock, the troposphere
    /// and the ionosphere, plus the slips so far.
    pub fn phase(&self, station: usize, freq: f64, time: f64, elevation: f64) -> f64 {
        let of = |list: &[f64]| list.get(station).copied().unwrap_or(0.0);
        let zenith = of(&self.zenith_delay) + self.wander.as_ref().map_or(0.0, |w| w.at(station, time));
        let tec = of(&self.ionosphere) + of(&self.vertical_tec) * ionosphere_mapping(elevation);
        let delay = of(&self.clock) + of(&self.clock_rate) * time + zenith * troposphere_mapping(elevation)
            - K_ION * tec / (freq * freq);
        let slipped: f64 = self.slips.iter().filter(|s| s.0 == station && time >= s.1).map(|s| s.2).sum();
        2.0 * PI * (slipped - freq * delay)
    }
}

/// A zenith delay that wanders as a random walk: the wet troposphere between calibrator scans.
#[derive(Clone, Debug, PartialEq)]
pub struct Walk {
    /// Spacing of the values [s].
    pub step: f64,
    /// Per station: the zenith delay [s] at `0, step, 2 step, ...`; linear between them.
    pub zenith: Vec<Vec<f64>>,
}

impl Walk {
    /// A walk for each of `stations` over `duration` [s] that starts at zero and has gone
    /// `sigma sqrt(t)` [s] (one sigma) after `t` seconds.
    pub fn new(stations: usize, duration: f64, step: f64, sigma: f64, seed: u64) -> Walk {
        let mut rng = Rng::new(seed);
        let steps = (duration / step).ceil() as usize + 1;
        let walk = |_| {
            let mut at = 0.0;
            let next = |_| {
                let here = at;
                at += sigma * step.sqrt() * rng.normal2().0;
                here
            };
            (0..=steps).map(next).collect()
        };
        Walk { step, zenith: (0..stations).map(walk).collect() }
    }

    /// The zenith delay [s] of `station` at `time` [s]; 0 for a station it does not have.
    pub fn at(&self, station: usize, time: f64) -> f64 {
        let Some(values) = self.zenith.get(station).filter(|v| !v.is_empty()) else { return 0.0 };
        let x = (time / self.step).clamp(0.0, (values.len() - 1) as f64);
        let k = (x.floor() as usize).min(values.len().saturating_sub(2));
        match values.get(k + 1) {
            Some(next) => values[k] + (x - k as f64) * (next - values[k]),
            None => values[k],
        }
    }
}

/// A source of a phase-referencing run.
#[derive(Clone, Debug, PartialEq)]
pub struct Pointing {
    pub name: String,
    /// The phase center [rad]: where the correlator's model points.
    pub ra: f64,
    pub dec: f64,
    /// Flux density [Jy].
    pub flux: f64,
    /// Where the source is, from its phase center [rad]: east, north.
    pub offset: [f64; 2],
    /// Time on the source in each of its scans [s].
    pub dwell: f64,
    /// The channels of each band the source emits in, first and one past the last; `None`: all
    /// (a continuum source). A spacecraft carrier is one channel.
    pub line: Option<(usize, usize)>,
}

impl Pointing {
    /// A continuum source at its phase center (`ra`, `dec` in degrees).
    pub fn new(name: &str, ra: f64, dec: f64, flux: f64, dwell: f64) -> Pointing {
        let (ra, dec) = (ra.to_radians(), dec.to_radians());
        Pointing { name: name.into(), ra, dec, flux, offset: [0.0; 2], dwell, line: None }
    }
}

/// A phase-referencing run: the array goes round the sources of `cycle`, `cycles` times, and ends
/// on the first of them, so that everything in between is bracketed by it.
#[derive(Clone, Debug, PartialEq)]
pub struct Nodding {
    pub sources: Vec<Pointing>,
    /// One round, as indexes into `sources`; the calibrator first.
    pub cycle: Vec<usize>,
    pub cycles: usize,
    /// Time between two scans [s].
    pub slew: f64,
    /// Integration time [s]; a scan has `dwell / integration` of them.
    pub integration: f64,
    /// Sidereal time at longitude 0 when the run starts [rad].
    pub sidereal_time: f64,
    /// Frequency of the first channel of each band [Hz].
    pub freq: Vec<f64>,
    /// Channel spacing [Hz] and channels per band.
    pub channel_width: f64,
    pub channels: usize,
    /// A station below this elevation [rad] does not observe.
    pub min_elevation: f64,
    /// The scans of the run one by one, as indexes into `sources`, in place of `cycle` and
    /// `cycles`; empty: the cycles.
    pub schedule: Vec<usize>,
}

impl Default for Nodding {
    /// A 1 Jy calibrator at RA 150 deg, Dec +30 deg, a 0.2 Jy target 2 deg north of it and a 0.2 Jy
    /// check source 1.5 deg south and 1 deg of RA east: calibrator, target, calibrator, check, 12
    /// times, a minute on the calibrator and two on the others with 20 s between scans (two hours),
    /// 10 s integrations, two bands of 16 channels of 1 MHz at 8.4 GHz. The run starts two hours
    /// before the calibrator crosses the meridian of 106.2 deg west.
    fn default() -> Nodding {
        Nodding {
            sources: vec![
                Pointing::new("CAL", 150.0, 30.0, 1.0, 60.0),
                Pointing::new("TARGET", 150.0, 32.0, 0.2, 120.0),
                Pointing::new("CHECK", 151.0, 28.5, 0.2, 120.0),
            ],
            cycle: vec![0, 1, 0, 2],
            cycles: 12,
            slew: 20.0,
            integration: 10.0,
            sidereal_time: (150.0f64 + 106.2 - 30.0).to_radians(),
            freq: vec![8.4e9, 8.45e9],
            channel_width: 1e6,
            channels: 16,
            min_elevation: 10f64.to_radians(),
            schedule: Vec::new(),
        }
    }
}

/// What a phase-referencing run gave, as a correlator writes it: one row per baseline and
/// integration, with a spectrum in every band, each source at its own phase center.
#[derive(Clone, Debug, PartialEq)]
pub struct Nodded {
    pub sources: Vec<Pointing>,
    /// Frequency of the first channel of each band [Hz], channel spacing [Hz], channels per band.
    pub freq: Vec<f64>,
    pub channel_width: f64,
    pub channels: usize,
    pub integration: f64,
    pub stations: usize,
    /// Where the stations are on the Earth [m], and the sidereal time at longitude 0 at the start
    /// of the run [rad]: what a file of the run states its geometry with.
    pub positions: Vec<[f64; 3]>,
    pub sidereal_time: f64,
    /// Middle of the integration [s] from the start of the run.
    pub time: Vec<f64>,
    /// Stations of the row, counted from 1.
    pub baseline: Vec<(u16, u16)>,
    /// Index of the source into `sources`, and of the scan.
    pub source: Vec<usize>,
    pub scan: Vec<u32>,
    /// Baseline projection [s]: station 1 minus station 2 (see the module documentation), toward
    /// east, north and the source. Times the frequency it is in wavelengths.
    pub uvw: Vec<[f64; 3]>,
    /// Elevation [rad] of the source at the two stations.
    pub elevation: Vec<[f64; 2]>,
    /// Row-major `rows x bands x channels` [Jy].
    pub vis: Vec<Complex<f64>>,
    /// Noise of the real and of the imaginary part of every visibility [Jy]; 0 before
    /// [`Nodded::add_noise`].
    pub sigma: f64,
}

impl Array {
    /// Observe a phase-referencing run: every baseline of the stations that see the source of the
    /// scan above `min_elevation`, with the sources where their offsets put them and no errors.
    pub fn nod(&self, n: &Nodding) -> Nodded {
        let mut o = Nodded {
            sources: n.sources.clone(),
            freq: n.freq.clone(),
            channel_width: n.channel_width,
            channels: n.channels,
            integration: n.integration,
            stations: self.stations.len(),
            positions: self.stations.clone(),
            sidereal_time: n.sidereal_time,
            time: Vec::new(),
            baseline: Vec::new(),
            source: Vec::new(),
            scan: Vec::new(),
            uvw: Vec::new(),
            elevation: Vec::new(),
            vis: Vec::new(),
            sigma: 0.0,
        };
        let cycles = n.cycle.iter().cycle().take(n.cycle.len() * n.cycles).chain(n.cycle.first());
        let visits: Vec<usize> = if n.schedule.is_empty() { cycles.copied().collect() } else { n.schedule.clone() };
        let mut start = 0.0;
        for (scan, &index) in visits.iter().enumerate() {
            let source = &n.sources[index];
            let (sd, cd) = source.dec.sin_cos();
            for i in 0..(source.dwell / n.integration).round() as usize {
                let time = start + n.integration * (i as f64 + 0.5);
                let (sh, ch) = (n.sidereal_time + SIDEREAL_RATE * time - source.ra).sin_cos();
                let toward = [cd * ch, -cd * sh, sd];
                let elevation: Vec<f64> = self
                    .stations
                    .iter()
                    .map(|p| ((p[0] * toward[0] + p[1] * toward[1] + p[2] * toward[2]) / EARTH_RADIUS).asin())
                    .collect();
                for a in 0..self.stations.len() {
                    for b in a + 1..self.stations.len() {
                        if elevation[a] < n.min_elevation || elevation[b] < n.min_elevation {
                            continue;
                        }
                        let [x, y, z] = [0, 1, 2].map(|k| (self.stations[a][k] - self.stations[b][k]) / C);
                        let uvw =
                            [x * sh + y * ch, -x * sd * ch + y * sd * sh + z * cd, x * cd * ch - y * cd * sh + z * sd];
                        o.time.push(time);
                        o.baseline.push((a as u16 + 1, b as u16 + 1));
                        o.source.push(index);
                        o.scan.push(scan as u32);
                        o.uvw.push(uvw);
                        o.elevation.push([elevation[a], elevation[b]]);
                        let turns = uvw[0] * source.offset[0] + uvw[1] * source.offset[1];
                        for first in &n.freq {
                            for chan in 0..n.channels {
                                let emits = source.line.is_none_or(|(from, to)| (from..to).contains(&chan));
                                let freq = first + n.channel_width * chan as f64;
                                let flux = if emits { source.flux } else { 0.0 };
                                o.vis.push(Complex::from_polar(flux, -2.0 * PI * freq * turns));
                            }
                        }
                    }
                }
            }
            start += source.dwell + n.slew;
        }
        o
    }
}

impl Nodded {
    pub fn rows(&self) -> usize {
        self.time.len()
    }

    /// Frequency [Hz] of channel `chan` of `band`.
    pub fn frequency(&self, band: usize, chan: usize) -> f64 {
        self.freq[band] + self.channel_width * chan as f64
    }

    /// The spectrum of `row` in `band`.
    pub fn spectrum(&self, row: usize, band: usize) -> &[Complex<f64>] {
        let at = (row * self.freq.len() + band) * self.channels;
        &self.vis[at..at + self.channels]
    }

    /// Turn every visibility by the errors of its two stations, station 2 minus station 1, each at
    /// the elevation it sees the source of the row at.
    pub fn corrupt(&mut self, errors: &StationErrors) {
        let per_row = self.freq.len() * self.channels;
        for row in 0..self.rows() {
            let ((a, b), time, elevation) = (self.baseline[row], self.time[row], self.elevation[row]);
            for k in 0..per_row {
                let freq = self.frequency(k / self.channels, k % self.channels);
                let phase = errors.phase(usize::from(b) - 1, freq, time, elevation[1])
                    - errors.phase(usize::from(a) - 1, freq, time, elevation[0]);
                self.vis[row * per_row + k] *= Complex::from_polar(1.0, phase);
            }
        }
    }

    /// Add Gaussian noise of `sigma` [Jy] to the real and to the imaginary part of every channel.
    pub fn add_noise(&mut self, sigma: f64, seed: u64) {
        let mut rng = Rng::new(seed);
        for vis in &mut self.vis {
            let (a, b) = rng.normal2();
            *vis += Complex::new(sigma * a, sigma * b);
        }
        self.sigma = self.sigma.hypot(sigma);
    }
}

impl Observation {
    /// Turn every visibility by the errors of its two stations: station 2 minus station 1.
    pub fn corrupt(&mut self, errors: &StationErrors) {
        for i in 0..self.vis.len() {
            let (a, b) = self.vis.baseline[i];
            let (freq, time) = (self.freq[usize::from(self.vis.band[i])], self.vis.time[i]);
            let phase = errors.phase(usize::from(b) - 1, freq, time, self.elevation[i][1])
                - errors.phase(usize::from(a) - 1, freq, time, self.elevation[i][0]);
            self.vis.vis[i] *= Complex::from_polar(1.0, phase);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coverage_has_every_baseline_and_the_longest_one() {
        let c = Coverage::default();
        let set = observe(&c, 1);
        assert_eq!(set.len(), 45 * c.scans * c.per_scan);
        assert_eq!(set.n_scans(), c.scans);
        // |(u, v, w)| is the baseline length, the same at every hour angle
        let longest = (0..set.len()).map(|i| (set.u[i].powi(2) + set.v[i].powi(2) + set.w[i].powi(2)).sqrt());
        assert!((longest.fold(0.0, f64::max) / c.max_baseline - 1.0).abs() < 1e-12);
        assert_eq!(observe(&c, 1), set);
        assert_ne!(observe(&c, 2), set);
        let mut noisy = set.clone();
        add_noise(&mut noisy, 0.5, 3);
        assert_eq!(noisy.weight[0], 4.0);
        let power: f64 = noisy.vis.iter().map(|v| v.norm_sqr()).sum::<f64>() / noisy.len() as f64;
        assert!((power / 0.5 - 1.0).abs() < 0.05, "{power}");
    }

    /// The VLBA's Mauna Kea, Los Alamos and St. Croix, near enough.
    fn three() -> Array {
        Array::at(&[(19.8, -155.5), (35.8, -106.2), (17.8, -64.6)])
    }

    /// Eight hours about the transit at Los Alamos.
    fn over_america() -> Track {
        Track { hour_angle: 106.2f64.to_radians() - 4.0 * 3600.0 * SIDEREAL_RATE, ..Default::default() }
    }

    #[test]
    fn an_array_on_the_earth_follows_a_source() {
        // at the pole the elevation is the declination, whatever the hour
        let polar = Array::at(&[(90.0, 0.0), (0.0, 0.0)]);
        let track = Track { scans: 3, per_scan: 1, hour_angle: -0.3, ..Default::default() };
        let seen = polar.track(&track);
        assert_eq!((seen.vis.len(), seen.vis.n_scans()), (3, 3));
        assert!(seen.elevation.iter().all(|e| (e[0] - track.dec).abs() < 1e-12));
        // on the equator, at transit, it is 90 deg minus the declination
        let transit = polar.track(&Track { scans: 1, per_scan: 1, hour_angle: 0.0, ..Default::default() });
        assert!((transit.elevation[0][1] - 60f64.to_radians()).abs() < 1e-12);
        // |(u, v, w)| is the baseline in wavelengths; at transit of the middle of an east-west pair, v = w = 0
        let length = EARTH_RADIUS * 2f64.sqrt() * 8.4e9 / C;
        let uvw = (seen.vis.u[0].powi(2) + seen.vis.v[0].powi(2) + seen.vis.w[0].powi(2)).sqrt();
        assert!((uvw / length - 1.0).abs() < 1e-12);
        let pair = Array::at(&[(0.0, -10.0), (0.0, 10.0)]);
        let overhead = pair.track(&Track { dec: 0.0, scans: 1, per_scan: 1, hour_angle: 0.0, ..Default::default() });
        let east_west = 2.0 * EARTH_RADIUS * 10f64.to_radians().sin() * 8.4e9 / C;
        assert!((overhead.vis.u[0] / -east_west - 1.0).abs() < 1e-12, "u is negative for station 2 to the east");
        assert!(overhead.vis.v[0].abs() < 1e-3 && overhead.vis.w[0].abs() < 1e-3);
        // two bands: the same baseline, scaled; below the horizon nothing is seen
        let two = three().track(&Track { freq: vec![8.4e9, 8.5e9], ..over_america() });
        assert_eq!((two.vis.band[0], two.vis.band[1]), (0, 1));
        assert!((two.vis.u[1] / two.vis.u[0] - 8.5 / 8.4).abs() < 1e-12);
        assert!(two.elevation.iter().all(|e| e[0] >= track.min_elevation && e[1] >= track.min_elevation));
        assert!((200..3 * 2 * 25 * 4).contains(&two.vis.len()), "Mauna Kea and St. Croix share a part of the track");
    }

    /// A source moved on the sky and the delay of that move, worked out from the station vectors
    /// and injected as clocks, are the same visibilities: geometry and station errors have one sign.
    #[test]
    fn a_geometric_delay_injected_as_a_clock_is_the_moved_source() {
        let array = three();
        let hour_angle = 106.2f64.to_radians() + 0.3;
        let track = Track { scans: 1, per_scan: 1, hour_angle, freq: vec![8.4e9, 8.6e9], ..Default::default() };
        let (l, m) = (1.0 * crate::MAS, -0.5 * crate::MAS);
        let mut moved = array.track(&track);
        assert_eq!(moved.vis.len(), 6);
        moved.vis.add_point(1.0, l, m);

        // the source moves by l east and m north; the wavefront reaches a station at -x . s / c
        let ((sd, cd), (sh, ch)) = (track.dec.sin_cos(), hour_angle.sin_cos());
        let (east, north) = ([sh, ch, 0.0], [-sd * ch, sd * sh, cd]);
        let late = |x: &[f64; 3]| -(0..3).map(|k| x[k] * (l * east[k] + m * north[k])).sum::<f64>() / C;
        let clock: Vec<f64> = array.stations.iter().map(late).collect();
        // Los Alamos is east of Mauna Kea: a source moved east reaches it sooner, by tens of ps
        assert!((-1e-10..-5e-11).contains(&(clock[1] - clock[0])), "{:e}", clock[1] - clock[0]);
        let mut clocked = array.track(&track);
        clocked.vis.vis.iter_mut().for_each(|v| *v = Complex::new(1.0, 0.0));
        clocked.corrupt(&StationErrors { clock, ..Default::default() });
        for i in 0..moved.vis.len() {
            let (a, b) = (moved.vis.vis[i], clocked.vis.vis[i]);
            assert!((a - b).norm() < 1e-9 && a.arg().abs() > 0.5, "{:?}: {a} and {b}", moved.vis.baseline[i]);
        }
    }

    /// A phase-referencing run: the scans in their order, each source at its own elevation, an
    /// offset source and a line.
    #[test]
    fn a_nodding_run_goes_round_its_sources() {
        let mut plan = Nodding { cycles: 3, ..Default::default() };
        plan.sources[1].offset = [1.0 * crate::MAS, -0.5 * crate::MAS];
        plan.sources[2].line = Some((12, 13));
        let run = three().nod(&plan);
        // calibrator, target, calibrator, check, three times, and the calibrator once more
        let scans: Vec<(u32, usize)> = run.scan.iter().copied().zip(run.source.iter().copied()).collect();
        let mut order = scans.clone();
        order.dedup();
        let sources: Vec<usize> = order.iter().map(|s| s.1).collect();
        assert_eq!(sources, [0, 1, 0, 2, 0, 1, 0, 2, 0, 1, 0, 2, 0]);
        // 6 integrations on the calibrator and 12 on the others, three baselines each
        assert_eq!(run.rows(), 3 * (7 * 6 + 6 * 12));
        assert_eq!(run.vis.len(), run.rows() * 2 * 16);
        assert_eq!((run.time[0], run.baseline[0], run.baseline[2]), (5.0, (1, 2), (2, 3)));
        // the first scan of the target starts 80 s into the run
        let first = run.source.iter().position(|s| *s == 1).unwrap();
        assert_eq!(run.time[first], 85.0);
        // the target is 2 deg north of the calibrator: the elevations differ by up to that
        // (and by the 80 s the Earth has turned in)
        assert_eq!(run.baseline[first], (1, 2));
        let apart = (0..2).map(|k| (run.elevation[first][k] - run.elevation[0][k]).abs()).fold(0.0, f64::max);
        assert!((0.5f64.to_radians()..2.5f64.to_radians()).contains(&apart), "{}", apart.to_degrees());
        // the calibrator is at its phase center; the target's offset is the phase -2 pi nu (u l + v m)
        assert!(run.spectrum(0, 1).iter().all(|v| (*v - Complex::new(1.0, 0.0)).norm() < 1e-12));
        let uvw = run.uvw[first];
        let expected =
            -2.0 * PI * run.frequency(1, 5) * (uvw[0] * plan.sources[1].offset[0] + uvw[1] * plan.sources[1].offset[1]);
        let seen = run.spectrum(first, 1)[5];
        assert!((seen - Complex::from_polar(0.2, expected)).norm() < 1e-12 && expected.abs() > 0.3, "{expected}");
        // the baseline in seconds: Mauna Kea to Los Alamos is 16 ms of light
        let length = (uvw[0].powi(2) + uvw[1].powi(2) + uvw[2].powi(2)).sqrt();
        assert!((0.015..0.017).contains(&length), "{length}");
        // the check source is a line in channel 12 of each band
        let check = run.source.iter().position(|s| *s == 2).unwrap();
        let lit: Vec<usize> = (0..16).filter(|c| run.spectrum(check, 0)[*c].norm() > 0.0).collect();
        assert_eq!(lit, [12]);
        // noise of 0.3 Jy per part
        let mut noisy = run.clone();
        noisy.add_noise(0.3, 4);
        let power: f64 = noisy.vis.iter().zip(&run.vis).map(|(a, b)| (a - b).norm_sqr()).sum();
        assert!((power / (2.0 * 0.09 * run.vis.len() as f64) - 1.0).abs() < 0.03 && noisy.sigma == 0.3);
    }

    /// What the stations do to a nodding run: a clock that runs is the same for all sources, the
    /// atmosphere is not.
    #[test]
    fn errors_reach_each_source_at_its_own_elevation() {
        let clean = three().nod(&Nodding { cycles: 2, ..Default::default() });
        let turned = |errors: &StationErrors| {
            let mut run = clean.clone();
            run.corrupt(errors);
            run
        };
        let wrap = |x: f64| (x + PI).rem_euclid(2.0 * PI) - PI;
        // a clock at station 2, 3 ns late and running at 1e-12: -2 pi nu (3 ns + 1e-12 t) on 1-2
        let clock =
            turned(&StationErrors { clock: vec![0.0, 3e-9], clock_rate: vec![0.0, 1e-12], ..Default::default() });
        for row in (0..clock.rows()).filter(|r| clock.baseline[*r] == (1, 2)) {
            for (band, chan) in [(0, 0), (1, 15)] {
                let delay = 3e-9 + 1e-12 * clock.time[row];
                let expected = -2.0 * PI * clock.frequency(band, chan) * delay;
                let seen = clock.spectrum(row, band)[chan].arg() - clean.spectrum(row, band)[chan].arg();
                assert!(wrap(seen - expected).abs() < 1e-6, "{row}");
            }
        }
        // 3 ns turn the phase by 2 pi 15e6 x 3e-9 = 0.28 rad from one end of a band to the other
        let across = (clock.spectrum(0, 0)[15] * clock.spectrum(0, 0)[0].conj()).arg();
        assert!((across + 2.0 * PI * 15e6 * (3e-9 + 1e-12 * 5.0)).abs() < 1e-9);

        // a zenith delay of 30 ps at station 1: more of it on the source that is lower
        let wet = turned(&StationErrors { zenith_delay: vec![30e-12], ..Default::default() });
        let (cal, target) = (0, clean.source.iter().position(|s| *s == 1).unwrap());
        for row in [cal, target] {
            let expected = 2.0 * PI * wet.frequency(0, 0) * 30e-12 * troposphere_mapping(wet.elevation[row][0]);
            assert!(wrap(wet.spectrum(row, 0)[0].arg() - expected).abs() < 1e-9);
        }
        assert!((troposphere_mapping(30f64.to_radians()) - 2.0).abs() < 1e-12);
        // the vertical ionosphere through its shell: 1 at the zenith, 2.5 at 10 deg where 1 / sin is 5.8
        assert!((ionosphere_mapping(PI / 2.0) - 1.0).abs() < 1e-12);
        assert!((ionosphere_mapping(10f64.to_radians()) - 2.55).abs() < 0.01);
        let tec = turned(&StationErrors { vertical_tec: vec![0.0, 0.0, 2.0], ..Default::default() });
        let row = (0..tec.rows()).find(|r| tec.baseline[*r].1 == 3).unwrap();
        // a phase that is early: +2 pi K TEC / nu at station 2
        let expected = 2.0 * PI * K_ION * 2.0 * ionosphere_mapping(tec.elevation[row][1]) / tec.frequency(0, 0);
        assert!(wrap(tec.spectrum(row, 0)[0].arg() - expected).abs() < 1e-9 && expected.abs() > 0.1);

        // a zenith delay that wanders: zero at the start, sigma sqrt(t) after t, the same from a seed
        let walk = Walk::new(40, 3600.0, 10.0, 1e-13, 8);
        assert_eq!(walk, Walk::new(40, 3600.0, 10.0, 1e-13, 8));
        assert!(walk.zenith.iter().all(|z| z[0] == 0.0) && walk.at(40, 100.0) == 0.0);
        assert!((walk.at(3, 15.0) - (walk.zenith[3][1] + walk.zenith[3][2]) / 2.0).abs() < 1e-25);
        let end: f64 = (0..40).map(|s| walk.at(s, 3600.0).powi(2)).sum::<f64>() / 40.0;
        assert!((end.sqrt() / (1e-13 * 60.0) - 1.0).abs() < 0.3, "{}", end.sqrt());
        assert_eq!(walk.at(3, 1e9), *walk.zenith[3].last().unwrap());
        let wandering = turned(&StationErrors { wander: Some(walk.clone()), ..Default::default() });
        let row = wandering.rows() - 1;
        let (a, b) = wandering.baseline[row];
        let at = |station: u16, k: usize| {
            walk.at(usize::from(station) - 1, wandering.time[row]) * troposphere_mapping(wandering.elevation[row][k])
        };
        let expected = -2.0 * PI * wandering.frequency(0, 3) * (at(b, 1) - at(a, 0));
        assert!(wrap(wandering.spectrum(row, 0)[3].arg() - expected).abs() < 1e-9 && expected.abs() > 1e-3);
    }

    #[test]
    fn station_errors_turn_the_phases_as_calibration_meets_them() {
        let track = Track { freq: vec![8.4e9, 8.6e9], ..over_america() };
        let clean = {
            let mut o = three().track(&track);
            o.vis.vis.iter_mut().for_each(|v| *v = Complex::new(1.0, 0.0));
            o
        };
        let turned = |errors: &StationErrors| {
            let mut o = clean.clone();
            o.corrupt(errors);
            o
        };
        let wrap = |x: f64| (x + PI).rem_euclid(2.0 * PI) - PI;
        // a clock 20 ps late at station 2: -2 pi nu tau on baseline 1-2, +2 pi nu tau on 2-3
        let clock = turned(&StationErrors { clock: vec![0.0, 20e-12, 0.0], ..Default::default() });
        for i in 0..clock.vis.len() {
            let sign = match clock.vis.baseline[i] {
                (1, 2) => -1.0,
                (2, 3) => 1.0,
                _ => 0.0,
            };
            let expected = sign * 2.0 * PI * clock.freq[usize::from(clock.vis.band[i])] * 20e-12;
            assert!(wrap(clock.vis.vis[i].arg() - expected).abs() < 1e-9);
        }
        // a zenith delay grows as the source sinks; an ionosphere falls with the frequency
        let wet = turned(&StationErrors { zenith_delay: vec![10e-12], ..Default::default() });
        let i = (0..wet.vis.len()).find(|i| wet.vis.baseline[*i].0 == 1 && wet.vis.band[*i] == 0).unwrap();
        let expected = 2.0 * PI * 8.4e9 * 10e-12 / wet.elevation[i][0].sin();
        assert!(wrap(wet.vis.vis[i].arg() - expected).abs() < 1e-9);
        let tec = turned(&StationErrors { ionosphere: vec![0.0, 0.0, 0.1], ..Default::default() });
        let i = (0..tec.vis.len()).find(|i| tec.vis.baseline[*i].1 == 3 && tec.vis.band[*i] == 0).unwrap();
        let (low, high) = (tec.vis.vis[i].arg(), tec.vis.vis[i + 1].arg());
        assert!((low - 2.0 * PI * K_ION * 0.1 / 8.4e9).abs() < 1e-9 && (high / low - 8.4 / 8.6).abs() < 1e-9);
        // a slip of a third of a turn at station 1 from 3000 s on; a whole turn is no slip
        let slip = turned(&StationErrors { slips: vec![(0, 3000.0, 1.0 / 3.0)], ..Default::default() });
        for i in 0..slip.vis.len() {
            let expected =
                if slip.vis.baseline[i].0 == 1 && slip.vis.time[i] >= 3000.0 { -2.0 * PI / 3.0 } else { 0.0 };
            assert!(wrap(slip.vis.vis[i].arg() - expected).abs() < 1e-9);
        }
        assert!(
            turned(&StationErrors { slips: vec![(1, 0.0, 2.0)], ..Default::default() })
                .vis
                .vis
                .iter()
                .all(|v| (v - Complex::new(1.0, 0.0)).norm() < 1e-9)
        );
        // station errors cancel around a triangle: the closure phase of a point source stays 0
        let all = turned(&StationErrors {
            clock: vec![1e-10, -3e-11, 5e-11],
            zenith_delay: vec![2e-11, 1e-11, -4e-11],
            ionosphere: vec![0.3, -0.2, 0.1],
            slips: vec![(2, 6000.0, 0.4)],
            clock_rate: vec![0.0, 1e-13, -2e-13],
            vertical_tec: vec![1.0, 0.5, -1.0],
            wander: Some(Walk::new(3, 30000.0, 60.0, 1e-13, 2)),
        });
        let mut closures = 0;
        for i in 0..all.vis.len() {
            if all.vis.baseline[i] == (1, 2) && i + 4 < all.vis.len() && all.vis.baseline[i + 4] == (2, 3) {
                assert_eq!((all.vis.baseline[i + 2], all.vis.time[i + 4]), ((1, 3), all.vis.time[i]));
                let closure = all.vis.vis[i] * all.vis.vis[i + 4] * all.vis.vis[i + 2].conj();
                assert!(closure.arg().abs() < 1e-9 && all.vis.vis[i].arg().abs() > 1e-3);
                closures += 1;
            }
        }
        assert!(closures > 50, "{closures}");
    }
}
