//! Synthetic observations, for tests and benchmarks of this crate and of what is built on it.
//!
//! Two generators. [`observe`] is a made-up array from a seed, scaled to a longest baseline: uv
//! coverage and nothing else. [`Array::track`] puts named stations on the Earth and follows a
//! source, so that every visibility knows the elevation at its two stations and its frequency:
//! on such an [`Observation`], [`StationErrors`] injects what calibration has to take out (clocks,
//! zenith delays, an ionosphere, phase slips). A source is added with [`VisSet::add_point`] and
//! noise with [`add_noise`].
//!
//! Signs. The baseline projection of stations 1 and 2 counts station 1 minus station 2 (the
//! negative of the `UU` of a file, as [`VisSet`] has it), so that a source `(l, m)` from the phase
//! center has the phase `-2 pi (u l + v m)`. Its wavefront reaches station 2 later than station 1
//! by `tau = (u l + v m) / nu` more than that of the phase center. A delay `tau` [s] at station 2
//! minus station 1, whatever it comes from, turns the visibility by `-2 pi nu tau`: this is how
//! [`StationErrors`] is applied and how `doppio fringe` counts its residual delays.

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
const SIDEREAL_RATE: f64 = 2.0 * PI / 86164.0905;
/// Ionospheric phase delay is `-K_ION TEC / nu^2` seconds, the TEC in TEC units (1e16 / m^2).
const K_ION: f64 = 40.3e16 / C;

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
        let delay =
            of(&self.clock) + of(&self.zenith_delay) / elevation.sin() - K_ION * of(&self.ionosphere) / (freq * freq);
        let slipped: f64 = self.slips.iter().filter(|s| s.0 == station && time >= s.1).map(|s| s.2).sum();
        2.0 * PI * (slipped - freq * delay)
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
