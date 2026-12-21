//! Synthetic observations: the Earth-rotation coverage of a made-up array and Gaussian noise, both
//! from a seed. What the tests, the benchmark and the examples of this crate observe.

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
    /// The scans are spread evenly over this range of hour angle [h], centred on transit.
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
    // antennas in an equatorial frame (X towards the meridian of the array, Z north), flattened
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
/// towards the centre, with unit visibilities and weights: a coverage of any size for benchmarks.
pub fn scatter(n: usize, max_baseline: f64, seed: u64) -> VisSet {
    let mut rng = Rng::new(seed);
    let mut set = VisSet::default();
    for i in 0..n {
        let (r, a) = (max_baseline * rng.uniform(), 2.0 * PI * rng.uniform());
        set.push([r * a.cos(), r * a.sin(), 0.0], Complex::new(1.0, 0.0), 1.0, i as f64, (1, 2), 0);
    }
    set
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
}
