//! What thermal noise alone can do to a map: its rms, and the height its strongest peak stays
//! below. Deconvolution and self-calibration start from a peak above that height or not at all.

use std::f64::consts::{PI, TAU};

use crate::{DirtyImage, VisSet, imaging_weights};

/// The chance that noise alone, somewhere in the field, exceeds the detection level.
pub const FALSE_ALARM: f64 = 1e-3;

/// Weights within this factor of the scatter of the data (in sigma) are taken at their word.
const TRUSTED: f64 = 2.0;
/// Pairs of successive visibilities needed to measure the scatter.
const MIN_PAIRS: usize = 30;

/// Thermal noise in a map.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Noise {
    /// Rms of the map [Jy/beam].
    pub sigma: f64,
    /// `sigma` over what the weights predict: 1 where the scatter of the data does not contradict them.
    pub scale: f64,
    /// Detection level in `sigma`: noise of either sign exceeds it with the chance [`FALSE_ALARM`].
    pub factor: f64,
    /// Independent noise peaks in the field, roughly: its area over `2 pi` correlation areas.
    pub cells: f64,
}

impl Noise {
    pub fn of(vis: &VisSet, map: &DirtyImage) -> Noise {
        let scale = match scatter(vis) {
            Some(s) if !(1.0 / TRUSTED..=TRUSTED).contains(&s) => s,
            _ => 1.0,
        };
        // The noise of a map is a stationary Gaussian field. Its spectrum is the variance each
        // visibility adds, and the second moments of that are the variances of its two slopes.
        let weight = imaging_weights(vis, map.weighting, map.n, map.cell);
        let (mut total, mut xx, mut xy, mut yy) = (0.0, 0.0, 0.0, 0.0);
        for (i, w) in weight.iter().enumerate() {
            let power = w * w / vis.weight[i];
            let (x, y) = (TAU * vis.u[i] * map.cell, TAU * vis.v[i] * map.cell);
            total += power;
            xx += power * x * x;
            xy += power * x * y;
            yy += power * y * y;
        }
        let (xx, xy, yy) = (xx / total, xy / total, yy / total);
        let side = map.n as f64;
        let area = side * side * (xx * yy - xy * xy).max(0.0).sqrt();
        let edge = side * (xx.sqrt() + yy.sqrt());
        Noise { sigma: scale * map.noise, scale, factor: level(area, edge), cells: (area / TAU).max(1.0) }
    }

    /// The detection level [Jy/beam].
    pub fn limit(&self) -> f64 {
        self.factor * self.sigma
    }
}

/// The level that a unit Gaussian field exceeds, up or down, with the chance [`FALSE_ALARM`]: the
/// expected Euler characteristic of the region above `t` (Adler and Taylor 2007, theorem 12.4.1),
/// for a field of `area` and half perimeter `edge` in units of the inverse rms slope.
fn level(area: f64, edge: f64) -> f64 {
    let chance = |t: f64| {
        let g = (-0.5 * t * t).exp();
        // the tail of the normal distribution, from above
        let tail = g / (t * TAU.sqrt());
        2.0 * (area * t * g / TAU.powf(1.5) + edge * g / TAU + tail)
    };
    let (mut low, mut high) = (2.0, 40.0);
    for _ in 0..60 {
        let mid = 0.5 * (low + high);
        if chance(mid) > FALSE_ALARM { low = mid } else { high = mid }
    }
    high
}

/// Successive samples of a baseline and band within a scan: the sky hardly changes from one to
/// the other and their noise is independent. Pairs further apart in the uv plane than 1 % of the
/// longest baseline are left out (120 s on an Earth track): there it does change. Empty with
/// fewer than [`MIN_PAIRS`] of them.
pub(crate) fn successive(vis: &VisSet) -> Vec<(usize, usize)> {
    let mut order: Vec<usize> = (0..vis.len()).collect();
    let key = |i: usize| (vis.baseline[i], vis.band[i], vis.scan[i]);
    order.sort_by(|&a, &b| key(a).cmp(&key(b)).then(vis.time[a].total_cmp(&vis.time[b])));
    let near = 0.01 * vis.uv_max();
    let close = |a: usize, b: usize| (vis.u[a] - vis.u[b]).hypot(vis.v[a] - vis.v[b]) <= near;
    let pairs: Vec<_> =
        order.windows(2).map(|p| (p[0], p[1])).filter(|&(a, b)| key(a) == key(b) && close(a, b)).collect();
    if pairs.len() < MIN_PAIRS { Vec::new() } else { pairs }
}

/// The noise of a visibility over what its weight says, from the differences of successive
/// samples; `None` without enough of them.
fn scatter(vis: &VisSet) -> Option<f64> {
    let mut chi: Vec<f64> = successive(vis)
        .iter()
        .map(|&(a, b)| (vis.vis[b] - vis.vis[a]).norm_sqr() / (1.0 / vis.weight[a] + 1.0 / vis.weight[b]))
        .collect();
    if chi.is_empty() {
        return None;
    }
    let mid = chi.len() / 2;
    // the median of a chi^2 with two degrees of freedom is 2 ln 2
    Some((*chi.select_nth_unstable_by(mid, f64::total_cmp).1 / (2.0 * std::f64::consts::LN_2)).sqrt())
}

/// The scatter that a robust rms over the field has for noise alone, relative.
pub(crate) fn rms_error(cells: f64) -> f64 {
    // the median absolute deviation of N normal deviates has the relative error 1.17 / sqrt(N);
    // a field has about 4 pi / 2 of them per 2 pi correlation areas
    1.17 / (PI * cells).sqrt()
}
