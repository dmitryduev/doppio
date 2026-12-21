//! Imaging weights: how much each visibility counts in the dirty image.
//!
//! Natural weights are the data weights (`1 / sigma^2`): the lowest noise, a beam shaped by where
//! the array has most baselines. Uniform weights divide by the summed weight of the uv cell a
//! visibility falls in (the cell of an `n x n` image of `cell` rad is `1 / (n cell)` wavelengths),
//! so every sampled cell counts the same: the narrowest beam, more noise. Robust weights
//! (Briggs 1995) go from one to the other with `R` from +2 to -2.

use crate::VisSet;

/// The weighting of a dirty image.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Weighting {
    Natural,
    Uniform,
    /// Briggs' robustness `R`: -2 is close to uniform, +2 close to natural.
    Robust(f64),
}

impl std::fmt::Display for Weighting {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Weighting::Natural => f.write_str("natural"),
            Weighting::Uniform => f.write_str("uniform"),
            Weighting::Robust(r) => write!(f, "robust {r}"),
        }
    }
}

/// The imaging weight of every visibility for an `n x n` image of `cell` [rad].
pub fn imaging_weights(vis: &VisSet, weighting: Weighting, n: usize, cell: f64) -> Vec<f64> {
    if weighting == Weighting::Natural {
        return vis.weight.clone();
    }
    // the summed weight of each uv cell, a visibility counted at (u, v) and at (-u, -v)
    let per_wavelength = n as f64 * cell;
    let at = |x: f64| ((x * per_wavelength).round() as i64 + n as i64 / 2).clamp(0, n as i64 - 1) as usize;
    let cells = |i: usize| [at(vis.v[i]) * n + at(vis.u[i]), at(-vis.v[i]) * n + at(-vis.u[i])];
    let mut density = vec![0.0; n * n];
    for i in 0..vis.len() {
        for c in cells(i) {
            density[c] += vis.weight[i];
        }
    }
    let f2 = match weighting {
        Weighting::Robust(r) => {
            let sum: f64 = 2.0 * vis.weight.iter().sum::<f64>();
            let squares: f64 = density.iter().map(|d| d * d).sum();
            (5.0 * 10f64.powf(-r)).powi(2) / (squares / sum)
        }
        _ => 0.0,
    };
    (0..vis.len())
        .map(|i| {
            let d = density[cells(i)[0]];
            match weighting {
                Weighting::Uniform => vis.weight[i] / d,
                _ => vis.weight[i] / (1.0 + d * f2),
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::synth::{Coverage, observe};

    #[test]
    fn uniform_flattens_the_cells_and_robust_runs_between() {
        let vis = observe(&Coverage::default(), 4);
        let (n, cell) = (64, 1.0 / (4.0 * vis.uv_max()));
        let natural = imaging_weights(&vis, Weighting::Natural, n, cell);
        assert_eq!(natural, vis.weight);
        // uniform: the weights of a cell (with its mirror) sum to one, so all sum to the number of
        // sampled cells over two
        let uniform = imaging_weights(&vis, Weighting::Uniform, n, cell);
        let mut sampled = std::collections::HashSet::new();
        for i in 0..vis.len() {
            let at = |x: f64| (x * n as f64 * cell).round() as i64;
            sampled.insert((at(vis.u[i]), at(vis.v[i])));
            sampled.insert((at(-vis.u[i]), at(-vis.v[i])));
        }
        let total: f64 = uniform.iter().sum();
        assert!((total - sampled.len() as f64 / 2.0).abs() < 1e-9, "{total} {}", sampled.len());
        // robust: proportional to natural at +4, to uniform at -4
        let spread = |w: &[f64], reference: &[f64]| {
            let ratio: Vec<f64> = w.iter().zip(reference).map(|(a, b)| a / b).collect();
            let (low, high) = ratio.iter().fold((f64::INFINITY, 0.0f64), |(l, h), r| (l.min(*r), h.max(*r)));
            high / low - 1.0
        };
        assert!(spread(&imaging_weights(&vis, Weighting::Robust(4.0), n, cell), &natural) < 1e-3);
        assert!(spread(&imaging_weights(&vis, Weighting::Robust(-4.0), n, cell), &uniform) < 1e-3);
        let middle = imaging_weights(&vis, Weighting::Robust(0.0), n, cell);
        assert!(spread(&middle, &natural) > 0.1 && spread(&middle, &uniform) > 0.1);
    }
}
