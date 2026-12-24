//! Nonnegative regularized maximum likelihood. See docs/RML_DESIGN.md for
//! the choice of likelihood, normalization, priors and references.

use super::{
    Algorithm, Complex, DirtyImage, Error, ImageOptions, Reconstruction, ReconstructionOptions, Result, Samples,
    Transform, VisSet, robust_rms,
};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RmlDiagnostics {
    /// Linear penalty [Jy] on the total model flux.
    pub regularization: f64,
    /// Quadratic penalty on differences between adjacent pixels.
    pub smoothness: f64,
    /// Starting and final objectives [Jy²], including both priors.
    pub initial_objective: f64,
    pub objective: f64,
}

/// Each edge of the non-periodic pixel lattice occurs exactly once.
fn edges(n: usize, mut add: impl FnMut(usize, usize)) {
    for i in 0..n * n {
        if i % n != 0 {
            add(i - 1, i);
        }
        if i >= n {
            add(i - n, i);
        }
    }
}

fn variation(n: usize, x: &[f64]) -> f64 {
    let mut sum = 0.;
    edges(n, |i, j| sum += (x[i] - x[j]).powi(2));
    sum
}

struct Problem<'a> {
    plan: Transform<'a>,
    n: usize,
    data: &'a [Complex<f64>],
    weight: &'a [f64],
    gamma: f64,
}

impl Problem<'_> {
    fn norm(&self, v: &[Complex<f64>]) -> f64 {
        self.weight.iter().zip(v).map(|(w, z)| w * z.norm_sqr()).sum()
    }

    fn residual(&self, predicted: &[Complex<f64>]) -> Result<Vec<f64>> {
        let v: Vec<_> = self.data.iter().zip(predicted).zip(self.weight).map(|((v, p), w)| (v - p) * w).collect();
        self.plan.adjoint(&v)
    }

    fn gradient(&self, plane: &[f64], predicted: &[Complex<f64>]) -> Result<Vec<f64>> {
        let mut g = self.residual(predicted)?;
        g.iter_mut().for_each(|x| *x = -*x);
        if self.gamma != 0. {
            edges(self.n, |i, j| {
                let d = self.gamma * (plane[i] - plane[j]);
                g[i] += d;
                g[j] -= d;
            });
        }
        Ok(g)
    }

    fn loss(&self, model: &[f64], predicted: &[Complex<f64>]) -> f64 {
        let delta: Vec<_> = predicted.iter().zip(self.data).map(|(p, v)| p - v).collect();
        0.5 * (self.norm(&delta) + self.gamma * variation(self.n, model))
    }
}

pub(super) fn estimate(
    samples: &Samples,
    vis: &VisSet,
    dirty: &DirtyImage,
    opt: &ImageOptions,
    cfg: &ReconstructionOptions,
) -> Result<Reconstruction> {
    let n = dirty.n;
    let lambda = cfg.regularization.unwrap_or(0.01 * dirty.peak.value.abs());
    let gamma = cfg.smoothness.unwrap_or(0.001);
    let problem = Problem { plan: Transform::new(samples, n, opt)?, n, data: &vis.vis, weight: &samples.weight, gamma };
    let initial_objective = 0.5 * problem.norm(&vis.vis);
    let mut model = vec![0.; n * n];
    let mut predicted = vec![Complex::default(); vis.len()];
    // Extrapolate in both domains. Linearity saves a transform per iteration.
    let mut y = model.clone();
    let mut ay = predicted.clone();
    let mut momentum: f64 = 1.;
    let mut curvature: f64 = 1.;
    let mut iterations = 0;
    let mut converged = false;

    for iteration in 1..=cfg.iterations {
        let gradient = problem.gradient(&y, &ay)?;
        if gradient.iter().any(|g| !g.is_finite()) {
            return Err(Error::Convergence("nonfinite RML gradient".into()));
        }
        // As the active pixels thin out, allow longer steps, still checked
        // against the exact quadratic bound on every iteration.
        curvature = (curvature * 0.85).max(1.);
        // For a quadratic smooth term, the backtracking condition is exactly
        // ||A d||²_W + gamma ||D d||² <= curvature ||d||². This avoids
        // subtracting nearly equal objective values close to the minimum.
        let (next, change, delta_norm) = loop {
            let next: Vec<_> = y.iter().zip(&gradient).map(|(x, g)| (x - (g + lambda) / curvature).max(0.)).collect();
            let delta: Vec<_> = next.iter().zip(&y).map(|(p, x)| p - x).collect();
            let delta_norm = delta.iter().map(|x| x * x).sum::<f64>();
            let change = problem.plan.forward(&delta)?;
            let bound = problem.norm(&change) + gamma * variation(n, &delta);
            if !bound.is_finite() || !delta_norm.is_finite() || curvature > 1e16 {
                return Err(Error::Convergence(
                    "RML backtracking: check visibility units, penalties and weights".into(),
                ));
            }
            if bound <= curvature * delta_norm {
                break (next, change, delta_norm);
            }
            curvature *= 2.;
        };
        let t = 0.5 * (1. + (1. + 4. * momentum.powi(2)).sqrt());
        let fraction = (momentum - 1.) / t;
        momentum = t;
        for ((x, old), &new) in y.iter_mut().zip(&mut model).zip(&next) {
            *x = new + fraction * (new - *old);
            *old = new;
        }
        for ((x, old), change) in ay.iter_mut().zip(&mut predicted).zip(change) {
            let new = *x + change;
            *x = new + (new - *old) * fraction;
            *old = new;
        }
        iterations = iteration;
        if delta_norm * curvature * curvature <= 1e-14 * model.iter().map(|x| x * x).sum::<f64>() {
            converged = true;
            break;
        }
    }
    // Recompute from the returned model to discard accumulated roundoff.
    let predicted = problem.plan.forward(&model)?;
    let objective = problem.loss(&model, &predicted) + lambda * model.iter().sum::<f64>();
    if !objective.is_finite() {
        return Err(Error::Convergence("nonfinite RML objective".into()));
    }
    let residual = problem.residual(&predicted)?;
    let residual_rms = robust_rms(&residual);
    let diagnostics = RmlDiagnostics { regularization: lambda, smoothness: gamma, initial_objective, objective };
    Ok(Reconstruction {
        algorithm: Algorithm::Rml,
        model,
        residual,
        residual_rms,
        iterations,
        converged,
        threshold: None,
        rml: Some(diagnostics),
        phases: vec![],
    })
}

#[test]
fn gradient_matches_differences_at_both_edges_and_interior() {
    let samples = Samples { x: vec![0.05, -0.135, 0.27], y: vec![-0.31, 0., 0.112], weight: vec![0.45, 0.35, 0.2] };
    let p = Problem {
        n: 8,
        plan: Transform::Direct(&samples, 8),
        weight: &samples.weight,
        data: &[Complex::new(1., -0.4); 3],
        gamma: 0.7,
    };
    let mut sky: Vec<_> = (0..64).map(|i| (i as f64).sin() * 0.03).collect();
    let gradient = p.gradient(&sky, &p.plan.forward(&sky).unwrap()).unwrap();
    let value = |x: &[f64]| p.loss(x, &p.plan.forward(x).unwrap());
    for k in [0, 3, 7, 10, 56, 63] {
        let mut probe = sky.clone();
        let h = 1e-6;
        probe[k] += h;
        sky[k] -= h;
        let numerical = (value(&probe) - value(&sky)) / (2. * h);
        sky[k] += h;
        assert!((numerical - gradient[k]).abs() < 1e-8);
    }
}
