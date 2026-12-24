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
    /// Number of initial coordinate updates, included in the iteration count.
    pub coordinate_steps: usize,
    /// Unit-step projected gradient at the returned sky, relative to its norm.
    pub projected_gradient: f64,
    pub tolerance: f64,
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

    /// The data curvature along one pixel is exactly one because each Fourier
    /// coefficient has unit modulus and the imaging weights sum to one.
    /// Pick the feasible coordinate move with the largest objective decrease.
    fn coordinate(&self, sky: &[f64], gradient: &[f64], lambda: f64) -> (usize, f64) {
        let mut best = 0.;
        let mut update = (0, 0.);
        for (i, (&x, &g)) in sky.iter().zip(gradient).enumerate() {
            let (u, v) = (i % self.n, i / self.n);
            let degree = 4 - (u == 0 || u + 1 == self.n) as usize - (v == 0 || v + 1 == self.n) as usize;
            let diagonal = 1. + self.gamma * degree as f64;
            let step = (-(g + lambda) / diagonal).max(-x);
            let reduction = -step * (g + lambda + 0.5 * diagonal * step);
            if reduction > best {
                best = reduction;
                update = (i, step);
            }
        }
        update
    }

    fn relative_gradient(&self, model: &[f64], predicted: &[Complex<f64>], lambda: f64) -> Result<f64> {
        let gradient = self.gradient(model, predicted)?;
        let norm = model.iter().map(|x| x * x).sum::<f64>().sqrt();
        let projected =
            model.iter().zip(gradient).map(|(&x, g)| (x - (x - g - lambda).max(0.)).powi(2)).sum::<f64>().sqrt();
        Ok(if norm > 0. { projected / norm } else { projected })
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
    let gamma = cfg.smoothness.unwrap_or(0.);
    let problem = Problem { plan: Transform::new(samples, n, opt)?, n, data: &vis.vis, weight: &samples.weight, gamma };
    let initial_objective = 0.5 * problem.norm(&vis.vis);
    let mut model = vec![0.; n * n];
    let mut predicted = vec![Complex::default(); vis.len()];
    // A dense first step puts positive sidelobes across the field. Without
    // short spacings this spurious flux can take thousands of iterations to
    // remove. Resolve bright compact components first, within the same cap.
    let mut coordinate_steps = 0;
    for _ in 0..8.min(cfg.iterations - 1) {
        let gradient = problem.gradient(&model, &predicted)?;
        let (i, step) = problem.coordinate(&model, &gradient, lambda);
        if step.abs() <= 1e-12 * dirty.peak.value.abs() {
            break;
        }
        model[i] += step;
        predicted = problem.plan.forward(&model)?;
        coordinate_steps += 1;
    }
    // Extrapolate in both domains. Linearity saves a transform per iteration.
    let mut y = model.clone();
    let mut ay = predicted.clone();
    let mut momentum: f64 = 1.;
    let mut curvature: f64 = 1.;
    let mut iterations = coordinate_steps;
    let tolerance =
        if opt.method != crate::Method::Direct && opt.precision == crate::Precision::F32 { 1e-5 } else { 1e-7 };

    for iteration in coordinate_steps + 1..=cfg.iterations {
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
        // O'Donoghue and Candès gradient restart. Discard momentum when
        // the update points back up the objective.
        let restart = next.iter().zip(&model).zip(&y).map(|((&x, &old), &y)| (x - old) * (y - x)).sum::<f64>() > 0.;
        if restart {
            momentum = 1.;
        }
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
        if delta_norm * curvature * curvature <= tolerance * tolerance * model.iter().map(|x| x * x).sum::<f64>()
            && problem.relative_gradient(&model, &predicted, lambda)? <= tolerance
        {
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
    let projected_gradient = problem.relative_gradient(&model, &predicted, lambda)?;
    let converged = projected_gradient <= tolerance;
    let diagnostics = RmlDiagnostics {
        regularization: lambda,
        smoothness: gamma,
        initial_objective,
        objective,
        coordinate_steps,
        projected_gradient,
        tolerance,
    };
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
