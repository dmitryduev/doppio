//! Nonnegative regularized maximum likelihood. See docs/RML_DESIGN.md for
//! the choice of likelihood, normalization, priors and references.

use super::{
    Algorithm, Complex, DirtyImage, Error, ImageOptions, Noise, Reconstruction, ReconstructionOptions, Result, Samples,
    Transform, VisSet, robust_rms,
};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RmlDiagnostics {
    /// Linear penalty [Jy] on the total model flux: it decides which pixels hold flux.
    pub regularization: f64,
    /// Updates of the fit without that penalty on the pixels found, included in the iteration
    /// count. `None` where the penalty was given or nothing was left to fit: the model is then the
    /// minimum of the penalized objective.
    pub refit: Option<usize>,
    /// Quadratic penalty on differences between adjacent pixels.
    pub smoothness: f64,
    /// Starting and final objectives [Jy²], including both priors. After a refit the final one
    /// is without the linear penalty.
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

    fn relative_gradient(&self, model: &[f64], predicted: &[Complex<f64>], penalty: &Penalty) -> Result<f64> {
        let gradient = self.gradient(model, predicted)?;
        let norm = model.iter().map(|x| x * x).sum::<f64>().sqrt();
        let projected = model
            .iter()
            .zip(gradient)
            .enumerate()
            .map(|(i, (&x, g))| (x - penalty.step(i, x, g, 1.)).powi(2))
            .sum::<f64>()
            .sqrt();
        Ok(if norm > 0. { projected / norm } else { projected })
    }

    fn loss(&self, model: &[f64], predicted: &[Complex<f64>]) -> f64 {
        let delta: Vec<_> = predicted.iter().zip(self.data).map(|(p, v)| p - v).collect();
        0.5 * (self.norm(&delta) + self.gamma * variation(self.n, model))
    }
}

/// The linear penalty and the pixels that may hold flux (`None`: all).
struct Penalty {
    lambda: f64,
    support: Option<Vec<bool>>,
}

impl Penalty {
    /// The proximal step of pixel `i` from `x` against the gradient `g`.
    fn step(&self, i: usize, x: f64, g: f64, curvature: f64) -> f64 {
        if self.support.as_ref().is_some_and(|s| !s[i]) { 0. } else { (x - (g + self.lambda) / curvature).max(0.) }
    }
}

/// A sky and the visibilities it predicts.
struct State {
    model: Vec<f64>,
    predicted: Vec<Complex<f64>>,
}

/// Accelerated proximal gradient from `state`, at most `cap` updates; returns how many it took.
fn minimize(problem: &Problem, state: &mut State, penalty: &Penalty, cap: usize, tolerance: f64) -> Result<usize> {
    let State { model, predicted } = state;
    // Extrapolate in both domains. Linearity saves a transform per iteration.
    let mut y = model.clone();
    let mut ay = predicted.clone();
    let mut momentum: f64 = 1.;
    let mut curvature: f64 = 1.;
    for iteration in 1..=cap {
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
            let next: Vec<_> =
                y.iter().zip(&gradient).enumerate().map(|(i, (x, g))| penalty.step(i, *x, *g, curvature)).collect();
            let delta: Vec<_> = next.iter().zip(&y).map(|(p, x)| p - x).collect();
            let delta_norm = delta.iter().map(|x| x * x).sum::<f64>();
            let change = problem.plan.forward(&delta)?;
            let bound = problem.norm(&change) + problem.gamma * variation(problem.n, &delta);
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
        let restart =
            next.iter().zip(model.iter()).zip(&y).map(|((&x, &old), &y)| (x - old) * (y - x)).sum::<f64>() > 0.;
        if restart {
            momentum = 1.;
        }
        let t = 0.5 * (1. + (1. + 4. * momentum.powi(2)).sqrt());
        let fraction = (momentum - 1.) / t;
        momentum = t;
        for ((x, old), &new) in y.iter_mut().zip(model.iter_mut()).zip(&next) {
            *x = new + fraction * (new - *old);
            *old = new;
        }
        for ((x, old), change) in ay.iter_mut().zip(predicted.iter_mut()).zip(change) {
            let new = *x + change;
            *x = new + (new - *old) * fraction;
            *old = new;
        }
        if delta_norm * curvature * curvature <= tolerance * tolerance * model.iter().map(|x| x * x).sum::<f64>()
            && problem.relative_gradient(model, predicted, penalty)? <= tolerance
        {
            return Ok(iteration);
        }
    }
    Ok(cap)
}

/// The pixels with flux, without the groups that together hold no more than `least` [Jy]. Pixels
/// within `reach` of each other are of one group: closer than the beam they are not told apart.
fn groups(model: &[f64], n: usize, reach: usize, least: f64) -> Vec<bool> {
    let mut support = vec![false; model.len()];
    let mut seen = vec![false; model.len()];
    for start in 0..model.len() {
        if model[start] <= 0. || seen[start] {
            continue;
        }
        seen[start] = true;
        let mut group = vec![start];
        let mut at = 0;
        while at < group.len() {
            let (x, y) = (group[at] % n, group[at] / n);
            at += 1;
            for j in y.saturating_sub(reach)..(y + reach + 1).min(n) {
                for i in x.saturating_sub(reach)..(x + reach + 1).min(n) {
                    let k = j * n + i;
                    if model[k] > 0. && !seen[k] {
                        seen[k] = true;
                        group.push(k);
                    }
                }
            }
        }
        if group.iter().map(|&k| model[k]).sum::<f64>() > least {
            group.iter().for_each(|&k| support[k] = true);
        }
    }
    support
}

pub(super) fn estimate(
    samples: &Samples,
    vis: &VisSet,
    dirty: &DirtyImage,
    opt: &ImageOptions,
    cfg: &ReconstructionOptions,
    noise: &Noise,
) -> Result<Reconstruction> {
    let n = dirty.n;
    // No pixel gains flux while its gradient is below the penalty, so at the detection level the
    // model of a field of noise is empty.
    let lambda = cfg.regularization.unwrap_or((0.01 * dirty.peak.value.abs()).max(noise.limit()));
    let gamma = cfg.smoothness.unwrap_or(0.);
    let problem = Problem { plan: Transform::new(samples, n, opt)?, n, data: &vis.vis, weight: &samples.weight, gamma };
    let initial_objective = 0.5 * problem.norm(&vis.vis);
    let mut state = State { model: vec![0.; n * n], predicted: vec![Complex::default(); vis.len()] };
    // A dense first step puts positive sidelobes across the field. Without
    // short spacings this spurious flux can take thousands of iterations to
    // remove. Resolve bright compact components first, within the same cap.
    let mut coordinate_steps = 0;
    for _ in 0..8.min(cfg.iterations - 1) {
        let gradient = problem.gradient(&state.model, &state.predicted)?;
        let (i, step) = problem.coordinate(&state.model, &gradient, lambda);
        if step.abs() <= 1e-12 * dirty.peak.value.abs() {
            break;
        }
        state.model[i] += step;
        state.predicted = problem.plan.forward(&state.model)?;
        coordinate_steps += 1;
    }
    let tolerance =
        if opt.method != crate::Method::Direct && opt.precision == crate::Precision::F32 { 1e-5 } else { 1e-7 };
    let mut penalty = Penalty { lambda, support: None };
    let mut iterations =
        coordinate_steps + minimize(&problem, &mut state, &penalty, cfg.iterations - coordinate_steps, tolerance)?;
    // Recompute from the returned model to discard accumulated roundoff.
    state.predicted = problem.plan.forward(&state.model)?;
    let mut projected_gradient = problem.relative_gradient(&state.model, &state.predicted, &penalty)?;
    // The penalty takes flux from every component. It has done its work once it has named the
    // pixels: fit them again without it, and drop what then turns out to be no more than noise.
    let mut refit = None;
    if cfg.regularization.is_none() && projected_gradient <= tolerance && state.model.iter().any(|f| *f > 0.) {
        let before = iterations;
        let reach = dirty.restoring.map_or(1, |b| (b.major / dirty.cell).ceil() as usize);
        let mut support: Vec<bool> = state.model.iter().map(|f| *f > 0.).collect();
        loop {
            penalty = Penalty { lambda: 0., support: Some(support.clone()) };
            iterations += minimize(&problem, &mut state, &penalty, cfg.iterations - iterations, tolerance)?;
            let kept = groups(&state.model, n, reach, noise.limit());
            let dropped = state.model.iter().zip(&kept).any(|(f, keep)| *f > 0. && !keep);
            if !dropped {
                break;
            }
            state.model.iter_mut().zip(&kept).for_each(|(f, keep)| *f = if *keep { *f } else { 0. });
            state.predicted = problem.plan.forward(&state.model)?;
            support.iter_mut().zip(&kept).for_each(|(s, keep)| *s &= keep);
        }
        state.predicted = problem.plan.forward(&state.model)?;
        projected_gradient = problem.relative_gradient(&state.model, &state.predicted, &penalty)?;
        refit = Some(iterations - before);
    }
    let State { model, predicted } = state;
    let objective = problem.loss(&model, &predicted) + penalty.lambda * model.iter().sum::<f64>();
    if !objective.is_finite() {
        return Err(Error::Convergence("nonfinite RML objective".into()));
    }
    let residual = problem.residual(&predicted)?;
    let residual_rms = robust_rms(&residual);
    let diagnostics = RmlDiagnostics {
        regularization: lambda,
        refit,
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
        converged: projected_gradient <= tolerance,
        threshold: None,
        rml: Some(diagnostics),
        phases: vec![],
        significant: false,
        warnings: vec![],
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
