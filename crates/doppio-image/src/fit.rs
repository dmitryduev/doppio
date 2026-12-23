//! The position of a compact source from its visibilities: a point source (offset and flux), or a
//! circular Gaussian (and its width), fitted in double precision by weighted least squares.
//!
//! The model is `V = S g exp(-2 pi i (u l + v m))`, with `g = 1` for a point and
//! `g = exp(-pi^2 theta^2 (u^2 + v^2) / (4 ln 2))` for a Gaussian of full width `theta` at half
//! maximum. The fit is Levenberg-Marquardt on `chi^2 = sum w |V - model|^2` from a starting point
//! (the peak of the dirty image: [`fit_position`]).
//!
//! Two statistical errors are reported, and nothing else is in them:
//!
//! * **Fisher**: the inverse of the normal matrix, scaled by the reduced `chi^2` of the fit, which
//!   is the same as rescaling the weights until the reduced `chi^2` is 1. Right when the residuals
//!   are independent from one visibility to the next.
//! * **Bootstrap**: scans are drawn with replacement and the fit repeated. Errors that scans share
//!   within themselves (the atmosphere left after calibration) widen it, where the Fisher error
//!   cannot know of them.
//!
//! Neither holds the systematic errors of phase-referenced astrometry: the delay error times the
//! separation from the calibrator, the ionosphere, the calibrator's own position and structure. A
//! reduced `chi^2` far above 1 says the source is not what the model assumes.

use std::f64::consts::{LN_2, PI, TAU};
use std::ops::Range;

use doppio_core::{Error, Result};
use rayon::prelude::*;

use crate::VisSet;
use crate::beam::ellipse;
use crate::dirty::{ImageOptions, dirty_image};
use crate::rng::Rng;

/// What is fitted.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Model {
    /// Offset and flux.
    Point,
    /// Offset, flux and the width of a circular Gaussian.
    Gaussian,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FitOptions {
    pub model: Model,
    /// Bootstrap replicates; 0: no bootstrap.
    pub bootstrap: usize,
    /// Seed of the resampling.
    pub seed: u64,
    pub max_iterations: usize,
}

impl Default for FitOptions {
    fn default() -> FitOptions {
        FitOptions { model: Model::Point, bootstrap: 200, seed: 1, max_iterations: 100 }
    }
}

/// One-sigma errors of a fit.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Errors {
    /// Of the offset [rad]: east (`d RA cos Dec`), north.
    pub sigma: [f64; 2],
    /// Correlation of the two.
    pub correlation: f64,
    /// The error ellipse: semi-axes [rad] and the position angle of the major one [rad], from north
    /// through east.
    pub major: f64,
    pub minor: f64,
    pub pa: f64,
    /// Of the flux [Jy].
    pub flux: f64,
}

impl Errors {
    /// From the covariance of (l, m) and the variance of the flux.
    fn new(ll: f64, lm: f64, mm: f64, flux: f64) -> Errors {
        let det = ll * mm - lm * lm;
        // the ellipse x^T C^-1 x = 1
        let (major, minor, pa) = ellipse(mm / det, -lm / det, ll / det).unwrap_or((f64::NAN, f64::NAN, f64::NAN));
        Errors {
            sigma: [ll.sqrt(), mm.sqrt()],
            correlation: lm / (ll * mm).sqrt(),
            major,
            minor,
            pa,
            flux: flux.sqrt(),
        }
    }
}

/// A fitted source.
#[derive(Clone, Debug, PartialEq)]
pub struct PositionFit {
    pub model: Model,
    /// Offset from the phase center [rad]: east (`d RA cos Dec`), north.
    pub offset: [f64; 2],
    /// Flux density [Jy].
    pub flux: f64,
    /// Gaussian: full width at half maximum [rad] and its error, `None` where the fit ended at zero
    /// width (not resolved).
    pub fwhm: Option<f64>,
    pub fwhm_sigma: Option<f64>,
    pub fisher: Errors,
    /// `None`: not asked for, or fewer than two scans.
    pub bootstrap: Option<Errors>,
    /// Replicates of the bootstrap that converged.
    pub replicates: usize,
    /// Reduced `chi^2` with the weights as given: 1 if they are `1 / sigma^2` and the model fits.
    pub chi2_reduced: f64,
    pub visibilities: usize,
    pub scans: usize,
    pub iterations: usize,
}

/// Parameters: l, m, flux, squared width.
const P: usize = 4;
/// `pi^2 / (4 ln 2)`: the Gaussian's visibility is `exp(-K theta^2 (u^2 + v^2))`.
const K: f64 = PI * PI / (4.0 * LN_2);

/// `chi^2`, the normal matrix and the right-hand side at one set of parameters.
#[derive(Clone, Copy, Default)]
struct Stats {
    chi2: f64,
    n: [[f64; P]; P],
    b: [f64; P],
}

impl Stats {
    fn add(&mut self, other: &Stats, times: f64) {
        self.chi2 += times * other.chi2;
        for i in 0..P {
            self.b[i] += times * other.b[i];
            for j in 0..P {
                self.n[i][j] += times * other.n[i][j];
            }
        }
    }
}

/// The visibilities in scan order.
struct Data {
    u: Vec<f64>,
    v: Vec<f64>,
    re: Vec<f64>,
    im: Vec<f64>,
    w: Vec<f64>,
    scans: Vec<Range<usize>>,
}

impl Data {
    fn new(vis: &VisSet) -> Data {
        let mut order: Vec<usize> = (0..vis.len()).collect();
        order.sort_by_key(|i| vis.scan[*i]);
        let mut scans: Vec<Range<usize>> = Vec::new();
        for (at, i) in order.iter().enumerate() {
            match scans.last_mut() {
                Some(last) if vis.scan[order[last.start]] == vis.scan[*i] => last.end = at + 1,
                _ => scans.push(at..at + 1),
            }
        }
        let take = |f: &dyn Fn(usize) -> f64| order.iter().map(|i| f(*i)).collect();
        Data {
            u: take(&|i| vis.u[i]),
            v: take(&|i| vis.v[i]),
            re: take(&|i| vis.vis[i].re),
            im: take(&|i| vis.vis[i].im),
            w: take(&|i| vis.weight[i]),
            scans,
        }
    }

    fn stats(&self, range: Range<usize>, p: &[f64; P], gaussian: bool) -> Stats {
        let mut s = Stats::default();
        let [l, m, flux, width2] = *p;
        for i in range {
            let (u, v, w) = (self.u[i], self.v[i], self.w[i]);
            let (sin, cos) = (-TAU * (u * l + v * m)).sin_cos();
            let r2 = u * u + v * v;
            let amp = if gaussian { (-K * width2 * r2).exp() } else { 1.0 };
            // e: the model of unit flux
            let (er, ei) = (amp * cos, amp * sin);
            let (rr, ri) = (self.re[i] - flux * er, self.im[i] - flux * ei);
            s.chi2 += w * (rr * rr + ri * ri);
            // derivatives of the model: -2 pi i u S e, -2 pi i v S e, e, -K r^2 S e
            let (au, av, aw) = (TAU * u * flux, TAU * v * flux, -K * r2 * flux);
            let j = [(au * ei, -au * er), (av * ei, -av * er), (er, ei), (aw * er, aw * ei)];
            for a in 0..P {
                s.b[a] += w * (j[a].0 * rr + j[a].1 * ri);
                for b in a..P {
                    s.n[a][b] += w * (j[a].0 * j[b].0 + j[a].1 * j[b].1);
                }
            }
        }
        for a in 0..P {
            for b in 0..a {
                s.n[a][b] = s.n[b][a];
            }
        }
        s
    }

    /// Over all visibilities, in parallel; the sum is taken in a fixed order.
    fn all(&self, p: &[f64; P], gaussian: bool) -> Stats {
        const CHUNK: usize = 16384;
        let parts: Vec<Stats> = (0..self.u.len().div_ceil(CHUNK))
            .into_par_iter()
            .map(|c| self.stats(c * CHUNK..((c + 1) * CHUNK).min(self.u.len()), p, gaussian))
            .collect();
        let mut total = Stats::default();
        parts.iter().for_each(|part| total.add(part, 1.0));
        total
    }

    /// Over scans drawn `counts[s]` times.
    fn resampled(&self, counts: &[u32], p: &[f64; P], gaussian: bool) -> Stats {
        let mut total = Stats::default();
        for (range, count) in self.scans.iter().zip(counts) {
            if *count > 0 {
                total.add(&self.stats(range.clone(), p, gaussian), f64::from(*count));
            }
        }
        total
    }
}

/// Solve `m x = b` for the first `np` unknowns (Gauss-Jordan with partial pivoting).
fn solve(mut m: [[f64; P]; P], mut b: [f64; P], np: usize) -> Option<[f64; P]> {
    for k in 0..np {
        let pivot = (k..np).max_by(|i, j| m[*i][k].abs().total_cmp(&m[*j][k].abs()))?;
        if m[pivot][k].is_nan() || m[pivot][k].abs() <= 1e-13 {
            return None;
        }
        m.swap(k, pivot);
        b.swap(k, pivot);
        for i in 0..np {
            if i != k {
                let f = m[i][k] / m[k][k];
                let row = m[k];
                for (x, r) in m[i].iter_mut().zip(row).take(np).skip(k) {
                    *x -= f * r;
                }
                b[i] -= f * b[k];
            }
        }
    }
    let mut x = [0.0; P];
    (0..np).for_each(|k| x[k] = b[k] / m[k][k]);
    Some(x)
}

/// `1 / sqrt(diagonal)`: the scaling that makes the normal matrix a correlation matrix. The offsets
/// are 1e-9 rad and the flux is 1 Jy: unscaled, the matrix spans 36 orders of magnitude.
fn scaling(s: &Stats, np: usize) -> [f64; P] {
    let mut d = [0.0; P];
    (0..np).for_each(|k| d[k] = if s.n[k][k] > 0.0 { 1.0 / s.n[k][k].sqrt() } else { 0.0 });
    d
}

/// The Levenberg-Marquardt step `(N + lambda diag N)^-1 b`.
fn step(s: &Stats, np: usize, lambda: f64) -> Option<[f64; P]> {
    let d = scaling(s, np);
    let (mut m, mut b) = ([[0.0; P]; P], [0.0; P]);
    for i in 0..np {
        b[i] = d[i] * s.b[i];
        for j in 0..np {
            m[i][j] = d[i] * d[j] * s.n[i][j];
        }
        m[i][i] += lambda;
    }
    let y = solve(m, b, np)?;
    Some(std::array::from_fn(|k| d[k] * y[k]))
}

/// The inverse of the normal matrix.
fn covariance(s: &Stats, np: usize) -> Option<[[f64; P]; P]> {
    let d = scaling(s, np);
    let mut m = [[0.0; P]; P];
    for i in 0..np {
        for j in 0..np {
            m[i][j] = d[i] * d[j] * s.n[i][j];
        }
    }
    let mut inverse = [[0.0; P]; P];
    for k in 0..np {
        let mut unit = [0.0; P];
        unit[k] = 1.0;
        let column = solve(m, unit, np)?;
        (0..np).for_each(|i| inverse[i][k] = d[i] * d[k] * column[i]);
    }
    Some(inverse)
}

fn singular() -> Error {
    Error::Convergence("source fit: the baselines do not constrain the position in two dimensions".into())
}

/// Minimise from `start`; `eval` gives the statistics at a set of parameters.
fn minimize(
    eval: impl Fn(&[f64; P]) -> Stats,
    start: [f64; P],
    np: usize,
    dof: f64,
    max_iterations: usize,
) -> Result<([f64; P], Stats, usize)> {
    let (mut p, mut lambda) = (start, 1e-3);
    let mut s = eval(&p);
    for iteration in 1..=max_iterations {
        let delta = step(&s, np, lambda).ok_or_else(singular)?;
        let mut q = p;
        (0..np).for_each(|k| q[k] += delta[k]);
        // a width squared below zero is no source
        q[3] = q[3].max(0.0);
        let t = eval(&q);
        if t.chi2.is_nan() || t.chi2 > s.chi2 {
            lambda *= 10.0;
            // no step lowers chi^2 any more: this is the minimum, to rounding
            if lambda > 1e12 {
                return Ok((p, s, iteration));
            }
            continue;
        }
        // converged: every parameter moved by less than a millionth of its formal error
        let variance = s.chi2 / dof;
        let done = (0..np).all(|k| delta[k] * delta[k] * s.n[k][k] <= 1e-12 * variance);
        (p, s, lambda) = (q, t, (lambda / 10.0).max(1e-9));
        if done {
            return Ok((p, s, iteration));
        }
    }
    Err(Error::Convergence(format!("source fit: no minimum in {max_iterations} iterations")))
}

/// Fit a source to the visibilities, starting from `start` [rad] (east, north) and `flux` [Jy].
/// The start must be within a fraction of the fringe spacing of the longest baselines of the
/// source: the peak of a dirty image is.
pub fn fit_source(vis: &VisSet, start: [f64; 2], flux: f64, opt: &FitOptions) -> Result<PositionFit> {
    vis.check()?;
    let gaussian = opt.model == Model::Gaussian;
    let np = if gaussian { 4 } else { 3 };
    let dof = 2.0 * vis.len() as f64 - np as f64;
    if dof <= 0.0 {
        return Err(Error::Missing(format!("visibilities: {} are too few to fit {np} parameters", vis.len())));
    }
    let data = Data::new(vis);
    let first = [start[0], start[1], if flux > 0.0 { flux } else { 1.0 }, 0.0];
    let (p, s, iterations) = minimize(|p| data.all(p, gaussian), first, np, dof, opt.max_iterations)?;
    let chi2_reduced = s.chi2 / dof;
    let cov = covariance(&s, np).ok_or_else(singular)?;
    let fisher = Errors::new(
        cov[0][0] * chi2_reduced,
        cov[0][1] * chi2_reduced,
        cov[1][1] * chi2_reduced,
        cov[2][2] * chi2_reduced,
    );
    if !(fisher.sigma[0].is_finite() && fisher.sigma[1].is_finite()) {
        return Err(singular());
    }

    let n_scans = data.scans.len();
    let (mut bootstrap, mut replicates) = (None, 0);
    if opt.bootstrap > 0 && n_scans >= 2 {
        let fits: Vec<[f64; P]> = (0..opt.bootstrap)
            .into_par_iter()
            .filter_map(|r| {
                let mut rng = Rng::new(opt.seed.wrapping_mul(0x9E37_79B9).wrapping_add(r as u64));
                let mut counts = vec![0u32; n_scans];
                (0..n_scans).for_each(|_| counts[rng.below(n_scans)] += 1);
                minimize(|q| data.resampled(&counts, q, gaussian), p, np, dof, opt.max_iterations).ok().map(|f| f.0)
            })
            .collect();
        replicates = fits.len();
        if replicates >= 2 {
            let mean: [f64; P] = std::array::from_fn(|k| fits.iter().map(|f| f[k]).sum::<f64>() / replicates as f64);
            let cross = |a: usize, b: usize| {
                fits.iter().map(|f| (f[a] - mean[a]) * (f[b] - mean[b])).sum::<f64>() / (replicates - 1) as f64
            };
            bootstrap = Some(Errors::new(cross(0, 0), cross(0, 1), cross(1, 1), cross(2, 2)));
        }
    }
    let fwhm = (gaussian && p[3] > 0.0).then(|| p[3].sqrt());
    Ok(PositionFit {
        model: opt.model,
        offset: [p[0], p[1]],
        flux: p[2],
        fwhm,
        // sigma of theta from sigma of theta^2
        fwhm_sigma: fwhm.map(|theta| (cov[3][3] * chi2_reduced).sqrt() / (2.0 * theta)),
        fisher,
        bootstrap,
        replicates,
        chi2_reduced,
        visibilities: vis.len(),
        scans: n_scans,
        iterations,
    })
}

/// Fit a source from the peak of the dirty image that `image` describes.
pub fn fit_position(vis: &VisSet, image: &ImageOptions, opt: &FitOptions) -> Result<PositionFit> {
    let dirty = dirty_image(vis, image)?;
    fit_source(vis, [dirty.peak.l, dirty.peak.m], dirty.peak.value, opt)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::MAS;
    use crate::synth::{Coverage, add_noise, observe};

    fn small() -> ImageOptions {
        ImageOptions { n: 64, ..Default::default() }
    }

    /// A source a thousandth of the beam from the phase center, each visibility at a signal-to-noise
    /// ratio of 200: the offset is measured at ten sigma and found within its reported error; without
    /// noise it is found to a billionth of the beam.
    #[test]
    fn an_offset_of_a_thousandth_of_the_beam_is_recovered_within_its_error() {
        let mut clean = observe(&Coverage::default(), 21);
        let beam = dirty_image(
            &{
                let mut v = clean.clone();
                v.add_point(1.0, 0.0, 0.0);
                v
            },
            &small(),
        )
        .unwrap()
        .restoring
        .unwrap();
        let truth = [1e-3 * beam.minor, -0.7e-3 * beam.minor];
        clean.add_point(1.0, truth[0], truth[1]);

        let exact = fit_position(&clean, &small(), &FitOptions { bootstrap: 0, ..Default::default() }).unwrap();
        let miss = (exact.offset[0] - truth[0]).hypot(exact.offset[1] - truth[1]);
        assert!(miss < 1e-9 * beam.minor, "{miss:e} rad, beam {:e}", beam.minor);
        assert!((exact.flux - 1.0).abs() < 1e-12 && exact.chi2_reduced < 1e-20 && exact.bootstrap.is_none());

        let mut noisy = clean.clone();
        add_noise(&mut noisy, 0.005, 5);
        let fit = fit_position(&noisy, &small(), &FitOptions::default()).unwrap();
        let sigma = fit.fisher.sigma;
        for k in 0..2 {
            assert!(
                (fit.offset[k] - truth[k]).abs() < 2.5 * sigma[k],
                "axis {k}: {:?} +- {sigma:?}, truth {truth:?}",
                fit.offset
            );
            // the error is a small part of the offset: a thousandth of the beam is measured, not guessed
            assert!(sigma[k] < 0.2 * truth[k].abs(), "{sigma:?}");
        }
        assert!((fit.flux - 1.0).abs() < 3.0 * fit.fisher.flux && fit.fisher.flux < 2e-4);
        // the weights were 1 / sigma^2
        assert!((fit.chi2_reduced - 1.0).abs() < 0.1, "{}", fit.chi2_reduced);
        assert!(fit.fisher.major >= fit.fisher.minor && fit.fisher.correlation.abs() < 1.0);
        assert_eq!((fit.visibilities, fit.scans), (noisy.len(), 24));
    }

    /// White noise: the scan bootstrap and the Fisher matrix give the same errors, within 1.5.
    #[test]
    fn bootstrap_and_fisher_errors_agree_on_white_noise() {
        let mut vis = observe(&Coverage { scans: 60, per_scan: 2, ..Default::default() }, 22);
        vis.add_point(1.0, 0.2 * MAS, 0.1 * MAS);
        add_noise(&mut vis, 0.3, 6);
        let fit = fit_position(&vis, &small(), &FitOptions { bootstrap: 400, ..Default::default() }).unwrap();
        let boot = fit.bootstrap.unwrap();
        assert_eq!(fit.replicates, 400);
        for (b, f) in [
            (boot.sigma[0], fit.fisher.sigma[0]),
            (boot.sigma[1], fit.fisher.sigma[1]),
            (boot.flux, fit.fisher.flux),
            (boot.major, fit.fisher.major),
        ] {
            assert!((1.0 / 1.5..1.5).contains(&(b / f)), "bootstrap {b:e}, Fisher {f:e}");
        }
        // the same seed, the same errors; another seed, others
        let again = fit_position(&vis, &small(), &FitOptions { bootstrap: 400, ..Default::default() }).unwrap();
        assert_eq!(again, fit);
        let other =
            fit_position(&vis, &small(), &FitOptions { bootstrap: 400, seed: 2, ..Default::default() }).unwrap();
        assert_ne!(other.bootstrap, fit.bootstrap);
        assert_eq!(other.offset, fit.offset);
    }

    /// Wrong weights do not change the errors: ten times the weights, a hundredth of the reduced
    /// chi^2... and the same sigma.
    #[test]
    fn errors_do_not_depend_on_the_scale_of_the_weights() {
        let mut vis = observe(&Coverage::default(), 23);
        vis.add_point(1.0, 0.0, 0.0);
        add_noise(&mut vis, 0.1, 7);
        let opt = FitOptions { bootstrap: 0, ..Default::default() };
        let a = fit_position(&vis, &small(), &opt).unwrap();
        vis.weight.iter_mut().for_each(|w| *w *= 100.0);
        let b = fit_position(&vis, &small(), &opt).unwrap();
        assert!((b.chi2_reduced / a.chi2_reduced - 100.0).abs() < 1e-9);
        assert!((b.fisher.sigma[0] / a.fisher.sigma[0] - 1.0).abs() < 1e-9);
    }

    /// A Gaussian of 0.3 mas under a 0.5 mas beam: its width is measured; a point fitted to it
    /// leaves a reduced chi^2 that says so.
    #[test]
    fn a_gaussian_source_has_its_width_measured() {
        let mut vis = observe(&Coverage::default(), 24);
        let (theta, l, m) = (0.3 * MAS, 0.05 * MAS, -0.02 * MAS);
        for i in 0..vis.len() {
            let r2 = vis.u[i].powi(2) + vis.v[i].powi(2);
            let phase = -TAU * (vis.u[i] * l + vis.v[i] * m);
            vis.vis[i] = crate::Complex::from_polar(2.0 * (-K * theta * theta * r2).exp(), phase);
        }
        add_noise(&mut vis, 0.05, 8);
        let opt = FitOptions { model: Model::Gaussian, bootstrap: 0, ..Default::default() };
        let fit = fit_position(&vis, &small(), &opt).unwrap();
        let (width, sigma) = (fit.fwhm.unwrap(), fit.fwhm_sigma.unwrap());
        assert!((width - theta).abs() < 3.0 * sigma && sigma < 0.01 * theta, "{width:e} +- {sigma:e}");
        assert!((fit.flux - 2.0).abs() < 3.0 * fit.fisher.flux);
        assert!(
            (fit.offset[0] - l).abs() < 3.0 * fit.fisher.sigma[0]
                && (fit.offset[1] - m).abs() < 3.0 * fit.fisher.sigma[1]
        );
        assert!((fit.chi2_reduced - 1.0).abs() < 0.1);
        let point = fit_position(&vis, &small(), &FitOptions { bootstrap: 0, ..Default::default() }).unwrap();
        assert!(point.chi2_reduced > 20.0 && point.fwhm.is_none(), "{}", point.chi2_reduced);
        // a point source fitted as a Gaussian: no width
        let mut unresolved = observe(&Coverage::default(), 24);
        unresolved.add_point(1.0, 0.0, 0.0);
        add_noise(&mut unresolved, 0.05, 9);
        let fit = fit_position(&unresolved, &small(), &opt).unwrap();
        assert!(fit.fwhm.is_none_or(|w| w < 0.05 * MAS), "{:?}", fit.fwhm);
    }

    /// A calibrator with a second component a fifth as bright: the point fit stays on the bright one,
    /// pulled by less than a tenth of the beam, and its reduced chi^2 shows the structure.
    #[test]
    fn a_second_component_shows_in_the_reduced_chi2() {
        let mut vis = observe(&Coverage::default(), 25);
        vis.add_point(1.0, 0.0, 0.0);
        vis.add_point(0.2, 1.5 * MAS, 0.6 * MAS);
        add_noise(&mut vis, 0.02, 10);
        let fit = fit_position(&vis, &small(), &FitOptions::default()).unwrap();
        assert!(fit.offset[0].hypot(fit.offset[1]) < 0.05 * MAS, "{:?}", fit.offset);
        assert!(fit.chi2_reduced > 20.0, "{}", fit.chi2_reduced);
        // the errors grew with it
        let mut single = observe(&Coverage::default(), 25);
        single.add_point(1.0, 0.0, 0.0);
        add_noise(&mut single, 0.02, 10);
        let alone = fit_position(&single, &small(), &FitOptions::default()).unwrap();
        assert!(fit.fisher.major > 3.0 * alone.fisher.major);
    }

    /// One baseline at one hour angle measures one direction only.
    #[test]
    fn a_single_baseline_snapshot_is_refused() {
        let mut vis = VisSet::default();
        for t in 0..6 {
            vis.push([1e8, 2e8, 0.0], crate::Complex::new(1.0, 0.0), 1.0, f64::from(t), (1, 2), 0);
        }
        let err = fit_source(&vis, [0.0, 0.0], 1.0, &FitOptions::default()).unwrap_err();
        assert!(err.to_string().contains("two dimensions"), "{err}");
        vis.vis.truncate(1);
        assert!(fit_source(&vis, [0.0, 0.0], 1.0, &FitOptions::default()).is_err());
    }
}
