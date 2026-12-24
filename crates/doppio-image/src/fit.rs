//! The position of a compact source from its visibilities: a point source (offset and flux), or a
//! circular Gaussian (and its width), fitted in double precision by weighted least squares.
//!
//! The model is `V = S g exp(-2 pi i (u l + v m))`, with `g = 1` for a point and
//! `g = exp(-pi^2 theta^2 (u^2 + v^2) / (4 ln 2))` for a Gaussian of full width `theta` at half
//! maximum. The fit is Levenberg-Marquardt on `chi^2 = sum w |V - model|^2` from a starting point.
//!
//! **Which lobe.** With few stations the likelihood has many maxima: three stations give two
//! independent phases, and their fringes repeat across the sky. For a point source the `chi^2` at
//! `(l, m)`, with the flux at its best, is `sum w |V|^2 - (sum w) D(l, m)^2`, where `D` is the
//! dirty image with the weights of the data: the maxima of that image are the maxima of the
//! likelihood. [`locate`] fits from the highest of them and reports the others ([`LobeSearch`]):
//! how much worse each is, and whether the best is the only one the data allow.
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
use crate::dirty::{DirtyImage, ImageOptions, Peak, dirty_image, maxima};
use crate::rng::Rng;
use crate::weight::Weighting;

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
    /// [`locate`]: how many of the highest maxima of the likelihood are fitted and reported at
    /// least (those that could compete with the best are fitted whatever this says); 1: the
    /// highest alone, without a comparison.
    pub lobes: usize,
}

impl Default for FitOptions {
    fn default() -> FitOptions {
        FitOptions { model: Model::Point, bootstrap: 200, seed: 1, max_iterations: 100, lobes: 5 }
    }
}

/// A lobe competes with the best one when it is more than this fraction as likely
/// (`delta chi^2` below 9.21) ...
pub const AMBIGUOUS_RATIO: f64 = 0.01;
/// ... or when it is the better one in more than this share of the scan resamplings.
pub const AMBIGUOUS_SHARE: f64 = 0.05;
/// The most maxima [`locate`] fits from.
pub const MAX_LOBES: usize = 256;
/// The share of bootstrap replicates that may fail to converge.
pub const MAX_DROPPED: f64 = 0.1;
/// With fewer scans than this a bootstrap over scans comes out low: it is reported with a warning.
pub const FEW_SCANS: usize = 5;

/// A maximum of the likelihood with a source fitted at it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Lobe {
    /// Offset from the phase center [rad]: east, north.
    pub offset: [f64; 2],
    /// Flux density [Jy].
    pub flux: f64,
    /// `chi^2` above that of the best lobe, with the weights scaled so that the best fit has a
    /// reduced `chi^2` of 1.
    pub delta_chi2: f64,
    /// `exp(-delta_chi2 / 2)`: how likely the lobe is against the best one, if the residuals are
    /// independent.
    pub likelihood_ratio: f64,
    /// Share of the scan resamplings of the bootstrap in which this lobe, at its fitted
    /// parameters, has the lowest `chi^2` of the lobes; `None` without a bootstrap.
    pub share: Option<f64>,
}

/// The maxima of the likelihood in the field of the image, and whether the best stands alone.
#[derive(Clone, Debug, PartialEq)]
pub struct LobeSearch {
    /// Side of the square field that was searched [rad].
    pub field: f64,
    /// Maxima of the likelihood in the field.
    pub maxima: usize,
    /// The lobes that were fitted, the best first: the highest maxima, as many as were asked for,
    /// and beyond them every maximum that the map does not put clearly behind (at most
    /// [`MAX_LOBES`] starts in all).
    pub lobes: Vec<Lobe>,
    /// Lobes other than the best that pass [`AMBIGUOUS_RATIO`] or [`AMBIGUOUS_SHARE`].
    pub competing: usize,
    /// Maxima that the map does not put clearly behind the best and where the fit failed: they are
    /// not among `lobes`, and nothing says they are worse.
    pub unfitted: usize,
    /// The data do not single out the best lobe: `competing` or `unfitted` is not zero.
    pub ambiguous: bool,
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
    /// Replicates of the bootstrap that converged, and those that did not. With more than
    /// [`MAX_DROPPED`] of them dropped there is no bootstrap error: what is left is a selected
    /// sample.
    pub replicates: usize,
    pub dropped: usize,
    /// Reduced `chi^2` with the weights as given: 1 if they are `1 / sigma^2` and the model fits.
    pub chi2_reduced: f64,
    pub visibilities: usize,
    pub scans: usize,
    pub iterations: usize,
    /// The other maxima of the likelihood ([`locate`]); `None` for a fit from one starting point.
    pub lobes: Option<LobeSearch>,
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

/// Minimize from `start`; `eval` gives the statistics at a set of parameters.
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
        // A width squared below zero is no source. A width at that bound which the data would
        // push below it (the gradient points out) is held there: the step and the test for
        // convergence are those of the other parameters. Noise does this to half of all point
        // sources.
        let held = np == P && p[3] <= 0.0 && s.b[3] <= 0.0;
        let np = if held { np - 1 } else { np };
        let delta = step(&s, np, lambda).ok_or_else(singular)?;
        let mut q = p;
        (0..np).for_each(|k| q[k] += delta[k]);
        q[3] = q[3].max(0.0);
        // A step too small to change any parameter: the minimum, to rounding. Data almost without
        // noise end here, their formal errors being as small as the rounding of a step.
        if q == p {
            return Ok((p, s, iteration));
        }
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
        if replicates >= 2 && (opt.bootstrap - replicates) as f64 <= MAX_DROPPED * opt.bootstrap as f64 {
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
        dropped: if opt.bootstrap > 0 && n_scans >= 2 { opt.bootstrap - replicates } else { 0 },
        chi2_reduced,
        visibilities: vis.len(),
        scans: n_scans,
        iterations,
        lobes: None,
    })
}

/// For each lobe (its parameters) the share of the scan resamplings in which it has the lowest
/// `chi^2`. The resamplings are those of the bootstrap of [`fit_source`].
fn shares(vis: &VisSet, lobes: &[[f64; P]], opt: &FitOptions) -> Option<Vec<f64>> {
    let data = Data::new(vis);
    let n_scans = data.scans.len();
    if opt.bootstrap == 0 || n_scans < 2 {
        return None;
    }
    let gaussian = opt.model == Model::Gaussian;
    // chi^2 of every scan under every lobe
    let chi2: Vec<Vec<f64>> = data
        .scans
        .par_iter()
        .map(|range| lobes.iter().map(|p| data.stats(range.clone(), p, gaussian).chi2).collect())
        .collect();
    let mut wins = vec![0usize; lobes.len()];
    for r in 0..opt.bootstrap {
        let mut rng = Rng::new(opt.seed.wrapping_mul(0x9E37_79B9).wrapping_add(r as u64));
        let mut total = vec![0.0; lobes.len()];
        for _ in 0..n_scans {
            let scan = rng.below(n_scans);
            total.iter_mut().zip(&chi2[scan]).for_each(|(t, c)| *t += c);
        }
        let best = (0..lobes.len()).fold(0, |best, k| if total[k] < total[best] { k } else { best });
        wins[best] += 1;
    }
    Some(wins.iter().map(|w| *w as f64 / opt.bootstrap as f64).collect())
}

/// A fit from each of the highest `lobes` maxima (`peaks`, the highest first, not empty) and from
/// every further one that could compete; fits that end within `same` [rad] of an earlier one are
/// that one again. Returns the fits, the one from the highest maximum first, and how many maxima
/// that could compete had no fit. A fit that fails at the highest maximum is the error: where
/// the source most likely is, nothing was measured, and no other lobe can be called the best.
fn fit_lobes(
    peaks: &[Peak],
    lobes: usize,
    weight: f64,
    same: f64,
    fit: impl Fn(&Peak) -> Result<PositionFit>,
) -> Result<(Vec<PositionFit>, usize)> {
    let top = peaks[0].value;
    let (mut fits, mut unfitted): (Vec<PositionFit>, usize) = (Vec::new(), 0);
    for (k, peak) in peaks.iter().enumerate().take(MAX_LOBES) {
        // The map says how much worse a maximum is, chi^2 = sum w |V|^2 - (sum w) D^2, but
        // between pixels it is good to a few percent only: twice the limit, and all that are
        // within 5 % of the highest, could compete.
        let scale = fits.first().map_or(1.0, |f| f.chi2_reduced);
        let behind = weight * (top * top - peak.value * peak.value) / scale;
        let could_compete = peak.value >= 0.95 * top || behind <= -4.0 * AMBIGUOUS_RATIO.ln();
        if k >= lobes && !could_compete {
            break;
        }
        match fit(peak) {
            Ok(fit) => {
                if fits.iter().all(|f| (f.offset[0] - fit.offset[0]).hypot(f.offset[1] - fit.offset[1]) > same) {
                    fits.push(fit);
                }
            }
            Err(Error::Convergence(detail)) if k == 0 => {
                return Err(Error::Convergence(format!(
                    "{detail} (from the highest maximum of the likelihood, {:+.4} mas east, {:+.4} mas north)",
                    peak.l / crate::MAS,
                    peak.m / crate::MAS
                )));
            }
            Err(e) if k == 0 => return Err(e),
            Err(_) if could_compete => unfitted += 1,
            Err(_) => {}
        }
    }
    Ok((fits, unfitted))
}

/// The dirty image that `image` describes and the source fitted from its field: from the highest
/// maximum of the likelihood, with the `opt.lobes` highest fitted and compared (the module
/// documentation says how). The field is that of the image: a lobe outside it is not seen.
pub fn locate(vis: &VisSet, image: &ImageOptions, opt: &FitOptions) -> Result<(DirtyImage, PositionFit)> {
    let dirty = dirty_image(vis, image)?;
    // the likelihood map is the image with the weights of the data
    let natural;
    let map = if image.weighting == Weighting::Natural {
        &dirty
    } else {
        natural = dirty_image(vis, &ImageOptions { weighting: Weighting::Natural, ..*image })?;
        &natural
    };
    let peaks = maxima(&map.image, map.n, map.cell);
    if opt.lobes <= 1 || peaks.is_empty() {
        let fit = fit_source(vis, [map.peak.l, map.peak.m], map.peak.value, opt)?;
        return Ok((dirty, fit));
    }
    // two starts that end within a quarter of the finest fringe found the same maximum
    let same = 0.25 / vis.uv_max();
    let quick = FitOptions { bootstrap: 0, ..*opt };
    let weight: f64 = vis.weight.iter().sum();
    let from = |peak: &Peak| fit_source(vis, [peak.l, peak.m], peak.value, &quick);
    let (mut fits, unfitted) = fit_lobes(&peaks, opt.lobes, weight, same, from)?;
    fits.sort_by(|a, b| a.chi2_reduced.total_cmp(&b.chi2_reduced));
    let first = &fits[0];
    let mut best = fit_source(vis, first.offset, first.flux, opt)?;

    let parameters: Vec<[f64; P]> =
        fits.iter().map(|f| [f.offset[0], f.offset[1], f.flux, f.fwhm.map_or(0.0, |w| w * w)]).collect();
    let share = shares(vis, &parameters, opt);
    let np = if opt.model == Model::Gaussian { 4.0 } else { 3.0 };
    let dof = 2.0 * vis.len() as f64 - np;
    let lobes: Vec<Lobe> = fits
        .iter()
        .enumerate()
        .map(|(k, f)| {
            let delta_chi2 = (f.chi2_reduced - first.chi2_reduced) * dof / first.chi2_reduced;
            Lobe {
                offset: f.offset,
                flux: f.flux,
                delta_chi2,
                likelihood_ratio: (-0.5 * delta_chi2).exp(),
                share: share.as_ref().map(|s| s[k]),
            }
        })
        .collect();
    // the first lobe is the fit that is returned, to the last digit
    let mut lobes = lobes;
    (lobes[0].offset, lobes[0].flux) = (best.offset, best.flux);
    let competes = |l: &&Lobe| l.likelihood_ratio > AMBIGUOUS_RATIO || l.share.is_some_and(|s| s > AMBIGUOUS_SHARE);
    let competing = lobes[1..].iter().filter(competes).count();
    let ambiguous = competing > 0 || unfitted > 0;
    let (field, maxima) = (map.n as f64 * map.cell, peaks.len());
    best.lobes = Some(LobeSearch { field, maxima, competing, unfitted, lobes, ambiguous });
    Ok((dirty, best))
}

/// The source of [`locate`] without its image.
pub fn fit_position(vis: &VisSet, image: &ImageOptions, opt: &FitOptions) -> Result<PositionFit> {
    Ok(locate(vis, image, opt)?.1)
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

    /// Mauna Kea, Los Alamos and St. Croix for five minutes: three baselines, two phases, and a
    /// sky full of lobes that are almost as good as the right one.
    fn snapshot(noise: f64, seed: u64) -> (VisSet, [f64; 2]) {
        use crate::synth::{Array, Track};
        let track = Track {
            hour_angle: 106.2f64.to_radians(),
            scans: 1,
            per_scan: 10,
            freq: vec![8.4e9, 8.5e9],
            ..Default::default()
        };
        let mut seen = Array::at(&[(19.8, -155.5), (35.8, -106.2), (17.8, -64.6)]).track(&track);
        let truth = [0.6 * MAS, -0.4 * MAS];
        seen.vis.add_point(1.0, truth[0], truth[1]);
        add_noise(&mut seen.vis, noise, seed);
        (seen.vis, truth)
    }

    fn far(a: [f64; 2], b: [f64; 2]) -> f64 {
        (a[0] - b[0]).hypot(a[1] - b[1]) / MAS
    }

    #[test]
    fn three_stations_the_highest_pixel_is_the_wrong_lobe() {
        let (vis, truth) = snapshot(0.05, 1);
        let (dirty, fit) = locate(&vis, &small(), &FitOptions::default()).unwrap();
        // the dirty image peaks on another lobe, and a fit from there stays on it
        assert!(far([dirty.peak.l, dirty.peak.m], truth) > 3.0, "{:?}", dirty.peak);
        let stuck = fit_source(&vis, [dirty.peak.l, dirty.peak.m], dirty.peak.value, &FitOptions::default()).unwrap();
        assert!(far(stuck.offset, truth) > 3.0 && stuck.lobes.is_none());
        // the search finds the better one, and here the data single it out
        assert!(far(fit.offset, truth) < 0.02, "{:?}", fit.offset);
        assert!(fit.chi2_reduced < stuck.chi2_reduced && (fit.chi2_reduced - 1.0).abs() < 0.3);
        let search = fit.lobes.as_ref().unwrap();
        assert!(!search.ambiguous && search.competing == 0 && search.maxima >= 10, "{search:?}");
        assert!((search.field / (64.0 * dirty.cell) - 1.0).abs() < 1e-12);
        let (best, next) = (&search.lobes[0], &search.lobes[1]);
        assert_eq!((best.offset, best.delta_chi2, best.likelihood_ratio, best.share), (fit.offset, 0.0, 1.0, None));
        assert!(next.delta_chi2 > 30.0 && next.likelihood_ratio < 1e-6, "{next:?}");
        assert!(search.lobes.windows(2).all(|pair| pair[0].delta_chi2 <= pair[1].delta_chi2));
        // the lobe the pixels preferred is in the list, with what it costs
        let theirs = search.lobes.iter().find(|l| far(l.offset, stuck.offset) < 0.02).unwrap();
        let dof = 2.0 * vis.len() as f64 - 3.0;
        let expected = (stuck.chi2_reduced - fit.chi2_reduced) * dof / fit.chi2_reduced;
        assert!((theirs.delta_chi2 / expected - 1.0).abs() < 1e-6, "{theirs:?} {expected}");
        // one start alone is the old behavior: the highest pixel, no comparison
        let single = locate(&vis, &small(), &FitOptions { lobes: 1, ..Default::default() }).unwrap().1;
        assert!(single.lobes.is_none() && far(single.offset, stuck.offset) < 1e-6);
    }

    #[test]
    fn three_stations_and_more_noise_the_best_lobe_is_wrong_and_flagged() {
        let (vis, truth) = snapshot(0.2, 0);
        let fit = locate(&vis, &small(), &FitOptions::default()).unwrap().1;
        // the best fit is a millisecond of arc from the source
        assert!(far(fit.offset, truth) > 1.0, "{:?}", fit.offset);
        let search = fit.lobes.as_ref().unwrap();
        assert!(search.ambiguous && search.competing >= 1, "{search:?}");
        // the right lobe is among those that compete: it is hardly less likely than the best
        let right = search.lobes.iter().find(|l| far(l.offset, truth) < 0.05).unwrap();
        assert!(right.likelihood_ratio > 0.5 && right.delta_chi2 < 2.0, "{right:?}");
        // more lobes were fitted than the five asked for: all that could compete
        assert!(search.lobes.len() > 5 && search.lobes[search.competing].likelihood_ratio > AMBIGUOUS_RATIO);
    }

    #[test]
    fn a_full_track_singles_out_its_lobe() {
        let mut vis = observe(&Coverage::default(), 11);
        let truth = [0.2 * MAS, -0.1 * MAS];
        vis.add_point(1.0, truth[0], truth[1]);
        add_noise(&mut vis, 0.5, 12);
        // uniform weighting for the image: the search still runs on the likelihood
        let image = ImageOptions { n: 128, weighting: Weighting::Uniform, ..Default::default() };
        let (dirty, fit) = locate(&vis, &image, &FitOptions { bootstrap: 50, ..Default::default() }).unwrap();
        assert_eq!(dirty.weighting, Weighting::Uniform);
        assert!(far(fit.offset, truth) < 3.0 * fit.fisher.major / MAS && fit.bootstrap.is_some());
        let search = fit.lobes.as_ref().unwrap();
        assert!(!search.ambiguous && search.lobes.len() >= 2 && search.lobes.len() <= 5, "{search:?}");
        assert_eq!(search.lobes[0].share, Some(1.0));
        assert!(search.lobes[1..].iter().all(|l| l.delta_chi2 > 100.0 && l.share == Some(0.0)));
        assert_eq!(fit_position(&vis, &image, &FitOptions { bootstrap: 50, ..Default::default() }).unwrap(), fit);
    }

    /// A Gaussian fitted to a source that is a point: noise wants a width squared below zero in
    /// half of the cases, the width stays at zero, and the fit still converges, in the bootstrap too.
    #[test]
    fn a_gaussian_fit_of_a_point_source_ends_at_zero_width() {
        let truth = [0.1 * MAS, -0.05 * MAS];
        let gaussian = FitOptions { model: Model::Gaussian, bootstrap: 0, ..Default::default() };
        let mut unresolved = 0;
        for seed in 0..60 {
            let mut vis = observe(&Coverage::default(), 100 + seed);
            vis.add_point(1.0, truth[0], truth[1]);
            add_noise(&mut vis, 0.1, 200 + seed);
            let fit = fit_source(&vis, truth, 1.0, &gaussian).unwrap_or_else(|e| panic!("seed {seed}: {e}"));
            assert!(far(fit.offset, truth) < 5.0 * fit.fisher.major / MAS && (fit.flux - 1.0).abs() < 0.05, "{fit:?}");
            assert_eq!(fit.fwhm.is_some(), fit.fwhm_sigma.is_some());
            unresolved += usize::from(fit.fwhm.is_none());
        }
        assert!((15..=45).contains(&unresolved), "{unresolved} of 60 ended at zero width");

        // through the lobe search: the source, alone, with every replicate of the bootstrap kept
        let options = FitOptions { model: Model::Gaussian, bootstrap: 40, ..Default::default() };
        for seed in 0..12 {
            let mut vis = observe(&Coverage::default(), 300 + seed);
            vis.add_point(1.0, truth[0], truth[1]);
            add_noise(&mut vis, 0.1, 400 + seed);
            let fit = fit_position(&vis, &small(), &options).unwrap_or_else(|e| panic!("seed {seed}: {e}"));
            let search = fit.lobes.as_ref().unwrap();
            assert!(far(fit.offset, truth) < 0.01 && !search.ambiguous && search.unfitted == 0, "seed {seed}: {fit:?}");
            assert_eq!((fit.replicates, fit.dropped, fit.bootstrap.is_some()), (40, 0, true), "seed {seed}");
        }
    }

    /// A maximum where the fit fails is not dropped in silence: at the highest one that is the
    /// error, and one that could compete makes the result ambiguous.
    #[test]
    fn a_maximum_that_cannot_be_fitted_is_an_error_or_a_flag() {
        let mut vis = observe(&Coverage::default(), 31);
        vis.add_point(1.0, 0.0, 0.0);
        add_noise(&mut vis, 0.1, 32);
        let one = fit_source(&vis, [0.0, 0.0], 1.0, &FitOptions { bootstrap: 0, ..Default::default() }).unwrap();
        let peak = |value: f64, l: f64| Peak { value, l: l * MAS, m: 0.0, ix: 0, iy: 0 };
        let at = |p: &Peak| Ok(PositionFit { offset: [p.l, p.m], ..one.clone() });
        let failing = |_: &Peak| Err(Error::Convergence("source fit: no minimum in 100 iterations".into()));
        let weight: f64 = vis.weight.iter().sum();
        // three maxima: the highest, one within 5 % of it, one far behind
        let peaks = [peak(1.0, 0.0), peak(0.97, 2.0), peak(0.3, 4.0)];

        let (fits, unfitted) = fit_lobes(&peaks, 5, weight, 0.1 * MAS, at).unwrap();
        assert_eq!((fits.len(), unfitted), (3, 0));
        let error = fit_lobes(&peaks, 5, weight, 0.1 * MAS, failing).unwrap_err().to_string();
        assert!(error.contains("no minimum") && error.contains("highest maximum of the likelihood"), "{error}");
        // the runner-up fails: it is counted; the distant one fails: it could not have competed
        let second = |p: &Peak| if p.l == peaks[1].l { failing(p) } else { at(p) };
        let (fits, unfitted) = fit_lobes(&peaks, 5, weight, 0.1 * MAS, second).unwrap();
        assert_eq!((fits.len(), unfitted), (2, 1));
        let third = |p: &Peak| if p.l == peaks[2].l { failing(p) } else { at(p) };
        let (fits, unfitted) = fit_lobes(&peaks, 5, weight, 0.1 * MAS, third).unwrap();
        assert_eq!((fits.len(), unfitted), (2, 0));

        // a fit that cannot converge is an error of `locate`, not a sidelobe
        let hurried = FitOptions { max_iterations: 1, bootstrap: 0, ..Default::default() };
        assert!(matches!(locate(&vis, &small(), &hurried), Err(Error::Convergence(_))));
        // and when too many replicates of the bootstrap fail there is no bootstrap error
        let few = FitOptions { max_iterations: 2, bootstrap: 30, ..Default::default() };
        if let Ok(fit) = fit_source(&vis, one.offset, one.flux, &few) {
            assert_eq!(fit.replicates + fit.dropped, 30);
            assert_eq!(fit.bootstrap.is_some(), fit.dropped <= 3, "{fit:?}");
        }
    }
}
