//! Phase-referenced position offset of the target at one epoch, from the calibrated phases of two or
//! more baselines.
//!
//! The measurement equation (frifit `solve.py`): a position offset `a = (da cos d, dd)` [rad] adds
//! `phi_b = -2 pi (u_b, v_b) . a` to the phase of baseline `b`, with `(u_b, v_b)` its projection in
//! wavelengths. Two estimates per epoch, as in the paper:
//!
//! * **least squares** on the phases after their ambiguities are resolved ([`resolve_ambiguities`],
//!   [`least_squares`]);
//! * **imaging**: the maximum of the dirty image `I(l, m) = sum_b w_b cos(2 pi (u_b l + v_b m + phi_b / 2 pi))`
//!   on a grid ([`dirty_image`]), refined on a finer grid around it ([`dirty_image_zoom`]) by a 2-D
//!   Gaussian fit ([`fit_gaussian`]).
//!
//! The image grid is the heavy part; `--features gpu` computes it on the GPU ([`crate::gpu`]).

use doppio_core::{Error, Result};
use std::f64::consts::PI;

/// Phases of one epoch: the projection `(u, v)` [wavelengths] of each baseline, its calibrated phase
/// [rad] and weight.
#[derive(Clone, Debug, Default)]
pub struct EpochPhases {
    pub uv: Vec<[f64; 2]>,
    pub phase: Vec<f64>,
    pub weight: Vec<f64>,
}

/// `image(n, J, phi, w, grid_step)` of frifit: `n x n`, row `l` (the `u` axis), column `m`, centre at
/// `n / 2`, spacing `step` [rad]. frifit transposed the result before use; this returns `I[l][m]`.
pub fn dirty_image(n: usize, e: &EpochPhases, step: f64) -> Vec<f64> {
    let h = (n / 2) as f64;
    let mut img = vec![0.0; n * n];
    for l in 0..n {
        for m in 0..n {
            img[l * n + m] = pixel(e, step, l as f64 - h, m as f64 - h);
        }
    }
    img
}

/// One pixel, `dl`, `dm` grid steps from the centre.
pub fn pixel(e: &EpochPhases, step: f64, dl: f64, dm: f64) -> f64 {
    let mut acc = 0.0;
    for ((uv, p), w) in e.uv.iter().zip(&e.phase).zip(&e.weight) {
        // frifit: J[0]*(l-n/2)*step + J[1]*(m-n/2)*step + phi/(2 pi), left to right
        let s = uv[0] * dl * step + uv[1] * dm * step + p / (2.0 * PI);
        acc += w * (2.0 * PI * s).cos();
    }
    acc
}

/// `image_max`: the `n_out x n_out` window around pixel `(mi, mj)` of the image refined `zoom` times.
pub fn dirty_image_zoom(
    mi: usize,
    mj: usize,
    n: usize,
    e: &EpochPhases,
    step: f64,
    zoom: usize,
    n_out: usize,
) -> Vec<f64> {
    let (new_n, new_step) = (n * zoom, step / zoom as f64);
    let (ci, cj) = (mi * zoom, mj * zoom);
    let h = (new_n / 2) as f64;
    let mut img = vec![0.0; n_out * n_out];
    for a in 0..n_out {
        for b in 0..n_out {
            let l = (ci + a) as f64 - (n_out / 2) as f64;
            let m = (cj + b) as f64 - (n_out / 2) as f64;
            img[a * n_out + b] = pixel(e, new_step, l - h, m - h);
        }
    }
    img
}

/// The normal-equation solution `a = (J^T W J)^-1 J^T W (-phi / 2 pi)` and its covariance factor
/// `(J^T W J)^-1`, with `J` the `uv` rows.
fn normal(e: &EpochPhases, phase: &[f64]) -> Result<([f64; 2], [f64; 4])> {
    let (mut n00, mut n01, mut n11, mut b0, mut b1) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for ((uv, p), w) in e.uv.iter().zip(phase).zip(&e.weight) {
        let r = -p / 2.0 / PI;
        n00 += uv[0] * w * uv[0];
        n01 += uv[0] * w * uv[1];
        n11 += uv[1] * w * uv[1];
        b0 += uv[0] * w * r;
        b1 += uv[1] * w * r;
    }
    let det = n00 * n11 - n01 * n01;
    if det.abs() <= 1e-12 * (n00 * n11).abs() || det == 0.0 {
        return Err(Error::out_of_range("astrometric solution", "baselines do not span two dimensions"));
    }
    let inv = [n11 / det, -n01 / det, -n01 / det, n00 / det];
    Ok(([inv[0] * b0 + inv[1] * b1, inv[2] * b0 + inv[3] * b1], inv))
}

/// Phase residuals `phi + 2 pi J a` [rad].
fn residuals(e: &EpochPhases, phase: &[f64], a: [f64; 2]) -> Vec<f64> {
    e.uv.iter().zip(phase).map(|(uv, p)| p + (uv[0] * a[0] + uv[1] * a[1]) * 2.0 * PI).collect()
}

/// How phase ambiguities are searched.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AmbiguityOptions {
    /// Each phase may be off by `-n_max..=n_max` steps.
    pub n_max: i32,
    /// Only offsets within this square window (|da|, |dd| <= window [rad]) are admissible.
    pub window: Option<f64>,
    /// frifit: steps of pi (half turns: the extrema of the dirty image, its minima included) rather
    /// than 2 pi, scored by the unweighted residual norm, the first minimum winning.
    pub legacy_half_turn: bool,
    /// frifit: with no window, no search at all.
    pub legacy_window_required: bool,
}

/// The phases with the combination of ambiguities that fits a single position offset best.
///
/// Default: steps of 2 pi, the weighted residual sum of squares, ties (two baselines always fit
/// exactly) broken by the smallest offset.
pub fn resolve_ambiguities(e: &EpochPhases, opt: &AmbiguityOptions) -> Result<Vec<f64>> {
    let nb = e.phase.len();
    let phi: Vec<f64> = e.phase.iter().map(|p| p.sin().atan2(p.cos())).collect();
    if opt.n_max == 0 || (opt.legacy_window_required && opt.window.is_none()) {
        return Ok(phi);
    }
    let legacy = opt.legacy_half_turn;
    let step = if legacy { PI } else { 2.0 * PI };
    let span = (2 * opt.n_max + 1) as usize;
    let total = span
        .checked_pow(nb as u32)
        .filter(|t| *t <= 50_000_000)
        .ok_or_else(|| Error::out_of_range("ambiguity search", format!("{span}^{nb} combinations")))?;
    let mut best: Option<(f64, f64, Vec<f64>)> = None;
    let mut trial = vec![0.0; nb];
    for code in 0..total {
        // itertools.product order: the last baseline changes fastest
        let mut c = code;
        for b in (0..nb).rev() {
            let k = (c % span) as i32 - opt.n_max;
            c /= span;
            trial[b] = phi[b] + f64::from(k) * step;
        }
        let (a, _) = normal(e, &trial)?;
        if let Some(win) = opt.window
            && win.abs() < a[0].abs().max(a[1].abs())
        {
            continue;
        }
        let r = residuals(e, &trial, a);
        let score = if legacy {
            r.iter().map(|x| x * x).sum::<f64>().sqrt()
        } else {
            r.iter().zip(&e.weight).map(|(x, w)| w * x * x).sum::<f64>()
        };
        let size = a[0].hypot(a[1]);
        let better = match &best {
            None => true,
            Some((s, _, _)) if legacy => score < *s,
            Some((s, sz, _)) => score < *s - 1e-9 || (score <= *s + 1e-9 && size < *sz),
        };
        if better {
            best = Some((score, size, trial.clone()));
        }
    }
    Ok(best.map_or(phi, |b| b.2))
}

/// Least-squares offset [rad] and its formal errors [rad] (`None` with two baselines: no degree of
/// freedom). The covariance `(J^T W J)^-1` is scaled by the weighted residual sum of squares in
/// cycles over the degrees of freedom; frifit used the unweighted one in radians (`legacy_sigma`).
pub fn least_squares(e: &EpochPhases, phase: &[f64], legacy_sigma: bool) -> Result<([f64; 2], Option<[f64; 2]>)> {
    let (a, inv) = normal(e, phase)?;
    let dof = phase.len() as f64 - 2.0;
    let r = residuals(e, phase, a);
    let s: f64 = if legacy_sigma {
        r.iter().map(|x| x * x).sum()
    } else {
        r.iter().zip(&e.weight).map(|(x, w)| w * x * x).sum::<f64>() / (2.0 * PI * 2.0 * PI)
    };
    let sig = |v: f64| (s * v / dof).sqrt();
    Ok((a, (dof > 0.0).then(|| [sig(inv[0]), sig(inv[3])])))
}

/// `gaussian(height, cx, cy, wx, wy)(x, y)` of frifit (the SciPy cookbook function).
pub fn gaussian(p: &[f64; 5], x: f64, y: f64) -> f64 {
    p[0] * (-(((p[1] - x) / p[3]).powi(2) + ((p[2] - y) / p[4]).powi(2)) / 2.0).exp()
}

/// `moments(data)`: the starting point of [`fit_gaussian`], for `rows x cols` data. The widths use
/// the other axis's centre, as the cookbook does.
pub fn moments(data: &[f64], rows: usize, cols: usize) -> [f64; 5] {
    let total: f64 = data.iter().sum();
    let (mut x, mut y) = (0.0, 0.0);
    for r in 0..rows {
        for c in 0..cols {
            x += r as f64 * data[r * cols + c];
            y += c as f64 * data[r * cols + c];
        }
    }
    x /= total;
    y /= total;
    let (yi, xi) = (y as usize, x as usize);
    let col: Vec<f64> = (0..rows).map(|r| data[r * cols + yi]).collect();
    // np.abs(...) is taken element by element, before the sum
    let wx = ((0..rows).map(|r| ((r as f64 - y).powi(2) * col[r]).abs()).sum::<f64>() / col.iter().sum::<f64>()).sqrt();
    let row = &data[xi * cols..(xi + 1) * cols];
    let wy = ((0..cols).map(|c| ((c as f64 - x).powi(2) * row[c]).abs()).sum::<f64>() / row.iter().sum::<f64>()).sqrt();
    let height = data.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    [height, x, y, wx, wy]
}

/// `fitgaussian(data)`: least-squares 2-D Gaussian from [`moments`], Levenberg-Marquardt with a
/// forward-difference Jacobian (MINPACK `lmdif` as `scipy.optimize.leastsq` calls it: steps of
/// sqrt(eps) |p|, column scaling, stopping at relative changes of 1.49e-8).
pub fn fit_gaussian(data: &[f64], rows: usize, cols: usize) -> Result<[f64; 5]> {
    let mut p = moments(data, rows, cols);
    let resid = |p: &[f64; 5]| -> Vec<f64> {
        let mut r = Vec::with_capacity(rows * cols);
        for i in 0..rows {
            for j in 0..cols {
                r.push(gaussian(p, i as f64, j as f64) - data[i * cols + j]);
            }
        }
        r
    };
    let tol = 1.49012e-8;
    let mut f = resid(&p);
    let mut cost: f64 = f.iter().map(|x| x * x).sum();
    let mut lambda = 1e-3;
    for _ in 0..200 * 6 {
        // Jacobian by forward differences
        let mut jac = vec![[0.0; 5]; f.len()];
        for k in 0..5 {
            let h = f64::EPSILON.sqrt() * p[k].abs().max(f64::EPSILON.sqrt());
            let mut q = p;
            q[k] += h;
            let fq = resid(&q);
            for (row, (a, b)) in jac.iter_mut().zip(fq.iter().zip(&f)) {
                row[k] = (a - b) / h;
            }
        }
        let mut jtj = [[0.0; 5]; 5];
        let mut jtf = [0.0; 5];
        for (row, fi) in jac.iter().zip(&f) {
            for a in 0..5 {
                jtf[a] += row[a] * fi;
                for b in 0..5 {
                    jtj[a][b] += row[a] * row[b];
                }
            }
        }
        let mut improved = false;
        for _ in 0..30 {
            let mut m = jtj;
            for (a, row) in m.iter_mut().enumerate() {
                row[a] += lambda * jtj[a][a].max(1e-300);
            }
            let Some(dp) = solve5(m, jtf.map(|v| -v)) else {
                lambda *= 10.0;
                continue;
            };
            let mut q = p;
            for k in 0..5 {
                q[k] += dp[k];
            }
            let fq = resid(&q);
            let cq: f64 = fq.iter().map(|x| x * x).sum();
            if cq <= cost {
                let rel_step = (0..5).map(|k| dp[k].abs() / q[k].abs().max(1e-300)).fold(0.0, f64::max);
                let rel_cost = (cost - cq) / cost.max(1e-300);
                p = q;
                f = fq;
                cost = cq;
                lambda = (lambda / 10.0).max(1e-12);
                improved = true;
                if rel_step < tol || rel_cost < tol {
                    return Ok(p);
                }
                break;
            }
            lambda *= 10.0;
        }
        if !improved {
            return Ok(p);
        }
    }
    Err(Error::Convergence("2-D Gaussian fit".into()))
}

fn solve5(mut a: [[f64; 5]; 5], mut b: [f64; 5]) -> Option<[f64; 5]> {
    for k in 0..5 {
        let piv = (k..5).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))?;
        if a[piv][k] == 0.0 {
            return None;
        }
        a.swap(k, piv);
        b.swap(k, piv);
        let pivot_row = a[k];
        for i in k + 1..5 {
            let f = a[i][k] / pivot_row[k];
            for (aij, akj) in a[i].iter_mut().zip(&pivot_row).skip(k) {
                *aij -= f * akj;
            }
            b[i] -= f * b[k];
        }
    }
    let mut x = [0.0; 5];
    for k in (0..5).rev() {
        x[k] = (b[k] - (k + 1..5).map(|j| a[k][j] * x[j]).sum::<f64>()) / a[k][k];
    }
    Some(x)
}

/// Parameters of [`solve_epoch`]. `Default` is frifit's GR035 call (`solve.py`): a 200 x 200 grid of
/// 0.1 mas, zoomed 10 times over 80 pixels, ambiguities within one step.
#[derive(Clone, Debug)]
pub struct SolveOptions {
    pub n: usize,
    /// Grid spacing [rad].
    pub grid_step: f64,
    pub zoom: usize,
    pub n_zoom: usize,
    pub n_max: i32,
    pub legacy_half_turn: bool,
    pub legacy_window_required: bool,
    /// frifit's least-squares errors (see [`least_squares`]).
    pub legacy_sigma: bool,
    /// frifit: the imaging error is the Gaussian width over 3.
    pub legacy_gauss_third: bool,
}

impl Default for SolveOptions {
    fn default() -> Self {
        let mas = PI / 180.0 / 3600.0 / 1000.0;
        SolveOptions {
            n: 200,
            grid_step: 0.1 * mas,
            zoom: 10,
            n_zoom: 80,
            n_max: 1,
            legacy_half_turn: false,
            legacy_window_required: false,
            legacy_sigma: false,
            legacy_gauss_third: false,
        }
    }
}

/// Both estimates of one epoch.
#[derive(Clone, Debug)]
pub struct EpochSolution {
    /// Least squares: offset [rad] (`da cos d`, `dd`) and formal errors.
    pub offset: [f64; 2],
    pub sigma: Option<[f64; 2]>,
    /// The phases after ambiguity resolution [rad].
    pub phase: Vec<f64>,
    /// Imaging: offset [rad] of the image maximum and its width-derived error [rad].
    pub image_offset: [f64; 2],
    pub image_sigma: [f64; 2],
}

/// Solve one epoch (`solve.solve`, inner loop). `image` computes the dirty image: [`dirty_image`] or
/// its GPU twin.
pub fn solve_epoch(
    e: &EpochPhases,
    opt: &SolveOptions,
    image: impl Fn(usize, &EpochPhases, f64) -> Vec<f64>,
) -> Result<EpochSolution> {
    if e.phase.len() < 2 {
        return Err(Error::Missing("two or more baselines at the epoch".into()));
    }
    let amb = AmbiguityOptions {
        n_max: opt.n_max,
        window: Some(opt.grid_step * opt.n as f64 / 2.0),
        legacy_half_turn: opt.legacy_half_turn,
        legacy_window_required: opt.legacy_window_required,
    };
    let phase = resolve_ambiguities(e, &amb)?;
    let (offset, sigma) = least_squares(e, &phase, opt.legacy_sigma)?;
    let n = opt.n;
    let img = image(n, e, opt.grid_step);
    let (imax, _) = img.iter().enumerate().fold((0, f64::NEG_INFINITY), |b, (i, v)| if *v > b.1 { (i, *v) } else { b });
    let (mi, mj) = (imax / n, imax % n);
    let zoomed = dirty_image_zoom(mi, mj, n, e, opt.grid_step, opt.zoom, opt.n_zoom);
    let p = fit_gaussian(&zoomed, opt.n_zoom, opt.n_zoom)?;
    let z = opt.zoom as f64;
    let half = (opt.n_zoom / 2) as f64;
    let fwhm = 2.0 * (2.0 * 2f64.ln()).sqrt();
    let div = if opt.legacy_gauss_third { 3.0 } else { 1.0 };
    let max_i = mi as f64 + (p[1] - half) / z;
    let max_j = mj as f64 + (p[2] - half) / z;
    let c = (n / 2) as f64;
    Ok(EpochSolution {
        offset,
        sigma,
        phase,
        image_offset: [(max_i - c) * opt.grid_step, (max_j - c) * opt.grid_step],
        image_sigma: [p[3] / fwhm / z / div * opt.grid_step, p[4] / fwhm / z / div * opt.grid_step],
    })
}
