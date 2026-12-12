//! Outlier flags for the fringe delays of one baseline, all scans together.
//!
//! frifit (`FringeFit.flagging`) normalised time and delay to their maxima, trained a one-class SVM
//! (`nu = 0.5`, RBF kernel, `gamma = 300`) on the pairs and dropped every point whose decision value
//! was below the 10th percentile of all of them: a tenth of the data, outliers or not. That is
//! [`Flagging::LegacySvm`], with libsvm's solver reimplemented. The default, [`Flagging::Robust`],
//! drops what deviates from a smooth curve by more than `k` robust standard deviations, and nothing
//! from clean data. The curve is fitted by least squares before the first clipping, so in a short run
//! an outlier at an end of the series or next to a scan gap pulls the curve to itself and stays,
//! whatever its size: on the GR035 delays, in runs of 5, 10 and 15 points; from 19 points on, 20 ns
//! added to any one point flags that point and no other.

use crate::num;
use doppio_core::{Error, Result};

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Flagging {
    /// Polynomial in time (degree up to 3, fewer for few points) fitted iteratively; a point is kept
    /// while its residual is within `k` times 1.4826 MAD of the residuals.
    Robust { k: f64 },
    /// frifit: one-class SVM, the lowest tenth of the decision values goes.
    LegacySvm,
    /// Keep everything.
    None,
}

impl Default for Flagging {
    fn default() -> Self {
        Flagging::Robust { k: 5.0 }
    }
}

/// `true` for every point to keep.
pub fn flag(t_mjd: &[f64], delay: &[f64], how: Flagging) -> Result<Vec<bool>> {
    let n = t_mjd.len();
    if n != delay.len() || n == 0 {
        return Err(Error::Missing("delays to flag".into()));
    }
    match how {
        Flagging::None => Ok(vec![true; n]),
        Flagging::Robust { k } => robust(t_mjd, delay, k),
        Flagging::LegacySvm => {
            let (x, y) = legacy_features(t_mjd, delay);
            let svm = OneClassSvm::fit(&x, &y, 0.5, 300.0, 1e-3)?;
            let dec: Vec<f64> = x.iter().zip(&y).map(|(a, b)| svm.decision(*a, *b)).collect();
            let thr = num::percentile(&dec, 10.0);
            Ok(dec.iter().map(|d| *d >= thr).collect())
        }
    }
}

/// frifit's features: seconds since the first point over their maximum, delay over its largest magnitude.
pub fn legacy_features(t_mjd: &[f64], delay: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let mut x: Vec<f64> = t_mjd.iter().map(|t| (t - t_mjd[0]) * 86400.0).collect();
    let xmax = x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    x.iter_mut().for_each(|v| *v /= xmax);
    let dmax = delay.iter().map(|d| d.abs()).fold(0.0, f64::max);
    (x, delay.iter().map(|d| d / dmax).collect())
}

fn robust(t_mjd: &[f64], delay: &[f64], k: f64) -> Result<Vec<bool>> {
    let n = t_mjd.len();
    let (t0, t1) = (t_mjd[0], t_mjd[n - 1]);
    let x: Vec<f64> = t_mjd.iter().map(|t| if t1 > t0 { 2.0 * (t - t0) / (t1 - t0) - 1.0 } else { 0.0 }).collect();
    let mut keep = vec![true; n];
    // ponytail: the first fit is ordinary least squares, which an outlier with leverage (an end, a gap)
    // masks in runs of fewer than about 20 points. A robust first fit (least median of squares) when
    // short runs need flagging; an L1 start flags good points at 10.
    for _ in 0..10 {
        let idx: Vec<usize> = (0..n).filter(|&i| keep[i]).collect();
        let deg = 3.min(idx.len().saturating_sub(1) / 4);
        let xs: Vec<f64> = idx.iter().map(|&i| x[i]).collect();
        let ys: Vec<f64> = idx.iter().map(|&i| delay[i]).collect();
        let c = num::chebfit(&xs, &ys, deg, None)?;
        let r: Vec<f64> = (0..n).map(|i| delay[i] - num::chebval(x[i], &c)).collect();
        let kept_r: Vec<f64> = idx.iter().map(|&i| r[i]).collect();
        let med = num::median(&kept_r);
        let mad = num::median(&kept_r.iter().map(|v| (v - med).abs()).collect::<Vec<_>>());
        let sigma = 1.4826 * mad;
        if sigma == 0.0 {
            return Ok(keep);
        }
        let next: Vec<bool> = r.iter().map(|v| (v - med).abs() <= k * sigma).collect();
        if next == keep {
            break;
        }
        keep = next;
    }
    Ok(keep)
}

/// One-class SVM with an RBF kernel, trained as libsvm 3 does it (`solve_one_class`, SMO with
/// second-order working-set selection, kernel rows cached in single precision). Without shrinking:
/// the optimum is the same, the path to it, and therefore the last digits, may differ.
pub struct OneClassSvm {
    x: Vec<[f64; 2]>,
    alpha: Vec<f64>,
    rho: f64,
    gamma: f64,
}

impl OneClassSvm {
    pub fn fit(xs: &[f64], ys: &[f64], nu: f64, gamma: f64, eps: f64) -> Result<OneClassSvm> {
        let l = xs.len();
        let x: Vec<[f64; 2]> = xs.iter().zip(ys).map(|(a, b)| [*a, *b]).collect();
        let sq: Vec<f64> = x.iter().map(|p| p[0] * p[0] + p[1] * p[1]).collect();
        let kern = |i: usize, j: usize| -> f64 {
            let dot = x[i][0] * x[j][0] + x[i][1] * x[j][1];
            (-gamma * (sq[i] + sq[j] - 2.0 * dot)).exp()
        };
        // Q rows as libsvm caches them: Qfloat (f32)
        let q: Vec<f32> = (0..l * l).map(|ij| kern(ij / l, ij % l) as f32).collect();
        let qd: Vec<f64> = (0..l).map(|i| kern(i, i)).collect();
        let nl = (nu * l as f64) as usize;
        let mut alpha = vec![0.0; l];
        for a in alpha.iter_mut().take(nl) {
            *a = 1.0;
        }
        if nl < l {
            alpha[nl] = nu * l as f64 - nl as f64;
        }
        let mut g: Vec<f64> = (0..l).map(|i| (0..l).map(|j| f64::from(q[i * l + j]) * alpha[j]).sum()).collect();
        const TAU: f64 = 1e-12;
        let c = 1.0;
        let max_iter = (100 * l).max(10_000_000);
        let mut iter = 0;
        loop {
            // select_working_set (y = +1 everywhere)
            let mut gmax = f64::NEG_INFINITY;
            let mut gmax_idx = None;
            for t in 0..l {
                if alpha[t] < c && -g[t] >= gmax {
                    gmax = -g[t];
                    gmax_idx = Some(t);
                }
            }
            let Some(i) = gmax_idx else { break };
            let mut gmax2 = f64::NEG_INFINITY;
            let mut gmin_idx = None;
            let mut obj_diff_min = f64::INFINITY;
            for j in 0..l {
                if alpha[j] > 0.0 {
                    let grad_diff = gmax + g[j];
                    if g[j] >= gmax2 {
                        gmax2 = g[j];
                    }
                    if grad_diff > 0.0 {
                        let quad = qd[i] + qd[j] - 2.0 * f64::from(q[i * l + j]);
                        let obj =
                            if quad > 0.0 { -(grad_diff * grad_diff) / quad } else { -(grad_diff * grad_diff) / TAU };
                        if obj <= obj_diff_min {
                            gmin_idx = Some(j);
                            obj_diff_min = obj;
                        }
                    }
                }
            }
            let Some(j) = gmin_idx else { break };
            if gmax + gmax2 < eps {
                break;
            }
            iter += 1;
            if iter > max_iter {
                return Err(Error::Convergence("one-class SVM: iteration limit".into()));
            }
            let (ai, aj) = (alpha[i], alpha[j]);
            let mut quad = qd[i] + qd[j] - 2.0 * f64::from(q[i * l + j]);
            if quad <= 0.0 {
                quad = TAU;
            }
            let delta = (g[i] - g[j]) / quad;
            let sum = alpha[i] + alpha[j];
            alpha[i] -= delta;
            alpha[j] += delta;
            if sum > c {
                if alpha[i] > c {
                    alpha[i] = c;
                    alpha[j] = sum - c;
                }
            } else if alpha[j] < 0.0 {
                alpha[j] = 0.0;
                alpha[i] = sum;
            }
            if sum > c {
                if alpha[j] > c {
                    alpha[j] = c;
                    alpha[i] = sum - c;
                }
            } else if alpha[i] < 0.0 {
                alpha[i] = 0.0;
                alpha[j] = sum;
            }
            let (dai, daj) = (alpha[i] - ai, alpha[j] - aj);
            for (k, gk) in g.iter_mut().enumerate() {
                *gk += f64::from(q[i * l + k]) * dai + f64::from(q[j * l + k]) * daj;
            }
        }
        // calculate_rho
        let (mut ub, mut lb, mut nfree, mut sfree) = (f64::INFINITY, f64::NEG_INFINITY, 0usize, 0.0);
        for t in 0..l {
            if alpha[t] >= c {
                lb = lb.max(g[t]);
            } else if alpha[t] <= 0.0 {
                ub = ub.min(g[t]);
            } else {
                nfree += 1;
                sfree += g[t];
            }
        }
        let rho = if nfree > 0 { sfree / nfree as f64 } else { (ub + lb) / 2.0 };
        Ok(OneClassSvm { x, alpha, rho, gamma })
    }

    /// Decision value at `(a, b)`: positive inside the learned region.
    pub fn decision(&self, a: f64, b: f64) -> f64 {
        let sq = a * a + b * b;
        self.x
            .iter()
            .zip(&self.alpha)
            .filter(|(_, al)| **al != 0.0)
            .map(|(p, al)| {
                let dot = p[0] * a + p[1] * b;
                al * (-self.gamma * (p[0] * p[0] + p[1] * p[1] + sq - 2.0 * dot)).exp()
            })
            .sum::<f64>()
            - self.rho
    }
}
