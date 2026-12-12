//! Phase connection across the scans of a baseline: which multiple of 2 pi each fringe phase is off.
//!
//! frifit (`FringeFit.phaseUnwrapKalman`, `filt`, `wkf`) tracks the phase with the wrapped Kalman
//! filter of Traa & Smaragdis (2013, IEEE SPL 20, 1257): state (phase, rate), observation the phase
//! modulo 2 pi, the innovation weighted over the three nearest wraps. It runs the filter backwards
//! once to seed the phase, then forwards twice, re-seeding phase and rate from Chebyshev fits whose
//! degree is chosen by 3-fold cross-validation (`optimalFit` of pypride, scikit-learn 0.16
//! `GridSearchCV`).
//!
//! frifit then reported the filter's state as the phase: a smoothed estimate, not the measurement.
//! By default the measured phase is returned, moved by the multiple of 2 pi that brings it nearest to
//! the state; `legacy_state_phase` returns the state.
//!
//! With frifit's process noise (15 rad^2 for the phase, 1e-3 for the rate) the rate state stays
//! within 1e-3 while the GR035 phases drift by 12 rad over the data: in effect each phase is put on
//! the turn nearest to the previous state. That holds while the phase moves by less than about a
//! quarter of a turn from one kept point to the next, scan gaps included, and fails silently
//! beyond: on synthetic ramps with 0.05 rad of noise no wrong turn up to 1.5 rad per point, every
//! series wrong at 1.9; 0.02 rad/s (0.4 rad per point) across a 600 s gap puts every point after
//! the gap on a wrong turn.

use crate::num::{self, chebval};
use doppio_core::{Error, Result};
use std::f64::consts::PI;

#[derive(Clone, Debug)]
pub struct ConnectOptions {
    /// Process noise of the phase [rad^2] and of the rate [(rad per unit time)^2]; time runs 0..1
    /// over the data. frifit used 15 and 1e-3 (`frifipy.frifi`).
    pub sigma_x: f64,
    pub sigma_v: f64,
    /// frifit: report the Kalman state instead of the connected measurement.
    pub legacy_state_phase: bool,
}

impl Default for ConnectOptions {
    fn default() -> Self {
        ConnectOptions { sigma_x: 15.0, sigma_v: 1e-3, legacy_state_phase: false }
    }
}

/// Phases connected across scans [rad], one per input point (`t_mjd` UTC, ascending).
pub fn connect(t_mjd: &[f64], phase: &[f64], opt: &ConnectOptions) -> Result<Vec<f64>> {
    if t_mjd.len() != phase.len() || t_mjd.len() < 3 {
        return Err(Error::Missing("three or more phases to connect".into()));
    }
    let tic = legacy_time(t_mjd);
    // frifit: ans = exp(1j*phase); filt() takes np.angle(ans)
    let wrapped: Vec<f64> = phase.iter().map(|p| p.sin().atan2(p.cos())).collect();
    let (state, _) = filter(&tic, &wrapped, opt.sigma_x, opt.sigma_v)?;
    // phases that do not vary (no observation noise to estimate), a NaN among them, equal times
    if state.iter().any(|s| !s.is_finite()) {
        return Err(Error::Convergence("phase connection: the Kalman filter's state is not finite".into()));
    }
    Ok(if opt.legacy_state_phase {
        state
    } else {
        phase.iter().zip(&state).map(|(p, s)| p + 2.0 * PI * ((s - p) / (2.0 * PI)).round()).collect()
    })
}

/// frifit's time axis: UTC as Python datetimes (astropy rounds to the microsecond), seconds since the
/// first point, divided by the last.
pub fn legacy_time(t_mjd: &[f64]) -> Vec<f64> {
    let day0 = t_mjd[0].floor();
    let us: Vec<i64> = t_mjd.iter().map(|t| ((t - day0) * 86400e6).round() as i64).collect();
    let tic: Vec<f64> = us.iter().map(|u| (u - us[0]) as f64 / 1e6).collect();
    let max = tic.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    tic.iter().map(|t| t / max).collect()
}

/// `fmod(x + pi, 2 pi) - pi`, numpy's spelling of a wrap into [-pi, pi).
fn wrap(x: f64) -> f64 {
    (x + PI) % (2.0 * PI) - PI
}

/// The wrapped Kalman filter (`wkf`): state estimates (phase, rate) for observations `y` [rad].
/// `dt[t]` is the step into point `t`; `dt[0]` (frifit's `A[0]`) matters only to the backward pass of
/// [`filter`], which reverses `dt` and so steps into its last point with it.
pub fn wkf(y: &[f64], dt: &[f64], cx: [f64; 2], cy: f64, x0: [f64; 2]) -> (Vec<f64>, Vec<f64>) {
    let n = y.len();
    let (mut ph, mut vel) = (vec![0.0; n], vec![0.0; n]);
    ph[0] = x0[0];
    vel[0] = x0[1];
    // C as [[c00, c01], [c10, c11]]
    let mut c = [cx[0], 0.0, 0.0, cx[1]];
    for t in 1..n {
        let d = dt[t];
        let (p, v) = (ph[t - 1] + d * vel[t - 1], vel[t - 1]);
        // A C A^T + Cx, with A = [[1, d], [0, 1]], as numpy evaluates (A*C)*A.T
        let ac = [c[0] + d * c[2], c[1] + d * c[3], c[2], c[3]];
        c = [ac[0] + ac[1] * d + cx[0], ac[1], ac[2] + ac[3] * d, ac[3] + cx[1]];
        let yp = [p - 2.0 * PI, p, p + 2.0 * PI];
        let yt = (yp[1] / (2.0 * PI)).round_ties_even() * 2.0 * PI + y[t];
        let pp: Vec<f64> = yp.iter().map(|q| -(yt - q) * (yt - q) / (2.0 * cy)).collect();
        let m = pp.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let lse = pp.iter().map(|q| (q - m).exp()).sum::<f64>().ln() + m;
        let w: Vec<f64> = pp.iter().map(|q| (q - lse).exp()).collect();
        let s = c[0] + cy;
        let k = [c[0] / s, c[2] / s];
        let yy: f64 = w.iter().zip(&yp).map(|(w, q)| w * (yt - q)).sum();
        ph[t] = p + k[0] * yy;
        vel[t] = v + k[1] * yy;
        c = [(1.0 - k[0]) * c[0], (1.0 - k[0]) * c[1], -k[1] * c[0] + c[2], -k[1] * c[1] + c[3]];
    }
    (ph, vel)
}

/// frifit's `filt(t, z, backpropagate=True, iterations=2)`: one backward pass to seed the phase, two
/// forward passes re-seeded from cross-validated Chebyshev fits. Returns (phase, rate) of the last pass.
pub fn filter(tic: &[f64], phase: &[f64], sigma_x: f64, sigma_v: f64) -> Result<(Vec<f64>, Vec<f64>)> {
    let n = tic.len();
    let y: Vec<f64> = phase.iter().map(|p| wrap(*p)).collect();
    let mut dt = vec![1.0; n];
    for i in 1..n {
        dt[i] = tic[i] - tic[i - 1];
    }
    let diff: Vec<f64> = phase.windows(2).map(|w| (w[1] - w[0]) % PI).collect();
    let sd = num::std(&diff);
    let cy = sd * sd;
    let cx = [sigma_x, sigma_v];
    // backward pass over reversed observations and reversed transition matrices
    let y_rev: Vec<f64> = y.iter().rev().copied().collect();
    let dt_rev: Vec<f64> = dt.iter().rev().copied().collect();
    let (back, _) = wkf(&y_rev, &dt_rev, cx, cy, [y[n - 1], 0.0]);
    let last = back[n - 1];
    let mut x0 = [wrap(last.sin().atan2(last.cos())), 0.0];
    let iskip = (n as f64 * 0.03) as usize;
    let mut out = (Vec::new(), Vec::new());
    for _ in 0..2 {
        out = wkf(&y, &dt, cx, cy, x0);
        let (pc, _) = optimal_cheb(&tic[iskip..], &out.0[iskip..], 0..4)?;
        let (vc, _) = optimal_cheb(&tic[iskip..], &out.1[iskip..], 0..2)?;
        x0 = [wrap(chebval(tic[0], &pc)), chebval(tic[0], &vc)];
    }
    Ok(out)
}

/// pypride's `optimalFit(x, y, min_order, max_order, 'cheb')`: the Chebyshev degree in `degrees`
/// (the upper end excluded, as `numpy.arange`) with the least mean squared error in 3-fold
/// cross-validation (contiguous folds, the first `n % 3` one longer; fold scores weighted by their
/// size; the lowest degree among equals), refitted to all points. Returns (coefficients, degree).
pub fn optimal_cheb(x: &[f64], y: &[f64], degrees: std::ops::Range<usize>) -> Result<(Vec<f64>, usize)> {
    let n = x.len();
    let mut bounds = vec![0usize];
    for f in 0..3 {
        bounds.push(bounds[f] + n / 3 + usize::from(f < n % 3));
    }
    let mut best: Option<(f64, usize)> = None;
    for deg in degrees {
        let mut score = 0.0;
        for f in 0..3 {
            let (a, b) = (bounds[f], bounds[f + 1]);
            let xt: Vec<f64> = x[..a].iter().chain(&x[b..]).copied().collect();
            let yt: Vec<f64> = y[..a].iter().chain(&y[b..]).copied().collect();
            let c = num::chebfit(&xt, &yt, deg, None)?;
            let mse = (a..b).map(|i| (y[i] - chebval(x[i], &c)).powi(2)).sum::<f64>() / (b - a) as f64;
            score += -mse * (b - a) as f64;
        }
        score /= n as f64;
        if best.is_none_or(|(s, _)| score > s) {
            best = Some((score, deg));
        }
    }
    let (_, deg) = best.ok_or_else(|| Error::Missing("Chebyshev degrees to try".into()))?;
    Ok((num::chebfit(x, y, deg, None)?, deg))
}
