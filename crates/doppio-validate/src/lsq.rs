//! Weighted linear least squares by dense normal equations and Cholesky factorisation: just
//! enough to fit per-station clock polynomials and zenith wet delays to O-C residuals.
// ponytail: normal equations square the condition number (fine for tens of well-scaled parameters;
// columns are equilibrated first). Switch to QR if a design ever gets ill-conditioned.

use doppio_core::{Error, Result};

/// Solution of `min sum_i ((y_i - sum_j a_ij x_j) / sigma_i)^2`.
#[derive(Clone, Debug, PartialEq)]
pub struct Fit {
    /// Estimated parameters.
    pub x: Vec<f64>,
    /// Parameter covariance `(A^T W A)^-1`, row-major `n x n`, for the sigmas as given
    /// (multiply by `chi2 / dof` to scale to unit reduced chi-square).
    pub cov: Vec<f64>,
    /// Post-fit residuals `y - A x`, in the units of `y`.
    pub residuals: Vec<f64>,
    /// Weighted sum of squared post-fit residuals.
    pub chi2: f64,
    /// Degrees of freedom: observations minus parameters.
    pub dof: usize,
}

impl Fit {
    /// Formal error of parameter `j` (for the sigmas as given).
    pub fn sigma(&self, j: usize) -> f64 {
        self.cov[j * (self.x.len() + 1)].sqrt()
    }
    /// Weighted RMS of the post-fit residuals: `sqrt(chi2 / sum(1/sigma^2))`, in the units of `y`.
    pub fn wrms(&self, sigma: &[f64]) -> f64 {
        (self.chi2 / sigma.iter().map(|s| 1.0 / (s * s)).sum::<f64>()).sqrt()
    }
}

/// Solve the weighted least-squares problem with design matrix `a` (row-major, `y.len()` rows of
/// `n` columns), observations `y` and their standard deviations `sigma` (same units as `y`).
/// Fails if there are fewer observations than parameters or the normal matrix is singular.
pub fn solve(a: &[f64], y: &[f64], sigma: &[f64], n: usize) -> Result<Fit> {
    let m = y.len();
    if n == 0 || a.len() != m * n || sigma.len() != m || m < n {
        return Err(Error::Other(format!(
            "least squares: {m} observations, {n} parameters, {} design elements, {} sigmas",
            a.len(),
            sigma.len()
        )));
    }
    if sigma.iter().any(|&s| s <= 0.0 || !s.is_finite()) || a.iter().chain(y).any(|v| !v.is_finite()) {
        return Err(Error::Other("least squares: non-finite input or non-positive sigma".into()));
    }
    // normal equations N = A^T W A, b = A^T W y (upper triangle, then mirrored)
    let (mut nm, mut b) = (vec![0.0; n * n], vec![0.0; n]);
    for ((row, &yi), &s) in a.chunks_exact(n).zip(y).zip(sigma) {
        let w = 1.0 / (s * s);
        for j in 0..n {
            b[j] += w * row[j] * yi;
            for k in j..n {
                nm[j * n + k] += w * row[j] * row[k];
            }
        }
    }
    // equilibrate: N' = D N D with D = diag(N)^-1/2, so that clock terms in s, s^2 and unit
    // mapping functions can share one matrix
    let d: Vec<f64> = (0..n).map(|j| 1.0 / nm[j * n + j].sqrt()).collect();
    if let Some(j) = d.iter().position(|v| !v.is_finite()) {
        return Err(Error::Other(format!("least squares: parameter {j} is not constrained by any observation")));
    }
    for j in 0..n {
        for k in j..n {
            nm[j * n + k] *= d[j] * d[k];
            nm[k * n + j] = nm[j * n + k];
        }
    }
    // Cholesky N' = L L^T (lower triangle, in place)
    for j in 0..n {
        for k in 0..=j {
            let s: f64 = (0..k).map(|p| nm[j * n + p] * nm[k * n + p]).sum();
            let v = nm[j * n + k] - s;
            if j == k {
                // 1 on the diagonal after equilibration: a pivot at rounding level means rank deficiency
                if v.is_nan() || v <= 1e-13 {
                    return Err(Error::Other(format!(
                        "least squares: singular normal matrix (parameter {j} is a combination of the others)"
                    )));
                }
                nm[j * n + j] = v.sqrt();
            } else {
                nm[j * n + k] = v / nm[k * n + k];
            }
        }
    }
    // L^-1 (lower triangular), then N'^-1 = L^-T L^-1
    let mut li = vec![0.0; n * n];
    for c in 0..n {
        for r in c..n {
            let rhs = if r == c { 1.0 } else { 0.0 };
            let s: f64 = (c..r).map(|p| nm[r * n + p] * li[p * n + c]).sum();
            li[r * n + c] = (rhs - s) / nm[r * n + r];
        }
    }
    let mut cov = vec![0.0; n * n];
    for j in 0..n {
        for k in 0..n {
            let s: f64 = (j.max(k)..n).map(|p| li[p * n + j] * li[p * n + k]).sum();
            cov[j * n + k] = s * d[j] * d[k];
        }
    }
    let x: Vec<f64> = (0..n).map(|j| (0..n).map(|k| cov[j * n + k] * b[k]).sum()).collect();
    let residuals: Vec<f64> =
        a.chunks_exact(n).zip(y).map(|(row, &yi)| yi - row.iter().zip(&x).map(|(r, x)| r * x).sum::<f64>()).collect();
    let chi2 = residuals.iter().zip(sigma).map(|(r, s)| (r / s) * (r / s)).sum();
    Ok(Fit { x, cov, residuals, chi2, dof: m - n })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_line_and_failures() {
        // y = 2 + 3 t, exact data: parameters to rounding, zero residuals
        let t = [0.0, 1.0, 2.0, 5.0];
        let a: Vec<f64> = t.iter().flat_map(|&t| [1.0, t]).collect();
        let y: Vec<f64> = t.iter().map(|&t| 2.0 + 3.0 * t).collect();
        let fit = solve(&a, &y, &[0.5; 4], 2).unwrap();
        assert!((fit.x[0] - 2.0).abs() < 1e-13 && (fit.x[1] - 3.0).abs() < 1e-13 && fit.chi2 < 1e-24);
        assert_eq!(fit.dof, 2);
        // covariance of an unweighted line fit, closed form: sigma^2 / (m * var(t)) for the slope
        let (m, mean) = (4.0, 2.0);
        let sxx: f64 = t.iter().map(|t| (t - mean) * (t - mean)).sum();
        assert!(
            (fit.cov[3] - 0.25 / sxx).abs() < 1e-15
                && (fit.cov[0] - 0.25 * (1.0 / m + mean * mean / sxx)).abs() < 1e-15
        );
        assert!((fit.sigma(1) - 0.5 / sxx.sqrt()).abs() < 1e-15);
        // rank deficient (two identical columns), under-determined, bad sigma, unconstrained column
        assert!(solve(&[1.0, 1.0, 2.0, 2.0, 3.0, 3.0], &[1.0, 2.0, 3.0], &[1.0; 3], 2).is_err());
        assert!(solve(&[1.0, 2.0], &[1.0], &[1.0], 2).is_err());
        assert!(solve(&a, &y, &[1.0, 0.0, 1.0, 1.0], 2).is_err());
        assert!(solve(&[1.0, 0.0, 2.0, 0.0, 3.0, 0.0], &[1.0, 2.0, 3.0], &[1.0; 3], 2).is_err());
        assert!(solve(&a, &[1.0, f64::NAN, 1.0, 1.0], &[1.0; 4], 2).is_err());
    }
}
