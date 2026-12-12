//! The small numerics the fitter needs: least squares, Chebyshev and power series, phase unwrapping,
//! percentiles. Each mirrors the numpy/scipy routine frifit called, to its rounding.

use doppio_core::{Error, Result};

/// Least-squares solution of `a x = b` (`a` is `m x n`, row-major) by Householder QR; for `m < n`
/// the minimum-norm solution of the column-scaled system, as numpy's `lstsq` gives it.
///
/// Columns are scaled to unit norm first, as `numpy.polynomial.chebfit` and `numpy.polyfit` do
/// before `lstsq`; the solution is the same as numpy's SVD solution of a full-rank problem to
/// rounding. A rank-deficient column (relative size below `m * eps`) is an error.
pub fn lstsq(a: &[f64], b: &[f64], n: usize) -> Result<Vec<f64>> {
    let m = b.len();
    if a.len() != m * n || n == 0 || m == 0 {
        return Err(Error::out_of_range("least squares", format!("{m} x {n} system with {} entries", a.len())));
    }
    if m < n {
        return min_norm(a, b, n);
    }
    let mut q = a.to_vec();
    let mut scl = vec![1.0; n];
    for (j, s) in scl.iter_mut().enumerate() {
        let norm = (0..m).map(|i| q[i * n + j] * q[i * n + j]).sum::<f64>().sqrt();
        if norm > 0.0 {
            *s = norm;
            for i in 0..m {
                q[i * n + j] /= norm;
            }
        }
    }
    let mut y = b.to_vec();
    let mut diag = vec![0.0; n];
    for k in 0..n {
        let norm = (k..m).map(|i| q[i * n + k] * q[i * n + k]).sum::<f64>().sqrt();
        if norm <= (m as f64) * f64::EPSILON {
            return Err(Error::out_of_range("least squares", format!("column {k} of {n} is degenerate")));
        }
        let alpha = if q[k * n + k] > 0.0 { -norm } else { norm };
        // v = x - alpha e1, stored in place of column k
        q[k * n + k] -= alpha;
        let vnorm2: f64 = (k..m).map(|i| q[i * n + k] * q[i * n + k]).sum();
        for j in k + 1..n {
            let dot: f64 = (k..m).map(|i| q[i * n + k] * q[i * n + j]).sum();
            let f = 2.0 * dot / vnorm2;
            for i in k..m {
                q[i * n + j] -= f * q[i * n + k];
            }
        }
        let dot: f64 = (k..m).map(|i| q[i * n + k] * y[i]).sum();
        let f = 2.0 * dot / vnorm2;
        for i in k..m {
            y[i] -= f * q[i * n + k];
        }
        diag[k] = alpha;
    }
    let mut x = vec![0.0; n];
    for k in (0..n).rev() {
        let s: f64 = (k + 1..n).map(|j| q[k * n + j] * x[j]).sum();
        x[k] = (y[k] - s) / diag[k];
    }
    for (xi, s) in x.iter_mut().zip(&scl) {
        *xi /= s;
    }
    Ok(x)
}

/// `m < n`: `x = S^-1 A_s^T (A_s A_s^T)^-1 b` with `A_s = A S^-1`, `S` the column norms.
fn min_norm(a: &[f64], b: &[f64], n: usize) -> Result<Vec<f64>> {
    let m = b.len();
    let mut s = a.to_vec();
    let mut scl = vec![1.0; n];
    for (j, sc) in scl.iter_mut().enumerate() {
        let norm = (0..m).map(|i| s[i * n + j] * s[i * n + j]).sum::<f64>().sqrt();
        if norm > 0.0 {
            *sc = norm;
            for i in 0..m {
                s[i * n + j] /= norm;
            }
        }
    }
    // G = A_s A_s^T (m x m), solved by Gaussian elimination with partial pivoting
    let mut g: Vec<f64> =
        (0..m * m).map(|ij| (0..n).map(|k| s[(ij / m) * n + k] * s[(ij % m) * n + k]).sum()).collect();
    let mut y = b.to_vec();
    for k in 0..m {
        let piv = (k..m).max_by(|&i, &j| g[i * m + k].abs().total_cmp(&g[j * m + k].abs())).unwrap_or(k);
        if g[piv * m + k].abs() <= 1e-13 {
            return Err(Error::out_of_range("least squares", format!("{m} x {n} system is rank deficient")));
        }
        for j in 0..m {
            g.swap(k * m + j, piv * m + j);
        }
        y.swap(k, piv);
        for i in k + 1..m {
            let f = g[i * m + k] / g[k * m + k];
            for j in k..m {
                g[i * m + j] -= f * g[k * m + j];
            }
            y[i] -= f * y[k];
        }
    }
    for k in (0..m).rev() {
        let t: f64 = (k + 1..m).map(|j| g[k * m + j] * y[j]).sum();
        y[k] = (y[k] - t) / g[k * m + k];
    }
    Ok((0..n).map(|j| (0..m).map(|i| s[i * n + j] * y[i]).sum::<f64>() / scl[j]).collect())
}

/// Chebyshev polynomials `T_0..T_deg` at `x` (`numpy.polynomial.chebyshev.chebvander`, one row).
pub fn cheb_row(x: f64, deg: usize, row: &mut [f64]) {
    row[0] = 1.0;
    if deg > 0 {
        row[1] = x;
        for k in 2..=deg {
            row[k] = 2.0 * x * row[k - 1] - row[k - 2];
        }
    }
}

/// Clenshaw evaluation of a Chebyshev series (`chebval`, numpy's recurrence and rounding; not
/// `doppio_core::interp::chebyshev`, which sums forwards: the cross-validation of `connect` picks a
/// degree by comparing sums of these values, as frifit's did).
pub fn chebval(x: f64, c: &[f64]) -> f64 {
    match c.len() {
        0 => 0.0,
        1 => c[0],
        2 => c[0] + c[1] * x,
        n => {
            let x2 = 2.0 * x;
            let mut c0 = c[n - 2];
            let mut c1 = c[n - 1];
            for i in 3..=n {
                let tmp = c0;
                c0 = c[n - i] - c1;
                c1 = tmp + c1 * x2;
            }
            c0 + c1 * x
        }
    }
}

/// `numpy.polynomial.chebyshev.chebfit(x, y, deg, w)`: no domain mapping; rows of zero weight drop out.
pub fn chebfit(x: &[f64], y: &[f64], deg: usize, w: Option<&[f64]>) -> Result<Vec<f64>> {
    let n = deg + 1;
    let mut a = Vec::with_capacity(x.len() * n);
    let mut b = Vec::with_capacity(x.len());
    let mut row = vec![0.0; n];
    for (i, (&xi, &yi)) in x.iter().zip(y).enumerate() {
        let wi = w.map_or(1.0, |w| w[i]);
        if wi == 0.0 {
            continue;
        }
        cheb_row(xi, deg, &mut row);
        a.extend(row.iter().map(|r| r * wi));
        b.push(yi * wi);
    }
    lstsq(&a, &b, n)
}

/// `numpy.polyfit(x, y, deg)`: coefficients from the highest power down.
pub fn polyfit(x: &[f64], y: &[f64], deg: usize) -> Result<Vec<f64>> {
    let n = deg + 1;
    let a: Vec<f64> = x.iter().flat_map(|&xi| (0..n).rev().map(move |k| xi.powi(k as i32))).collect();
    lstsq(&a, y, n)
}

/// `numpy.unwrap` of a phase sequence [rad].
pub fn unwrap(p: &[f64]) -> Vec<f64> {
    use std::f64::consts::PI;
    let mut out = p.to_vec();
    let mut correction = 0.0;
    for i in 1..p.len() {
        let dd = p[i] - p[i - 1];
        let mut ddmod = (dd + PI).rem_euclid(2.0 * PI) - PI;
        if ddmod == -PI && dd > 0.0 {
            ddmod = PI;
        }
        if dd.abs() >= PI {
            correction += ddmod - dd;
        }
        out[i] = p[i] + correction;
    }
    out
}

/// `scipy.stats.scoreatpercentile(a, per)` with linear interpolation between order statistics.
pub fn percentile(a: &[f64], per: f64) -> f64 {
    let mut s = a.to_vec();
    s.sort_by(f64::total_cmp);
    let idx = per / 100.0 * (s.len() - 1) as f64;
    let lo = idx.floor() as usize;
    if idx == lo as f64 { s[lo] } else { s[lo] + (s[lo + 1] - s[lo]) * (idx - lo as f64) }
}

/// `numpy.std` (population standard deviation).
pub fn std(a: &[f64]) -> f64 {
    let n = a.len() as f64;
    let mean = a.iter().sum::<f64>() / n;
    (a.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / n).sqrt()
}

/// Median of a non-empty slice.
pub fn median(a: &[f64]) -> f64 {
    let mut s = a.to_vec();
    s.sort_by(f64::total_cmp);
    let n = s.len();
    if n % 2 == 1 { s[n / 2] } else { 0.5 * (s[n / 2 - 1] + s[n / 2]) }
}

/// Python's `round(x, ndigits)` for the magnitudes frifit rounds (integration times in s).
pub fn round_to(x: f64, ndigits: i32) -> f64 {
    let f = 10f64.powi(ndigits);
    (x * f).round() / f
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lstsq_recovers_an_exact_polynomial() {
        let x: Vec<f64> = (0..20).map(|i| i as f64 / 7.0 - 1.0).collect();
        let y: Vec<f64> = x.iter().map(|x| 0.5 - 2.0 * x + 3.0 * x * x).collect();
        let p = polyfit(&x, &y, 2).unwrap();
        for (got, want) in p.iter().zip([3.0, -2.0, 0.5]) {
            assert!((got - want).abs() < 1e-12, "{p:?}");
        }
        let c = chebfit(&x, &y, 2, None).unwrap();
        for (&xi, &yi) in x.iter().zip(&y) {
            assert!((chebval(xi, &c) - yi).abs() < 1e-12);
        }
    }

    /// Fewer points than coefficients (a cross-validation fold of a short run): the minimum-norm
    /// solution of the column-scaled system, as `numpy.polynomial.chebyshev.chebfit` (2.5.5) gives it.
    #[test]
    fn chebfit_with_fewer_points_than_coefficients_matches_numpy() {
        let cases: [(&[f64], &[f64], [f64; 4]); 2] = [
            (
                &[-0.5, 0.1, 0.8],
                &[1.0, -2.0, 0.5],
                [0.335_665_412_328_725_9, 0.324_360_579_785_208_94, 1.882_493_853_322_994_7, 1.767_761_804_225_376_4],
            ),
            (
                &[-0.3, 0.6],
                &[2.0, -1.0],
                [0.256_604_167_425_956_76, -1.263_044_604_291_121_4, -0.891_682_708_396_147_2, 0.799_624_533_335_689_4],
            ),
        ];
        for (x, y, want) in cases {
            let got = chebfit(x, y, 3, None).unwrap();
            for (g, w) in got.iter().zip(want) {
                assert!((g - w).abs() < 1e-13, "{got:?}");
            }
        }
    }

    #[test]
    fn unwrap_matches_numpy() {
        // numpy.unwrap([0, 3, -3, 0.5, 6.5, -1]) = [0, 3, 3.2831853, 0.5, 0.21681469, -1]
        let got = unwrap(&[0.0, 3.0, -3.0, 0.5, 6.5, -1.0]);
        let want = [0.0, 3.0, 3.283_185_307_179_586_5, 0.5, 0.216_814_692_820_413_9, -1.0];
        for (g, w) in got.iter().zip(want) {
            assert!((g - w).abs() < 1e-12, "{got:?}");
        }
    }

    #[test]
    fn percentile_interpolates() {
        assert_eq!(percentile(&[4.0, 1.0, 3.0, 2.0], 50.0), 2.5);
        assert_eq!(percentile(&[1.0, 2.0, 3.0, 4.0, 5.0], 10.0), 1.4);
    }
}
