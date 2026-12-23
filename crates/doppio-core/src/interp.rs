//! Small interpolation kernels shared across crates.

/// Start index of the `n`-node window of the ascending grid `xs` best centered on `x`
/// (shifted, not truncated, at the ends). Requires `xs.len() >= n`.
pub fn window(xs: &[f64], x: f64, n: usize) -> usize {
    let i = xs.partition_point(|&v| v <= x); // first node > x
    i.saturating_sub(n / 2).min(xs.len() - n)
}

/// Lagrange interpolation through all given nodes: (value, derivative) at `x`.
pub fn lagrange(xs: &[f64], ys: &[f64], x: f64) -> (f64, f64) {
    let n = xs.len();
    let (mut p, mut dp) = (0.0, 0.0);
    for i in 0..n {
        let mut li = 1.0;
        let mut dli = 0.0;
        for j in 0..n {
            if j == i {
                continue;
            }
            let inv = 1.0 / (xs[i] - xs[j]);
            li *= (x - xs[j]) * inv;
            let mut term = inv;
            for k in 0..n {
                if k != i && k != j {
                    term *= (x - xs[k]) / (xs[i] - xs[k]);
                }
            }
            dli += term;
        }
        p += ys[i] * li;
        dp += ys[i] * dli;
    }
    (p, dp)
}

/// Chebyshev series `sum c_k T_k(tau)` and its derivative with respect to `tau`, `tau` in [-1, 1].
pub fn chebyshev(coeffs: &[f64], tau: f64) -> (f64, f64) {
    // T_k and T'_k by the three-term recurrences
    let (mut t0, mut t1) = (1.0, tau);
    let (mut d0, mut d1) = (0.0, 1.0);
    let mut p = coeffs.first().copied().unwrap_or(0.0);
    let mut dp = 0.0;
    if let Some(c1) = coeffs.get(1) {
        p += c1 * t1;
        dp += c1 * d1;
    }
    for c in coeffs.iter().skip(2) {
        let t2 = 2.0 * tau * t1 - t0;
        let d2 = 2.0 * t1 + 2.0 * tau * d1 - d0;
        p += c * t2;
        dp += c * d2;
        (t0, t1, d0, d1) = (t1, t2, d1, d2);
    }
    (p, dp)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kernels() {
        // a cubic is reproduced exactly by 4 nodes
        let f = |x: f64| 2.0 - x + 0.5 * x * x * x;
        let df = |x: f64| -1.0 + 1.5 * x * x;
        let xs = [0.0, 1.0, 2.5, 4.0];
        let ys = xs.map(f);
        let (p, dp) = lagrange(&xs, &ys, 1.7);
        assert!((p - f(1.7)).abs() < 1e-13 && (dp - df(1.7)).abs() < 1e-13);
        // T_3(x) = 4x^3 - 3x
        let (p, dp) = chebyshev(&[0.0, 0.0, 0.0, 1.0], 0.3);
        assert!((p - (4.0 * 0.027 - 0.9)).abs() < 1e-15 && (dp - (12.0 * 0.09 - 3.0)).abs() < 1e-15);
        let grid: Vec<f64> = (0..10).map(f64::from).collect();
        assert_eq!(window(&grid, 4.5, 4), 3);
        assert_eq!(window(&grid, -1.0, 4), 0);
        assert_eq!(window(&grid, 99.0, 4), 6);
    }
}
