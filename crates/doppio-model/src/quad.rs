//! Gauss-Legendre quadrature nodes.

/// `(node, weight)` pairs of the `n`-point Gauss-Legendre rule on [-1, 1] (exact for polynomials
/// of degree `2n - 1`), by Newton iteration on the Legendre polynomial. `n >= 1`.
pub fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    assert!(n >= 1, "Gauss-Legendre rule needs at least one node");
    let nf = n as f64;
    (0..n)
        .map(|i| {
            let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (nf + 0.5)).cos();
            let mut dp = 1.0;
            for _ in 0..50 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let kf = k as f64;
                    (p0, p1) = (p1, ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf);
                }
                dp = nf * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_for_degree_2n_minus_1() {
        for n in 1..=16 {
            let gl = gauss_legendre(n);
            assert!((gl.iter().map(|&(_, w)| w).sum::<f64>() - 2.0).abs() < 4e-15);
            // integral of x^(2n-2) over [-1, 1] = 2/(2n-1)
            let p = 2 * n as i32 - 2;
            let s: f64 = gl.iter().map(|&(x, w)| w * x.powi(p)).sum();
            assert!((s - 2.0 / (p as f64 + 1.0)).abs() < 4e-15, "n = {n}: {s}");
        }
    }
}
