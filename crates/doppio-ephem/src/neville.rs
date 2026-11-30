//! Lagrange and Hermite interpolation on a small window of nodes by Neville-Aitken recursion.
//!
//! Neville's scheme combines neighbouring estimates of the same value, so its round-off stays at a
//! few ulp of the result even for one-sided windows, where summing weighted node values (the
//! Lagrange-basis form) loses 1-2 digits. Callers pass nodes and abscissa relative to a nearby
//! origin (two-part time), which keeps every difference exact to ~1e-11 s.

use doppio_core::{Error, Result};

/// Largest supported window (SPICE allows Lagrange degree 27, i.e. 28 nodes).
pub(crate) const MAX_NODES: usize = 32;

fn check(n: usize) -> Result<()> {
    if n == 0 || n > MAX_NODES {
        return Err(Error::Other(format!("interpolation window of {n} nodes (supported: 1..={MAX_NODES})")));
    }
    Ok(())
}

/// One Neville sweep over the working arrays: on entry `p[i]`, `d[i]` hold value and derivative at `x`
/// of the interpolant through nodes `z[i..i + from]`; on exit `p[0]`, `d[0]` those through all of `z`.
fn sweep(z: &[f64], p: &mut [f64], d: &mut [f64], x: f64, from: usize) -> (f64, f64) {
    let n = z.len();
    for m in from..n {
        for i in 0..n - m {
            let (a, b) = (x - z[i], x - z[i + m]);
            let inv = 1.0 / (z[i + m] - z[i]);
            d[i] = (a * d[i + 1] - b * d[i] + p[i + 1] - p[i]) * inv;
            p[i] = (a * p[i + 1] - b * p[i]) * inv;
        }
    }
    (p[0], d[0])
}

/// Value and derivative at `x` of the polynomial of degree `n - 1` through `(xs[i], y(i))`.
pub(crate) fn lagrange(xs: &[f64], y: impl Fn(usize) -> f64, x: f64) -> Result<(f64, f64)> {
    let n = xs.len();
    check(n)?;
    let mut p = [0.0; MAX_NODES];
    let mut d = [0.0; MAX_NODES];
    for (i, pi) in p[..n].iter_mut().enumerate() {
        *pi = y(i);
    }
    Ok(sweep(xs, &mut p[..n], &mut d[..n], x, 1))
}

/// Value and derivative at `x` of the polynomial of degree `2n - 1` that matches the values `y(i)`
/// and first derivatives `dy(i)` at the nodes `xs[i]` (confluent Neville scheme on doubled nodes).
pub(crate) fn hermite(xs: &[f64], y: impl Fn(usize) -> f64, dy: impl Fn(usize) -> f64, x: f64) -> Result<(f64, f64)> {
    let n = xs.len();
    check(n)?;
    let mut z = [0.0; 2 * MAX_NODES];
    let mut p = [0.0; 2 * MAX_NODES];
    let mut d = [0.0; 2 * MAX_NODES];
    // first level, pairs (z[k], z[k + 1]): a doubled node gives the tangent line, two distinct
    // neighbours the chord
    for i in 0..n {
        (z[2 * i], z[2 * i + 1]) = (xs[i], xs[i]);
        let (yi, dyi) = (y(i), dy(i));
        p[2 * i] = yi + dyi * (x - xs[i]);
        d[2 * i] = dyi;
        if i + 1 < n {
            let (yn, h) = (y(i + 1), xs[i + 1] - xs[i]);
            p[2 * i + 1] = ((x - xs[i]) * yn - (x - xs[i + 1]) * yi) / h;
            d[2 * i + 1] = (yn - yi) / h;
        }
    }
    Ok(sweep(&z[..2 * n], &mut p[..2 * n], &mut d[..2 * n], x, 2))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn polynomials_are_reproduced() {
        // degree-5 polynomial: exact for 6-node Lagrange and for 3-node Hermite
        let f = |x: f64| 1.0 - 2.0 * x + 0.3 * x.powi(3) - 0.01 * x.powi(5);
        let df = |x: f64| -2.0 + 0.9 * x * x - 0.05 * x.powi(4);
        let xs = [-2.0, -0.7, 0.1, 1.0, 2.2, 3.5];
        for x in [-1.3, 0.1, 0.55, 3.4] {
            let (p, dp) = lagrange(&xs, |i| f(xs[i]), x).unwrap();
            assert!((p - f(x)).abs() < 1e-13 && (dp - df(x)).abs() < 1e-13, "lagrange at {x}");
            let h = &xs[1..4];
            let (p, dp) = hermite(h, |i| f(h[i]), |i| df(h[i]), x).unwrap();
            // x = -1.3 and 3.4 extrapolate far outside the three Hermite nodes: looser bound
            assert!(
                (p - f(x)).abs() < 1e-11 && (dp - df(x)).abs() < 1e-11,
                "hermite at {x}: {:e} {:e}",
                p - f(x),
                dp - df(x)
            );
        }
        // a single node: constant (Lagrange) and tangent line (Hermite)
        assert_eq!(lagrange(&[1.0], |_| 7.0, 3.0).unwrap(), (7.0, 0.0));
        assert_eq!(hermite(&[1.0], |_| 7.0, |_| 2.0, 3.0).unwrap(), (11.0, 2.0));
        assert!(lagrange(&[], |_| 0.0, 0.0).is_err());
    }
}
