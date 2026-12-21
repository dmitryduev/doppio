//! The restoring beam: the elliptical Gaussian that fits the main lobe of the dirty beam.

use doppio_core::{Error, Result};

/// An elliptical Gaussian beam.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Beam {
    /// Full widths at half maximum [rad].
    pub major: f64,
    pub minor: f64,
    /// Position angle of the major axis [rad], from north through east, in (-pi/2, pi/2].
    pub pa: f64,
}

/// Axes and position angle of the ellipse `a l^2 + 2 b l m + c m^2 = 1` (`l` east, `m` north):
/// semi-major, semi-minor, angle of the major axis from north through east in (-pi/2, pi/2].
/// `None` unless the form is positive definite.
pub fn ellipse(a: f64, b: f64, c: f64) -> Option<(f64, f64, f64)> {
    let (mean, diff) = ((a + c) / 2.0, (a - c) / 2.0);
    let root = diff.hypot(b);
    let (small, large) = (mean - root, mean + root);
    if !(small > 0.0 && large.is_finite()) {
        return None;
    }
    // the major axis is the eigenvector of the smaller eigenvalue: (b, small - a) or (small - c, b)
    let (l, m) = if (small - a).abs() > (small - c).abs() { (b, small - a) } else { (small - c, b) };
    let mut pa = if l == 0.0 && m == 0.0 { 0.0 } else { l.atan2(m) };
    if pa > std::f64::consts::FRAC_PI_2 {
        pa -= std::f64::consts::PI;
    } else if pa <= -std::f64::consts::FRAC_PI_2 {
        pa += std::f64::consts::PI;
    }
    Some((1.0 / small.sqrt(), 1.0 / large.sqrt(), pa))
}

/// Fit an elliptical Gaussian to the main lobe of an `n x n` dirty beam with its peak at pixel
/// `(n / 2, n / 2)` and pixels of `cell` [rad]: least squares on the logarithm of the pixels that
/// are above half the peak and connected to it, each weighted by its square (which makes it close
/// to a fit of the beam itself).
pub fn fit_beam(beam: &[f64], n: usize, cell: f64) -> Result<Beam> {
    let centre = n / 2;
    let top = beam[centre * n + centre];
    let no_lobe = || {
        Error::Convergence("restoring beam: the dirty beam has no main lobe to fit (is the cell too coarse?)".into())
    };
    if top.is_nan() || top <= 0.0 {
        return Err(no_lobe());
    }
    // the lobe: flood fill from the centre over pixels above half the peak
    let mut seen = vec![false; n * n];
    let mut stack = vec![(centre, centre)];
    seen[centre * n + centre] = true;
    let (mut s, mut rhs) = ([[0.0; 3]; 3], [0.0; 3]);
    let mut pixels = 0;
    while let Some((ix, iy)) = stack.pop() {
        let value = beam[iy * n + ix] / top;
        // l east is to the left
        let (l, m) = (-(ix as f64 - centre as f64), iy as f64 - centre as f64);
        let basis = [l * l, 2.0 * l * m, m * m];
        let weight = value * value;
        for i in 0..3 {
            rhs[i] -= weight * basis[i] * value.ln();
            for j in 0..3 {
                s[i][j] += weight * basis[i] * basis[j];
            }
        }
        pixels += 1;
        for (dx, dy) in [(-1isize, 0isize), (1, 0), (0, -1), (0, 1)] {
            let (jx, jy) = (ix as isize + dx, iy as isize + dy);
            if jx < 0 || jy < 0 || jx >= n as isize || jy >= n as isize {
                // the lobe runs off the image
                return Err(no_lobe());
            }
            let at = jy as usize * n + jx as usize;
            if !seen[at] && beam[at] > 0.5 * top {
                seen[at] = true;
                stack.push((jx as usize, jy as usize));
            }
        }
    }
    if pixels < 6 {
        return Err(no_lobe());
    }
    // 3 x 3 normal equations by Cramer's rule
    let det = |m: &[[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det(&s);
    if d == 0.0 || !d.is_finite() {
        return Err(no_lobe());
    }
    let solve = |k: usize| {
        let mut m = s;
        (0..3).for_each(|i| m[i][k] = rhs[i]);
        det(&m) / d
    };
    // beam = exp(-(a l^2 + 2 b l m + c m^2)) in pixels; half maximum where the form is ln 2
    let ln2 = std::f64::consts::LN_2;
    let (major, minor, pa) = ellipse(solve(0) / ln2, solve(1) / ln2, solve(2) / ln2).ok_or_else(no_lobe)?;
    Ok(Beam { major: 2.0 * major * cell, minor: 2.0 * minor * cell, pa })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ellipse_axes_and_angle() {
        // l^2 / 4 + m^2 = 1: major axis 2 along l (east): PA 90 deg
        let (major, minor, pa) = ellipse(0.25, 0.0, 1.0).unwrap();
        assert!((major - 2.0).abs() < 1e-15 && (minor - 1.0).abs() < 1e-15 && (pa.to_degrees() - 90.0).abs() < 1e-12);
        let (_, _, pa) = ellipse(1.0, 0.0, 0.25).unwrap();
        assert_eq!(pa, 0.0);
        // major axis towards north-east: along (1, 1) / sqrt 2
        let (major, minor, pa) = ellipse(0.625, -0.375, 0.625).unwrap();
        assert!((major - 2.0).abs() < 1e-12 && (minor - 1.0).abs() < 1e-12 && (pa.to_degrees() - 45.0).abs() < 1e-12);
        let (_, _, pa) = ellipse(1.0, 0.0, 1.0).unwrap();
        assert_eq!(pa, 0.0);
        assert!(ellipse(1.0, 2.0, 1.0).is_none());
    }

    /// A Gaussian beam of 7.3 x 4.1 pixels at PA 28 deg (and at -62 deg) is found as it was drawn.
    #[test]
    fn a_gaussian_beam_is_recovered() {
        let (n, cell) = (64usize, 2e-10);
        for pa_deg in [28.0f64, -62.0, 90.0] {
            let (major, minor, pa) = (7.3, 4.1, pa_deg.to_radians());
            let mut beam = vec![0.0; n * n];
            for iy in 0..n {
                for ix in 0..n {
                    let (l, m) = (-(ix as f64 - 32.0), iy as f64 - 32.0);
                    // along and across the major axis
                    let (p, q) = (l * pa.sin() + m * pa.cos(), l * pa.cos() - m * pa.sin());
                    beam[iy * n + ix] = (-4.0 * 2f64.ln() * ((p / major).powi(2) + (q / minor).powi(2))).exp();
                }
            }
            let fit = fit_beam(&beam, n, cell).unwrap();
            assert!((fit.major / cell - major).abs() < 1e-9 && (fit.minor / cell - minor).abs() < 1e-9, "{fit:?}");
            assert!((fit.pa.to_degrees() - pa_deg).abs() < 1e-8, "{fit:?}");
        }
        assert!(fit_beam(&vec![1.0; n * n], n, cell).is_err());
        assert!(fit_beam(&vec![0.0; n * n], n, cell).is_err());
    }
}
