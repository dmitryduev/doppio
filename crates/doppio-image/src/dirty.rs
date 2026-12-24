//! The dirty image and the dirty beam of a visibility set.
//!
//! `image(l, m) = sum_j w_j Re(V_j exp(2 pi i (u_j l + v_j m))) / sum_j w_j`: with this
//! normalization a point source of `S` Jy shows a peak of `S` (Jy per beam), and the beam (the
//! image of unit visibilities) is 1 at its center. Two ways to the same numbers:
//!
//! * the **direct transform** ([`direct_adjoint`]): every visibility at every pixel, exact, in
//!   `f64`; the reference, and the faster way for small sets;
//! * the **NUFFT** ([`crate::nufft`]): gridding and one FFT, for large ones.
//!
//! The `w` term is left out. Its phase is `2 pi w (sqrt(1 - l^2 - m^2) - 1)`: 5e-4 rad at 100 mas
//! from the phase center on a 10000 km baseline at 22 GHz.
// ponytail: no w term. It reaches 0.05 rad at one arcsecond on those baselines: stack w planes
// in the gridder when a field that wide is wanted.

use doppio_core::{Error, Result};
use rayon::prelude::*;

use crate::beam::{Beam, fit_beam};
use crate::nufft::Nufft;
use crate::weight::{Weighting, imaging_weights};
use crate::{Complex, Real, VisSet};

/// `image[ky][kx] = sum_j c_j exp(2 pi i (kx x_j + ky y_j))` for an `n x n` image, pixels counted
/// from `n / 2`, `x` and `y` in cycles per pixel: the transform of [`Nufft::adjoint`], term by term.
pub fn direct_adjoint(x: &[f64], y: &[f64], c: &[Complex<f64>], n: usize) -> Vec<Complex<f64>> {
    let tau = std::f64::consts::TAU;
    let half = (n / 2) as f64;
    let mut image = vec![Complex::default(); n * n];
    image.par_chunks_mut(n).enumerate().for_each(|(iy, row)| {
        let ky = iy as f64 - half;
        let turned: Vec<Complex<f64>> = c.iter().zip(y).map(|(c, y)| c * Complex::cis(tau * ky * y)).collect();
        for (ix, pixel) in row.iter_mut().enumerate() {
            let kx = ix as f64 - half;
            *pixel = turned.iter().zip(x).map(|(c, x)| c * Complex::cis(tau * kx * x)).sum();
        }
    });
    image
}

/// `c_j = sum image[ky][kx] exp(-2 pi i (kx x_j + ky y_j))`: [`Nufft::forward`], term by term.
pub fn direct_forward(x: &[f64], y: &[f64], image: &[Complex<f64>], n: usize) -> Vec<Complex<f64>> {
    let tau = std::f64::consts::TAU;
    let half = (n / 2) as f64;
    x.par_iter()
        .zip(y)
        .map(|(x, y)| {
            let columns: Vec<Complex<f64>> = (0..n).map(|ix| Complex::cis(-tau * (ix as f64 - half) * x)).collect();
            let mut sum = Complex::default();
            for (iy, row) in image.chunks(n).enumerate() {
                let line: Complex<f64> = row.iter().zip(&columns).map(|(f, e)| f * e).sum();
                sum += line * Complex::cis(-tau * (iy as f64 - half) * y);
            }
            sum
        })
        .collect()
}

/// How the dirty image is computed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Method {
    /// The direct transform up to [`DIRECT_LIMIT`] visibility-pixel pairs, the NUFFT beyond.
    Auto,
    Direct,
    Nufft,
    /// Explicit NVIDIA NUFFT. Returns a diagnostic when CUDA is unavailable.
    Cuda,
}

/// Visibilities times pixels up to which [`Method::Auto`] takes the direct transform (a few
/// seconds on one core).
pub const DIRECT_LIMIT: usize = 200_000_000;

/// The floating-point type of the NUFFT grid.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Precision {
    F64,
    F32,
}

/// What image to make.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ImageOptions {
    /// Pixels along one side.
    pub n: usize,
    /// Pixel size [rad]; `None`: a sixth of the fringe spacing of the longest baseline.
    pub cell: Option<f64>,
    pub weighting: Weighting,
    pub method: Method,
    pub precision: Precision,
    /// Relative error of the NUFFT; `None`: 1e-9 in `f64`, 1e-5 in `f32`.
    pub tolerance: Option<f64>,
}

impl ImageOptions {
    /// Select a processor for an image request from either user interface.
    pub fn with_backend(mut self, name: &str) -> Result<Self> {
        match (name, self.method) {
            ("cpu", Method::Cuda) => return Err(Error::out_of_range("backend", "CUDA method requires a CUDA backend")),
            ("cpu", _) => {}
            ("cuda", Method::Direct) => {
                return Err(Error::out_of_range("backend", "direct transform requires the CPU backend"));
            }
            ("cuda", _) => self.method = Method::Cuda,
            _ => return Err(Error::out_of_range("backend", "expected cpu or cuda")),
        }
        Ok(self)
    }
}

impl Default for ImageOptions {
    fn default() -> ImageOptions {
        ImageOptions {
            n: 512,
            cell: None,
            weighting: Weighting::Natural,
            method: Method::Auto,
            precision: Precision::F64,
            tolerance: None,
        }
    }
}

/// The brightest pixel of an image, refined between pixels.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Peak {
    /// Brightness at the refined maximum [Jy/beam].
    pub value: f64,
    /// Its offset from the phase center [rad]: `l` east, `m` north.
    pub l: f64,
    pub m: f64,
    /// The brightest pixel.
    pub ix: usize,
    pub iy: usize,
}

/// An image with its dirty beam. With [`crate::reconstruct`], `image` holds the restored map.
#[derive(Clone, Debug, PartialEq)]
pub struct DirtyImage {
    pub n: usize,
    /// Pixel size [rad].
    pub cell: f64,
    /// `n x n`, row-major, rows along `m` (north), columns along `-l` (east to the left) [Jy/beam].
    pub image: Vec<f64>,
    /// The dirty beam, 1 at pixel `(n / 2, n / 2)`.
    pub beam: Vec<f64>,
    pub weighting: Weighting,
    /// `"direct"`, `"nufft"` or `"cuda"`.
    pub method: &'static str,
    pub peak: Peak,
    /// Robust rms of the whole image [Jy/beam]: 1.4826 times the median distance from the median.
    /// In a dirty image that is sidelobes as much as noise.
    pub rms: f64,
    /// The thermal noise the weights predict [Jy/beam], if they are `1 / sigma^2` in Jy.
    pub noise: f64,
    /// The elliptical Gaussian fitted to the main lobe of the beam; `None` if it has none to fit.
    pub restoring: Option<Beam>,
    /// Model and residual for a restored image.
    pub reconstruction: Option<crate::Reconstruction>,
}

impl DirtyImage {
    /// Offset `(l, m)` [rad] of pixel `(ix, iy)`.
    pub fn offset(&self, ix: f64, iy: f64) -> (f64, f64) {
        let half = (self.n / 2) as f64;
        (-(ix - half) * self.cell, (iy - half) * self.cell)
    }
}

/// The default pixel: six across the fringe of the longest baseline.
pub fn default_cell(vis: &VisSet) -> f64 {
    1.0 / (6.0 * vis.uv_max())
}

/// The maximum of an `n x n` image, refined by a parabola through it and its neighbors on each axis.
pub fn peak(image: &[f64], n: usize, cell: f64) -> Peak {
    let at = image.iter().enumerate().fold(0, |best, (i, v)| if *v > image[best] { i } else { best });
    refine(image, n, cell, at)
}

/// Every local maximum above zero of an `n x n` image, the highest first, each refined as
/// [`peak`] refines the highest. A maximum is a pixel no lower than its eight neighbors; the
/// pixels of the border are none.
pub fn maxima(image: &[f64], n: usize, cell: f64) -> Vec<Peak> {
    let mut found: Vec<Peak> = (1..n.saturating_sub(1))
        .into_par_iter()
        .flat_map_iter(|iy| {
            (1..n - 1).filter_map(move |ix| {
                let at = iy * n + ix;
                let here = image[at];
                let around = [at - n - 1, at - n, at - n + 1, at - 1, at + 1, at + n - 1, at + n, at + n + 1];
                // of two equal neighbors the first in the image is the maximum
                let highest = around.iter().all(|o| image[*o] < here || (image[*o] == here && *o > at));
                (here > 0.0 && highest).then(|| refine(image, n, cell, at))
            })
        })
        .collect();
    found.sort_by(|a, b| b.value.total_cmp(&a.value).then(a.iy.cmp(&b.iy)).then(a.ix.cmp(&b.ix)));
    found
}

/// The pixel `at` as a peak, moved to the vertex of the parabola through it and its neighbors on
/// each axis where there is one.
fn refine(image: &[f64], n: usize, cell: f64, at: usize) -> Peak {
    let (ix, iy) = (at % n, at / n);
    let (mut value, mut fx, mut fy) = (image[at], 0.0, 0.0);
    let vertex = |before: f64, here: f64, after: f64| {
        let curvature = before - 2.0 * here + after;
        if curvature < 0.0 {
            Some((0.5 * (before - after) / curvature, -0.125 * (before - after).powi(2) / curvature))
        } else {
            None
        }
    };
    if (1..n - 1).contains(&ix)
        && let Some((shift, gain)) = vertex(image[at - 1], image[at], image[at + 1])
    {
        fx = shift;
        value += gain;
    }
    if (1..n - 1).contains(&iy)
        && let Some((shift, gain)) = vertex(image[at - n], image[at], image[at + n])
    {
        fy = shift;
        value += gain;
    }
    let half = (n / 2) as f64;
    Peak { value, l: -(ix as f64 + fx - half) * cell, m: (iy as f64 + fy - half) * cell, ix, iy }
}

/// 1.4826 times the median absolute deviation from the median.
pub fn robust_rms(image: &[f64]) -> f64 {
    let mut values = image.to_vec();
    let mid = values.len() / 2;
    let median = *values.select_nth_unstable_by(mid, f64::total_cmp).1;
    values.iter_mut().for_each(|v| *v = (*v - median).abs());
    1.4826 * *values.select_nth_unstable_by(mid, f64::total_cmp).1
}

/// Image and beam through a NUFFT whose grid is of type `T`.
fn by_nufft<T: Real>(
    x: &[f64],
    y: &[f64],
    data: &[Complex<f64>],
    weights: &[f64],
    n: usize,
    tol: f64,
) -> Result<[Vec<f64>; 2]> {
    let plan: Nufft<T> = Nufft::new(n, x, y, tol)?;
    let real = |c: Vec<Complex<T>>| c.iter().map(|c| c.re.f64()).collect();
    let narrow = |c: &Complex<f64>| Complex::new(T::of(c.re), T::of(c.im));
    let image = plan.adjoint(&data.iter().map(narrow).collect::<Vec<_>>());
    let beam = plan.adjoint(&weights.iter().map(|w| Complex::new(T::of(*w), T::zero())).collect::<Vec<_>>());
    Ok([real(image), real(beam)])
}

/// The dirty image and beam of `vis`.
pub fn dirty_image(vis: &VisSet, opt: &ImageOptions) -> Result<DirtyImage> {
    vis.check()?;
    let n = opt.n;
    if !(8..=16384).contains(&n) {
        return Err(Error::out_of_range("image size", format!("{n} pixels: 8 to 16384 a side")));
    }
    if let Weighting::Robust(robust) = opt.weighting
        && !robust.is_finite()
    {
        return Err(Error::out_of_range("robustness", format!("{robust}: a number, -2 (uniform) to 2 (natural)")));
    }
    let uv_max = vis.uv_max();
    if uv_max <= 0.0 {
        return Err(Error::out_of_range("visibility set", "every baseline has zero length"));
    }
    let cell = opt.cell.unwrap_or_else(|| default_cell(vis));
    if !(cell > 0.0 && cell * uv_max <= 0.5) {
        return Err(Error::out_of_range(
            "cell",
            format!(
                "{:.4e} rad: more than half the fringe spacing {:.4e} rad of the longest baseline, the image would be aliased",
                cell,
                1.0 / uv_max
            ),
        ));
    }
    let weights = imaging_weights(vis, opt.weighting, n, cell);
    let total: f64 = weights.iter().sum();
    let norm: Vec<f64> = weights.iter().map(|w| w / total).collect();
    let data: Vec<Complex<f64>> = vis.vis.iter().zip(&norm).map(|(v, w)| v * w).collect();
    // east is to the left: l = -(ix - n / 2) cell
    let x: Vec<f64> = vis.u.iter().map(|u| -u * cell).collect();
    let y: Vec<f64> = vis.v.iter().map(|v| v * cell).collect();
    let direct = match opt.method {
        Method::Direct => true,
        Method::Nufft | Method::Cuda => false,
        Method::Auto => vis.len().saturating_mul(n * n) <= DIRECT_LIMIT,
    };
    let [image, beam] = if opt.method == Method::Cuda {
        #[cfg(not(feature = "cuda"))]
        return Err(Error::Missing(
            "CUDA imaging needs a build with --features cuda. Select the CPU backend or enable cuda".into(),
        ));
        #[cfg(feature = "cuda")]
        {
            let plan = crate::cuda::Plan::new(n, &x, &y, opt)?;
            let unit: Vec<_> = norm.iter().map(|&w| Complex::new(w, 0.)).collect();
            [plan.adjoint(&data)?, plan.adjoint(&unit)?]
        }
    } else if direct {
        let unit: Vec<Complex<f64>> = norm.iter().map(|w| Complex::new(*w, 0.0)).collect();
        let real = |c: Vec<Complex<f64>>| c.iter().map(|c| c.re).collect();
        [real(direct_adjoint(&x, &y, &data, n)), real(direct_adjoint(&x, &y, &unit, n))]
    } else {
        match opt.precision {
            Precision::F64 => by_nufft::<f64>(&x, &y, &data, &norm, n, opt.tolerance.unwrap_or(1e-9))?,
            Precision::F32 => by_nufft::<f32>(&x, &y, &data, &norm, n, opt.tolerance.unwrap_or(1e-5))?,
        }
    };
    // sigma^2 of the image = sum (w'^2 / w) / (sum w')^2, with w the data weights 1 / sigma^2
    let noise = weights.iter().zip(&vis.weight).map(|(i, w)| i * i / w).sum::<f64>().sqrt() / total;
    Ok(DirtyImage {
        n,
        cell,
        peak: peak(&image, n, cell),
        rms: robust_rms(&image),
        noise,
        reconstruction: None,
        restoring: fit_beam(&beam, n, cell).ok(),
        image,
        beam,
        weighting: opt.weighting,
        method: if direct {
            "direct"
        } else if opt.method == Method::Cuda {
            "cuda"
        } else {
            "nufft"
        },
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::MAS;
    use crate::synth::{Coverage, add_noise, observe};

    /// A point source: the beam is 1 at the center, the image peaks at the source with its flux,
    /// east to the left; the direct transform and the NUFFT (f64 and f32) give the same image.
    #[test]
    fn a_point_source_peaks_where_it_is() {
        let mut vis = observe(&Coverage::default(), 11);
        let (flux, l, m) = (2.5, 1.3 * MAS, -0.8 * MAS);
        vis.add_point(flux, l, m);
        let opt = ImageOptions { n: 128, method: Method::Direct, ..Default::default() };
        let direct = dirty_image(&vis, &opt).unwrap();
        assert_eq!(direct.method, "direct");
        assert!((direct.beam[64 * 128 + 64] - 1.0).abs() < 1e-12);
        assert!((direct.peak.value / flux - 1.0).abs() < 1e-3, "{}", direct.peak.value);
        assert!((direct.peak.l - l).hypot(direct.peak.m - m) < 0.05 * direct.cell, "{:?}", direct.peak);
        // l > 0 is left of the center, m < 0 below it
        assert!(direct.peak.ix < 64 && direct.peak.iy < 64);
        assert_eq!(direct.offset(direct.peak.ix as f64, 64.0).1, 0.0);
        // unit weights: the noise the weights predict is 1 / sqrt(N)
        assert!((direct.noise * (vis.len() as f64).sqrt() - 1.0).abs() < 1e-12);

        let nufft = dirty_image(&vis, &ImageOptions { method: Method::Nufft, ..opt }).unwrap();
        assert_eq!(nufft.method, "nufft");
        let worst = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(worst(&nufft.image, &direct.image) < 1e-8 * flux);
        assert!(worst(&nufft.beam, &direct.beam) < 1e-8);
        let single = ImageOptions { method: Method::Nufft, precision: Precision::F32, ..opt };
        let single = dirty_image(&vis, &single).unwrap();
        assert!(worst(&single.image, &direct.image) < 1e-4 * flux);
        assert_eq!(dirty_image(&vis, &ImageOptions::default()).unwrap().method, "nufft");
    }

    /// A calibrator of two components, 2 Jy and 0.5 Jy five beams apart: both stand in the dirty
    /// image at their places, the weaker one on top of the sidelobes of the stronger.
    #[test]
    fn a_two_component_calibrator() {
        let mut vis = observe(&Coverage { scans: 48, ..Default::default() }, 12);
        let (a, b) = ((0.0, 0.0), (2.4 * MAS, 1.2 * MAS));
        vis.add_point(2.0, a.0, a.1);
        vis.add_point(0.5, b.0, b.1);
        add_noise(&mut vis, 0.05, 1);
        let opt = ImageOptions { n: 256, cell: Some(0.05 * MAS), ..Default::default() };
        let direct = dirty_image(&vis, &ImageOptions { method: Method::Direct, ..opt }).unwrap();
        let nufft = dirty_image(&vis, &ImageOptions { method: Method::Nufft, ..opt }).unwrap();
        for img in [&direct, &nufft] {
            assert!(img.peak.l.hypot(img.peak.m) < 0.05 * MAS, "{:?}", img.peak);
            // the brightness at each component is its flux plus the other's beam there
            let index = |(l, m): (f64, f64)| {
                let (ix, iy) = (128 - (l / img.cell).round() as isize, 128 + (m / img.cell).round() as isize);
                iy as usize * 256 + ix as usize
            };
            let beam_ab = img.beam[index(b)];
            let (at_a, at_b) = (img.image[index(a)], img.image[index(b)]);
            assert!((at_a - (2.0 + 0.5 * beam_ab)).abs() < 0.01, "{at_a} {beam_ab}");
            assert!((at_b - (0.5 + 2.0 * beam_ab)).abs() < 0.01, "{at_b} {beam_ab}");
            // the second component is the brightest thing away from the first
            let mut rest = img.image.clone();
            for iy in 0..256usize {
                for ix in 0..256usize {
                    if (ix as f64 - 128.0).hypot(iy as f64 - 128.0) < 12.0 {
                        rest[iy * 256 + ix] = 0.0;
                    }
                }
            }
            let second = peak(&rest, 256, img.cell);
            assert!((second.l - b.0).hypot(second.m - b.1) < 0.1 * MAS, "{second:?}");
        }
        let worst = nufft.image.iter().zip(&direct.image).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(worst < 1e-8, "{worst}");
    }

    #[test]
    fn bad_requests_are_errors() {
        let mut vis = observe(&Coverage::default(), 11);
        vis.add_point(1.0, 0.0, 0.0);
        assert!(dirty_image(&vis, &ImageOptions { n: 4, ..Default::default() }).is_err());
        let coarse = ImageOptions { cell: Some(1.0 / vis.uv_max()), ..Default::default() };
        assert!(dirty_image(&vis, &coarse).unwrap_err().to_string().contains("aliased"));
        assert!(dirty_image(&VisSet::default(), &ImageOptions::default()).is_err());
    }

    #[test]
    fn robust_rms_of_a_ramp() {
        let ramp: Vec<f64> = (0..1001).map(f64::from).collect();
        assert!((robust_rms(&ramp) - 1.4826 * 250.0).abs() < 1e-9);
    }
}
