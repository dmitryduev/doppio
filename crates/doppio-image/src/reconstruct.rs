//! Image reconstruction at fixed, calibrated visibility phases.
//!
//! Högbom CLEAN updates the entire residual with each point. The dirty beam needs
//! every difference of two pixel coordinates. Even a component in a corner thus
//! subtracts the correct response at the opposite edge. The restoring Gaussian
//! and all output planes use the orientation in [`crate::dirty`].
use doppio_core::{Error, Result};
use std::f64::consts::LN_2;

use crate::dirty::{direct_adjoint, peak, robust_rms};
use crate::{
    Beam, Complex, DirtyImage, ImageOptions, Method, Nufft, Precision, Real, VisSet, dirty_image, imaging_weights,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Algorithm {
    #[default]
    Clean,
}

impl Algorithm {
    pub fn name(self) -> &'static str {
        match self {
            Self::Clean => "clean",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReconstructionOptions {
    pub algorithm: Algorithm,
    /// Maximum number of updates.
    pub iterations: usize,
    /// CLEAN stopping level [Jy/beam]. None uses four times the residual MAD scaled to rms.
    pub threshold: Option<f64>,
}

impl Default for ReconstructionOptions {
    fn default() -> Self {
        Self { algorithm: Algorithm::Clean, iterations: 200, threshold: None }
    }
}

/// The reconstruction behind a restored image. The beam in the image is always
/// the sampling response, and its Gaussian fit is the beam used for restoration.
#[derive(Debug, Clone, PartialEq)]
pub struct Reconstruction {
    pub algorithm: Algorithm,
    /// Unconvolved sky brightness [Jy/pixel].
    pub model: Vec<f64>,
    /// The image of the remaining visibilities [Jy/dirty beam].
    pub residual: Vec<f64>,
    pub iterations: usize,
    pub threshold: f64,
    pub residual_rms: f64,
}

/// Normalized imaging weights and image-space sampling frequencies. The cell
/// densities depend on the field of the output map, even for a larger PSF.
struct Samples {
    x: Vec<f64>,
    y: Vec<f64>,
    weight: Vec<f64>,
}

impl Samples {
    fn new(vis: &VisSet, map: &DirtyImage) -> Self {
        let mut weight = imaging_weights(vis, map.weighting, map.n, map.cell);
        let total: f64 = weight.iter().sum();
        weight.iter_mut().for_each(|w| *w /= total);
        Self {
            x: vis.u.iter().map(|u| -u * map.cell).collect(),
            y: vis.v.iter().map(|v| v * map.cell).collect(),
            weight,
        }
    }

    fn beam(&self, n: usize, opt: &ImageOptions) -> Result<Vec<f64>> {
        fn transform<T: Real>(samples: &Samples, n: usize, tol: f64) -> Result<Vec<f64>> {
            let plan = Nufft::<T>::new(n, &samples.x, &samples.y, tol)?;
            let unit: Vec<_> = samples.weight.iter().map(|&w| Complex::new(T::of(w), T::zero())).collect();
            Ok(plan.adjoint(&unit).iter().map(|c| c.re.f64()).collect())
        }
        if opt.method == Method::Direct {
            let unit: Vec<_> = self.weight.iter().map(|&w| Complex::new(w, 0.)).collect();
            Ok(direct_adjoint(&self.x, &self.y, &unit, n).iter().map(|c| c.re).collect())
        } else {
            match opt.precision {
                Precision::F64 => transform::<f64>(self, n, opt.tolerance.unwrap_or(1e-9)),
                Precision::F32 => transform::<f32>(self, n, opt.tolerance.unwrap_or(1e-5)),
            }
        }
    }
}

/// Högbom CLEAN with signed components, loop gain 0.1, full field of view.
fn clean(
    samples: &Samples,
    dirty: &DirtyImage,
    opt: &ImageOptions,
    cfg: &ReconstructionOptions,
) -> Result<Reconstruction> {
    let n = dirty.n;
    let width = 2 * n - 1;
    let psf = samples.beam(width, opt)?;
    let center = psf[(n - 1) * width + n - 1];
    let mut residual = dirty.image.clone();
    let mut model = vec![0.; n * n];
    let mut limit = cfg.threshold.unwrap_or(4. * dirty.rms);
    let mut iterations = 0;
    for i in 0..cfg.iterations {
        let mut at = 0;
        for (k, f) in residual.iter().enumerate() {
            if f.abs() > residual[at].abs() {
                at = k;
            }
        }
        if residual[at].abs() <= limit && cfg.threshold.is_none() {
            limit = 4. * robust_rms(&residual);
        }
        if residual[at].abs() <= limit {
            break;
        }
        let flux = 0.1 * residual[at] / center;
        model[at] += flux;
        let start = (n - 1 - at / n) * width + n - 1 - at % n;
        for (row, beam) in residual.chunks_mut(n).zip(psf[start..].chunks(width)) {
            for (value, response) in row.iter_mut().zip(beam) {
                *value -= flux * response;
            }
        }
        iterations = i + 1;
    }
    let residual_rms = robust_rms(&residual);
    Ok(Reconstruction { algorithm: Algorithm::Clean, model, residual, iterations, threshold: limit, residual_rms })
}

/// Convolve the components with a peak-one restoring beam. A square patch
/// extending three major-axis FWHMs omits values below 2^-36.
fn restore(sky: &Reconstruction, n: usize, cell: f64, beam: Beam) -> Vec<f64> {
    let r = ((3. * beam.major / cell).ceil() as usize).min(n - 1);
    let width = 2 * r + 1;
    let (s, c) = beam.pa.sin_cos();
    let mut gaussian = vec![0.; width * width];
    for (i, g) in gaussian.iter_mut().enumerate() {
        let l = (r as f64 - (i % width) as f64) * cell;
        let m = ((i / width) as f64 - r as f64) * cell;
        let u = (s * l + c * m) / beam.major;
        let v = (c * l - s * m) / beam.minor;
        *g = (-4. * LN_2 * (u * u + v * v)).exp();
    }
    let mut map = sky.residual.clone();
    for (at, flux) in sky.model.iter().enumerate().filter(|(_, f)| **f != 0.) {
        let (x, y) = (at % n, at / n);
        let x0 = x.saturating_sub(r);
        let x1 = (x + r + 1).min(n);
        for j in y.saturating_sub(r)..(y + r + 1).min(n) {
            let k = (j + r - y) * width + x0 + r - x;
            for (z, g) in map[j * n + x0..j * n + x1].iter_mut().zip(&gaussian[k..]) {
                *z += flux * g;
            }
        }
    }
    map
}

/// Deconvolve and restore an image, retaining its model and residual.
/// Fit positions on the calibrated visibilities with [`crate::locate`].
pub fn reconstruct(vis: &VisSet, opt: &ImageOptions, cfg: &ReconstructionOptions) -> Result<DirtyImage> {
    if cfg.iterations == 0 || cfg.threshold.is_some_and(|t| !t.is_finite() || t < 0.) {
        return Err(Error::out_of_range(
            "deconvolution",
            "give positive iterations and a finite nonnegative threshold",
        ));
    }
    let mut map = dirty_image(vis, opt)?;
    let beam = map.restoring.ok_or_else(|| {
        Error::Missing("restoring beam: no resolved central lobe, check the cell and uv coverage".into())
    })?;
    let samples = Samples::new(vis, &map);
    let sky = match cfg.algorithm {
        Algorithm::Clean => clean(&samples, &map, opt, cfg)?,
    };
    map.image = restore(&sky, map.n, map.cell, beam);
    if map.image.iter().any(|x| !x.is_finite()) {
        return Err(Error::Other("nonfinite restored image, check the data and weights".into()));
    }
    map.peak = peak(&map.image, map.n, map.cell);
    map.rms = robust_rms(&map.image);
    map.reconstruction = Some(sky);
    Ok(map)
}
