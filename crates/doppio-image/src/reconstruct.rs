//! Image reconstruction with optional per-scan phase self-calibration.
//!
//! Högbom CLEAN updates the entire residual with each point. The dirty beam needs
//! every difference of two pixel coordinates. Even a component in a corner thus
//! subtracts the correct response at the opposite edge. The restoring Gaussian
//! and all output planes use the orientation in [`crate::dirty`].
mod rml;
pub use rml::RmlDiagnostics;

use doppio_core::{Error, Result};
use std::f64::consts::LN_2;

use crate::dirty::{direct_adjoint, direct_forward, peak, robust_rms};
use crate::{
    Beam, Complex, DirtyImage, ImageOptions, Method, Nufft, Precision, Real, VisSet, dirty_image, imaging_weights,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Algorithm {
    #[default]
    Clean,
    Rml,
}

impl Algorithm {
    pub fn name(self) -> &'static str {
        match self {
            Self::Clean => "clean",
            Self::Rml => "rml",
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
    /// Solve antenna phases against an initial model, then image again.
    pub self_cal: bool,
    /// RML sparsity penalty in Jy. Default 1% of the magnitude of the dirty peak.
    pub regularization: Option<f64>,
    /// RML total squared variation coefficient. Default zero for compact sources.
    pub smoothness: Option<f64>,
}

impl Default for ReconstructionOptions {
    fn default() -> Self {
        Self {
            algorithm: Algorithm::Clean,
            iterations: 200,
            threshold: None,
            self_cal: false,
            regularization: None,
            smoothness: None,
        }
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
    pub threshold: Option<f64>,
    pub converged: bool,
    pub rml: Option<RmlDiagnostics>,
    pub residual_rms: f64,
    /// Instrumental phases removed in the second pass. Empty for fixed phases.
    pub phases: Vec<crate::Phase>,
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
}

enum Transform<'a> {
    Direct(&'a Samples, usize),
    Single(Nufft<f32>),
    Double(Nufft<f64>),
    #[cfg(feature = "cuda")]
    Cuda(Box<crate::cuda::Plan>),
}

impl<'a> Transform<'a> {
    fn new(samples: &'a Samples, n: usize, opt: &ImageOptions) -> Result<Self> {
        if opt.method == Method::Direct {
            return Ok(Self::Direct(samples, n));
        }
        let (x, y) = (&samples.x, &samples.y);
        #[cfg(feature = "cuda")]
        if opt.method == Method::Cuda {
            return Ok(Self::Cuda(Box::new(crate::cuda::Plan::new(n, x, y, opt)?)));
        }
        Ok(match opt.precision {
            Precision::F64 => Self::Double(Nufft::new(n, x, y, opt.tolerance.unwrap_or(1e-9))?),
            Precision::F32 => Self::Single(Nufft::new(n, x, y, opt.tolerance.unwrap_or(1e-5))?),
        })
    }
    fn forward(&self, sky: &[f64]) -> Result<Vec<Complex<f64>>> {
        fn complex<T: Real>(plane: &[f64]) -> Vec<Complex<T>> {
            plane.iter().map(|&f| Complex::new(T::of(f), T::zero())).collect()
        }
        Ok(match self {
            #[cfg(feature = "cuda")]
            Self::Cuda(p) => return p.forward(sky),
            Self::Direct(s, n) => direct_forward(&s.x, &s.y, &complex(sky), *n),
            Self::Double(p) => p.forward(&complex(sky)),
            Self::Single(p) => {
                p.forward(&complex(sky)).iter().map(|z| Complex::new(z.re as f64, z.im as f64)).collect()
            }
        })
    }
    fn adjoint(&self, data: &[Complex<f64>]) -> Result<Vec<f64>> {
        Ok(match self {
            #[cfg(feature = "cuda")]
            Self::Cuda(p) => return p.adjoint(data),
            Self::Direct(s, n) => direct_adjoint(&s.x, &s.y, data, *n).iter().map(|z| z.re).collect(),
            Self::Double(p) => p.adjoint(data).iter().map(|z| z.re).collect(),
            Self::Single(p) => {
                let values: Vec<_> = data.iter().map(|z| Complex::new(z.re as f32, z.im as f32)).collect();
                p.adjoint(&values).iter().map(|z| z.re as f64).collect()
            }
        })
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
    let unit: Vec<_> = samples.weight.iter().map(|&w| Complex::new(w, 0.)).collect();
    let psf = Transform::new(samples, width, opt)?.adjoint(&unit)?;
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
    let converged = residual.iter().all(|v| v.abs() <= limit);
    Ok(Reconstruction {
        algorithm: Algorithm::Clean,
        model,
        residual,
        iterations,
        threshold: Some(limit),
        converged,
        rml: None,
        residual_rms,
        phases: vec![],
    })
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
    let invalid = |x: f64| !x.is_finite() || x < 0.;
    if cfg.iterations == 0
        || cfg.threshold.is_some_and(invalid)
        || cfg.regularization.is_some_and(invalid)
        || cfg.smoothness.is_some_and(invalid)
    {
        return Err(Error::out_of_range(
            "deconvolution",
            "give positive iterations and finite nonnegative thresholds and penalties",
        ));
    }
    if cfg.algorithm == Algorithm::Clean && (cfg.regularization.is_some() || cfg.smoothness.is_some()) {
        return Err(Error::out_of_range("regularization", "regularization and smoothness require RML"));
    }
    if cfg.algorithm == Algorithm::Rml && cfg.threshold.is_some() {
        return Err(Error::out_of_range("threshold", "threshold applies to CLEAN only"));
    }
    let mut map = dirty_image(vis, opt)?;
    let beam = map.restoring.ok_or_else(|| {
        Error::Missing("restoring beam: no resolved central lobe, check the cell and uv coverage".into())
    })?;
    let samples = Samples::new(vis, &map);
    let sky = match cfg.algorithm {
        Algorithm::Clean => clean(&samples, &map, opt, cfg)?,
        Algorithm::Rml => rml::estimate(&samples, vis, &map, opt, cfg)?,
    };
    if cfg.self_cal {
        let prediction = Transform::new(&samples, map.n, opt)?.forward(&sky.model)?;
        let (corrected, phases) = crate::selfcal::calibrate(vis, &prediction)?;
        let mut result = reconstruct(&corrected, opt, &ReconstructionOptions { self_cal: false, ..*cfg })?;
        if let Some(final_sky) = result.reconstruction.as_mut() {
            final_sky.phases = phases;
        }
        return Ok(result);
    }
    map.image = restore(&sky, map.n, map.cell, beam);
    if map.image.iter().any(|x| !x.is_finite()) {
        return Err(Error::Other("nonfinite restored image, check the data and weights".into()));
    }
    map.peak = peak(&map.image, map.n, map.cell);
    map.rms = robust_rms(&map.image);
    map.reconstruction = Some(sky);
    Ok(map)
}
