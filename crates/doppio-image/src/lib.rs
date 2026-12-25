//! Imaging and astrometry from calibrated visibilities: a dirty image, its beam, and the position
//! of a compact source with an error that says what it covers.
//!
//! | module | does |
//! |---|---|
//! | [`vis`] | the visibility set: `u, v, w` [wavelengths], complex visibility, weight, time, baseline, band, scan |
//! | [`weight`] | natural, uniform and robust imaging weights |
//! | [`nufft`] | the gridded non-uniform FFT (exponential-of-semicircle kernel) between visibilities and an image |
//! | [`backend`] | grid, degrid and fft2 of the NUFFT behind one trait; the CPU implementation |
//! | [`dirty`] | dirty image and beam (direct transform or NUFFT), peak, rms |
//! | [`noise`] | the thermal noise of a map and the peak height it can reach by itself |
//! | [`reconstruct`] | CLEAN or RML model, residual and restored image |
//! | [`beam`] | the elliptical Gaussian restoring beam fitted to the dirty beam |
//! | [`fit`] | point source or circular Gaussian fitted to the visibilities: offset, flux, Fisher and bootstrap errors |
//! | [`synth`] | synthetic observations for tests and benchmarks |
//!
//! Conventions. A source `(l, m)` [rad] from the phase center, `l` toward east (`d RA cos Dec`), `m`
//! toward north, has the visibility `S exp(-2 pi i (u l + v m))`: the sign of
//! `doppio_fringe::solve`, with `(u, v)` of station 1 minus station 2. A FITS-IDI file is that as
//! it is written, a UVFITS file its conjugate; the reader (`doppio::image`) says how that was
//! found. An image is row-major with rows along `m`
//! (north up) and columns along `-l` (east to the left), as a FITS image stores it: pixel
//! `(ix, iy)` is `l = -(ix - n / 2) cell`, `m = (iy - n / 2) cell`.
//!
//! Precision. Positions come from [`fit`], in double precision on the visibilities, never from an
//! image. The NUFFT is generic over `f32` and `f64` ([`Real`]); the grid cell and the fractional
//! offset of every visibility are prepared in `f64` whatever the grid holds, so a single-precision
//! backend (a GPU without doubles) loses nothing in the phases.
//!
//! The crate takes numbers, never files: readers are `doppio_io`'s, the pipeline is `doppio::image`.

// units are written in square brackets ([rad], [Jy]) as in doppio-core
#![allow(rustdoc::broken_intra_doc_links)]

pub mod backend;
pub mod beam;
#[cfg(feature = "cuda")]
mod cuda;
pub mod dirty;
pub mod fit;
pub mod noise;
pub mod nufft;
pub mod reconstruct;
mod rng;
pub mod selfcal;
pub mod synth;
pub mod vis;
pub mod weight;

pub use rustfft::num_complex::Complex;

pub use backend::{Backend, Cpu};
pub use beam::{Beam, fit_beam};
pub use dirty::{DirtyImage, ImageOptions, Method, Peak, Precision, dirty_image};
pub use fit::{Errors, FitOptions, Lobe, LobeSearch, Model, PositionFit, fit_position, fit_source, locate};
pub use noise::Noise;
pub use nufft::Nufft;
pub use reconstruct::{Algorithm, Reconstruction, ReconstructionOptions, RmlDiagnostics, reconstruct};
pub use selfcal::Phase;
pub use vis::VisSet;
pub use weight::{Weighting, imaging_weights};

/// One milliarcsecond [rad].
pub const MAS: f64 = std::f64::consts::PI / 180.0 / 3600.0 / 1000.0;

/// The floating-point type of a grid: `f32` or `f64`.
pub trait Real: rustfft::FftNum + rustfft::num_traits::Float + rustfft::num_traits::NumAssign + Default {
    /// `"f32"` or `"f64"`.
    const NAME: &'static str;
    fn of(x: f64) -> Self;
    fn f64(self) -> f64;
}

impl Real for f32 {
    const NAME: &'static str = "f32";
    fn of(x: f64) -> f32 {
        x as f32
    }
    fn f64(self) -> f64 {
        f64::from(self)
    }
}

impl Real for f64 {
    const NAME: &'static str = "f64";
    fn of(x: f64) -> f64 {
        x
    }
    fn f64(self) -> f64 {
        self
    }
}
