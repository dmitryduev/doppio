//! The non-uniform FFT between visibilities and an image, as FINUFFT does it (Barnett, Magland and
//! af Klinteberg 2019, SIAM J. Sci. Comput. 41, C479): spread every visibility onto a grid twice as
//! fine as the image needs with a compact kernel, transform the grid with an FFT, divide the image
//! by the kernel's Fourier transform. The cost is `width^2` per visibility plus one FFT, whatever
//! the size of the image; the error is set by the width of the kernel ([`Kernel::for_tolerance`]).
//!
//! With `x`, `y` the position of a visibility in cycles per image pixel and `kx`, `ky` the pixel
//! counted from the center `n / 2`:
//!
//! * [`Nufft::adjoint`]: `image[ky][kx] = sum_j c_j exp(+2 pi i (kx x_j + ky y_j))` (type 1);
//! * [`Nufft::forward`]: `c_j = sum image[ky][kx] exp(-2 pi i (kx x_j + ky y_j))` (type 2).
//!
//! For a sky image, `x = -u cell` and `y = v cell` ([`crate::dirty`]).

use doppio_core::{Error, Result};
use rayon::prelude::*;
use rustfft::num_traits::Zero;

use crate::backend::{Backend, Cpu, Kernel, MAX_WIDTH, Points, gauss_legendre};
use crate::{Complex, Real};

/// A plan: the visibilities placed on the grid of one image size, ready to transform any number of
/// value sets.
pub struct Nufft<T: Real, B: Backend<T> = Cpu> {
    backend: B,
    n: usize,
    points: Points<T>,
    /// What an image pixel is divided by, per axis: the kernel's Fourier transform at that pixel.
    pub(crate) correction: Vec<f64>,
}

/// The smallest even number of the form 2^a 3^b 5^c that is `least` or more: a size rustfft is fast at.
fn fft_size(least: usize) -> usize {
    (least.max(2)..)
        .find(|n| {
            let mut m = *n;
            for p in [2, 3, 5] {
                while m % p == 0 {
                    m /= p;
                }
            }
            m == 1 && n % 2 == 0
        })
        .unwrap()
}

impl<T: Real> Nufft<T, Cpu> {
    /// Plan on the CPU: see [`Nufft::with_backend`].
    pub fn new(n: usize, x: &[f64], y: &[f64], tol: f64) -> Result<Self> {
        Self::with_backend(Cpu, n, x, y, tol)
    }
}

impl<T: Real, B: Backend<T>> Nufft<T, B> {
    /// Plan transforms between an `n x n` image and visibilities at `x`, `y` [cycles per pixel,
    /// within +-0.5] to a relative error of `tol`.
    pub fn with_backend(backend: B, n: usize, x: &[f64], y: &[f64], tol: f64) -> Result<Self> {
        if n == 0 || x.len() != y.len() {
            return Err(Error::out_of_range("NUFFT", "an image of no pixels, or x and y of different lengths"));
        }
        if let Some(far) = x.iter().chain(y).find(|c| c.is_nan() || c.abs() > 0.5) {
            return Err(Error::out_of_range(
                "NUFFT",
                format!(
                    "a visibility at {far} cycles per pixel: beyond 0.5 the image is aliased, the cell is too large"
                ),
            ));
        }
        let kernel = Kernel::for_tolerance(tol);
        let nf = fft_size((2 * n).max(2 * MAX_WIDTH));
        let nodes = gauss_legendre(64);
        let correction = (0..n)
            .map(|i| {
                let k = i as f64 - (n / 2) as f64;
                kernel.width as f64 * kernel.fourier(k * kernel.width as f64 * std::f64::consts::PI / nf as f64, &nodes)
            })
            .collect();
        Ok(Nufft { backend, n, points: Points::prepare(nf, kernel, x, y), correction })
    }

    /// Pixels along one side of the image.
    pub fn size(&self) -> usize {
        self.n
    }

    /// Cells along one side of the oversampled grid.
    pub fn fine_size(&self) -> usize {
        self.points.nf
    }

    pub fn kernel(&self) -> Kernel {
        self.points.kernel
    }

    pub fn points(&self) -> &Points<T> {
        &self.points
    }

    pub fn backend(&self) -> &B {
        &self.backend
    }

    /// The grid bin of image pixel `i` along one axis.
    fn bin(&self, i: usize) -> usize {
        (i + self.points.nf - self.n / 2) % self.points.nf
    }

    /// Visibility values to the image (type 1), `n x n` row-major.
    pub fn adjoint(&self, c: &[Complex<T>]) -> Vec<Complex<T>> {
        assert_eq!(c.len(), self.points.len(), "one value per visibility");
        let (n, nf) = (self.n, self.points.nf);
        let sorted: Vec<Complex<T>> = self.points.order.iter().map(|j| c[*j as usize]).collect();
        let mut grid = self.backend.zeros(nf);
        self.backend.grid(&self.points, &sorted, &mut grid);
        self.backend.fft2(&mut grid, nf, false);
        let grid = self.backend.download(grid);
        let mut image = vec![Complex::zero(); n * n];
        image.par_chunks_mut(n).enumerate().for_each(|(iy, row)| {
            let from = &grid[self.bin(iy) * nf..(self.bin(iy) + 1) * nf];
            for (ix, pixel) in row.iter_mut().enumerate() {
                *pixel = from[self.bin(ix)].scale(T::of(1.0 / (self.correction[iy] * self.correction[ix])));
            }
        });
        image
    }

    /// An image to the visibilities (type 2).
    pub fn forward(&self, image: &[Complex<T>]) -> Vec<Complex<T>> {
        let (n, nf) = (self.n, self.points.nf);
        assert_eq!(image.len(), n * n, "an n x n image");
        let mut grid = vec![Complex::zero(); nf * nf];
        // image row iy goes to grid row bin(iy): rows of the grid are filled in parallel
        let row_of: Vec<Option<usize>> = {
            let mut rows = vec![None; nf];
            (0..n).for_each(|iy| rows[self.bin(iy)] = Some(iy));
            rows
        };
        grid.par_chunks_mut(nf).zip(row_of).for_each(|(to, iy)| {
            let Some(iy) = iy else { return };
            for ix in 0..n {
                let scale = T::of(1.0 / (self.correction[iy] * self.correction[ix]));
                to[self.bin(ix)] = image[iy * n + ix].scale(scale);
            }
        });
        let mut grid = self.backend.upload(grid, nf);
        self.backend.fft2(&mut grid, nf, true);
        let sorted = self.backend.degrid(&self.points, &grid);
        let mut out = vec![Complex::zero(); sorted.len()];
        for (value, j) in sorted.into_iter().zip(&self.points.order) {
            out[*j as usize] = value;
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dirty::{direct_adjoint, direct_forward};
    use crate::rng::Rng;

    fn random(n: usize, seed: u64) -> (Vec<f64>, Vec<f64>, Vec<Complex<f64>>) {
        let mut rng = Rng::new(seed);
        let x = (0..n).map(|_| rng.uniform() - 0.5).collect();
        let y = (0..n).map(|_| rng.uniform() - 0.5).collect();
        let c = (0..n).map(|_| Complex::new(rng.uniform() - 0.5, rng.uniform() - 0.5)).collect();
        (x, y, c)
    }

    /// The largest difference over the largest value.
    fn error<T: Real>(a: &[Complex<T>], b: &[Complex<f64>]) -> f64 {
        let wide = |c: &Complex<T>| Complex::new(c.re.f64(), c.im.f64());
        let worst = a.iter().zip(b).map(|(a, b)| (wide(a) - b).norm()).fold(0.0, f64::max);
        worst / b.iter().map(|b| b.norm()).fold(0.0, f64::max)
    }

    #[test]
    fn fft_sizes_are_even_and_smooth() {
        assert_eq!([1, 32, 33, 130, 257, 1024, 2049].map(fft_size), [2, 32, 36, 144, 270, 1024, 2160]);
    }

    /// The NUFFT against the direct transform in f64: better than 1e-6 relative at the default
    /// tolerance of the imager, in both directions, for an even and an odd image.
    #[test]
    fn nufft_is_the_direct_transform_to_its_tolerance() {
        for (n, tol, bound) in [(64, 1e-9, 1e-8), (45, 1e-9, 1e-8), (64, 1e-6, 1e-5), (30, 1e-12, 1e-11)] {
            let (x, y, c) = random(2000, n as u64);
            let plan: Nufft<f64> = Nufft::new(n, &x, &y, tol).unwrap();
            let e = error(&plan.adjoint(&c), &direct_adjoint(&x, &y, &c, n));
            assert!(e < bound, "adjoint n = {n}, tol = {tol}: {e}");
            let image: Vec<Complex<f64>> = random(n * n, 9).2;
            let e = error(&plan.forward(&image), &direct_forward(&x, &y, &image, n));
            assert!(e < bound, "forward n = {n}, tol = {tol}: {e}");
        }
    }

    /// Single precision: the same transform to what f32 holds.
    #[test]
    fn nufft_in_single_precision() {
        let n = 64;
        let (x, y, c) = random(2000, 3);
        let narrow: Vec<Complex<f32>> = c.iter().map(|c| Complex::new(c.re as f32, c.im as f32)).collect();
        let plan: Nufft<f32> = Nufft::new(n, &x, &y, 1e-5).unwrap();
        let e = error(&plan.adjoint(&narrow), &direct_adjoint(&x, &y, &c, n));
        assert!(e < 1e-4, "{e}");
        let image: Vec<Complex<f64>> = random(n * n, 9).2;
        let narrow: Vec<Complex<f32>> = image.iter().map(|c| Complex::new(c.re as f32, c.im as f32)).collect();
        let e = error(&plan.forward(&narrow), &direct_forward(&x, &y, &image, n));
        assert!(e < 1e-4, "{e}");
    }

    /// Forward and adjoint are each other's conjugate transpose: `<A f, c> = <f, A^H c>`.
    #[test]
    fn forward_and_adjoint_are_adjoint() {
        let n = 48;
        let (x, y, c) = random(500, 1);
        let plan: Nufft<f64> = Nufft::new(n, &x, &y, 1e-9).unwrap();
        let f: Vec<Complex<f64>> = random(n * n, 2).2;
        let lhs: Complex<f64> = plan.forward(&f).iter().zip(&c).map(|(a, b)| a * b.conj()).sum();
        let rhs: Complex<f64> = f.iter().zip(plan.adjoint(&c)).map(|(a, b)| a * b.conj()).sum();
        assert!((lhs - rhs).norm() / lhs.norm() < 1e-12, "{lhs} {rhs}");
    }

    #[test]
    fn aliased_visibilities_are_refused() {
        assert!(Nufft::<f64>::new(64, &[0.6], &[0.0], 1e-9).is_err());
        assert!(Nufft::<f64>::new(64, &[f64::NAN], &[0.0], 1e-9).is_err());
        assert!(Nufft::<f64>::new(0, &[], &[], 1e-9).is_err());
    }
}
