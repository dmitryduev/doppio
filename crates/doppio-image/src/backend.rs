//! The three heavy operations of the NUFFT behind one trait, so that a GPU can take them over:
//! spreading visibilities onto the oversampled grid ([`Backend::grid`]), reading the grid at the
//! visibilities ([`Backend::degrid`]) and the 2-D FFT of the grid ([`Backend::fft2`]).
//!
//! A backend never sees `u`, `v` or a phase: [`Points`] holds, for every visibility, the first grid
//! cell its kernel touches and the fraction of a cell from there to the visibility, both computed
//! in `f64` on the CPU. The fraction is in `[0, 1)`, so single precision keeps seven digits of a
//! cell wherever the visibility lies on the grid. The grid lives where the backend wants it
//! ([`Backend::Grid`]); [`Cpu`] is the reference and the only implementation so far.

use rayon::prelude::*;
use rustfft::num_traits::Zero;
use rustfft::{FftDirection, FftPlanner};

use crate::{Complex, Real};

/// The widest kernel [grid cells]: a tolerance of 1e-15.
pub const MAX_WIDTH: usize = 16;

/// The exponential-of-semicircle kernel of FINUFFT (Barnett, Magland and af Klinteberg 2019):
/// `exp(beta (sqrt(1 - z^2) - 1))` on `|z| <= 1`, with `z` the distance in units of half the width.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Kernel {
    /// Grid cells a visibility is spread over, per axis.
    pub width: usize,
    pub beta: f64,
}

impl Kernel {
    /// The kernel for a relative error of `tol` at an oversampling of 2: one more cell than digits.
    pub fn for_tolerance(tol: f64) -> Kernel {
        let digits = -tol.clamp(1e-15, 1e-1).log10();
        let width = (digits.ceil() as usize + 1).clamp(2, MAX_WIDTH);
        let per_cell = match width {
            2 => 2.20,
            3 => 2.26,
            4 => 2.38,
            _ => 2.30,
        };
        Kernel { width, beta: per_cell * width as f64 }
    }

    /// The kernel at the `width` grid cells from the first one, which lies `width / 2 - d` cells
    /// before the visibility (`0 <= d < 1`).
    #[inline]
    pub fn values<T: Real>(&self, d: T) -> [T; MAX_WIDTH] {
        let mut out = [T::zero(); MAX_WIDTH];
        let (w, beta, one) = (T::of(self.width as f64), T::of(self.beta), T::one());
        let two = one + one;
        for (t, value) in out.iter_mut().enumerate().take(self.width) {
            let z = (two * (d + T::of(t as f64)) - w) / w;
            *value = (beta * ((one - z * z).max(T::zero()).sqrt() - one)).exp();
        }
        out
    }

    /// `integral_0^1 exp(beta (sqrt(1 - z^2) - 1)) cos(a z) dz`: half the Fourier transform of the
    /// kernel, by Gauss-Legendre quadrature.
    pub fn fourier(&self, a: f64, nodes: &[(f64, f64)]) -> f64 {
        nodes.iter().map(|(z, weight)| weight * (self.beta * ((1.0 - z * z).sqrt() - 1.0)).exp() * (a * z).cos()).sum()
    }
}

/// Nodes and weights of the `m`-point Gauss-Legendre rule on [0, 1].
pub fn gauss_legendre(m: usize) -> Vec<(f64, f64)> {
    (0..m)
        .map(|i| {
            let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (m as f64 + 0.5)).cos();
            let mut slope = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=m {
                    (p0, p1) = (p1, ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64);
                }
                slope = m as f64 * (x * p1 - p0) / (x * x - 1.0);
                let step = p1 / slope;
                x -= step;
                if step.abs() < 1e-15 {
                    break;
                }
            }
            ((x + 1.0) / 2.0, 1.0 / ((1.0 - x * x) * slope * slope))
        })
        .collect()
}

/// Where the visibilities lie on the oversampled grid of `nf x nf` cells, sorted for the gridder.
#[derive(Clone, Debug)]
pub struct Points<T> {
    pub nf: usize,
    pub kernel: Kernel,
    /// First column and first row a visibility's kernel touches, in `0..nf`. The kernel may run
    /// past the last column or row and continues at the first: the grid is periodic.
    pub ix: Vec<u32>,
    pub iy: Vec<u32>,
    /// `width / 2` minus the distance [cells] from that column or row to the visibility: in `[0, 1)`.
    pub dx: Vec<T>,
    pub dy: Vec<T>,
    /// Rows in a stripe: the grid is cut into stripes of this many rows.
    pub stripe_rows: usize,
    /// The visibilities are sorted by the stripe their first row is in, then by column: those of
    /// stripe `s` are `stripes[s]..stripes[s + 1]`. The last range holds the visibilities whose
    /// kernel runs past the last row, in no stripe.
    pub stripes: Vec<usize>,
    /// The index in the caller's order of each sorted visibility.
    pub order: Vec<u32>,
}

/// Where a point sits on the fine grid, along x and along y: the first cell of its kernel and the
/// fraction of a cell beyond it.
type Placed = ((u32, f64), (u32, f64));

impl<T: Real> Points<T> {
    /// Place visibilities at `x`, `y` [cycles per image pixel, within +-0.5] on the grid: the image
    /// is `sum c exp(2 pi i (kx x + ky y))` over them.
    pub fn prepare(nf: usize, kernel: Kernel, x: &[f64], y: &[f64]) -> Points<T> {
        // ponytail: one thread places and sorts the points; at 1e7 of them that takes as long as
        // gridding them (0.2 s). Parallel when a deconvolver prepares more than once.
        let half = kernel.width as f64 / 2.0;
        // the first cell and the fraction, in f64: nf (x mod 1) is good to 1e-12 of a cell
        let place = |x: f64| {
            let first = nf as f64 * (x - x.floor()) - half;
            let cell = first.ceil();
            ((cell as i64).rem_euclid(nf as i64) as u32, cell - first)
        };
        let rows = MAX_WIDTH;
        let (stripes, tiles) = (nf.div_ceil(rows), nf.div_ceil(rows));
        let placed: Vec<((u32, f64), (u32, f64))> = x.par_iter().zip(y).map(|(x, y)| (place(*x), place(*y))).collect();
        let key = |p: &((u32, f64), (u32, f64))| {
            let (ix, iy) = (p.0.0 as usize, p.1.0 as usize);
            if iy + kernel.width > nf { stripes * tiles } else { iy / rows * tiles + ix / rows }
        };
        // counting sort
        let mut start = vec![0usize; stripes * tiles + 2];
        for p in &placed {
            start[key(p) + 1] += 1;
        }
        for k in 1..start.len() {
            start[k] += start[k - 1];
        }
        let stripe_starts: Vec<usize> = (0..=stripes).map(|s| start[s * tiles]).chain([placed.len()]).collect();
        let mut order = vec![0u32; placed.len()];
        for (j, p) in placed.iter().enumerate() {
            let k = key(p);
            order[start[k]] = j as u32;
            start[k] += 1;
        }
        let pick = |f: fn(&Placed) -> u32| order.iter().map(|j| f(&placed[*j as usize])).collect();
        let frac = |f: fn(&Placed) -> f64| order.iter().map(|j| T::of(f(&placed[*j as usize]))).collect();
        Points {
            nf,
            kernel,
            ix: pick(|p| p.0.0),
            iy: pick(|p| p.1.0),
            dx: frac(|p| p.0.1),
            dy: frac(|p| p.1.1),
            stripe_rows: rows,
            stripes: stripe_starts,
            order,
        }
    }

    pub fn len(&self) -> usize {
        self.order.len()
    }

    pub fn is_empty(&self) -> bool {
        self.order.is_empty()
    }
}

/// Where grid, degrid and fft2 run. The values a backend is given and returns are in the sorted
/// order of [`Points`].
pub trait Backend<T: Real>: Sync {
    /// An `nf x nf` complex grid, row-major, wherever the backend keeps it.
    type Grid;
    fn name(&self) -> &'static str;
    fn zeros(&self, nf: usize) -> Self::Grid;
    fn upload(&self, grid: Vec<Complex<T>>, nf: usize) -> Self::Grid;
    fn download(&self, grid: Self::Grid) -> Vec<Complex<T>>;
    /// Add every value, spread by the kernel, onto the grid.
    fn grid(&self, points: &Points<T>, values: &[Complex<T>], grid: &mut Self::Grid);
    /// The grid read through the kernel at every point.
    fn degrid(&self, points: &Points<T>, grid: &Self::Grid) -> Vec<Complex<T>>;
    /// The unnormalized 2-D FFT of the grid in place, with `exp(-2 pi i ...)` when `forward` and
    /// `exp(+2 pi i ...)` otherwise.
    fn fft2(&self, grid: &mut Self::Grid, nf: usize, forward: bool);
}

/// The CPU backend: rayon over stripes of the grid and over rows of the FFT.
#[derive(Clone, Copy, Debug, Default)]
pub struct Cpu;

/// Spread points `range` onto `rows`, a whole number of grid rows that starts at row `row0`. A
/// kernel that runs past the last of them continues at the first: only the whole grid is given so.
fn spread<T: Real>(
    p: &Points<T>,
    values: &[Complex<T>],
    range: std::ops::Range<usize>,
    rows: &mut [Complex<T>],
    row0: usize,
) {
    let (nf, w) = (p.nf, p.kernel.width);
    let n_rows = rows.len() / nf;
    for j in range {
        let (kx, ky) = (p.kernel.values(p.dx[j]), p.kernel.values(p.dy[j]));
        let (ix, iy) = (p.ix[j] as usize, p.iy[j] as usize - row0);
        for (t, weight) in ky[..w].iter().enumerate() {
            let value = values[j].scale(*weight);
            let r = if iy + t >= n_rows { iy + t - n_rows } else { iy + t };
            let row = &mut rows[r * nf..(r + 1) * nf];
            if ix + w <= nf {
                for (cell, k) in row[ix..ix + w].iter_mut().zip(&kx[..w]) {
                    *cell += value.scale(*k);
                }
            } else {
                for (t, k) in kx[..w].iter().enumerate() {
                    row[(ix + t) % nf] += value.scale(*k);
                }
            }
        }
    }
}

/// `dst = src` transposed, both `n x n`, in blocks of rows that stay in the cache.
fn transpose<T: Copy + Send + Sync>(src: &[T], dst: &mut [T], n: usize) {
    const BLOCK: usize = 32;
    dst.par_chunks_mut(BLOCK * n).enumerate().for_each(|(block, out)| {
        let (first, rows) = (block * BLOCK, out.len() / n);
        for c in 0..n {
            for (r, value) in src[c * n + first..c * n + first + rows].iter().enumerate() {
                out[r * n + c] = *value;
            }
        }
    });
}

impl<T: Real> Backend<T> for Cpu {
    type Grid = Vec<Complex<T>>;

    fn name(&self) -> &'static str {
        "cpu"
    }

    fn zeros(&self, nf: usize) -> Self::Grid {
        vec![Complex::zero(); nf * nf]
    }

    fn upload(&self, grid: Vec<Complex<T>>, _nf: usize) -> Self::Grid {
        grid
    }

    fn download(&self, grid: Self::Grid) -> Vec<Complex<T>> {
        grid
    }

    fn grid(&self, p: &Points<T>, values: &[Complex<T>], grid: &mut Self::Grid) {
        let (nf, rows) = (p.nf, p.stripe_rows);
        let stripes = p.stripes.len() - 2;
        // A visibility of stripe s writes into stripes s and s + 1 (a stripe is as high as the
        // widest kernel). So the even stripes are spread in parallel, each owning itself and the
        // next one, and then the odd ones.
        for parity in 0..2 {
            let (_, body) = grid.split_at_mut((parity * rows * nf).min(nf * nf));
            body.par_chunks_mut(2 * rows * nf).enumerate().for_each(|(pair, chunk)| {
                let s = 2 * pair + parity;
                if s < stripes {
                    spread(p, values, p.stripes[s]..p.stripes[s + 1], chunk, s * rows);
                }
            });
        }
        // the few whose kernel wraps from the last row to the first
        spread(p, values, p.stripes[stripes]..p.stripes[stripes + 1], grid, 0);
    }

    fn degrid(&self, p: &Points<T>, grid: &Self::Grid) -> Vec<Complex<T>> {
        let (nf, w) = (p.nf, p.kernel.width);
        (0..p.len())
            .into_par_iter()
            .with_min_len(1024)
            .map(|j| {
                let (kx, ky) = (p.kernel.values(p.dx[j]), p.kernel.values(p.dy[j]));
                let (ix, iy) = (p.ix[j] as usize, p.iy[j] as usize);
                let mut sum = Complex::zero();
                for (t, weight) in ky[..w].iter().enumerate() {
                    let r = (iy + t) % nf;
                    let row = &grid[r * nf..(r + 1) * nf];
                    let mut line = Complex::zero();
                    if ix + w <= nf {
                        for (cell, k) in row[ix..ix + w].iter().zip(&kx[..w]) {
                            line += cell.scale(*k);
                        }
                    } else {
                        for (t, k) in kx[..w].iter().enumerate() {
                            line += row[(ix + t) % nf].scale(*k);
                        }
                    }
                    sum += line.scale(*weight);
                }
                sum
            })
            .collect()
    }

    fn fft2(&self, grid: &mut Self::Grid, nf: usize, forward: bool) {
        let direction = if forward { FftDirection::Forward } else { FftDirection::Inverse };
        let fft = FftPlanner::<T>::new().plan_fft(nf, direction);
        let rows = |g: &mut [Complex<T>]| {
            g.par_chunks_mut(nf).for_each_init(
                || vec![Complex::zero(); fft.get_inplace_scratch_len()],
                |scratch, row| fft.process_with_scratch(row, scratch),
            )
        };
        // ponytail: the columns are transformed as the rows of a transposed copy, which doubles the
        // memory (2 GB for an 8192^2 f64 grid). Transform them in place, in blocks, when that hurts.
        rows(grid);
        let mut turned = vec![Complex::zero(); nf * nf];
        transpose(grid, &mut turned, nf);
        rows(&mut turned);
        transpose(&turned, grid, nf);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gauss_legendre_integrates_polynomials() {
        let nodes = gauss_legendre(12);
        let integral = |f: fn(f64) -> f64| nodes.iter().map(|(x, w)| w * f(*x)).sum::<f64>();
        assert!((integral(|_| 1.0) - 1.0).abs() < 1e-14);
        assert!((integral(|x| x.powi(7)) - 0.125).abs() < 1e-14);
        assert!((integral(|x| x.powi(22)) - 1.0 / 23.0).abs() < 1e-14);
    }

    #[test]
    fn kernel_width_follows_the_tolerance() {
        assert_eq!(Kernel::for_tolerance(1e-6).width, 7);
        assert_eq!(Kernel::for_tolerance(1e-9).width, 10);
        assert_eq!(Kernel::for_tolerance(1e-30).width, MAX_WIDTH);
        assert_eq!(Kernel::for_tolerance(1.0).width, 2);
        let k = Kernel::for_tolerance(1e-9);
        // symmetric about the visibility, one at it
        let v = k.values(0.0f64);
        assert_eq!(v[5], 1.0);
        assert!((v[4] - v[6]).abs() < 1e-15 && v[0] < 1e-9 && v[10] == 0.0);
        let (a, b) = (k.values(0.25f64), k.values(0.25f32));
        assert!((0..10).all(|t| (a[t] - f64::from(b[t])).abs() < 1e-6));
    }

    /// Spreading in stripes equals spreading one visibility after another, on a grid small enough
    /// that many kernels wrap around both edges.
    #[test]
    fn striped_gridding_is_the_serial_sum() {
        let (nf, kernel) = (80, Kernel::for_tolerance(1e-9));
        let mut rng = crate::rng::Rng::new(5);
        let (x, y): (Vec<f64>, Vec<f64>) = (0..3000).map(|_| (rng.uniform() - 0.5, rng.uniform() - 0.5)).unzip();
        let p: Points<f64> = Points::prepare(nf, kernel, &x, &y);
        assert_eq!(p.stripes.len(), nf / MAX_WIDTH + 2);
        assert!(p.stripes[5] < p.len() && *p.stripes.last().unwrap() == p.len());
        let values: Vec<Complex<f64>> = (0..p.len()).map(|_| Complex::new(rng.uniform(), rng.uniform())).collect();
        let mut striped = Backend::<f64>::zeros(&Cpu, nf);
        Cpu.grid(&p, &values, &mut striped);
        let mut serial = vec![Complex::zero(); nf * nf];
        spread(&p, &values, 0..p.len(), &mut serial, 0);
        let worst = striped.iter().zip(&serial).map(|(a, b)| (a - b).norm()).fold(0.0, f64::max);
        assert!(worst < 1e-12, "{worst}");
        // the sum of the grid is the sum of the values times the sum of the kernel
        let mass: Complex<f64> = striped.iter().sum();
        assert!(mass.norm() > 100.0);
        // degridding is the transpose of gridding: <grid(c), g> = <c, degrid(g)>
        let g: Vec<Complex<f64>> = (0..nf * nf).map(|_| Complex::new(rng.uniform(), rng.uniform())).collect();
        let lhs: Complex<f64> = striped.iter().zip(&g).map(|(a, b)| a * b).sum();
        let rhs: Complex<f64> = values.iter().zip(Cpu.degrid(&p, &g)).map(|(a, b)| a * b).sum();
        assert!((lhs - rhs).norm() / lhs.norm() < 1e-13);
    }

    #[test]
    fn fft2_is_the_two_dimensional_transform() {
        let nf = 12;
        let mut g = vec![Complex::<f64>::zero(); nf * nf];
        g[2 * nf + 5] = Complex::new(1.0, 0.0);
        Cpu.fft2(&mut g, nf, true);
        for (r, c) in [(0, 0), (1, 0), (0, 1), (7, 3)] {
            let expect = Complex::from_polar(1.0, -std::f64::consts::TAU * (2 * r + 5 * c) as f64 / nf as f64);
            assert!((g[r * nf + c] - expect).norm() < 1e-13);
        }
        Cpu.fft2(&mut g, nf, false);
        assert!((g[2 * nf + 5].re / (nf * nf) as f64 - 1.0).abs() < 1e-13 && g[0].norm() < 1e-12);
    }
}
