//! How long the CPU backend takes to grid and degrid, in `f32` and in `f64`:
//!
//! ```text
//! cargo run --release -p doppio-image --example bench            # 1e5 / 1024, 1e6 / 2048, 1e7 / 4096
//! cargo run --release -p doppio-image --example bench -- 1e6 2048
//! ```
//!
//! Each line is one visibility count and image size at one precision: the kernel width, then the
//! best of three runs of placing the visibilities on the grid (`prepare`, always in `f64`), of
//! `grid`, of `degrid`, of one `fft2` of the oversampled grid, and of the whole transforms.

use std::time::Instant;

use doppio_image::backend::{Backend, Cpu};
use doppio_image::{Complex, Nufft, Real, synth};

fn best(mut run: impl FnMut()) -> f64 {
    (0..3)
        .map(|_| {
            let start = Instant::now();
            run();
            start.elapsed().as_secs_f64()
        })
        .fold(f64::INFINITY, f64::min)
}

fn case<T: Real>(visibilities: usize, n: usize, tol: f64) {
    let set = synth::scatter(visibilities, 1.0, 1);
    // three pixels across the fringe of the longest baseline
    let (x, y): (Vec<f64>, Vec<f64>) = set.u.iter().zip(&set.v).map(|(u, v)| (-u / 3.0, v / 3.0)).unzip();
    let start = Instant::now();
    let plan: Nufft<T> = Nufft::new(n, &x, &y, tol).unwrap();
    let prepare = start.elapsed().as_secs_f64();
    let (points, nf) = (plan.points(), plan.fine_size());
    let values = vec![Complex::new(T::one(), T::zero()); visibilities];
    let mut grid = Backend::<T>::zeros(&Cpu, nf);
    let grid_s = best(|| {
        grid.fill(Complex::new(T::zero(), T::zero()));
        Cpu.grid(points, &values, &mut grid)
    });
    let fill = best(|| grid.fill(Complex::new(T::zero(), T::zero())));
    Cpu.grid(points, &values, &mut grid);
    let degrid_s = best(|| drop(std::hint::black_box(Cpu.degrid(points, &grid))));
    let fft = best(|| Cpu.fft2(&mut grid, nf, false));
    drop(grid);
    let image = vec![Complex::new(T::one(), T::zero()); n * n];
    let adjoint = best(|| drop(std::hint::black_box(plan.adjoint(&values))));
    let forward = best(|| drop(std::hint::black_box(plan.forward(&image))));
    let (grid_s, pair) = (grid_s - fill, grid_s - fill + degrid_s);
    println!(
        "{visibilities:>9} {n:>5} {:>4} {:>5} {prepare:>8.3} {grid_s:>8.3} {degrid_s:>8.3} {pair:>8.3} {:>7.1} {fft:>8.3} {adjoint:>8.3} {forward:>8.3}",
        T::NAME,
        plan.kernel().width,
        visibilities as f64 / pair / 1e6,
    );
}

fn main() {
    let args: Vec<f64> = std::env::args().skip(1).map(|a| a.parse().expect("a number")).collect();
    let cases: Vec<(usize, usize)> = match args.as_slice() {
        [] => vec![(100_000, 1024), (1_000_000, 2048), (10_000_000, 4096)],
        [visibilities, n] => vec![(*visibilities as usize, *n as usize)],
        _ => panic!("usage: bench [VISIBILITIES PIXELS]"),
    };
    println!("{} threads; times in seconds, best of 3", rayon::current_num_threads());
    println!(
        "{:>9} {:>5} {:>4} {:>5} {:>8} {:>8} {:>8} {:>8} {:>7} {:>8} {:>8} {:>8}",
        "vis", "n", "type", "width", "prepare", "grid", "degrid", "pair", "Mvis/s", "fft2", "adjoint", "forward"
    );
    for (visibilities, n) in cases {
        case::<f32>(visibilities, n, 1e-5);
        case::<f64>(visibilities, n, 1e-9);
        // the same kernel in both, to compare the arithmetic alone
        case::<f64>(visibilities, n, 1e-5);
    }
}
