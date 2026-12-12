//! Dirty-image timings, CPU (one thread and all of them) and GPU:
//! `cargo run --release -p doppio-fringe --features gpu --example image_bench`
use doppio_fringe::solve::{self, EpochPhases};
use std::time::Instant;

fn epoch(nb: usize) -> EpochPhases {
    let lambda = 299_792_458.0 / 8.42e9;
    let mut e = EpochPhases::default();
    for b in 0..nb {
        let a = b as f64 * 2.399;
        e.uv.push([a.cos() * (2e6 + 6e5 * b as f64) / lambda, a.sin() * (2e6 + 6e5 * b as f64) / lambda]);
        e.phase.push((b as f64 * 1.3).sin() * 3.0);
        e.weight.push(1.0);
    }
    e
}

fn threaded(n: usize, e: &EpochPhases, step: f64) -> Vec<f64> {
    let h = (n / 2) as f64;
    let mut img = vec![0.0; n * n];
    let threads = std::thread::available_parallelism().map_or(1, |p| p.get());
    let rows = n.div_ceil(threads);
    std::thread::scope(|s| {
        for (c, chunk) in img.chunks_mut(rows * n).enumerate() {
            s.spawn(move || {
                for (k, v) in chunk.iter_mut().enumerate() {
                    let (l, m) = (c * rows + k / n, k % n);
                    *v = solve::pixel(e, step, l as f64 - h, m as f64 - h);
                }
            });
        }
    });
    img
}

fn time<T>(f: impl Fn() -> T) -> f64 {
    let _ = f();
    let reps = 3;
    let t = Instant::now();
    for _ in 0..reps {
        std::hint::black_box(f());
    }
    t.elapsed().as_secs_f64() / reps as f64
}

fn main() {
    let mas = std::f64::consts::PI / 180.0 / 3600.0 / 1000.0;
    #[cfg(feature = "gpu")]
    let gpu = doppio_fringe::gpu::Gpu::new().ok();
    #[cfg(feature = "gpu")]
    if let Some(g) = &gpu {
        println!("GPU: {}", g.adapter);
    }
    println!("{:>6} {:>4} {:>12} {:>12} {:>12}", "n", "nb", "cpu 1 [ms]", "cpu all [ms]", "gpu [ms]");
    for (n, nb) in [(200, 10), (200, 45), (1000, 45), (2000, 45), (4000, 45)] {
        let e = epoch(nb);
        let one = if n <= 2000 { time(|| solve::dirty_image(n, &e, 0.1 * mas)) * 1e3 } else { f64::NAN };
        let all = time(|| threaded(n, &e, 0.1 * mas)) * 1e3;
        #[allow(unused_mut)]
        let mut g = f64::NAN;
        #[cfg(feature = "gpu")]
        if let Some(gp) = &gpu {
            g = time(|| gp.dirty_image(n, &e, 0.1 * mas).unwrap()) * 1e3;
        }
        println!("{n:>6} {nb:>4} {one:>12.2} {all:>12.2} {g:>12.2}");
    }
}
