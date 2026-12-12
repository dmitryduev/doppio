//! The GPU dirty image against the CPU one (f64) on a GR035-like epoch: 10 EVN/VLBA baselines up
//! to 8000 km at X band, the 200 x 200 grid of 0.1 mas that frifit used. SKIP without an adapter.
#![cfg(feature = "gpu")]

use doppio_fringe::gpu::Gpu;
use doppio_fringe::solve::{self, EpochPhases};

pub fn epoch(nb: usize) -> EpochPhases {
    let lambda = 299_792_458.0 / 8.42e9;
    let mut s = 7u64;
    let mut r = || {
        s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (s >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut e = EpochPhases::default();
    for _ in 0..nb {
        e.uv.push([(r() - 0.5) * 16e6 / lambda, (r() - 0.5) * 16e6 / lambda]);
        e.phase.push((r() - 0.5) * 6.0);
        e.weight.push(0.3 + 0.7 * r());
    }
    e
}

#[test]
fn gpu_image_matches_cpu() {
    let gpu = match Gpu::new() {
        Ok(g) => g,
        Err(e) => {
            println!("SKIP: {e}");
            return;
        }
    };
    let mas = std::f64::consts::PI / 180.0 / 3600.0 / 1000.0;
    for (n, step) in [(200, 0.1 * mas), (256, 1.0 * mas)] {
        let e = epoch(10);
        let cpu = solve::dirty_image(n, &e, step);
        let got = gpu.dirty_image(n, &e, step).unwrap();
        let wsum: f64 = e.weight.iter().sum();
        let max = cpu.iter().zip(&got).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        println!(
            "{} n={n} step={:.1} mas: max |GPU - CPU| = {max:.2e} of a peak <= {wsum:.2}",
            gpu.adapter,
            step / mas
        );
        assert!(max < 2e-4 * wsum, "{max}");
        let am = |v: &[f64]| v.iter().enumerate().fold((0, f64::MIN), |b, (i, x)| if *x > b.1 { (i, *x) } else { b }).0;
        assert_eq!(am(&cpu), am(&got), "peak pixel");
    }
    // more than one 128 MiB buffer, and no pixel at all: errors, where wgpu itself would panic
    assert_eq!(gpu.dirty_image(5792, &epoch(1), mas).unwrap().len(), 5792 * 5792);
    assert!(gpu.dirty_image(5793, &epoch(1), mas).is_err());
    assert!(gpu.dirty_image(0, &epoch(1), mas).is_err());
}
