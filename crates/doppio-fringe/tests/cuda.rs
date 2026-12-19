//! See docs/CUDA.md for running the mandatory hardware comparison explicitly.
#![cfg(feature = "cuda")]

use doppio_fringe::{
    cuda::Cuda,
    fx::{Backend, Cpu},
};
use std::{f64::consts::TAU, time::Instant};

#[test]
fn rejects_bad_setup_before_loading_cuda() {
    assert!(Cuda::new(12, 2, 0).is_err());
    assert!(Cuda::new(256, 0, 0).is_err());
    assert!(Cuda::new(256, 2, usize::MAX).is_err());
}

#[cfg(target_os = "macos")]
#[test]
fn missing_driver_is_actionable() {
    let message = Cuda::new(256, 2, 0).err().expect("no NVIDIA CUDA on this host").to_string();
    assert!(message.contains("CUDA") && message.contains("CPU"), "{message}");
}

// Three station voltages are impulses at different offsets. The analytic
// answer exercises the Fourier sign, phase, conjugation, Nyquist, selective
// masking, output addition, reversed pairs and plan reuse for a short tail.
fn impulses(engine: &mut dyn Backend) {
    const N: usize = 1024;
    const K: usize = N / 2 + 1;
    let pairs = [[0, 1], [1, 0], [1, 2], [0, 2]];
    let mut sums = vec![[2., -3., 4., 5.]; K * pairs.len()];
    let mut expected = sums.clone();
    for (blocks, moving) in [(128, false), (3, false), (37, true), (4, true), (1, false)] {
        let rows = 3 * blocks;
        let phase: Vec<_> =
            (0..rows).map(|i| [0.05 * (i % 11) as f64 - 0.2, ((i % 7) as f64 - 3.) / (8. * N as f64)]).collect();
        let valid: Vec<_> = (0..rows).map(|i| i % 5 != 0 && i < 2 * blocks).collect();
        let mut input = vec![0.; rows * N];
        for row in 0..rows {
            input[row * N + row % N] = 1.;
        }
        let rates: Vec<_> = (0..rows).map(|i| if moving { ((i % 15) as f64 - 7.) / N as f64 } else { 0. }).collect();
        if moving {
            engine.process_with_rates(&input, &phase, &rates, &valid, &pairs, &mut sums).unwrap();
        } else {
            engine.process(&input, &phase, &valid, &pairs, &mut sums).unwrap();
        }
        for (&[a, b], row) in pairs.iter().zip(expected.chunks_exact_mut(K)) {
            for (k, sum) in row.iter_mut().enumerate() {
                let turns = |i: usize| {
                    phase[i][0]
                        + k as f64 * (phase[i][1] - (i % N) as f64 / N as f64)
                        + rates[i] * ((i % N) as f64 - 0.5 * (N - 1) as f64)
                };
                for t in 0..blocks {
                    let (ia, ib) = (a * blocks + t, b * blocks + t);
                    if valid[ia] && valid[ib] {
                        let (s, c) = (TAU * (turns(ia) - turns(ib))).sin_cos();
                        sum[0] += c;
                        sum[1] += s;
                        sum[2] += 1.;
                        sum[3] += 1.;
                    }
                }
            }
        }
        for (x, y) in sums.iter().zip(&expected) {
            for j in 0..4 {
                let scale = if j < 2 { (y[2] * y[3]).sqrt() } else { y[j] };
                assert!((x[j] - y[j]).abs() < 1e-5 * scale, "{x:?} vs {y:?}");
            }
        }
    }
    assert!(engine.process(&[0.; 3 * N], &[[0.; 2]; 3], &[true; 3], &[[1, 3]], &mut sums[..K]).is_err());
    assert!(engine.process(&[0.; 3 * N], &[[0.; 2]; 3], &[true; 3], &pairs, &mut sums[1..]).is_err());
}

#[test]
fn cpu_reference_matches_analytic_impulses() {
    impulses(&mut Cpu::new(1024, 3).unwrap());
}

#[test]
#[ignore = "requires an NVIDIA GPU, CUDA driver, NVRTC and cuFFT"]
fn cuda_parity_and_throughput() {
    impulses(&mut Cuda::new(1024, 3, 0).unwrap());
    const N: usize = 32768;
    const K: usize = N / 2 + 1;
    const STATIONS: usize = 4;
    const BLOCKS: usize = 64;
    const ROWS: usize = STATIONS * BLOCKS;
    let mut device = Cuda::new(N, STATIONS, 0).unwrap();
    let mut cpu = Cpu::new(N, STATIONS).unwrap();
    let pairs = [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]];
    let window: Vec<_> = (0..N).map(|i| (0.5 - 0.5 * (TAU * i as f64 / (N - 1) as f64).cos()) as f32).collect();
    let mut state = 23u32;
    let mut noise = || {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        state as i32 as f32 / 2_147_483_648.
    };
    let input: Vec<_> = window.iter().cycle().take(N * ROWS).map(|w| w * noise()).collect();
    let phase: Vec<_> = (0..ROWS).map(|_| [noise() as f64, noise() as f64 * 0.5 / N as f64]).collect();
    let valid: Vec<_> = (0..ROWS).map(|row| row % 17 != 0).collect();
    for (kind, max_turns) in [("R2C", 0.), ("C2C", 13.)] {
        let rates: Vec<_> = (0..ROWS).map(|_| noise() as f64 * max_turns / N as f64).collect();
        let time = |engine: &mut dyn Backend| {
            let mut output = vec![[0.; 4]; pairs.len() * K];
            // Warm up once. Include every transfer and synchronisation.
            engine.process_with_rates(&input, &phase, &rates, &valid, &pairs, &mut output).unwrap();
            let mut times = [0.; 9];
            for dt in &mut times {
                output.fill([0.; 4]);
                let start = Instant::now();
                engine.process_with_rates(&input, &phase, &rates, &valid, &pairs, &mut output).unwrap();
                *dt = start.elapsed().as_secs_f64() * 1000.;
            }
            times.sort_by(f64::total_cmp);
            (times[times.len() / 2], output)
        };
        let (tc, reference) = time(&mut cpu);
        let (tg, gpu) = time(&mut device);
        let mut max_error = 0.0f64;
        for (c, g) in reference.iter().zip(&gpu) {
            let cross = (c[0] - g[0]).hypot(c[1] - g[1]) / (c[2] * c[3]).sqrt();
            for error in [cross, (1. - g[2] / c[2]).abs(), (1. - g[3] / c[3]).abs()] {
                assert!(error.is_finite());
                max_error = max_error.max(error);
            }
        }
        println!(
            "{} {kind} 4 x 64 x 32768 median CPU {tc:.3} ms, CUDA {tg:.3} ms, {:.2}x, max error {max_error:.3e}",
            device.name().unwrap(),
            tc / tg
        );
        assert!(max_error <= 1e-5);
    }
}
