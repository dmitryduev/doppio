//! Independent sky voltages for the complete delay, fringe and FX pipeline.
use doppio_core::{Error, Result};
use doppio_fringe::fx::{Backend, Cpu, Input, Setup, Visibility, integrate};
use rustfft::num_complex::Complex64;
use std::f64::consts::TAU;

const FS: f64 = 32_000_000.;
const LO: f64 = 8_436_100_000.;
const PAD: i64 = 96;

fn setup(n: usize, sign: i8) -> Setup {
    Setup { rate: FS as u32, edge: LO, sign, fft: n, first: 0, channels: n / 2, reverse: false }
}

struct Sky {
    volts: Vec<Vec<f32>>,
    // Delay at geocentric time zero in samples, derivative in s/s.
    model: Vec<[f64; 2]>,
    gaps: Vec<(usize, i64)>,
}

impl Input for Sky {
    fn read(&mut self, station: usize, first: i64, n: usize) -> Result<(Vec<f32>, Vec<bool>)> {
        let i = usize::try_from(first + PAD).map_err(|_| Error::Missing("before fake scan".into()))?;
        let row = self.volts[station].get(i..i + n).ok_or_else(|| Error::Missing("after fake scan".into()))?;
        let mut valid = vec![true; n];
        for &(a, at) in &self.gaps {
            if a == station && (first..first + n as i64).contains(&at) {
                valid[(at - first) as usize] = false;
            }
        }
        Ok((row.to_vec(), valid))
    }

    fn delay(&self, station: usize, t: f64) -> Result<f64> {
        let [offset, rate] = self.model[station];
        Ok(offset / FS + rate * t)
    }
}

// Real broadband noise from random sky sinusoids. At station time u the
// geocentric time is t = (u - offset)/(1 + rate) in sample units. Mix each
// incoming phase down by the station LO at u, then keep the real voltage.
// This generator has no segmentation, interpolation, rounding or FFT.
fn noise(sign: i8, model: &[[f64; 2]], phases: &[f64], count: usize) -> Sky {
    let mut state = 178_u64;
    let mut rand = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as f64 / 4294967296.
    };
    let mut volts = vec![vec![0f32; count + 2 * PAD as usize]; model.len()];
    for i in 0..384 {
        let f = LO / FS + sign as f64 * (0.025 + 0.45 * (i as f64 + rand()) / 384.);
        let initial = TAU * rand();
        for (station, v) in volts.iter_mut().enumerate() {
            let [offset, rate] = model[station];
            let u = -PAD as f64;
            let t = (u - offset) / (1. + rate);
            let phi = initial + phases[station] + TAU * (f * t - LO / FS * u);
            let mut z = Complex64::from_polar((station + 1) as f64, phi);
            let step = Complex64::from_polar(1., TAU * (f / (1. + rate) - LO / FS));
            for x in v {
                *x += z.re as f32;
                z *= step;
            }
        }
    }
    Sky { volts, model: model.to_vec(), gaps: vec![] }
}

fn run(sky: &mut Sky, config: Setup, count: usize) -> Result<Vec<Visibility>> {
    let stations = sky.volts.len();
    let mut cpu = Cpu::new(config.fft, stations)?;
    integrate(sky, &mut cpu, config, stations, 0, count)
}

fn coherence(v: &Visibility) -> Complex64 {
    v.spectrum.iter().map(|&[r, i]| Complex64::new(r as f64, i as f64)).sum::<Complex64>()
        / (v.spectrum.len() - 1) as f64
}

#[test]
fn fractional_delay_lo_sidebands_and_controls() {
    let count = 16384;
    let model = [[7.375, 0.], [-11.25, 0.]];
    let phi = [0.64, -0.51];
    for sign in [1, -1] {
        let mut sky = noise(sign, &model, &phi, count);
        let config = setup(1024, sign);
        let expected = Complex64::from_polar(1., sign as f64 * (phi[0] - phi[1]));
        let v = run(&mut sky, config, count).unwrap().remove(0);
        assert_eq!(v.pair, [0, 1]);
        assert_eq!((v.windows, v.total_windows), (31, 31));
        assert!((coherence(&v) - expected).norm() < 0.0001, "{sign} {:?}", coherence(&v));

        let wrong = run(&mut sky, Setup { sign: -sign, ..config }, count).unwrap();
        let delta = (model[0][0] - model[1][0]) / FS;
        let angle = -2. * TAU * sign as f64 * LO * delta;
        assert!((coherence(&wrong[0]) - expected * Complex64::from_polar(1., angle)).norm() < 0.0001);
        // Read the same arrival times as if both station clocks were zero.
        sky.model.fill([0., 0.]);
        let control = run(&mut sky, config, count).unwrap();
        assert!(coherence(&control[0]).norm() < 0.06);
    }
}

#[test]
fn fast_fringe_rotates_within_each_window() {
    // The changing station delay sweeps 4.75 turns at the LO per FFT.
    // A phase correction only at the midpoint loses the common signal.
    let count = 4 * 16384;
    for sign in [1, -1] {
        let config = setup(16384, sign);
        let mut sky = noise(sign, &[[0., 0.], [1.46, 1.1e-6]], &[0., 0.], count);
        let result = run(&mut sky, config, count).unwrap();
        let z = coherence(&result[0]);
        assert!((z - Complex64::new(1., 0.)).norm() < 0.001, "{sign} {z:?}");
        sky.model[1][1] = 0.;
        let control = run(&mut sky, config, count).unwrap();
        assert!(coherence(&control[0]).norm() < 0.01);
    }
}

#[test]
fn reversing_outer_band_and_ordering_sky_frequencies() {
    let count = 4096;
    let mut sky = noise(1, &[[0., 0.]; 2], &[0.9, 0.], count);
    let config = setup(512, 1);
    let full = run(&mut sky, config, count).unwrap().remove(0);
    let outer = Setup { first: 128, channels: 128, ..config };
    let direct = run(&mut sky, outer, count).unwrap().remove(0);
    let flipped = run(&mut sky, Setup { reverse: true, ..outer }, count).unwrap().remove(0);
    assert_eq!(flipped.spectrum.len(), 129);
    let scale = direct.spectrum[23][0] / full.spectrum[151][0];
    for (k, &[re, im]) in direct.spectrum.iter().enumerate() {
        assert_eq!(flipped.spectrum[128 - k], [re, -im]);
        let [x, y] = full.spectrum[128 + k];
        assert!((re - scale * x).hypot(im - scale * y) < 3e-6);
    }
    let row = flipped.spectra(60000., true);
    assert_eq!(row.nf, 128);
    assert_eq!(row.time_mjd, [60000.]);
    assert_eq!(row.data, direct.spectrum[..128]);
    assert_eq!(direct.spectra(60000., false).data, row.data);
}

#[test]
fn gaps_cross_batch_boundary_and_only_mask_affected_baselines() {
    const N: usize = 128;
    const W: usize = 261;
    let count = (W + 1) * N / 2 + 3;
    let mut sky = noise(1, &[[0., 0.]; 3], &[0.; 3], count);
    // One missing sample invalidates its two overlapping Hann windows.
    // Cross into the short third batch while reusing the first buffer.
    sky.gaps = vec![(0, 256 * 64 + 1), (1, 3 * 64 + 7)];
    let data = run(&mut sky, setup(N, 1), count).unwrap();
    assert_eq!(data.len(), 3);
    for (v, (pair, bad)) in data.iter().zip([([0, 1], 4), ([0, 2], 2), ([1, 2], 2)]) {
        assert_eq!(v.pair, pair);
        assert_eq!((v.windows, v.total_windows), (W - bad, W));
        assert_eq!(v.valid_samples, ((W - bad) * N / 2) as u64);
        assert_eq!(v.spectra(60000., false).weight, [(W - bad) as f32 / W as f32]);
        assert!((coherence(v) - Complex64::new(1., 0.)).norm() < 2e-6);
    }

    // A failed read in the tail must not produce a shorter, plausible spectrum.
    sky.volts[0].truncate(PAD as usize + 258 * 64);
    assert!(matches!(run(&mut sky, setup(N, 1), count), Err(Error::Missing(_))));
}

#[test]
fn partial_hop_leaves_equal_margins() {
    let mut sky = noise(1, &[[0., 0.]; 2], &[0.; 2], 88);
    // Only a centered 64-sample transform avoids both flagged edges.
    sky.gaps = vec![(0, 11), (1, 76)];
    let data = run(&mut sky, setup(64, 1), 88).unwrap();
    assert_eq!(data[0].windows, 1);
}

#[test]
fn rejects_malformed_integrations_and_batches() {
    for (n, stations) in [(0, 2), (17, 2), (16, 1), (256, 65), (262144, 64)] {
        assert!(Cpu::new(n, stations).is_err());
    }
    let config = setup(64, 1);
    let mut sky = noise(1, &[[0., 0.]; 2], &[0.; 2], 256);
    for bad in [
        Setup { sign: 0, ..config },
        Setup { rate: 0, ..config },
        Setup { edge: f64::NAN, ..config },
        Setup { first: usize::MAX, ..config },
        Setup { channels: 33, ..config },
        Setup { channels: 7, ..config },
    ] {
        assert!(run(&mut sky, bad, 128).is_err());
    }
    assert!(run(&mut sky, config, 63).is_err());
    // 3 windows x 2 stations could be silently reshaped to 2 x 3.
    assert!(integrate(&mut sky, &mut Cpu::new(64, 3).unwrap(), config, 2, 0, 128).is_err());
    assert!(integrate(&mut sky, &mut Cpu::new(64, 2).unwrap(), config, 2, i64::MAX, 64).is_err());
    for bad in [[f64::NAN, 0.], [2. * FS, 0.], [0., 0.01]] {
        sky.model[0] = bad;
        assert!(run(&mut sky, config, 128).is_err());
    }
    sky.model.fill([0., 0.]);
    sky.gaps.push((1, 32));
    assert!(run(&mut sky, config, 64).is_err());
    sky.gaps.clear();
    sky.volts[0].fill(0.);
    assert!(run(&mut sky, config, 64).is_err());

    let mut cpu = Cpu::new(64, 2).unwrap();
    let mut out = [[1.; 4]; 33];
    let phase = [[0.; 2]; 2];
    let pairs = [[0, 1]];
    assert!(cpu.process(&[0.; 128], &[[0., f64::NAN]; 2], &[true; 2], &pairs, &mut out).is_err());
    assert!(cpu.process(&[0.; 127], &phase, &[true; 2], &pairs, &mut out).is_err());
    assert!(cpu.process(&[0.; 128], &phase, &[true], &pairs, &mut out).is_err());
    assert!(cpu.process(&[0.; 128], &phase, &[true; 2], &[[0, 2]], &mut out).is_err());
    assert!(cpu.process(&[0.; 128], &phase, &[true; 2], &pairs, &mut out[..32]).is_err());
    for rates in [&[0.][..], &[0., f64::INFINITY]] {
        assert!(cpu.process_with_rates(&[0.; 128], &phase, rates, &[true; 2], &pairs, &mut out).is_err());
    }
    assert_eq!(out, [[1.; 4]; 33]);
}

#[test]
fn sfxc_short_blocks_track_a_sample_crossing_and_require_contiguous_usb() {
    use doppio_fringe::sfxc_delay;
    let count = 65536;
    let mut sky = noise(1, &[[7.25, 8e-6], [-11.25, -6e-6]], &[0.64, -0.51], count);
    let mut cpu = Cpu::new(512, 2).unwrap();
    for reverse in [false, true] {
        let config = Setup { reverse, first: if reverse { 128 } else { 0 }, channels: 128, ..setup(512, 1) };
        let v = sfxc_delay::integrate(&mut sky, &mut cpu, config, 2, 0, count).unwrap();
        assert_eq!(v[0].windows, 255);
        let c = coherence(&v[0]);
        let expected = if reverse { -1.15 } else { 1.15 };
        assert!(c.norm() > 0.97 && (c.arg() - expected).abs() < 0.02, "{c:?}");
    }
    assert!(sfxc_delay::integrate(&mut sky, &mut cpu, setup(512, -1), 2, 0, count).is_err());
    assert!(sfxc_delay::integrate(&mut sky, &mut cpu, setup(512, 1), 2, 0, count - 1).is_err());
    sky.gaps.push((0, 40_000));
    assert!(sfxc_delay::integrate(&mut sky, &mut cpu, setup(512, 1), 2, 0, count).is_err());
}
