//! What the thermal noise may and may not do to a model. The visibilities are written here from
//! `V = S exp(-2 pi i (u l + v m))` plus normal deviates, and the truth is the injected flux.
use doppio_image::synth::{Coverage, observe};
use doppio_image::{Algorithm, Complex, DirtyImage, ImageOptions, Method, ReconstructionOptions, VisSet, reconstruct};

/// Normal deviates: twelve uniform ones (a linear congruential generator) minus their mean.
struct Normal(u64);

impl Normal {
    fn next(&mut self) -> f64 {
        let mut uniform = || {
            self.0 = self.0.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        };
        (0..12).map(|_| uniform()).sum::<f64>() - 6.0
    }
}

/// `flux` [Jy] at `(l, m)` [pixels of the default cell], and `thermal` [Jy/beam] of noise in the
/// map; every station turned by its own phase of rms `turn` [rad] in every scan.
fn sky(coverage: Coverage, flux: f64, (l, m): (f64, f64), thermal: f64, turn: f64, seed: u64) -> VisSet {
    let mut set = observe(&coverage, seed);
    let mut normal = Normal(seed.wrapping_mul(7919) + 1);
    let cell = 1.0 / (6.0 * set.uv_max());
    let phases: Vec<f64> = (0..coverage.scans * coverage.antennas).map(|_| turn * normal.next()).collect();
    let sigma = thermal * (set.len() as f64).sqrt();
    for i in 0..set.len() {
        let at = |antenna: u16| phases[set.scan[i] as usize * coverage.antennas + antenna as usize - 1];
        let (a, b) = set.baseline[i];
        let phase = -std::f64::consts::TAU * (set.u[i] * l + set.v[i] * m) * cell + at(a) - at(b);
        set.vis[i] =
            Complex::new(flux * phase.cos() + sigma * normal.next(), flux * phase.sin() + sigma * normal.next());
        set.weight[i] = 1.0 / (sigma * sigma);
    }
    set
}

fn image(set: &VisSet, n: usize, algorithm: Algorithm, self_cal: bool) -> DirtyImage {
    let opt = ImageOptions { n, method: Method::Nufft, ..Default::default() };
    reconstruct(set, &opt, &ReconstructionOptions { algorithm, self_cal, iterations: 1000, ..Default::default() })
        .unwrap()
}

fn flux(map: &DirtyImage) -> f64 {
    map.reconstruction.as_ref().unwrap().model.iter().sum()
}

/// A 1 Jy point at 30 times the noise of the map: the mean over fields is 1 Jy and no field is
/// far off. (With a penalty of 1 % of the peak whatever the noise it was above 2 Jy.)
#[test]
fn rml_flux_of_a_point_in_noise_is_its_flux() {
    let coverage = Coverage { scans: 12, ..Default::default() };
    let runs: Vec<(f64, bool)> = (0..6)
        .map(|seed| {
            let set = sky(coverage, 1.0, (7.0, -5.0), 1.0 / 30.0, 0.0, 100 + seed);
            let map = image(&set, 96, Algorithm::Rml, false);
            (flux(&map), map.reconstruction.unwrap().converged)
        })
        .collect();
    let (fluxes, converged): (Vec<f64>, Vec<bool>) = runs.into_iter().unzip();
    let mean = fluxes.iter().sum::<f64>() / fluxes.len() as f64;
    // the error of a flux is 1/30 Jy, that of the mean of six 0.014 Jy
    assert!((mean - 1.0).abs() < 0.05, "{fluxes:?}");
    assert!(fluxes.iter().all(|f| (f - 1.0).abs() < 0.15), "{fluxes:?}");
    assert!(converged.iter().all(|c| *c));
}

/// Noise alone: no model, and self-calibration does not make one.
#[test]
fn noise_alone_gives_no_source() {
    for (antennas, scans) in [(3, 1), (3, 12), (5, 12), (10, 24)] {
        let coverage = Coverage { antennas, scans, per_scan: 2, ..Default::default() };
        for seed in 0..8 {
            let set = sky(coverage, 0.0, (0.0, 0.0), 1.0, 0.0, 300 + seed);
            for algorithm in [Algorithm::Rml, Algorithm::Clean] {
                let map = image(&set, 64, algorithm, true);
                let what = format!("{antennas} antennas, {scans} scans, seed {seed}, {algorithm:?}");
                assert_eq!(flux(&map), 0.0, "{what}");
                assert!(map.reconstruction.as_ref().unwrap().phases.is_empty(), "{what}");
                assert!(map.peak.value < 6.0, "{what}: {}", map.peak.value);
            }
        }
    }
}

/// A source strong enough in every scan is still self-calibrated, by both algorithms.
#[test]
fn a_strong_source_is_self_calibrated() {
    let coverage = Coverage { antennas: 8, scans: 8, per_scan: 1, ..Default::default() };
    let set = sky(coverage, 1.0, (6.0, -4.0), 0.01, 0.5, 9);
    for algorithm in [Algorithm::Clean, Algorithm::Rml] {
        let (plain, solved) = (image(&set, 64, algorithm, false), image(&set, 64, algorithm, true));
        // phases of 0.5 rad rms on both stations leave exp(-0.25) = 0.78 of the peak
        assert!(plain.peak.value < 0.9, "{}", plain.peak.value);
        assert!((solved.peak.value - 1.0).abs() < 0.03, "{algorithm:?} {}", solved.peak.value);
        assert_eq!(solved.reconstruction.unwrap().phases.len(), 8 * 8);
    }
}
