use doppio_image::synth::{Coverage, add_noise, observe};
use doppio_image::{Complex, ImageOptions, Method, ReconstructionOptions, reconstruct};

#[test]
fn phase_only_selfcal_recovers_station_phases_without_mutating_data() {
    let mut vis = observe(&Coverage { per_scan: 3, scans: 12, ..Default::default() }, 272);
    let cell = 0.2 / vis.uv_max();
    vis.add_point(1., -4. * cell, 3. * cell);
    let phase = |id: u16, scan: u32| 0.35 * (id as f64 * 0.73 + scan as f64 * 1.77).sin();
    for i in 0..vis.len() {
        let (a, b) = vis.baseline[i];
        let scan = vis.scan[i];
        vis.vis[i] *= Complex::from_polar(1., phase(a, scan) - phase(b, scan));
        if i % 3 == 0 {
            vis.baseline[i] = (b, a);
            vis.u[i] *= -1.;
            vis.v[i] *= -1.;
            vis.vis[i] = vis.vis[i].conj();
        }
    }
    let original = vis.vis.clone();
    let opt = ImageOptions { n: 32, cell: Some(cell), method: Method::Nufft, ..Default::default() };
    let cfg = ReconstructionOptions { threshold: Some(0.05), ..Default::default() };
    let raw = reconstruct(&vis, &opt, &cfg).unwrap();
    let corrected = reconstruct(&vis, &opt, &ReconstructionOptions { self_cal: true, ..cfg }).unwrap();
    assert_eq!(vis.vis, original);
    assert!(raw.peak.value < 0.96);
    assert!((corrected.peak.value - 1.).abs() < 0.001, "{}", corrected.peak.value);
    let gains = corrected.reconstruction.unwrap().phases;
    assert_eq!(gains.len(), 120);
    for p in gains {
        let injected = phase(p.antenna, p.scan) - phase(p.reference, p.scan);
        assert!((injected - p.radians).abs() < 0.02, "{p:?} {injected}");
    }
}

#[test]
fn selfcal_needs_a_model_and_a_closed_array() {
    let mut vis = observe(&Coverage { per_scan: 1, ..Default::default() }, 4);
    vis.add_point(1., 0., 0.);
    let opt = ImageOptions { n: 32, ..Default::default() };
    let cfg = ReconstructionOptions { self_cal: true, threshold: Some(2.), ..Default::default() };
    // the threshold leaves no model: the image of the original phases, and the reason
    let skipped = reconstruct(&vis, &opt, &cfg).unwrap().reconstruction.unwrap();
    assert!(skipped.phases.is_empty());
    assert!(skipped.warnings[0].starts_with("Phase self-calibration was skipped"), "{:?}", skipped.warnings);
    vis.baseline.fill((1, 2));
    assert!(reconstruct(&vis, &opt, &ReconstructionOptions { threshold: Some(0.1), ..cfg }).is_err());
}

/// Weak stations are left out, not solved against noise, and three stations are said to be few.
#[test]
fn selfcal_says_what_it_did_not_solve() {
    let cfg = ReconstructionOptions { self_cal: true, threshold: Some(0.3), ..Default::default() };
    let opt = ImageOptions { n: 32, ..Default::default() };
    // unit weights are 1 Jy per visibility and component: 1 / sqrt(count) at an antenna and scan
    let mut vis = observe(&Coverage { antennas: 6, scans: 4, per_scan: 8, ..Default::default() }, 21);
    vis.add_point(1., 0., 0.);
    add_noise(&mut vis, 1., 22);
    // antenna 6 is ten times noisier: 5 baselines of 8 samples give it 0.6, the others 5.7
    for i in 0..vis.len() {
        if vis.baseline[i].1 == 6 {
            vis.weight[i] = 0.01;
        }
    }
    let sky = reconstruct(&vis, &opt, &cfg).unwrap().reconstruction.unwrap();
    assert_eq!(sky.phases.len(), 5 * 4, "{:?}", sky.warnings);
    assert!(sky.phases.iter().all(|p| p.antenna != 6));
    assert!(sky.warnings.iter().any(|w| w.contains("skipped 4 of 24 antenna phases")), "{:?}", sky.warnings);

    let mut three = observe(&Coverage { antennas: 3, scans: 4, ..Default::default() }, 21);
    three.add_point(1., 0., 0.);
    add_noise(&mut three, 0.05, 23);
    let sky = reconstruct(&three, &opt, &cfg).unwrap().reconstruction.unwrap();
    assert_eq!(sky.phases.len(), 12);
    assert!(sky.warnings.iter().any(|w| w.contains("one closure phase per scan")), "{:?}", sky.warnings);
}
