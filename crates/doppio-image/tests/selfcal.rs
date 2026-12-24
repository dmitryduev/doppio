use doppio_image::synth::{Coverage, observe};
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
    assert!(reconstruct(&vis, &opt, &cfg).is_err());
    vis.baseline.fill((1, 2));
    assert!(reconstruct(&vis, &opt, &ReconstructionOptions { threshold: Some(0.1), ..cfg }).is_err());
}
