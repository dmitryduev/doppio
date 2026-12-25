use doppio_image::synth::{Coverage, add_noise, observe};
use doppio_image::{Complex, ImageOptions, Method, ReconstructionOptions, Weighting, dirty_image, reconstruct};

#[test]
fn clean_recovers_two_points_at_opposite_edges() {
    let mut vis = observe(&Coverage { scans: 10, per_scan: 1, ..Default::default() }, 12);
    let cell = 0.22 / vis.uv_max();
    vis.add_point(1.0, 13.0 * cell, 9.0 * cell);
    vis.add_point(0.4, -13.0 * cell, -10.0 * cell);
    for (n, method) in [(32, Method::Direct), (33, Method::Nufft)] {
        let opt = ImageOptions { n, method, cell: Some(cell), weighting: Weighting::Uniform, ..Default::default() };
        let dirty = dirty_image(&vis, &opt).unwrap();
        let result = reconstruct(
            &vis,
            &opt,
            &ReconstructionOptions { iterations: 400, threshold: Some(1e-6), ..Default::default() },
        )
        .unwrap();
        let clean = result.reconstruction.unwrap();
        assert!(clean.iterations < 400);
        assert_eq!(result.beam, dirty.beam);
        assert!(result.rms < dirty.rms * 0.01);
        assert!((result.peak.value - 1.).abs() < 1e-5);
        for (flux, k) in [(1., 25 * n + 3), (0.4, 6 * n + 29)] {
            assert!((clean.model[k] - flux).abs() < 2e-6);
            assert!((result.image[k] - flux).abs() < 2e-6);
        }
        // Independently predict every visibility of every retained component, then re-image.
        let mut residual = vis.clone();
        for (i, &f) in clean.model.iter().enumerate().filter(|(_, v)| **v != 0.) {
            let (l, m) = dirty.offset((i % n) as f64, (i / n) as f64);
            residual.add_point(-f, l, m);
        }
        for (a, b) in dirty_image(&residual, &opt).unwrap().image.iter().zip(&clean.residual) {
            assert!((a - b).abs() < 1e-8, "{a} {b}");
        }
    }
}

#[test]
fn clean_respects_the_requested_cutoff_and_rejects_bad_options() {
    let mut vis = observe(&Coverage { per_scan: 1, ..Default::default() }, 5);
    vis.vis.fill(Complex::new(1., 0.));
    let opt = ImageOptions { n: 32, ..Default::default() };
    let mut cfg = ReconstructionOptions { threshold: Some(1.1), ..Default::default() };
    let result = reconstruct(&vis, &opt, &cfg).unwrap();
    assert_eq!(result.image, dirty_image(&vis, &opt).unwrap().image);
    assert_eq!(result.reconstruction.unwrap().iterations, 0);
    cfg.threshold = Some(f64::NAN);
    assert!(reconstruct(&vis, &opt, &cfg).is_err());
    cfg.threshold = None;
    cfg.iterations = 0;
    assert!(reconstruct(&vis, &opt, &cfg).is_err());
}

/// Weights that are not 1/sigma^2 in Jy: the level is that of the scatter of the data, both where
/// the weights would hide a source and where they would make one of noise.
#[test]
fn wrong_weights_are_found_and_said() {
    let opt = ImageOptions { n: 64, ..Default::default() };
    let mut vis = observe(&Coverage { scans: 12, ..Default::default() }, 40);
    vis.add_point(0.01, 0., 0.);
    add_noise(&mut vis, 0.01, 41);
    vis.weight.fill(1.);
    let sky = reconstruct(&vis, &opt, &Default::default()).unwrap().reconstruction.unwrap();
    assert!(sky.significant && (sky.model.iter().sum::<f64>() - 0.01).abs() < 0.0015);
    assert!(sky.warnings.iter().any(|w| w.contains("not 1/sigma^2")), "{:?}", sky.warnings);
    vis.vis.fill(Complex::default());
    add_noise(&mut vis, 1., 42);
    vis.weight.fill(100.);
    let sky = reconstruct(&vis, &opt, &Default::default()).unwrap().reconstruction.unwrap();
    assert!(!sky.significant && sky.model.iter().all(|f| *f == 0.));
}
