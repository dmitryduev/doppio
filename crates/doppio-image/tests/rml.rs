use doppio_image::synth::{Coverage, add_noise, observe};
use doppio_image::{Algorithm, ImageOptions, Method, Precision, ReconstructionOptions, dirty_image, reconstruct};

fn rml() -> ReconstructionOptions {
    ReconstructionOptions {
        algorithm: Algorithm::Rml,
        iterations: 120,
        regularization: Some(0.01),
        smoothness: Some(0.),
        ..Default::default()
    }
}

#[test]
fn rml_recovers_a_point_and_the_predicted_shrinkage() {
    let mut vis = observe(&Coverage { scans: 10, per_scan: 1, antennas: 7, ..Default::default() }, 12);
    let cell = 0.27 / vis.uv_max();
    vis.add_point(1., 3. * cell, -2. * cell);
    let mut previous = None;
    for (method, precision) in
        [(Method::Direct, Precision::F64), (Method::Nufft, Precision::F64), (Method::Nufft, Precision::F32)]
    {
        let opt = ImageOptions { n: 17, cell: Some(cell), method, precision, ..Default::default() };
        let map = reconstruct(&vis, &opt, &rml()).unwrap();
        let sky = map.reconstruction.unwrap();
        let r = sky.rml.unwrap();
        assert!((r.initial_objective - 0.5).abs() < 1e-6);
        // A single on-grid point has the global minimum at max(0, 1 - lambda).
        assert!((r.objective - 0.00995).abs() < 1e-5, "{r:?}");
        assert!((sky.model[6 * 17 + 5] - 0.99).abs() < 0.002, "{:?}", sky.model[6 * 17 + 5]);
        assert!(sky.model.iter().all(|f| *f >= 0.0));
        if let Some(reference) = previous {
            for (a, b) in sky.model.iter().zip(reference) {
                let delta: f64 = *a - b;
                assert!(delta.abs() < 2e-4);
            }
        }
        previous = Some(sky.model);
    }
}

#[test]
fn rml_recovers_extended_emission_and_the_actual_residual() {
    let mut vis = observe(&Coverage { scans: 16, per_scan: 2, ..Default::default() }, 72);
    let cell = 0.25 / vis.uv_max();
    for i in -2..=2 {
        for j in -2..=2 {
            let flux = (-0.5 * ((i * i + j * j) as f64)).exp() / 6.168924;
            vis.add_point(flux, cell * (i + 4) as f64, cell * (j - 3) as f64);
        }
    }
    add_noise(&mut vis, 0.01, 15);
    let opt = ImageOptions { n: 32, cell: Some(cell), method: Method::Nufft, ..Default::default() };
    let cfg = ReconstructionOptions { regularization: Some(0.002), smoothness: Some(0.01), ..rml() };
    let map = reconstruct(&vis, &opt, &cfg).unwrap();
    assert!((map.peak.l / cell - 4.).abs() < 0.05 && (map.peak.m / cell + 3.).abs() < 0.05);
    let sky = map.reconstruction.as_ref().unwrap();
    assert!((sky.model.iter().sum::<f64>() - 1.).abs() < 0.02);
    assert!(sky.residual_rms < 0.001, "{}", sky.residual_rms);
    let mut remaining = vis.clone();
    for (i, &f) in sky.model.iter().enumerate().filter(|(_, f)| **f > 0.) {
        let (l, m) = map.offset((i % 32) as f64, (i / 32) as f64);
        remaining.add_point(-f, l, m);
    }
    for (a, b) in dirty_image(&remaining, &opt).unwrap().image.iter().zip(&sky.residual) {
        assert!((a - b).abs() < 1e-8);
    }
    for bad in [
        ReconstructionOptions { smoothness: Some(-1.), ..cfg },
        ReconstructionOptions { regularization: Some(f64::NAN), ..cfg },
        ReconstructionOptions { threshold: Some(1.), ..cfg },
        ReconstructionOptions { algorithm: Algorithm::Clean, ..cfg },
    ] {
        assert!(reconstruct(&vis, &opt, &bad).is_err());
    }
}
