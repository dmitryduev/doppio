use doppio_image::{
    ImageOptions, Method, dirty_image,
    synth::{Coverage, observe},
};

#[cfg(not(feature = "cuda"))]
#[test]
fn cuda_is_explicit_and_never_silently_falls_back() {
    let vis = observe(&Coverage { scans: 1, per_scan: 1, ..Default::default() }, 1);
    let opt = ImageOptions { n: 32, method: Method::Cuda, ..Default::default() };
    let e = dirty_image(&vis, &opt).unwrap_err();
    assert!(e.to_string().contains("cuda"), "{e}");
}

#[cfg(feature = "cuda")]
mod gpu {
    use super::*;
    use doppio_image::{Algorithm, Precision, ReconstructionOptions, reconstruct, synth::add_noise};

    fn difference(a: &[f64], b: &[f64]) -> f64 {
        assert_eq!(a.len(), b.len());
        a.iter()
            .zip(b)
            .map(|(a, b)| {
                assert!(a.is_finite() && b.is_finite());
                (a - b).abs()
            })
            .fold(0., f64::max)
    }

    #[test]
    #[ignore = "requires NVIDIA hardware, cuFFT and NVRTC"]
    fn cuda_parity() {
        let mut vis = observe(&Coverage { scans: 10, per_scan: 1, ..Default::default() }, 333);
        let cell = 0.25 / vis.uv_max();
        vis.add_point(1.2, 6. * cell, -4. * cell);
        vis.add_point(0.3, -11. * cell, 8. * cell);
        add_noise(&mut vis, 0.01, 54);
        for (n, precision, tol) in [(32, Precision::F64, 1e-7), (33, Precision::F32, 5e-5)] {
            let cpu = ImageOptions { n, cell: Some(cell), method: Method::Nufft, precision, ..Default::default() };
            let gpu = ImageOptions { method: Method::Cuda, ..cpu };
            let a = dirty_image(&vis, &cpu).unwrap();
            let b = dirty_image(&vis, &gpu).unwrap();
            let error = difference(&a.image, &b.image).max(difference(&a.beam, &b.beam));
            eprintln!("{precision:?}, {n}x{n}, dirty and PSF max difference {error:.5e}");
            assert!(error < tol);
            assert_eq!(b.method, "cuda");
            for algorithm in [Algorithm::Clean, Algorithm::Rml] {
                let cfg = ReconstructionOptions { algorithm, iterations: 40, ..Default::default() };
                let a = reconstruct(&vis, &cpu, &cfg).unwrap();
                let b = reconstruct(&vis, &gpu, &cfg).unwrap();
                let image = difference(&a.image, &b.image);
                let sa = a.reconstruction.unwrap();
                let sb = b.reconstruction.unwrap();
                let model = difference(&sa.model, &sb.model);
                let residual = difference(&sa.residual, &sb.residual);
                eprintln!(
                    "{precision:?}, {algorithm:?}, max difference: restored {image:.5e}, model {model:.5e}, residual {residual:.5e}"
                );
                assert!(image.max(model).max(residual) < tol * 10.);
            }
        }
    }

    #[test]
    #[ignore = "optional end-to-end benchmark on an NVIDIA host"]
    fn cuda_benchmark() {
        use std::time::Instant;
        let mut vis = observe(&Coverage { antennas: 20, scans: 40, per_scan: 50, ..Default::default() }, 4242);
        vis.add_point(1., 0., 0.);
        add_noise(&mut vis, 0.01, 34);
        let cfg = ReconstructionOptions { algorithm: Algorithm::Rml, iterations: 15, ..Default::default() };
        let mut reference = None;
        for method in [Method::Nufft, Method::Cuda] {
            let opt = ImageOptions { n: 512, method, precision: Precision::F32, ..Default::default() };
            let start = Instant::now();
            let image = reconstruct(&vis, &opt, &cfg).unwrap();
            let elapsed = start.elapsed();
            eprintln!(
                "{method:?} {:.3} s end-to-end, {} visibilities, {} px, {} iterations, peak {:.6} Jy/beam",
                elapsed.as_secs_f64(),
                vis.len(),
                opt.n,
                image.reconstruction.unwrap().iterations,
                image.peak.value
            );
            if let Some(cpu) = reference.as_deref() {
                let error = difference(cpu, &image.image);
                eprintln!("restored max difference {error:.5e}");
                assert!(error < 1e-3);
            }
            reference = Some(image.image);
        }
    }
}
