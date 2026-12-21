//! The per-epoch phase-referenced solve of `doppio_fringe::solve` (frifit's dirty image of phases
//! and its least squares) and `doppio_image`, on the same synthetic phases: one sign convention, one
//! dirty image, one offset.

use std::f64::consts::PI;

use doppio::doppio_fringe::solve::{EpochPhases, SolveOptions, dirty_image as phase_image, solve_epoch};
use doppio::doppio_image::{Complex, FitOptions, ImageOptions, MAS, Method, VisSet, dirty_image, fit_source};

/// `nb` baselines on a spiral out to `max_m` meters at `freq` Hz with the phases of a source `off`
/// [rad] from the phase center plus `noise` [rad] of a fixed pattern: the epoch of the tests of
/// `doppio_fringe::solve`.
fn epoch(nb: usize, max_m: f64, freq: f64, off: [f64; 2], noise: f64) -> EpochPhases {
    let mut e = EpochPhases::default();
    for b in 0..nb {
        let (a, r) = (b as f64 * 2.399, max_m * (b + 1) as f64 / nb as f64 * freq / 299_792_458.0);
        e.uv.push([r * a.cos(), r * a.sin()]);
        e.phase.push(-2.0 * PI * (e.uv[b][0] * off[0] + e.uv[b][1] * off[1]) + noise * (b as f64 * 1.7).sin());
        e.weight.push(1.0 + 0.1 * b as f64);
    }
    e
}

/// The phases as visibilities of unit amplitude.
fn visibilities(e: &EpochPhases) -> VisSet {
    let mut vis = VisSet::default();
    for b in 0..e.phase.len() {
        let uvw = [e.uv[b][0], e.uv[b][1], 0.0];
        vis.push(uvw, Complex::from_polar(1.0, e.phase[b]), e.weight[b], b as f64, (1, b as u16 + 2), 0);
    }
    vis
}

#[test]
fn the_dirty_image_is_the_one_of_the_phase_solve() {
    let e = epoch(10, 7e6, 8.42e9, [0.31 * MAS, -0.42 * MAS], 0.1);
    let opt = SolveOptions::default();
    let theirs = phase_image(opt.n, &e, opt.grid_step);
    let image = ImageOptions { n: opt.n, cell: Some(opt.grid_step), method: Method::Direct, ..Default::default() };
    let ours = dirty_image(&visibilities(&e), &image).unwrap();
    // theirs: rows along +l, columns along m, a plain sum; ours: rows along m, columns along -l,
    // divided by the sum of the weights
    let (n, total) = (opt.n, e.weight.iter().sum::<f64>());
    let mut worst: f64 = 0.0;
    for iy in 0..n {
        for ix in 1..n {
            worst = worst.max((ours.image[iy * n + ix] * total - theirs[(n - ix) * n + iy]).abs());
        }
    }
    assert!(worst < 1e-11, "{worst}");
    // and the NUFFT is that image too
    let nufft = dirty_image(&visibilities(&e), &ImageOptions { method: Method::Nufft, ..image }).unwrap();
    let worst = nufft.image.iter().zip(&ours.image).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    assert!(worst < 1e-8, "{worst}");
}

#[test]
fn the_visibility_fit_and_the_phase_solve_give_the_same_offset() {
    let truth = [0.31 * MAS, -0.42 * MAS];
    let image = ImageOptions { n: 200, cell: Some(0.1 * MAS), method: Method::Direct, ..Default::default() };
    let fit = |e: &EpochPhases| {
        let vis = visibilities(e);
        let dirty = dirty_image(&vis, &image).unwrap();
        let options = FitOptions { bootstrap: 0, ..Default::default() };
        (dirty.peak, fit_source(&vis, [dirty.peak.l, dirty.peak.m], dirty.peak.value, &options).unwrap())
    };
    let apart = |a: [f64; 2], b: [f64; 2]| (a[0] - b[0]).hypot(a[1] - b[1]) / MAS;

    // exact phases: both find the source, to rounding
    let e = epoch(10, 7e6, 8.42e9, truth, 0.0);
    let solve = solve_epoch(&e, &SolveOptions::default(), phase_image).unwrap();
    let (peak, ours) = fit(&e);
    assert!(apart(solve.offset, truth) < 1e-9 && apart(ours.offset, truth) < 1e-9);
    assert!(apart(solve.offset, ours.offset) < 1e-9, "{:?} {:?}", solve.offset, ours.offset);
    assert!((ours.flux - 1.0).abs() < 1e-12);
    // the maxima of the two dirty images: a Gaussian fit there, a parabola here
    assert!(apart(solve.image_offset, [peak.l, peak.m]) < 0.02, "{:?} {peak:?}", solve.image_offset);

    // phases 0.1 rad off: the least squares on phases and the fit of visibilities are the same
    // estimate to first order in the phase errors
    let e = epoch(10, 7e6, 8.42e9, truth, 0.1);
    let solve = solve_epoch(&e, &SolveOptions::default(), phase_image).unwrap();
    let (peak, ours) = fit(&e);
    let sigma = solve.sigma.unwrap();
    let gap = apart(solve.offset, ours.offset);
    assert!(gap < 0.1 * sigma[0].hypot(sigma[1]) / MAS, "{gap} mas apart, sigma {sigma:?}");
    assert!(apart(solve.image_offset, [peak.l, peak.m]) < 0.02);
    assert!(apart(solve.image_offset, ours.offset) < 0.02);
    // the formal errors: the same data, the same size (the solve scales by the phase residuals,
    // the fit by those of the visibilities)
    for k in 0..2 {
        assert!((0.5..2.0).contains(&(ours.fisher.sigma[k] / sigma[k])), "{:?} {sigma:?}", ours.fisher.sigma);
    }
}
