//! Least-squares helper against numpy.linalg.lstsq (tools/oracle/validate_lsq.py), on a synthetic
//! design and on real O - C residuals of the committed Intensive.

mod common;

use common::f64s;
use doppio_validate::Session;
use doppio_validate::lsq::{Fit, solve};

/// Parameters agree with numpy's SVD solution to `tol` of their formal error (the natural scale:
/// the normal equations lose cond(A)^2 * eps, far below 1e-6 sigma here), covariance to 1e-8 relative.
#[track_caller]
fn check(fit: &Fit, want: &serde_json::Value, tol: f64) {
    let (x, cov) = (f64s(&want["x"]), f64s(&want["cov"]));
    let n = x.len();
    for j in 0..n {
        assert!(
            (fit.x[j] - x[j]).abs() <= tol * fit.sigma(j),
            "x[{j}]: {:e} vs {:e} (sigma {:e})",
            fit.x[j],
            x[j],
            fit.sigma(j)
        );
        for k in 0..n {
            let scale = (cov[j * n + j] * cov[k * n + k]).sqrt();
            assert!((fit.cov[j * n + k] - cov[j * n + k]).abs() <= 1e-8 * scale, "cov[{j}][{k}]");
        }
    }
    let chi2 = want["chi2"].as_f64().unwrap();
    assert!((fit.chi2 - chi2).abs() <= 1e-9 * chi2, "chi2 {} vs {chi2}", fit.chi2);
}

#[test]
fn synthetic_clock_and_mapping_design() {
    let fx = &common::fixture("lsq.json")["synthetic"];
    let (a, y, sigma) = (f64s(&fx["a"]), f64s(&fx["y"]), f64s(&fx["sigma"]));
    let fit = solve(&a, &y, &sigma, fx["n"].as_u64().unwrap() as usize).unwrap();
    check(&fit, fx, 1e-6);
    assert_eq!(fit.dof, 194);
    assert!((fit.wrms(&sigma) - fx["wrms"].as_f64().unwrap()).abs() < 1e-18);
    // noise was drawn with the given sigmas: reduced chi-square ~ 1, truth within 4 sigma
    assert!((fit.chi2 / fit.dof as f64 - 1.0).abs() < 0.3);
    for (j, truth) in [3e-7, -2e-13, 4e-19, 2.5e-10, 4e-10, 1e-11].into_iter().enumerate() {
        assert!((fit.x[j] - truth).abs() < 4.0 * fit.sigma(j), "parameter {j}");
    }
}

/// O - C = (X-band group delay - ionosphere calibration) - (Calc theoretical + NMF hydrostatic
/// delay, station 2 - station 1), over the observations the analyst kept, fitted with a quadratic
/// clock and one zenith wet delay per station. Exercises the whole reading chain on real data.
fn omc_fit(s: &Session, iono_sign: f64, dry_sign: f64) -> (Fit, Vec<f64>, Vec<f64>) {
    let good: Vec<usize> = (0..s.obs.len()).filter(|&i| s.obs.delay_flag[i] == 0).collect();
    let t0 = good.iter().map(|&i| s.obs.epoch[i].sec()).sum::<f64>() / good.len() as f64;
    let dry = s.baseline(|st, row| st.trop_dry.value[row]);
    let (mut a, mut y, mut sigma) = (Vec::new(), Vec::new(), Vec::new());
    for &i in &good {
        let ((sta1, r1), (sta2, r2)) = (s.station_row(i, 0), s.station_row(i, 1));
        let t = s.obs.epoch[i].sec() - t0;
        y.push(s.obs.delay[i] - iono_sign * s.obs.iono_delay[i] - s.theo.delay[i] - dry_sign * dry[i]);
        a.extend([1.0, t, t * t, s.stations[sta2].nmf_wet.value[r2], -s.stations[sta1].nmf_wet.value[r1]]);
        sigma.push(s.obs.delay_sigma[i].hypot(s.obs.iono_delay_sigma[i]));
    }
    (solve(&a, &y, &sigma, 5).unwrap(), y, sigma)
}

#[test]
fn intensive_clock_and_zenith_wet_delay() {
    let fx = &common::fixture("lsq.json")["intensive"];
    let s = Session::open(common::intensive()).unwrap();
    let (fit, y, sigma) = omc_fit(&s, 1.0, 1.0);
    // the O - C vector built from the typed view equals the oracle's (independent netCDF4 reading):
    // 1e-18 s = rounding of sums of ~1e-2 s terms
    let want = f64s(&fx["omc"]);
    assert_eq!(y.len(), 28);
    assert!(y.iter().zip(&want).all(|(a, b)| (a - b).abs() < 1e-17));
    check(&fit, fx, 1e-6);
    let wrms = fit.wrms(&sigma);
    assert!((wrms - fx["wrms"].as_f64().unwrap()).abs() < 1e-15);
    eprintln!(
        "I13363 O-C fit: clock {:.3} us, rate {:.2e} s/s, ZWD WETTZELL {:.0} ps, KOKEE {:.0} ps, WRMS {:.1} ps (dof {})",
        fit.x[0] * 1e6,
        fit.x[1],
        fit.x[3] * 1e12,
        fit.x[4] * 1e12,
        wrms * 1e12,
        fit.dof
    );
    // physics sanity. The raw O - C is a 40.65 us clock offset (the notes' "-40.6 us"); after the
    // fit 64 ps remain (UT1 is not estimated here), and the zenith wet delays are a few cm.
    assert!((fit.x[0] + 40.651e-6).abs() < 1e-9);
    assert!(wrms < 70e-12, "WRMS {wrms:e}");
    assert!(fit.x[3] > 50e-12 && fit.x[3] < 500e-12 && fit.x[4] > 50e-12 && fit.x[4] < 500e-12);
    // sign conventions, on real data: the ionosphere calibration is "add to theoretical" (flipping
    // it degrades the fit: 78 ps), and the troposphere terms are station 2 - station 1 with positive
    // station delays (flipping them is absorbed by absurd ~14 ns "wet" zenith delays)
    let (flipped, _, sigma) = omc_fit(&s, -1.0, 1.0);
    assert!(flipped.wrms(&sigma) > 1.15 * wrms);
    assert!((flipped.wrms(&sigma) - fx["wrms_wrong_iono_sign"].as_f64().unwrap()).abs() < 1e-15);
    let (flipped, _, _) = omc_fit(&s, 1.0, -1.0);
    assert!(flipped.x[3] > 10e-9 && flipped.x[4] > 10e-9);
}
