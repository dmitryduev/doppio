//! doppio-fringe against frifit itself: commit 622de0c (2015-08-14) run under the Python 2.7 stack
//! of 2015 by tools/oracle/fringe_frifit.py, on GR035 visibilities (T6Zc, sub-band 5) and on
//! synthetic solve cases. What frifit computed is reproduced to rounding; where the default differs
//! (a defect of frifit), the legacy switch reproduces it and the test says by how much it differs.

use doppio_fringe::connect::{self, ConnectOptions};
use doppio_fringe::flag::{self, Flagging, OneClassSvm};
use doppio_fringe::solve::{self, AmbiguityOptions, EpochPhases};
use doppio_fringe::{FitOptions, Spectra, fit_scan};
use doppio_io::{Experiment, Npy};
use serde_json::Value;
use std::path::PathBuf;

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn fixture(name: &str) -> Value {
    let p = root().join("tests/fixtures").join(name);
    serde_json::from_str(&std::fs::read_to_string(&p).unwrap()).unwrap()
}

fn f64s(v: &Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect()
}

fn npy(dir: &std::path::Path, name: &str) -> Npy {
    Npy::parse(&std::fs::read(dir.join(name)).unwrap()).unwrap()
}

fn spectra(file: &str) -> Spectra {
    let dir = root().join("tests/data/gr035/noion").join(file);
    let data = npy(&dir, "data.npy");
    let nf = data.shape[1];
    Spectra {
        time_mjd: npy(&dir, "time.npy").values,
        weight: npy(&dir, "weight.npy").values.iter().map(|w| *w as f32).collect(),
        nf,
        data: data.values.chunks_exact(2).map(|c| [c[0] as f32, c[1] as f32]).collect(),
    }
}

/// frifit's FringeFit.schedVex: scans with both stations, from the start for the shorter of their
/// two durations; each spectrum goes to the first scan that contains it (bounds included).
fn split_scans(spec: &Spectra, st1: &str, st2: &str) -> Vec<(String, Spectra)> {
    let vex = std::fs::read_to_string(root().join("../doppio-io/tests/data/GR035.vix")).unwrap();
    let exp = Experiment::parse(&vex).unwrap();
    let windows: Vec<(String, f64, f64)> = exp
        .scans
        .iter()
        .filter_map(|s| {
            let a = s.stations.iter().find(|x| x.code == st1)?;
            let b = s.stations.iter().find(|x| x.code == st2)?;
            let start = s.start.mjd();
            Some((s.name.clone(), start, start + a.data_stop.min(b.data_stop) / 86400.0))
        })
        .collect();
    let mut out: Vec<(String, Vec<usize>)> = Vec::new();
    for (i, &t) in spec.time_mjd.iter().enumerate() {
        let (name, _, _) = windows.iter().find(|(_, a, b)| *a <= t && t <= *b).expect("spectrum outside every scan");
        match out.iter_mut().find(|(n, _)| n == name) {
            Some((_, v)) => v.push(i),
            None => out.push((name.clone(), vec![i])),
        }
    }
    out.sort_by(|a, b| a.0.cmp(&b.0));
    out.into_iter().map(|(n, idx)| (n, spec.select(&idx))).collect()
}

/// Fringe times [MJD] and delays [ns] of all the scans of a run, as frifit fitted them.
fn delays(run: &Value) -> (Vec<f64>, Vec<f64>) {
    let (mut t, mut d) = (Vec::new(), Vec::new());
    for s in run["scans"].as_array().unwrap() {
        t.extend(f64s(&s["t"]));
        d.extend(f64s(&s["delay1_ns"]).iter().zip(f64s(&s["delay2_ns"])).map(|(a, b)| a + b));
    }
    (t, d)
}

fn close(what: &str, got: &[f64], want: &[f64], abs: f64, rel: f64) {
    assert_eq!(got.len(), want.len(), "{what}: lengths");
    for (i, (g, w)) in got.iter().zip(want).enumerate() {
        assert!((g - w).abs() <= abs + rel * w.abs(), "{what}[{i}]: {g} vs {w} (diff {:e})", g - w);
    }
}

#[test]
fn fringe_fit_per_scan_reproduces_frifit() {
    let fx = fixture("frifit_fringe.json");
    for run in fx["runs"].as_array().unwrap() {
        let file = run["file"].as_str().unwrap();
        if run["folder"] != "noion" || !root().join("tests/data/gr035/noion").join(file).exists() {
            continue;
        }
        let spec = spectra(file);
        let scans = split_scans(&spec, "T6", "Zc");
        let want = run["scans"].as_array().unwrap();
        assert_eq!(scans.len(), want.len(), "{file}: scans");
        for ((name, s), w) in scans.iter().zip(want) {
            assert_eq!(name, w["scan"].as_str().unwrap());
            let fit = fit_scan(s, &FitOptions::default()).unwrap();
            let tag = format!("{file} {name}");
            close(&format!("{tag} t"), &fit.time_mjd, &f64s(&w["t"]), 1e-11, 0.0);
            close(&format!("{tag} delay1"), &fit.delay1_lag, &f64s(&w["delay1_lag"]), 1e-9, 0.0);
            close(&format!("{tag} delay2"), &fit.delay2_lag, &f64s(&w["delay2_lag"]), 1e-9, 0.0);
            close(&format!("{tag} snr1"), &fit.snr1, &f64s(&w["snr1"]), 0.0, 1e-8);
            close(&format!("{tag} snr"), &fit.snr, &f64s(&w["snr2"]), 0.0, 1e-8);
            close(&format!("{tag} phase"), &fit.phase, &f64s(&w["phase"]), 1e-10, 0.0);
            let ns: Vec<f64> = fit.delay.iter().map(|d| d * 1e9).collect();
            let want_ns: Vec<f64> =
                f64s(&w["delay1_ns"]).iter().zip(f64s(&w["delay2_ns"])).map(|(a, b)| a + b).collect();
            close(&format!("{tag} delay [ns]"), &ns, &want_ns, 1e-9, 0.0);
            assert_eq!(fit.interval, w["tint"].as_f64().unwrap());
        }
    }
}

#[test]
fn legacy_flagging_drops_a_tenth_as_frifit_did() {
    let fx = fixture("frifit_fringe.json");
    for run in fx["runs"].as_array().unwrap() {
        let tag = format!("{} {}", run["folder"], run["file"]);
        let (x, y) = (f64s(&run["flag_x"]), f64s(&run["flag_y"]));
        let want_dec = f64s(&run["flag_decision"]);
        let svm = OneClassSvm::fit(&x, &y, 0.5, 300.0, 1e-3).unwrap();
        let dec: Vec<f64> = x.iter().zip(&y).map(|(a, b)| svm.decision(*a, *b)).collect();
        // libsvm stops at a KKT violation of 1e-3 and shrinks; this solver does not shrink
        close(&format!("{tag} decision"), &dec, &want_dec, 2e-3, 0.0);
        // the same features from the fringe times and delays of the scans
        let (t, d) = delays(run);
        let keep = flag::flag(&t, &d, Flagging::LegacySvm).unwrap();
        let want: Vec<bool> = run["keep"].as_array().unwrap().iter().map(|k| k.as_bool().unwrap()).collect();
        assert_eq!(keep, want, "{tag}: flags");
        let n = keep.len();
        assert_eq!(n - keep.iter().filter(|k| **k).count(), (n as f64 * 0.1).ceil() as usize, "{tag}: a tenth");
    }
}

/// The default flagging keeps every point of the eight runs; 20 ns added to any one point of the
/// long ones (70 and 95 points) flags that point and no other. Short runs: see `flag.rs`.
#[test]
fn robust_flagging_keeps_clean_delays_and_drops_an_outlier() {
    let fx = fixture("frifit_fringe.json");
    for run in fx["runs"].as_array().unwrap() {
        let tag = format!("{} {}", run["folder"], run["file"]);
        let (t, d) = delays(run);
        let keep = flag::flag(&t, &d, Flagging::default()).unwrap();
        assert!(keep.iter().all(|k| *k), "{tag}: {keep:?}");
        for i in 0..if t.len() >= 70 { t.len() } else { 0 } {
            let mut bad = d.clone();
            bad[i] += 20.0;
            let keep = flag::flag(&t, &bad, Flagging::default()).unwrap();
            assert!(keep.iter().enumerate().all(|(j, k)| *k == (j != i)), "{tag}: outlier at {i}: {keep:?}");
        }
    }
}

#[test]
fn kalman_filter_reproduces_frifit() {
    let fx = fixture("frifit_kalman.json");
    for c in fx["cases"].as_array().unwrap() {
        let tag = c["file"].as_str().unwrap();
        let (ph, vel) = connect::filter(
            &f64s(&c["tic"]),
            &f64s(&c["phase"]),
            c["sigma_x"].as_f64().unwrap(),
            c["sigma_v"].as_f64().unwrap(),
        )
        .unwrap();
        close(&format!("{tag} phase"), &ph, &f64s(&c["phase_hat"]), 1e-8, 0.0);
        close(&format!("{tag} rate"), &vel, &f64s(&c["velocity_hat"]), 1e-7, 1e-8);
    }
    for (i, c) in fx["optimal_fit"].as_array().unwrap().iter().enumerate() {
        let (x, y) = (f64s(&c["x"]), f64s(&c["y"]));
        let lo = c["min_order"].as_u64().unwrap() as usize;
        let hi = c["max_order"].as_u64().unwrap() as usize;
        let (coef, deg) = connect::optimal_cheb(&x, &y, lo..hi).unwrap();
        assert_eq!(deg as u64, c["best_deg"].as_u64().unwrap(), "case {i}: degree");
        let pred: Vec<f64> = x.iter().map(|v| doppio_fringe::num::chebval(*v, &coef)).collect();
        close(&format!("case {i} prediction"), &pred, &f64s(&c["predict"]), 1e-11, 1e-11);
    }
}

#[test]
fn phase_connection_reproduces_frifit_with_the_legacy_switch() {
    let fx = fixture("frifit_fringe.json");
    // measured minus the state frifit reported [rad], largest and rms, per run in the fixture's order:
    // J1222+0413, CAL5, J1232-0224, MEX without and then with the ionosphere in the correlator model
    let off = [(0.094, 0.047), (0.248, 0.083), (0.079, 0.010), (0.959, 0.122)];
    let off_ion = [(0.031, 0.019), (0.044, 0.015), (0.243, 0.049), (0.646, 0.119)];
    let runs = fx["runs"].as_array().unwrap();
    assert_eq!(runs.len(), 8);
    for (run, (want_max, want_rms)) in runs.iter().zip(off.iter().chain(&off_ion)) {
        let tag = format!("{} {}", run["folder"], run["file"]);
        let (t, ph) = (f64s(&run["kalman_t_mjd"]), f64s(&run["kalman_phase_in"]));
        let want = f64s(&run["phase_out"]);
        let legacy = ConnectOptions { legacy_state_phase: true, ..Default::default() };
        let got = connect::connect(&t, &ph, &legacy).unwrap();
        close(&format!("{tag} state"), &got, &want, 1e-7, 0.0);
        // the default returns the measurements, on the state's turn
        let fixed = connect::connect(&t, &ph, &ConnectOptions::default()).unwrap();
        let dev: Vec<f64> = fixed.iter().zip(&want).map(|(a, b)| a - b).collect();
        let max = dev.iter().map(|d| d.abs()).fold(0.0, f64::max);
        let rms = (dev.iter().map(|d| d * d).sum::<f64>() / dev.len() as f64).sqrt();
        assert!((max - want_max).abs() < 1e-3 && (rms - want_rms).abs() < 1e-3, "{tag}: max {max:.4}, rms {rms:.4}");
    }
    // phases that do not vary leave the filter without a noise estimate: an error, not NaN
    let t: Vec<f64> = (0..30).map(|i| 56654.0 + f64::from(i) * 20.0 / 86400.0).collect();
    assert!(connect::connect(&t, &[0.4; 30], &ConnectOptions::default()).is_err());
}

fn epoch(c: &Value) -> EpochPhases {
    EpochPhases {
        uv: c["J"].as_array().unwrap().iter().map(|r| [r[0].as_f64().unwrap(), r[1].as_f64().unwrap()]).collect(),
        phase: f64s(&c["phi"]),
        weight: f64s(&c["w"]),
    }
}

#[test]
fn dirty_images_reproduce_frifit() {
    let fx = fixture("frifit_solve.json");
    for (i, c) in fx["image"].as_array().unwrap().iter().enumerate() {
        let n = c["n"].as_u64().unwrap() as usize;
        let got = solve::dirty_image(n, &epoch(c), c["grid_step"].as_f64().unwrap());
        let want: Vec<f64> = c["I"].as_array().unwrap().iter().flat_map(f64s).collect();
        close(&format!("image {i}"), &got, &want, 1e-12, 0.0);
    }
    for (i, c) in fx["image_max"].as_array().unwrap().iter().enumerate() {
        let u = |k: &str| c[k].as_u64().unwrap() as usize;
        let got = solve::dirty_image_zoom(
            u("mi"),
            u("mj"),
            u("n"),
            &epoch(c),
            c["grid_step"].as_f64().unwrap(),
            u("zoom_factor"),
            u("n_out"),
        );
        let want: Vec<f64> = c["I"].as_array().unwrap().iter().flat_map(f64s).collect();
        close(&format!("zoomed image {i}"), &got, &want, 1e-12, 0.0);
    }
}

#[test]
fn ambiguity_search_reproduces_frifit() {
    let fx = fixture("frifit_solve.json");
    for (i, c) in fx["ambi"].as_array().unwrap().iter().enumerate() {
        let e = epoch(c);
        let opt = AmbiguityOptions {
            n_max: c["N_max"].as_i64().unwrap() as i32,
            window: c["ad_max"].as_f64(),
            legacy_half_turn: true,
            legacy_window_required: true,
        };
        let got = solve::resolve_ambiguities(&e, &opt).unwrap();
        let want = f64s(&c["phi_out"]);
        if e.phase.len() > 2 {
            close(&format!("ambi {i}"), &got, &want, 1e-12, 0.0);
        } else {
            // two baselines fit any combination exactly: frifit's pick is rounding noise; both picks
            // must be admissible exact fits, i.e. phases that differ by multiples of pi
            for (g, w) in got.iter().zip(&want) {
                let k = (g - w) / std::f64::consts::PI;
                assert!((k - k.round()).abs() < 1e-9, "ambi {i}: {got:?} vs {want:?}");
            }
        }
    }
}

#[test]
fn gaussian_fit_reproduces_frifit() {
    let fx = fixture("frifit_solve.json");
    for (i, c) in fx["gauss"].as_array().unwrap().iter().enumerate() {
        let rows = c["data"].as_array().unwrap();
        let (nr, nc) = (rows.len(), rows[0].as_array().unwrap().len());
        let data: Vec<f64> = rows.iter().flat_map(f64s).collect();
        close(&format!("moments {i}"), &solve::moments(&data, nr, nc).unwrap(), &f64s(&c["moments"]), 1e-12, 1e-12);
        let p = solve::fit_gaussian(&data, nr, nc).unwrap();
        close(&format!("gauss {i}"), &p, &f64s(&c["params"]), 1e-6, 1e-6);
    }
}
