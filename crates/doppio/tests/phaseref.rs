//! Phase referencing from end to end on synthetic runs: a calibrator, a target and a check source
//! observed in turn by an array with clocks, an atmosphere and noise, written as a correlator
//! writes them and calibrated by `doppio::phaseref`.

use std::f64::consts::{PI, TAU};
use std::path::{Path, PathBuf};

use doppio::doppio_core::{Epoch, Utc, Vec3};
use doppio::doppio_fringe::antenna::{Outcome, Why};
use doppio::doppio_image::synth::{Array, Nodded, Nodding, SIDEREAL_RATE, StationErrors, Walk, troposphere_mapping};
use doppio::doppio_image::{Complex, ImageOptions, MAS};
use doppio::doppio_io::idi;
use doppio::fringe::InputFile;
use doppio::image::{self, FitOptions, Polarization};
use doppio::phaseref::{self, Data, Options, PhaseRef, Role};

const STATIONS: [&str; 5] = ["MK", "LA", "SC", "BR", "FD"];

/// Five stations of the VLBA, near enough: Mauna Kea, Los Alamos, St. Croix, Brewster, Fort Davis.
fn array() -> Array {
    Array::at(&[(19.8, -155.5), (35.8, -106.2), (17.8, -64.6), (48.1, -119.7), (30.6, -103.9)])
}

/// Three hours on a 2 Jy calibrator, a 0.2 Jy target 2 deg north of it that is 0.8 mas east and
/// 0.5 mas south of its phase center, and a 0.2 Jy check source 0.3 mas west and 0.4 mas north of
/// its own.
fn plan() -> Nodding {
    let mut plan = Nodding { cycles: 24, ..Default::default() };
    plan.sources[0].flux = 2.0;
    plan.sources[1].offset = [0.8 * MAS, -0.5 * MAS];
    plan.sources[2].offset = [-0.3 * MAS, 0.4 * MAS];
    plan
}

/// Clocks that are tens of ns off and run: what every source sees alike.
fn clocks() -> StationErrors {
    StationErrors {
        clock: vec![0.0, 31e-9, -18e-9, 7e-9, -42e-9],
        clock_rate: vec![0.0, 9e-13, -4e-13, 2.5e-13, -7e-13],
        ..Default::default()
    }
}

fn start() -> Epoch<Utc> {
    Epoch::from_ymd(2026, 3, 1, 3600.0)
}

/// The run as the reader takes it, without a file.
fn data(run: &Nodded) -> Data {
    let (tables, vis) = phaseref::synthetic_idi(run, &STATIONS, start());
    let input = InputFile { path: "synthetic".into(), sha256: String::new() };
    Data::from_idi(&tables, &[vis], Polarization::Product(-1), &[0, 1], input).unwrap()
}

fn options() -> Options {
    Options { check: Some("CHECK".into()), ..Options::new("CAL", "TARGET") }
}

fn fit(result: &PhaseRef, role: Role, bootstrap: usize) -> image::PositionFit {
    let source = result.source(role).unwrap();
    image::fit_position(&source.vis, &ImageOptions::default(), &FitOptions { bootstrap, ..Default::default() }).unwrap()
}

struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Scratch {
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("phaseref-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        Scratch(dir)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// Mean and rms of a list.
fn moments(values: &[f64]) -> (f64, f64) {
    let n = values.len() as f64;
    let mean = values.iter().sum::<f64>() / n;
    (mean, (values.iter().map(|x| x * x).sum::<f64>() / n).sqrt())
}

fn wrap(x: f64) -> f64 {
    (x + PI).rem_euclid(TAU) - PI
}

/// Clocks are the same toward every source: phase referencing removes them. The offsets of the
/// target and of the check source come back within their errors, and over 300 noise realizations
/// those errors are the scatter.
#[test]
fn common_errors_are_removed_and_the_errors_are_the_scatter() {
    use rayon::prelude::*;
    let mut clean = array().nod(&plan());
    clean.corrupt(&clocks());
    let truth = [(Role::Target, plan().sources[1].offset), (Role::Check, plan().sources[2].offset)];
    // without noise nothing is left of the clocks
    let exact = phaseref::calibrate(&data(&clean), &options()).unwrap();
    for (role, truth) in truth {
        let fit = fit(&exact, role, 0);
        assert!((fit.offset[0] - truth[0]).hypot(fit.offset[1] - truth[1]) < 1e-6 * MAS, "{role:?} {:?}", fit.offset);
    }
    let realization = |seed: u64| {
        let mut run = clean.clone();
        run.add_noise(0.5, seed);
        phaseref::calibrate(&data(&run), &options()).unwrap()
    };

    // one realization, looked at closely
    let result = realization(1);
    assert_eq!(
        (result.stations.iter().map(String::as_str).collect::<Vec<_>>(), result.reference),
        (STATIONS.to_vec(), 0)
    );
    assert_eq!((result.intervals.len(), result.failed.len(), result.outcomes()), (49, 0, [49 * 2 * 4, 0, 0, 0]));
    let connection = result.connection();
    assert_eq!((connection.gaps, connection.connected), (48 * 2 * 4, 48 * 2 * 4));
    // the solutions are the clocks against that of the reference station: a late clock is a
    // positive delay
    let (clock, mut normalized) = (clocks(), Vec::new());
    for s in result.solutions.iter().filter(|s| s.station != 0) {
        let Outcome::Solved(x) = s.outcome else { panic!("{s:?}") };
        let time = s.time - 3600.0;
        let delay = clock.clock[s.station] + clock.clock_rate[s.station] * time;
        normalized.push((x.delay - delay) / x.sigma_delay);
        normalized.push((x.rate - clock.clock_rate[s.station]) / x.sigma_rate);
        normalized.push(wrap(x.phase + TAU * result.reference_frequency[s.band] * delay) / x.sigma_phase);
        assert!(x.sigma_phase < 0.03 && x.sigma_delay < 1.5e-9 && x.detection > 15.0, "{x:?}");
    }
    let (mean, rms) = moments(&normalized);
    assert!(mean.abs() < 0.1 && (0.9..1.1).contains(&rms), "station solutions: mean {mean:.3}, rms {rms:.3}");
    // the clock of Los Alamos turns the phase 1.7 times between two calibrator scans: the rates carry it
    let turns: Vec<f64> = result.series[2].gaps.iter().map(|g| g.turns).collect();
    assert!(turns.iter().all(|t| *t == -2.0 || *t == -1.0) && turns.contains(&-2.0), "{turns:?}");
    for (role, truth) in truth {
        let source = result.source(role).unwrap();
        assert_eq!((source.vis.len(), source.left_out.uncalibrated(), source.info.scans), (24 * 12 * 10 * 2, 0, 24));
        assert_eq!(source.info.calibrator.as_ref().unwrap().name, "CAL");
        let fit = fit(&result, role, 200);
        let boot = fit.bootstrap.unwrap();
        for (k, truth) in truth.iter().enumerate() {
            assert!((fit.offset[k] - truth).abs() < 3.0 * fit.fisher.sigma[k], "{role:?} {:?}", fit.offset);
            assert!((0.6..1.6).contains(&(boot.sigma[k] / fit.fisher.sigma[k])), "{boot:?} {:?}", fit.fisher);
        }
        assert!(fit.fisher.sigma[0] < 0.004 * MAS && fit.fisher.sigma[1] < 0.01 * MAS);
        assert!(!fit.lobes.unwrap().ambiguous && (fit.chi2_reduced - 1.0).abs() < 0.1);
    }
    // the calibrator itself, calibrated, sits at its phase center
    let calibrator = fit(&result, Role::Calibrator, 0);
    assert!(calibrator.offset[0].hypot(calibrator.offset[1]) < 0.003 * MAS && (calibrator.flux - 2.0).abs() < 0.01);

    // 300 realizations: (fitted - true) / sigma, east and north. The sigma is of the fit to the
    // source's own visibilities; the noise of the calibration is not in it, and with a calibrator
    // of 2 Jy against 0.2 Jy of noise it does not have to be
    let trials = 300;
    let errors: Vec<[f64; 4]> = (1..=trials)
        .into_par_iter()
        .map(|seed| {
            let result = realization(seed);
            let of = |(role, truth): (Role, [f64; 2])| {
                let fit = fit(&result, role, 0);
                [0, 1].map(|k| (fit.offset[k] - truth[k]) / fit.fisher.sigma[k])
            };
            let (target, check) = (of(truth[0]), of(truth[1]));
            [target[0], target[1], check[0], check[1]]
        })
        .collect();
    for (column, name) in ["target east", "target north", "check east", "check north"].iter().enumerate() {
        let values: Vec<f64> = errors.iter().map(|e| e[column]).collect();
        let (mean, rms) = moments(&values);
        println!("{name}: (fitted - true) / sigma over {trials} realizations: mean {mean:+.3}, rms {rms:.3}");
        // the rms of 300 unit normal deviates is 1 +- 0.04, their mean 0 +- 0.06
        assert!(mean.abs() < 0.2 && (0.88..1.12).contains(&rms), "{name}: mean {mean:.3}, rms {rms:.3}");
    }
}

/// The offset a set of phase errors [rad] moves a point source by: the least-squares fit of
/// `-2 pi (u l + v m)` to them, `u` and `v` in wavelengths.
fn shift(u: &[f64], v: &[f64], phase: &[f64]) -> [f64; 2] {
    let (mut uu, mut uv, mut vv, mut up, mut vp) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for i in 0..u.len() {
        (uu, uv, vv) = (uu + u[i] * u[i], uv + u[i] * v[i], vv + v[i] * v[i]);
        (up, vp) = (up + u[i] * phase[i], vp + v[i] * phase[i]);
    }
    let det = uu * vv - uv * uv;
    [-(vv * up - uv * vp) / det / TAU, -(uu * vp - uv * up) / det / TAU]
}

/// A zenith delay that is wrong at one station is not the same toward two sources: what is left
/// of it after the calibrator is taken out is the error times the difference of the mapping
/// function between the two, and it moves the target, and the check source, by what geometry
/// predicts. No error bar knows of it.
#[test]
fn a_zenith_delay_error_moves_the_sources_by_what_geometry_predicts() {
    let (array, plan) = (array(), plan());
    let cal = &plan.sources[0];
    // 1.5 cm and 6 cm of path at Mauna Kea, where the sources rise through 20 to 60 deg of elevation
    for (zenith, tolerance) in [(50e-12, 0.05), (200e-12, 0.1)] {
        let errors = StationErrors { zenith_delay: vec![zenith], ..clocks() };
        let mut run = array.nod(&plan);
        run.corrupt(&errors);
        let result = phaseref::calibrate(&data(&run), &options()).unwrap();
        assert_eq!(result.connection().gaps, result.connection().connected);
        let nu = (result.reference_frequency[0] + result.reference_frequency[1]) / 2.0;
        let mut rows = Vec::new();
        for (index, role) in [(1, Role::Target), (2, Role::Check)] {
            // what geometry predicts: the delay left at Mauna Kea is the error times the difference
            // of the mapping function between the source and the calibrator, at each time
            let (mut u, mut v, mut phase, mut joined) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
            let mut left = 0.0f64;
            for row in (0..run.rows()).filter(|r| run.source[*r] == index) {
                let toward_cal = |station: usize, time: f64| {
                    troposphere_mapping(array.elevation(
                        station,
                        cal.ra,
                        cal.dec,
                        plan.sidereal_time + SIDEREAL_RATE * time,
                    ))
                };
                // the same, with the calibrator where the transfer has it: on the line between
                // the two scans of it around this time
                let between = |station: usize| {
                    let time = run.time[row] + 3600.0;
                    let next = result.intervals.iter().position(|i| (i.start + i.stop) / 2.0 > time).unwrap();
                    let at = [next - 1, next].map(|i| (result.intervals[i].start + result.intervals[i].stop) / 2.0);
                    let x = (time - at[0]) / (at[1] - at[0]);
                    (1.0 - x) * toward_cal(station, at[0] - 3600.0) + x * toward_cal(station, at[1] - 3600.0)
                };
                let delay = |station: u16, k: usize, calibrator: &dyn Fn(usize) -> f64| {
                    let station = usize::from(station) - 1;
                    let error = errors.zenith_delay.get(station).copied().unwrap_or(0.0);
                    error * (troposphere_mapping(run.elevation[row][k]) - calibrator(station))
                };
                let (a, b) = run.baseline[row];
                let now = |station: usize| toward_cal(station, run.time[row]);
                let tau = delay(b, 1, &now) - delay(a, 0, &now);
                left = left.max(tau.abs());
                u.push(run.uvw[row][0] * nu);
                v.push(run.uvw[row][1] * nu);
                phase.push(-TAU * nu * tau);
                joined.push(-TAU * nu * (delay(b, 1, &between) - delay(a, 0, &between)));
            }
            let (predicted, with_transfer) = (shift(&u, &v, &phase), shift(&u, &v, &joined));
            let fit = fit(&result, role, 0);
            let truth = plan.sources[index].offset;
            let measured = [fit.offset[0] - truth[0], fit.offset[1] - truth[1]];
            let mas = |x: [f64; 2]| format!("{:+.4} {:+.4}", x[0] / MAS, x[1] / MAS);
            println!(
                "zenith delay {:.0} ps, {role:?}: at most {:.1} ps left; predicted {} mas (calibrator interpolated: \
                 {}), measured {} mas",
                zenith * 1e12,
                left * 1e12,
                mas(predicted),
                mas(with_transfer),
                mas(measured)
            );
            let size = predicted[0].hypot(predicted[1]);
            assert!(size > 0.003 * MAS, "a bias to see: {:.4} mas", size / MAS);
            // the prediction is linear in the phases; the fit is of visibilities, and at 6 cm the
            // phases left are a third of a turn
            let off = |p: [f64; 2]| (measured[0] - p[0]).hypot(measured[1] - p[1]) / size;
            assert!(off(predicted) < tolerance, "{role:?}: off by {:.3} of {:.4} mas", off(predicted), size / MAS);
            assert!(off(with_transfer) < tolerance, "{role:?}: off by {:.3}", off(with_transfer));
            // at 1.5 cm what is left of the difference is the calibrator's mapping function, which
            // the transfer takes on a straight line between two scans
            assert!(zenith > 60e-12 || off(with_transfer) < 0.01, "{role:?}: off by {:.4}", off(with_transfer));
            rows.push((role, truth, size));
        }
        // with noise: the errors of the fit know nothing of the bias; the check source shows it
        run.add_noise(0.5, 7);
        let noisy = phaseref::calibrate(&data(&run), &options()).unwrap();
        for (role, truth, size) in rows {
            let fit = fit(&noisy, role, 0);
            let sigma = fit.fisher.sigma;
            let sigmas = ((fit.offset[0] - truth[0]) / sigma[0]).hypot((fit.offset[1] - truth[1]) / sigma[1]);
            println!(
                "zenith delay {:.0} ps, {role:?}: bias {:.4} mas, {sigmas:.1} sigma (sigma {:.4} {:.4} mas)",
                zenith * 1e12,
                size / MAS,
                sigma[0] / MAS,
                sigma[1] / MAS
            );
            assert!(role == Role::Target || sigmas > 5.0, "{role:?}: {sigmas}");
        }
    }
}

/// A check source that was correlated 18 mas from its position says that the target is not to be
/// trusted. With its position given it says what is left: nothing in a run without errors, and what
/// the troposphere does to it where that is there, as in a run that has it at its phase center.
#[test]
fn a_check_source_counts_from_the_position_given_for_it() {
    let off = [12.0 * MAS, -14.0 * MAS];
    let run = |offset: [f64; 2], zenith: f64| {
        let mut plan = plan();
        plan.sources[2].offset = offset;
        let mut run = array().nod(&plan);
        run.corrupt(&StationErrors { zenith_delay: vec![zenith], ..clocks() });
        run.add_noise(0.1, 7);
        run
    };
    // small angles: at 18 mas the sky is flat to 1e-6 mas
    let check = &plan().sources[2];
    let at = |[east, north]: [f64; 2]| (check.ra + east / check.dec.cos(), check.dec + north);
    let verdict = |run: &Nodded, position: Option<(f64, f64)>| {
        let result = phaseref::calibrate(&data(run), &Options { check_position: position, ..options() }).unwrap();
        let (source, fit) = (result.source(Role::Check).unwrap(), fit(&result, Role::Check, 0));
        let located = result.locate_all(&ImageOptions::default(), &FitOptions { bootstrap: 0, ..Default::default() });
        let because = result.trusts(&located.unwrap())[1].doubts.join("; ");
        (source.miss(&fit).map(|x| x / MAS), source.in_sigmas(&fit).map(f64::abs), because)
    };

    let clean = run(off, 0.0);
    let (miss, sigmas, because) = verdict(&clean, None);
    assert!((miss[0] - 12.0).hypot(miss[1] + 14.0) < 0.05 && sigmas[0] > 100.0, "{miss:?} {sigmas:?}");
    assert!(because.contains("CHECK") && because.contains("--check-position"), "{because}");
    let (miss, sigmas, because) = verdict(&clean, Some(at(off)));
    assert!(miss[0].hypot(miss[1]) < 0.05 && sigmas[0].max(sigmas[1]) < 3.0, "{miss:?} {sigmas:?}");
    assert_eq!(because, "");
    // a position that is itself 0.3 mas wrong
    let (miss, _, because) = verdict(&clean, Some(at([off[0] - 0.3 * MAS, off[1]])));
    assert!((miss[0] - 0.3).hypot(miss[1]) < 0.05 && because.contains("from the position given for it"), "{because}");

    // 6 cm of path too much at Mauna Kea
    let (there, there_sigmas, _) = verdict(&run([0.0; 2], 200e-12), None);
    let (miss, sigmas, because) = verdict(&run(off, 200e-12), Some(at(off)));
    println!("left by the troposphere: {there:?} mas at its phase center, {miss:?} mas from the position given");
    assert!(there_sigmas[0].max(there_sigmas[1]) > 5.0 && sigmas[0].max(sigmas[1]) > 5.0, "{sigmas:?}");
    assert!((miss[0] - there[0]).hypot(miss[1] - there[1]) < 0.05, "{miss:?} {there:?}");
    assert!(because.contains("from the position given for it"), "{because}");

    // a position in degrees for hours, one without a check source, one for a file that is not J2000
    let fails = |data: &Data, opt: Options| phaseref::calibrate(data, &opt).unwrap_err().to_string();
    let given = |ra: f64| Options { check_position: Some((ra, check.dec)), ..options() };
    assert!(fails(&data(&clean), given(check.ra / 15.0)).contains("arcsec from its coordinates in the file"));
    let alone = Options { check: None, ..given(check.ra) };
    assert!(fails(&data(&clean), alone).contains("no check source named"));
    let mut old = data(&clean);
    old.sources.iter_mut().for_each(|s| s.equinox = "B1950".into());
    assert!(fails(&old, given(check.ra)).contains("is taken as J2000"));
}

/// The position is relative to the calibrator's assumed coordinates: a calibrator that is 0.3 mas
/// east and 0.2 mas north of them moves the target by as much the other way.
#[test]
fn the_position_is_relative_to_the_assumed_calibrator() {
    let mut plan = plan();
    plan.sources[0].offset = [0.3 * MAS, 0.2 * MAS];
    let mut run = array().nod(&plan);
    run.corrupt(&clocks());
    let result = phaseref::calibrate(&data(&run), &options()).unwrap();
    for (index, role) in [(1, Role::Target), (2, Role::Check)] {
        let fit = fit(&result, role, 0);
        let moved = [0, 1].map(|k| fit.offset[k] - plan.sources[index].offset[k]);
        println!("{role:?}: moved by {:+.4} {:+.4} mas", moved[0] / MAS, moved[1] / MAS);
        // to the 2 deg between the sources: the baselines are projected a little differently
        assert!((moved[0] + 0.3 * MAS).hypot(moved[1] + 0.2 * MAS) < 0.02 * MAS, "{moved:?}");
    }
    let calibrator = fit(&result, Role::Calibrator, 0);
    assert!(calibrator.offset[0].hypot(calibrator.offset[1]) < 1e-4 * MAS, "it is calibrated on itself");
}

/// A calibrator cycle that the rates can bridge is connected; one too long for their errors is
/// refused by its two scans, and the visibilities in it are left out and counted, not wrapped.
/// The whole run, where it is asked, bridges it from what the other scans say of the rate.
#[test]
fn a_cycle_too_long_for_the_rate_error_is_refused() {
    // 40 minutes on the target between two calibrator scans; the check source keeps its 2 minutes
    let mut plan = Nodding { cycles: 3, ..plan() };
    plan.sources[1].dwell = 2400.0;
    let mut run = array().nod(&plan);
    run.corrupt(&clocks());
    run.add_noise(0.5, 3);
    let two_scans = phaseref::ConnectOptions { whole: false, ..Default::default() };
    let result = phaseref::calibrate(&data(&run), &Options { connect: two_scans, ..options() }).unwrap();
    let connection = result.connection();
    // per station and band: three gaps across the target, three across the check source
    assert_eq!((connection.gaps, connection.not_unique, connection.connected, connection.jumps), (48, 24, 24, 0));
    let long = result.series[2].gaps[0];
    println!(
        "a gap of 2500 s: prediction good to {:.2} rad; of 220 s: {:.2} rad",
        long.sigma, result.series[2].gaps[1].sigma
    );
    assert!(long.sigma > 1.0 && result.series[2].gaps[1].sigma < 0.3);
    let target = result.source(Role::Target).unwrap();
    assert_eq!((target.vis.len(), target.left_out.unconnected), (0, 3 * 240 * 10 * 2));
    assert!(target.info.warnings[0].contains("14400 of 14400 visibilities of TARGET are not calibrated"));
    assert!(image::fit_position(&target.vis, &ImageOptions::default(), &FitOptions::default()).is_err());
    let report = result.report();
    assert_eq!(report["connection"]["not_unique"], 24);
    assert_eq!(report["sources"][1]["left_out"]["unconnected_gap"], 14400);
    // the check source is bracketed by calibrator scans 220 s apart and is calibrated
    let check = result.source(Role::Check).unwrap();
    assert_eq!((check.vis.len(), check.left_out.uncalibrated()), (3 * 12 * 10 * 2, 0));
    // told to take one sigma for enough, more of the long gaps are bridged (right or not: the
    // three sigma are there for that)
    let bold = Options { connect: phaseref::ConnectOptions { sigmas: 1.0, ..two_scans }, ..options() };
    let bridged = phaseref::calibrate(&data(&run), &bold).unwrap().connection();
    assert!(bridged.not_unique < 24 && bridged.connected > 24, "{bridged:?}");

    // the whole run knows more than two scans: the three short gaps of a station give its rate at
    // three times an hour apart, and it is the same to a few degrees over a long gap. The 19
    // turns across each long gap are then the only ones that fit, the target is calibrated, and
    // it is where it was put.
    let whole = phaseref::calibrate(&data(&run), &options()).unwrap();
    let (connection, by_run) = (whole.connection(), whole.whole_run().unwrap());
    println!("{}", by_run.summary());
    assert_eq!((connection.connected, connection.by_run, connection.not_unique, connection.jumps), (48, 24, 0, 0));
    assert_eq!((by_run.tried, by_run.bridged, by_run.cycle), (24, 24, 2500.0));
    let target = whole.source(Role::Target).unwrap();
    assert_eq!((target.vis.len(), target.left_out.unconnected), (3 * 240 * 10 * 2, 0));
    let fit = fit(&whole, Role::Target, 0);
    let off = [0, 1].map(|k| (fit.offset[k] - plan.sources[1].offset[k]) / fit.fisher.sigma[k]);
    println!("the target across gaps of 2500 s: off by {:+.1} and {:+.1} sigma", off[0], off[1]);
    assert!(off[0].hypot(off[1]) < 3.5, "{off:?}");

    // The same calibrated visibilities, with the fitted excursion replaced by a known
    // walk. Increasing its size must increase the position covariance as well.
    let uncertainty = |walk: f64| {
        let mut opt = options();
        opt.connect.stiffness = Some(phaseref::Stiffness { walk: walk.to_radians(), scatter: 0.0 });
        let r = phaseref::calibrate(&data(&run), &opt).unwrap();
        let t = r.source(Role::Target).unwrap();
        assert_eq!(t.vis.len(), target.vis.len());
        t.calibration_error().unwrap()
    };
    let (small, large) = (uncertainty(0.5), uncertainty(5.0));
    assert!(large[0] > small[0] && large[1] > small[1]);
}

/// Calibrator, target, calibrator, check source, calibrator, ... with `scans` scans of the
/// calibrator, whose station delays walk by `wander` ps in the square root of an hour, and those
/// delays: `[station][second]`. The walk is made here, a step a second, and an integration has
/// its mean.
fn short_run(scans: usize, dwell: f64, wander: f64, seed: u64) -> (Nodded, Vec<Vec<f64>>) {
    let mut plan = plan();
    plan.sources[1].dwell = dwell;
    plan.schedule = (0..2 * scans - 1).map(|k| [0, 1, 0, 2][k % 4]).collect();
    let mut run = array().nod(&plan);
    let mut state = seed.wrapping_mul(0x5851_F42D_4C95_7F2D) | 1;
    let mut uniform = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    // the sum of twelve uniform deviates is normal enough
    let mut normal = || (0..12).map(|_| uniform()).sum::<f64>() - 6.0;
    for _ in 0..100 {
        normal();
    }
    let seconds = run.time.last().unwrap().ceil() as usize + 10;
    let clocks = clocks();
    let delay: Vec<Vec<f64>> = (0..STATIONS.len())
        .map(|s| {
            let mut walk = 0.0;
            let mut at = |t: usize| {
                walk += wander * 1e-12 / 60.0 * normal();
                clocks.clock[s] + clocks.clock_rate[s] * t as f64 + walk
            };
            (0..seconds).map(&mut at).collect()
        })
        .collect();
    let per = run.freq.len() * run.channels;
    for row in 0..run.rows() {
        let (from, to) = ((run.time[row] - 5.0) as usize, (run.time[row] + 5.0) as usize);
        let mean = |s: u16| delay[s as usize - 1][from..to].iter().sum::<f64>() / (to - from) as f64;
        let late = mean(run.baseline[row].1) - mean(run.baseline[row].0);
        for k in 0..per {
            let freq = run.frequency(k / run.channels, k % run.channels);
            run.vis[row * per + k] *= Complex::from_polar(1.0, -TAU * freq * late);
        }
    }
    run.add_noise(0.1, seed);
    (run, delay)
}

/// With three scans of the calibrator nothing checks the number of turns across a gap. The rates of
/// a strong calibrator have errors of 4e-15 while a phase that walks by 10 ps in the square root of
/// an hour tilts a scan by 3e-14: 40 minutes on, that is half a turn, and turns that are
/// certain by the errors of the fits are wrong in every third run. Such a gap is not bridged,
/// and one of 140 s is, with the turns of the walk that was put in.
#[test]
fn a_run_too_short_to_check_its_turns_is_bridged_only_where_they_are_certain() {
    use doppio::doppio_fringe::transfer::Link;
    let mut long = 0;
    for (dwell, bridged) in [(2400.0, false), (60.0, true)] {
        for seed in 1..=12 {
            let (run, delay) = short_run(3, dwell, 10.0, seed);
            let result = phaseref::calibrate(&data(&run), &options()).unwrap();
            for (k, series) in result.series.iter().enumerate().filter(|(k, _)| k / 2 != result.reference) {
                assert_eq!(series.points.len(), 3);
                for (gap, pair) in series.gaps.iter().zip(series.points.windows(2)) {
                    let wide = pair[1].time - pair[0].time > 1000.0;
                    long += usize::from(wide);
                    assert!(!wide || gap.link == Link::NotUnique, "{gap:?}");
                    if gap.link != Link::Connected {
                        continue;
                    }
                    let at = |t: f64| {
                        let second = (t - 3600.0) as usize;
                        -TAU * series.freq * (delay[k / 2][second] - delay[result.reference][second])
                    };
                    let off = (pair[1].phase - pair[0].phase) - (at(pair[1].time) - at(pair[0].time));
                    assert!(off.abs() < 1.5, "a wrong turn: {off} rad, seed {seed}");
                }
            }
            let target = result.source(Role::Target).unwrap();
            assert_eq!(target.vis.is_empty(), !bridged);
            if !bridged {
                continue;
            }
            // what was bridged is said not to be checked, in the report as well
            let said = "rests on 3 calibrator scans and could not be checked";
            assert!(result.warnings.iter().any(|w| w.contains(said)), "{:?}", result.warnings);
            let report = result.report();
            assert_eq!(report["connection"]["unchecked"]["calibrator_scans"]["most"], 3);
            assert!(report["warnings"].to_string().contains(said));
        }
    }
    assert_eq!(long, 12 * 8);
}

/// In a gap that two scans of the calibrator bridge the phase walks, and the error there says
/// so. Truth: the walk that was put in, whose standard deviation from the line between the scans is
/// half of what it walks over the gap. On the errors of the fits alone the misses were 10 times
/// their errors.
#[test]
fn the_error_inside_a_gap_of_two_scans_holds_the_walk() {
    let (wander, mut misses, mut errors) = (15.0, Vec::new(), Vec::new());
    for seed in 1..=30 {
        let (run, delay) = short_run(2, 60.0, wander, 100 + seed);
        let result = phaseref::calibrate(&data(&run), &options()).unwrap();
        for (k, series) in result.series.iter().enumerate().filter(|(k, _)| k / 2 != result.reference) {
            let middle = (series.points[0].time + series.points[1].time) / 2.0;
            let value = series.value(middle).unwrap();
            let second = (middle - 3600.0) as usize;
            let truth = -TAU * series.freq * (delay[k / 2][second] - delay[result.reference][second]);
            misses.push(wrap(value.phase - truth) / value.sigma_phase);
            errors.push(value.sigma_phase);
        }
    }
    // two stations walk: sqrt(2) times 15 ps in the square root of an hour, over 140 s, halved
    let expected = TAU * 8.4e9 * wander * 1e-12 * (2.0f64 * 140.0 / 3600.0).sqrt() / 2.0;
    let (rms, typical) = (moments(&misses).1, moments(&errors).1);
    println!("misses {rms:.2} times their errors; error {typical:.3} rad, of the walk {expected:.3}");
    assert!((0.6..1.4).contains(&rms), "{rms}");
    assert!((0.7..1.6).contains(&(typical / expected)), "{typical} {expected}");
}

/// Three alternations of long and short gaps can constrain the turn count without
/// constraining the interpolation. Include uncertainty in the inferred stiffness.
#[test]
fn a_short_wet_run_does_not_take_the_best_stiffness_as_known() {
    use doppio::doppio_fringe::transfer::Link;

    let mut plan = Nodding { cycles: 3, ..plan() };
    plan.sources[1].dwell = 2400.0;
    let mut run = array().nod(&plan);
    let duration = run.time.last().unwrap() + 200.0;
    let wander = Walk::new(STATIONS.len(), duration, 15.0, 3e-12 / 60.0, 106);
    run.corrupt(&StationErrors { wander: Some(wander), ..clocks() });
    run.add_noise(0.5, 6);
    let result = phaseref::calibrate(&data(&run), &options()).unwrap();
    let mut larger = 0;
    for series in &result.series {
        let whole = series.whole.as_ref().unwrap();
        for (k, gap) in series.gaps.iter().enumerate() {
            if gap.link != Link::Connected || whole.gaps[k].is_none() {
                continue;
            }
            let length = series.points[k + 1].time - series.points[k].time;
            if length > 2400. && whole.rates == 1.0 {
                let walk = whole.stiffness.walk * (length / whole.cycle).powf(1.5);
                let best = (walk / 2.).hypot(whole.stiffness.scatter / 2f64.sqrt());
                let uncertainty = series.between(k, 0.5);
                assert!(uncertainty >= best - 1e-12);
                larger += usize::from(uncertainty > 1.5 * best);
            }
        }
    }
    assert!(larger > 0);
}

/// A calibrator weak enough that two scans rarely decide the gap between them (its rates predict
/// the phase 220 s on to 50 deg), over 40 realizations of the noise. Two scans bridge a third
/// of the gaps and the target keeps a third of its visibilities; the whole run bridges all of
/// them, every one with the turns of the clocks the run was made with. The target's position is
/// then within its errors of where it was put, and those errors are half of what they were.
#[test]
fn the_whole_run_gives_the_target_its_visibilities_back() {
    use doppio::doppio_fringe::transfer::Link;
    use rayon::prelude::*;
    let mut clean = array().nod(&plan());
    clean.corrupt(&clocks());
    let rates = clocks().clock_rate;
    let truth = plan().sources[1].offset;
    let two_scans = phaseref::ConnectOptions { whole: false, ..Default::default() };
    // per realization: gaps; bridged by two scans, by the run, wrongly; visibilities and errors
    // of the target with two scans and with the run; how far it is off, in its errors
    let realization = |seed: u64| {
        let mut run = clean.clone();
        run.add_noise(3.0, seed);
        let two = phaseref::calibrate(&data(&run), &Options { connect: two_scans, ..options() }).unwrap();
        let whole = phaseref::calibrate(&data(&run), &options()).unwrap();
        let n_band = whole.groups.len();
        let mut wrong = 0;
        for (k, series) in whole.series.iter().enumerate().filter(|(k, _)| k / n_band != whole.reference) {
            let rate = rates[k / n_band] - rates[whole.reference];
            for (g, pair) in
                series.points.windows(2).enumerate().filter(|(g, _)| series.gaps[*g].link == Link::Connected)
            {
                let expected = -TAU * series.freq * rate * (pair[1].time - pair[0].time);
                wrong += usize::from((pair[1].phase - pair[0].phase - expected).abs() > 1.5);
                assert!(two.series[k].gaps[g].link != Link::Connected || two.series[k].gaps[g] == series.gaps[g]);
            }
        }
        let of = |result: &PhaseRef| {
            let fit = fit(result, Role::Target, 0);
            let off = [0, 1].map(|k| (fit.offset[k] - truth[k]) / fit.fisher.sigma[k]);
            (result.source(Role::Target).unwrap().vis.len(), fit.fisher.sigma, off)
        };
        let (c2, c) = (two.connection(), whole.connection());
        ([c.gaps, c2.connected, c.connected, wrong], of(&two), of(&whole))
    };
    let runs: Vec<_> = (0..40u64).into_par_iter().map(realization).collect();
    let total = |k: usize| runs.iter().map(|r| r.0[k]).sum::<usize>();
    let (gaps, by_two, by_run, wrong) = (total(0), total(1), total(2), total(3));
    let vis = |whole: bool| runs.iter().map(|r| if whole { r.2.0 } else { r.1.0 }).sum::<usize>();
    let gain: Vec<[f64; 2]> = runs.iter().map(|r| [0, 1].map(|k| r.1.1[k] / r.2.1[k])).collect();
    let (east, north) = (
        moments(&gain.iter().map(|g| g[0]).collect::<Vec<_>>()).0,
        moments(&gain.iter().map(|g| g[1]).collect::<Vec<_>>()).0,
    );
    let z: Vec<f64> = runs.iter().flat_map(|r| r.2.2).collect();
    println!(
        "{gaps} gaps: {by_two} bridged by two scans, {by_run} with the whole run, {wrong} wrong; target visibilities \
         {} and {}; its errors fall by {east:.2} (east) and {north:.2} (north); off by {:.2} of them rms",
        vis(false),
        vis(true),
        moments(&z).1
    );
    assert!(by_two * 2 < gaps && by_run * 100 >= gaps * 99 && wrong == 0, "{gaps} {by_two} {by_run} {wrong}");
    assert!(vis(false) * 2 < vis(true) && east > 1.5 && north > 1.5, "{east} {north}");
    assert!(moments(&z).1 < 1.4, "{}", moments(&z).1);
}

/// The errors of the fits hold the noise of the scans, not what the atmosphere does between them:
/// that is in how far the phases miss their predictions across the gaps. With clocks alone the
/// misses are what the errors say; under a troposphere that wanders they are many times that, and
/// where they reach a third of a turn in the rule's three sigma the run says that the turns are
/// not safe. The scatter of the rates exposes even the milder walk before its phase misses
/// reach the warning threshold. Both walks reopen pairs that looked safe by the fits alone.
#[test]
fn the_misses_across_the_gaps_show_what_the_fits_do_not_know() {
    let mut calm = array().nod(&plan());
    calm.corrupt(&clocks());
    calm.add_noise(0.2, 1);
    let result = phaseref::calibrate(&data(&calm), &options()).unwrap();
    let (rms, ratio, _) = result.misses().unwrap();
    println!("clocks alone: misses of {:.1} deg rms, {ratio:.2} times their errors", rms.to_degrees());
    assert!((0.8..1.25).contains(&ratio) && rms.to_degrees() < 15.0 && result.warnings.is_empty());

    for (wander, warned) in [(20e-12, false), (120e-12, true)] {
        let mut wet = array().nod(&plan());
        let walk = Walk::new(STATIONS.len(), 2.5 * 3600.0, 30.0, wander / 60.0, 17);
        wet.corrupt(&StationErrors { wander: Some(walk), ..clocks() });
        wet.add_noise(0.2, 1);
        let result = phaseref::calibrate(&data(&wet), &options()).unwrap();
        let (rms, ratio, _) = result.misses().unwrap();
        let c = result.connection();
        println!(
            "a zenith delay that wanders {:.0} ps in an hour: misses of {:.1} deg rms, {ratio:.1} times their errors; \
             {} of {} gaps bridged, {} jumps",
            wander * 1e12,
            rms.to_degrees(),
            c.connected,
            c.gaps,
            c.jumps
        );
        assert!(ratio > 3.0, "{ratio}");
        assert_eq!(result.warnings.iter().any(|w| w.contains("miss what the rates predict")), warned, "{rms}");
        let rates = "the rates of the calibrator's scans miss by more than their errors allow";
        assert!(result.warnings.iter().any(|w| w.contains(rates) && w.contains("were opened again")));
        assert!(result.series.iter().any(|s| s.rate_scatter().is_some_and(|x| x >= 3.0)));
        let report = result.report();
        assert!(report["warnings"].to_string().contains("wrong by a turn per cycle"));
        assert_eq!(report["warnings"].as_array().unwrap().len(), 2 + usize::from(warned));
        let whole = result.whole_run();
        assert!(whole.is_some_and(|w| w.rates_are_beyond_their_errors() && w.reopened > 0), "{whole:?}");
    }
}

/// A spacecraft carrier is a line in one channel, not at the middle of its band: the solution is
/// evaluated at the frequency of the line. With clocks tens of ns off, the middle of the band is
/// more than a radian away.
#[test]
fn the_solution_is_applied_at_the_frequency_of_a_line() {
    let mut plan = plan();
    plan.sources[1].line = Some((13, 14));
    let mut run = array().nod(&plan);
    run.corrupt(&clocks());
    let opt = Options { target_channels: Some((13, 14)), ..options() };
    let result = phaseref::calibrate(&data(&run), &opt).unwrap();
    let target = result.source(Role::Target).unwrap();
    // the band of the output is the channel of the line
    assert_eq!((target.bands[0].freq, target.bands[1].freq, target.bands[0].ch_width), (8.413e9, 8.463e9, 1e6));
    let truth = plan.sources[1].offset;
    let (mut worst, mut at_center) = (0.0f64, 0.0f64);
    for i in 0..target.vis.len() {
        let vis = &target.vis;
        let expected = Complex::from_polar(0.2, -TAU * (vis.u[i] * truth[0] + vis.v[i] * truth[1]));
        worst = worst.max((vis.vis[i] - expected).norm() / 0.2);
        // what applying the solution at the middle of the band would leave: 2 pi (nu_line - nu_ref) tau
        let band = usize::from(vis.band[i]);
        let delay =
            |station: u16| result.series[(usize::from(station) - 1) * 2 + band].value(vis.time[i]).unwrap().delay;
        let offset = target.bands[band].freq - result.reference_frequency[band];
        at_center = at_center.max((TAU * offset * (delay(vis.baseline[i].1) - delay(vis.baseline[i].0))).abs());
    }
    println!(
        "line 5.5 MHz from the middle of the band: calibrated to {worst:.1e} of its amplitude; at the middle {at_center:.2} rad off"
    );
    assert!(worst < 1e-3, "{worst}");
    assert!(at_center > 2.0, "{at_center}");
    // (data this exact, single precision apart, are also what the fit must stop on: its steps
    // become too small to change a parameter before they are small against its formal errors)
    let line = fit(&result, Role::Target, 0);
    assert!((line.offset[0] - truth[0]).hypot(line.offset[1] - truth[1]) < 1e-4 * MAS, "{:?}", line.offset);
    assert!((line.flux - 0.2).abs() < 1e-6);
    let outside = Options { target_channels: Some((13, 17)), ..options() };
    assert!(matches!(phaseref::calibrate(&data(&run), &outside), Err(doppio::doppio_core::Error::OutOfRange { .. })));
}

/// One sign for everything: the baseline of the simulator is the negative of the delay model's
/// (`doppio_model::uvw`, station 2 minus station 1), a source moved east by `l` has the phase
/// `-2 pi nu u l`, and a station that is late has a positive delay in the solutions.
#[test]
fn signs_tie_to_the_delay_model() {
    let (array, plan) = (array(), plan());
    let mut run = array.nod(&plan);
    for row in [0, 37, 4000, run.rows() - 1] {
        let (a, b) = (usize::from(run.baseline[row].0) - 1, usize::from(run.baseline[row].1) - 1);
        // the stations in the celestial frame: the Earth turned by the sidereal time
        let (sin, cos) = (plan.sidereal_time + SIDEREAL_RATE * run.time[row]).sin_cos();
        let celestial = |p: [f64; 3]| Vec3::new(p[0] * cos - p[1] * sin, p[0] * sin + p[1] * cos, p[2]);
        let source = &plan.sources[run.source[row]];
        let toward = Vec3::from_lon_lat(source.ra, source.dec);
        let model = doppio::doppio_model::uvw::uvw(celestial(array.stations[b]) - celestial(array.stations[a]), toward);
        for (k, expected) in [model.x, model.y, model.z].into_iter().enumerate() {
            let simulated = run.uvw[row][k] * 299_792_458.0;
            assert!((simulated + expected).abs() < 1e-6, "row {row}: {simulated} and {expected}");
        }
        // (so the geometric delay of station 2 minus station 1, -w / c of the model, is +w of the
        // simulator); and the elevations the errors are mapped with are those of the array
        let elevations = [a, b]
            .map(|s| array.elevation(s, source.ra, source.dec, plan.sidereal_time + SIDEREAL_RATE * run.time[row]));
        assert!(
            (elevations[0] - run.elevation[row][0]).abs() < 1e-12
                && (elevations[1] - run.elevation[row][1]).abs() < 1e-12
        );
    }
    // Los Alamos 20 ns late: the phase of Mauna Kea to Los Alamos falls with the frequency ...
    run.corrupt(&StationErrors { clock: vec![0.0, 20e-9], ..Default::default() });
    let spectrum = run.spectrum(0, 0);
    assert_eq!(run.baseline[0], (1, 2));
    let slope = (spectrum[15] * spectrum[0].conj()).arg() / 15e6;
    assert!((slope + TAU * 20e-9).abs() < 1e-12, "{slope:e}");
    // ... and its delay in the solutions is +20 ns
    let result = phaseref::calibrate(&data(&run), &options()).unwrap();
    for s in result.solutions.iter().filter(|s| s.station == 1) {
        let x = s.outcome.solved().unwrap();
        assert!((x.delay - 20e-9).abs() < 1e-13 && x.rate.abs() < 1e-17, "{x:?}");
        assert!(wrap(x.phase + TAU * result.reference_frequency[s.band] * 20e-9).abs() < 1e-5, "{x:?}");
    }
}

/// A phase slip between two calibrator scans is a jump the rates do not explain, and a station
/// without fringes has no solutions: both are counted and what they touch is left out.
#[test]
fn slips_and_dead_stations_are_flagged() {
    let mut run = array().nod(&plan());
    // St. Croix slips by 0.4 of a turn in the middle of the fifth scan of the target
    let slip = run.time[(0..run.rows()).filter(|r| run.source[*r] == 1 && run.scan[*r] == 17).nth(60).unwrap()];
    run.corrupt(&StationErrors { slips: vec![(2, slip, 0.4)], ..clocks() });
    // Fort Davis records noise
    let per_row = run.vis.len() / run.rows();
    for row in (0..run.rows()).filter(|r| run.baseline[*r].1 == 5) {
        run.vis[row * per_row..(row + 1) * per_row].fill(Complex::new(0.0, 0.0));
    }
    run.add_noise(0.5, 11);
    let result = phaseref::calibrate(&data(&run), &options()).unwrap();
    assert_eq!(result.outcomes(), [49 * 2 * 3, 49 * 2, 0, 0]);
    let connection = result.connection();
    assert_eq!((connection.jumps, connection.not_unique, connection.connected), (2, 0, 48 * 2 * 3 - 2));
    let jump =
        result.series[2 * 2].gaps.iter().find(|g| g.link == doppio::doppio_fringe::transfer::Link::Jump).unwrap();
    assert!((jump.remainder.abs() - 0.4 * TAU).abs() < 0.2, "{jump:?}");
    let target = result.source(Role::Target).unwrap();
    // left out: every visibility of Fort Davis, and those of St. Croix in the scan of the slip
    // (the one baseline that is both counts as St. Croix's)
    assert_eq!(target.left_out.unsolved, 24 * 12 * 4 * 2 - 12 * 2);
    assert_eq!(target.left_out.unconnected, 12 * 4 * 2);
    assert_eq!(target.vis.len(), 24 * 12 * 6 * 2 - 12 * 3 * 2);
    assert_eq!(target.info.antennas, ["MK", "LA", "SC", "BR"]);
    let truth = plan().sources[1].offset;
    let fit = fit(&result, Role::Target, 0);
    for (k, truth) in truth.iter().enumerate() {
        assert!((fit.offset[k] - truth).abs() < 4.0 * fit.fisher.sigma[k], "{:?} {:?}", fit.offset, fit.fisher.sigma);
    }
    let table = result.solutions_json();
    let weak = table["solutions"].as_array().unwrap().iter().filter(|s| s["status"] == "weak").count();
    assert_eq!((weak, table["reference_station"].as_str()), (98, Some("MK")));
    let jumps = table["gaps"].as_array().unwrap().iter().filter(|g| g["link"] == "jump").count();
    assert_eq!(jumps, 2);
}

/// The two hands of a correlator's file have their own phase at every station until they are
/// aligned. Each hand alone is calibrated; their mean is not the visibility of a point, and the
/// calibrated target loses flux on the baselines where the hands are more than a quarter turn
/// apart. So one hand is read where nothing is asked for, and the mean only where it is.
#[test]
fn hands_that_are_not_aligned_are_not_averaged() {
    let mut run = array().nod(&Nodding { cycles: 8, ..plan() });
    run.corrupt(&clocks());
    run.add_noise(0.2, 3);
    let (mut tables, rr) = phaseref::synthetic_idi(&run, &STATIONS, start());
    // LL: the same sky, every station with its own phase against RR
    let turned = [0.0, 2.0, 4.0, 1.0, 3.0];
    let mut ll = rr.clone();
    ll.stokes = -2;
    let per_row = ll.n_band * ll.n_chan;
    for (row, (a, b)) in ll.baseline.clone().into_iter().enumerate() {
        let turn = Complex::from_polar(1.0, turned[b as usize - 1] - turned[a as usize - 1]);
        for c in &mut ll.data[row * per_row..(row + 1) * per_row] {
            let v = Complex::new(f64::from(c[0]), f64::from(c[1])) * turn;
            *c = [v.re as f32, v.im as f32];
        }
    }
    tables.stokes = vec![-1, -2];
    let input = InputFile { path: "memory".into(), sha256: String::new() };
    let truth = plan().sources[1].offset;
    let mut fluxes = Vec::new();
    for (hands, polarization) in [
        (vec![rr.clone()], Polarization::Product(-1)),
        (vec![ll.clone()], Polarization::Product(-2)),
        (vec![rr, ll], Polarization::I),
    ] {
        let data = Data::from_idi(&tables, &hands, polarization, &[0, 1], input.clone()).unwrap();
        if polarization == Polarization::I {
            // the mean of the hands is neither hand: with the bands fitted together, where the feed
            // rotation is taken out, it is refused
            let bands = Options { combine: phaseref::Combine::Bands, ..options() };
            let why = phaseref::calibrate(&data, &bands).unwrap_err().to_string();
            assert!(why.contains("is neither"), "{why}");
        }
        let result = phaseref::calibrate(&data, &options()).unwrap();
        let target = result.source(Role::Target).unwrap();
        let fit = image::fit_position(&target.vis, &ImageOptions::default(), &FitOptions::default());
        match fit {
            Ok(fit) => {
                let off = [0, 1].map(|k| (fit.offset[k] - truth[k]) / fit.fisher.sigma[k]);
                println!(
                    "{}: flux {:.3} Jy, off by {:+.1} and {:+.1} sigma, {:?}",
                    polarization.name(),
                    fit.flux,
                    off[0],
                    off[1],
                    result.outcomes()
                );
                fluxes.push((fit.flux, off[0].hypot(off[1])));
            }
            Err(e) => {
                println!("{}: {e}", polarization.name());
                fluxes.push((0.0, f64::INFINITY));
            }
        }
    }
    assert!(fluxes[..2].iter().all(|(flux, off)| (flux - 0.2).abs() < 0.01 && *off < 4.0), "{fluxes:?}");
    assert!(fluxes[2].0 < 0.15, "{fluxes:?}");
}

/// The weights of the calibrator rows of `station` (from 0) for which `flag` says so, set to
/// zero: `flag` takes the scan and the index of the integration in it.
fn flag_calibrator(vis: &mut idi::Visibilities, run: &Nodded, station: usize, flag: &dyn Fn(u32, usize) -> bool) {
    let mut first: std::collections::BTreeMap<u32, f64> = std::collections::BTreeMap::new();
    for row in 0..run.rows() {
        let t = first.entry(run.scan[row]).or_insert(run.time[row]);
        *t = t.min(run.time[row]);
    }
    for row in (0..run.rows()).filter(|r| run.source[*r] == 0) {
        let on = usize::from(run.baseline[row].0) == station + 1 || usize::from(run.baseline[row].1) == station + 1;
        let index = ((run.time[row] - first[&run.scan[row]]) / run.integration).round() as usize;
        if on && flag(run.scan[row], index) {
            vis.weight[row * vis.n_band..(row + 1) * vis.n_band].fill(0.0);
        }
    }
}

/// A big dish that comes on source for the last 6 s of every 60 s on the calibrator: a detection
/// on all of its baselines that determines no rate. The solutions of the other stations are what
/// they are without it (620 of 5871 were off by 6 sigma when the fit started along the strongest
/// detections), no fit fails, and the dish itself, whose rate over 6 s does not count the turns
/// to the next scan, is left out of the target instead of being guessed.
#[test]
fn a_station_late_on_the_calibrator_spoils_no_other() {
    let nodding = Nodding { cycles: 12, integration: 2.0, ..plan() };
    let mut clean = array().nod(&nodding);
    let errors = clocks();
    clean.corrupt(&errors);
    // Brewster with 4 times the gain
    let per = clean.freq.len() * clean.channels;
    for row in (0..clean.rows()).filter(|r| clean.baseline[*r].0 == 4 || clean.baseline[*r].1 == 4) {
        clean.vis[row * per..(row + 1) * per].iter_mut().for_each(|v| *v *= 4.0);
    }
    let (mut wrong, mut solved, mut refused, mut gaps) = (0, 0, 0, 0);
    for seed in 0..6 {
        let mut run = clean.clone();
        // a calibrator of 2 Jy at a signal to noise of 20 on a baseline in a scan and a band
        run.add_noise(2.0 * (30.0f64 * 16.0).sqrt() / 20.0, seed + 1);
        let (tables, mut vis) = phaseref::synthetic_idi(&run, &STATIONS, start());
        flag_calibrator(&mut vis, &run, 3, &|_, index| index < 27);
        let input = InputFile { path: "synthetic".into(), sha256: String::new() };
        let data = Data::from_idi(&tables, &[vis], Polarization::Product(-1), &[0, 1], input).unwrap();
        let result = phaseref::calibrate(&data, &Options { reference: Some("MK".into()), ..options() }).unwrap();
        assert!(result.failed.is_empty(), "{:?}", result.failed);
        for s in result.solutions.iter().filter(|s| s.station != 0 && s.station != 3) {
            let x = s.outcome.solved().unwrap_or_else(|| panic!("{s:?}"));
            solved += 1;
            if ((x.rate - errors.clock_rate[s.station]) / x.sigma_rate).abs() > 6.0 {
                wrong += 1;
            }
        }
        for (k, series) in result.series.iter().enumerate().filter(|(k, _)| k / 2 != 0 && k / 2 != 3) {
            gaps += series.gaps.len();
            refused +=
                series.gaps.iter().filter(|g| g.link != doppio::doppio_fringe::transfer::Link::Connected).count();
            assert!(k / 2 < 5);
        }
    }
    println!("{solved} solutions of the three full stations, {wrong} off by 6 sigma; {refused} of {gaps} gaps refused");
    assert_eq!((solved, wrong), (6 * 25 * 2 * 3, 0));
    assert!(refused * 50 <= gaps, "{refused} of {gaps}");
}

/// The station with the most visibilities is not the reference where it is the one that fails.
/// Mauna Kea sweeps across the calibrator in every third scan (fringes in two bursts, which no
/// rate fits alone): asked for as the reference it takes every station with it in those scans;
/// left to choose, the run hangs the others on a station that is solid, says so, and loses
/// Mauna Kea alone.
#[test]
fn the_reference_is_a_station_that_is_solid() {
    let mut run = array().nod(&Nodding { cycles: 12, integration: 2.0, ..plan() });
    run.corrupt(&clocks());
    run.add_noise(1.0, 3);
    let (tables, mut vis) = phaseref::synthetic_idi(&run, &STATIONS, start());
    flag_calibrator(&mut vis, &run, 0, &|scan, index| scan.is_multiple_of(6) && (4..26).contains(&index));
    let input = || InputFile { path: "synthetic".into(), sha256: String::new() };
    let swept = Data::from_idi(&tables, &[vis], Polarization::Product(-1), &[0, 1], input()).unwrap();
    let forced = phaseref::calibrate(&swept, &Options { reference: Some("MK".into()), ..options() }).unwrap();
    let chosen = phaseref::calibrate(&swept, &options()).unwrap();
    println!(
        "MK: {:?} {:?}; chosen {}: {:?} {:?}",
        forced.outcomes(),
        forced.unsure(),
        chosen.stations[chosen.reference],
        chosen.outcomes(),
        chosen.unsure()
    );
    // 9 of the 25 calibrator scans are swept: with Mauna Kea as the reference nothing is solved in them
    let reference = Why::ALL.iter().position(|w| *w == Why::Reference).unwrap();
    assert_eq!(forced.unsure()[reference], 9 * 2 * 4);
    assert_eq!((forced.outcomes()[0], forced.reference), ((25 - 9) * 2 * 4, 0));
    assert_ne!(chosen.reference, 0);
    assert_eq!((chosen.outcomes()[0], chosen.unsure()[0]), (25 * 2 * 4 - 9 * 2, 9 * 2));
    assert!(chosen.notes.iter().any(|n| n.contains("reference station") && n.contains("MK")), "{:?}", chosen.notes);
    assert!(forced.notes.is_empty());
    // and the target is where it is
    let truth = plan().sources[1].offset;
    let found = fit(&chosen, Role::Target, 0);
    let off =
        [(found.offset[0] - truth[0]) / found.fisher.sigma[0], (found.offset[1] - truth[1]) / found.fisher.sigma[1]];
    assert!(off.iter().all(|z| z.abs() < 4.0), "{off:?}");

    // Mauna Kea off the source in those scans (noise on its baselines, the others as before):
    // against it the others are detected and have no solution, which the report says in those
    // words; left to choose, the run takes a station that has them
    let mut off_source = array().nod(&Nodding { cycles: 12, integration: 2.0, ..plan() });
    off_source.corrupt(&clocks());
    let per = off_source.freq.len() * off_source.channels;
    for row in (0..off_source.rows()).filter(|r| off_source.source[*r] == 0 && off_source.scan[*r].is_multiple_of(6)) {
        if off_source.baseline[row].0 == 1 || off_source.baseline[row].1 == 1 {
            off_source.vis[row * per..(row + 1) * per].fill(Complex::new(0.0, 0.0));
        }
    }
    off_source.add_noise(1.0, 3);
    let forced =
        phaseref::calibrate(&data(&off_source), &Options { reference: Some("MK".into()), ..options() }).unwrap();
    let chosen = phaseref::calibrate(&data(&off_source), &options()).unwrap();
    let untied = Why::ALL.iter().position(|w| *w == Why::Untied).unwrap();
    println!(
        "off source, MK: {:?} {:?}; chosen: {:?} {:?}",
        forced.outcomes(),
        forced.unsure(),
        chosen.outcomes(),
        chosen.unsure()
    );
    assert_eq!((forced.outcomes()[0], forced.unsure()[untied]), ((25 - 9) * 2 * 4, 9 * 2 * 4));
    assert_ne!(chosen.reference, 0);
    assert_eq!(chosen.outcomes(), [25 * 2 * 4 - 9 * 2, 9 * 2, 0, 0]);
}

/// Two sources observed at once (a target in the beam of its calibrator, or two parts of the
/// array) have scans that overlap: each source is cut into scans on its own. Cut by the change
/// of source, every integration was a scan, every fit failed for want of a second integration,
/// and the bootstrap of a position drew from integrations.
#[test]
fn sources_observed_at_once_keep_their_scans() {
    let mut run = array().nod(&Nodding { cycles: 6, ..plan() });
    run.corrupt(&clocks());
    run.add_noise(0.5, 2);
    let (tables, vis) = phaseref::synthetic_idi(&run, &STATIONS, start());
    // every calibrator row again as a row of the target at the same time
    let mut both = vis.clone();
    let per = vis.n_band * vis.n_chan;
    for row in (0..vis.rows()).filter(|r| vis.source[*r] == 1) {
        both.time.push(vis.time[row]);
        both.baseline.push(vis.baseline[row]);
        both.source.push(2);
        both.inttim.push(vis.inttim[row]);
        both.uvw.push(vis.uvw[row]);
        both.weight.extend_from_slice(&vis.weight[row * vis.n_band..(row + 1) * vis.n_band]);
        both.data.extend_from_slice(&vis.data[row * per..(row + 1) * per]);
    }
    let input = InputFile { path: "synthetic".into(), sha256: String::new() };
    let data = Data::from_idi(&tables, &[both], Polarization::Product(-1), &[0, 1], input).unwrap();
    let scan = data.scans(None);
    let scans_of = |id: i32| {
        let mut of: Vec<u32> = (0..data.rows()).filter(|r| data.source[*r] == id).map(|r| scan[r]).collect();
        of.sort_unstable();
        of.dedup();
        of
    };
    // 13 calibrator scans and 6 of the check source, as without the copy. The target is now on
    // from a calibrator scan through its own to the next calibrator scan (the slews are shorter
    // than the gap that ends a scan), and off while the array is on the check source: 7 scans
    assert_eq!((scans_of(1).len(), scans_of(2).len(), scans_of(3).len()), (13, 7, 6));
    assert!(scans_of(1).iter().all(|s| !scans_of(2).contains(s)));
    let result = phaseref::calibrate(&data, &Options::new("CAL", "TARGET")).unwrap();
    assert_eq!((result.intervals.len(), result.failed.len()), (13, 0));
    assert_eq!(result.outcomes(), [13 * 2 * 4, 0, 0, 0]);
    assert_eq!(result.source(Role::Target).unwrap().info.scans, 7);
}

/// The direction of the baseline projections is checked against the station coordinates of the
/// file, in `doppio phaseref` and in `doppio image` and `doppio position`: a file that counts
/// its baselines the other way round is turned and gives the same positions, with a warning;
/// one without coordinates is taken as FITS-IDI has it, and the warning says that it could not
/// be checked.
#[test]
fn projections_that_run_the_other_way_are_turned() {
    let scratch = Scratch::new("direction");
    let mut run = array().nod(&Nodding { cycles: 6, ..plan() });
    run.corrupt(&clocks());
    run.add_noise(0.5, 4);
    let (tables, vis) = phaseref::synthetic_idi(&run, &STATIONS, start());
    assert_eq!(image::projections(&tables, &vis), Some(true));
    let mut mirrored = vis.clone();
    mirrored.uvw.iter_mut().for_each(|u| *u = u.map(|x| -x));
    assert_eq!(image::projections(&tables, &mirrored), Some(false));
    let mut bare = tables.clone();
    bare.antennas.iter_mut().for_each(|a| a.xyz = [0.0; 3]);
    assert_eq!(image::projections(&bare, &vis), None);
    // stations somewhere else on the Earth agree with nothing
    let mut moved = tables.clone();
    moved.antennas.iter_mut().for_each(|a| a.xyz = [a.xyz[2], a.xyz[0], a.xyz[1]]);
    assert_eq!(image::projections(&moved, &vis), None);

    let input = || InputFile { path: "synthetic".into(), sha256: String::new() };
    let read = |tables: &idi::Idi, vis: &idi::Visibilities| {
        Data::from_idi(tables, std::slice::from_ref(vis), Polarization::Product(-1), &[0, 1], input()).unwrap()
    };
    let (straight, turned, unchecked) = (read(&tables, &vis), read(&tables, &mirrored), read(&bare, &vis));
    assert!(straight.warnings.is_empty(), "{:?}", straight.warnings);
    assert!(turned.warnings.len() == 1 && turned.warnings[0].contains("turned around"), "{:?}", turned.warnings);
    assert!(unchecked.warnings.len() == 1 && unchecked.warnings[0].contains("could not be checked"));
    assert_eq!((&turned.uvw, &unchecked.uvw), (&straight.uvw, &straight.uvw));
    let result = phaseref::calibrate(&turned, &options()).unwrap();
    assert!(result.warnings.iter().any(|w| w.contains("turned around")));
    let truth = plan().sources[1].offset;
    let found = fit(&result, Role::Target, 0);
    assert!((found.offset[0] - truth[0]).hypot(found.offset[1] - truth[1]) < 0.05 * MAS, "{:?}", found.offset);

    // `doppio image` and `doppio position` on the files: the calibrator with a clean clock is a
    // source at its phase center whichever way; the check is in what they say
    for (name, tables, vis, said) in [
        ("straight", &tables, &vis, None),
        ("mirrored", &tables, &mirrored, Some("turned around")),
        ("bare", &bare, &vis, Some("could not be checked")),
    ] {
        let path = scratch.0.join(format!("{name}.fits"));
        std::fs::write(&path, idi::write(tables, vis)).unwrap();
        let select = image::Selection {
            source: Some("TARGET".into()),
            polarization: Polarization::Product(-1),
            bands: vec![],
            scan_gap: None,
        };
        let (set, info) = image::read_visibilities(&path, &select).unwrap();
        match said {
            Some(said) => assert!(info.warnings.iter().any(|w| w.contains(said)), "{name}: {:?}", info.warnings),
            None => assert!(info.warnings.iter().all(|w| !w.contains("projections")), "{:?}", info.warnings),
        }
        // the projections that reach the image are the same in all three
        let (first, _) = image::read_visibilities(scratch.0.join("straight.fits"), &select).unwrap();
        assert_eq!((set.u.len(), set.u[0], set.v[7]), (first.u.len(), first.u[0], first.v[7]), "{name}");
    }
}

/// From a file and to files: a FITS-IDI file and a multi-source UVFITS file of the same run give
/// the same calibration, and the target comes back from its UVFITS file with its calibrator.
#[test]
fn files_in_and_out() {
    let scratch = Scratch::new("files");
    let mut run = array().nod(&Nodding { cycles: 8, ..plan() });
    run.corrupt(&clocks());
    run.add_noise(0.5, 5);
    let (tables, vis) = phaseref::synthetic_idi(&run, &STATIONS, start());
    let path = scratch.0.join("run.fits");
    std::fs::write(&path, idi::write(&tables, &vis)).unwrap();
    let result = phaseref::phaseref(&path, &options()).unwrap();
    let memory = phaseref::calibrate(&data(&run), &options()).unwrap();
    assert_eq!((result.format, result.polarization), ("FITS-IDI", Polarization::Product(-1)));
    assert_eq!(result.input.sha256.len(), 64);
    // the same solutions: delays to a hundredth of their errors (the file is single precision)
    let delays = |r: &PhaseRef| -> Vec<(f64, f64)> {
        r.solutions.iter().filter_map(|s| s.outcome.solved().map(|x| (x.delay, x.sigma_delay))).collect()
    };
    let same = |a: &PhaseRef, b: &PhaseRef, within: f64| {
        let (a, b) = (delays(a), delays(b));
        let worst = a.iter().zip(&b).map(|(a, b)| (a.0 - b.0).abs() / a.1).fold(0.0, f64::max);
        println!("{} and {} solutions, worst difference of delays {worst:.2e} sigma", a.len(), b.len());
        a.len() == b.len() && a.len() > 50 && worst < within
    };
    assert!(same(&result, &memory, 0.01));
    let (from_file, from_memory) = (fit(&result, Role::Target, 0), fit(&memory, Role::Target, 0));
    assert!(
        (from_file.offset[0] - from_memory.offset[0]).hypot(from_file.offset[1] - from_memory.offset[1]) < 1e-6 * MAS
    );

    // the calibrated target as a UVFITS file, through the reader of `doppio position`
    let target = result.source(Role::Target).unwrap();
    let out = scratch.0.join("TARGET.uvf");
    std::fs::write(&out, doppio::doppio_io::uvfits::write(&target.uvfits(&result.antennas()))).unwrap();
    let (read, info) = image::read_visibilities(&out, &image::Selection::default()).unwrap();
    assert_eq!(
        (read.len(), info.scans, info.source.as_str(), info.frame.as_str()),
        (target.vis.len(), 8, "TARGET", "J2000")
    );
    let calibrator = info.calibrator.clone().unwrap();
    assert_eq!((calibrator.name.as_str(), calibrator.equinox.as_str()), ("CAL", "J2000"));
    assert!((calibrator.ra - 150f64.to_radians()).abs() < 1e-12 && (info.dec - 32f64.to_radians()).abs() < 1e-12);
    assert_eq!(info.antennas, STATIONS);
    let reread =
        image::fit_position(&read, &ImageOptions::default(), &FitOptions { bootstrap: 0, ..Default::default() })
            .unwrap();
    assert!((reread.offset[0] - from_file.offset[0]).hypot(reread.offset[1] - from_file.offset[1]) < 2e-4 * MAS);
    let (dirty, located) = image::locate(&read, &ImageOptions::default(), &FitOptions::default()).unwrap();
    let provenance = image::ImageProvenance::new(Some(&info), String::new());
    let report = image::position_report(Some(&info), &read, &dirty, &located, &provenance);
    assert_eq!(report["relative_to"]["name"], "CAL");
    assert!((report["relative_to"]["dec_deg"].as_f64().unwrap() - 30.0).abs() < 1e-9);

    // the same run as a multi-source UVFITS file with its channels
    let mut multi = target.uvfits(&result.antennas());
    multi.n_chan = run.channels;
    multi.stokes = vec![-1];
    multi.bands = tables.bands.clone();
    multi.sources = tables.sources.clone();
    multi.calibrator = None;
    (multi.time, multi.baseline, multi.uvw, multi.inttim) =
        (vis.time.clone(), vis.baseline.clone(), vis.uvw.clone(), vis.inttim.clone());
    multi.source = vis.source.clone();
    // as AIPS writes it: the same baselines, the conjugate visibilities
    multi.data = vis.data.iter().map(|c| [c[0], -c[1], 4.0]).collect();
    let uv_path = scratch.0.join("run.uvf");
    std::fs::write(&uv_path, doppio::doppio_io::uvfits::write(&multi)).unwrap();
    let from_uvfits =
        phaseref::phaseref(&uv_path, &Options { polarization: Some(Polarization::Product(-1)), ..options() }).unwrap();
    assert_eq!((from_uvfits.format, from_uvfits.outcomes()), ("UVFITS", result.outcomes()));
    assert!(same(&from_uvfits, &result, 0.01));
    // and with their sign: the station 31 ns late is 31 ns late from the UVFITS file too
    let late = from_uvfits.solutions.iter().find(|s| s.station == 1).and_then(|s| s.outcome.solved()).unwrap();
    assert!((late.delay - 31e-9).abs() < 5.0 * late.sigma_delay && late.sigma_delay < 1e-9, "{late:?}");
    let uv_fit = fit(&from_uvfits, Role::Target, 0);
    // times of day are single precision in UVFITS: the solutions are interpolated to slightly other times
    assert!((uv_fit.offset[0] - from_file.offset[0]).hypot(uv_fit.offset[1] - from_file.offset[1]) < 2e-3 * MAS);

    // another reference station, by name; two solutions per calibrator scan
    let other = Options { reference: Some("la".into()), solint: Some(30.0), ..options() };
    let halves = phaseref::phaseref(&path, &other).unwrap();
    assert_eq!((halves.reference, halves.intervals.len()), (1, 34));
    assert!((halves.intervals[0].stop - halves.intervals[0].start - 20.0).abs() < 1e-6);
    let fit_halves = fit(&halves, Role::Target, 0);
    for k in 0..2 {
        assert!((fit_halves.offset[k] - from_file.offset[k]).abs() < 3.0 * from_file.fisher.sigma[k], "{k}");
    }
    // a solution interval the scans of a minute are three of: not four for the rounding of the
    // times of a UVFITS file, which make such a scan 0.1 ms longer
    let whole = phaseref::phaseref(&uv_path, &Options { solint: Some(20.0), ..options() }).unwrap();
    assert_eq!(whole.intervals.len(), 3 * 17);

    // what cannot be done says so
    use doppio::doppio_core::Error;
    let fails = |opt: Options| phaseref::phaseref(&path, &opt).unwrap_err();
    assert!(matches!(fails(Options::new("NOSUCH", "TARGET")), Error::Missing(m) if m.contains("CAL, TARGET, CHECK")));
    assert!(matches!(fails(Options::new("CAL", "cal")), Error::OutOfRange { .. }));
    assert!(
        matches!(fails(Options { reference: Some("XX".into()), ..options() }), Error::Missing(m) if m.contains("MK, LA"))
    );
    assert!(matches!(fails(Options { bands: vec![2], ..options() }), Error::Parse { .. }));
    assert!(matches!(fails(Options { polarization: Some(Polarization::Product(-2)), ..options() }), Error::Missing(_)));
    assert!(
        matches!(phaseref::phaseref(&out, &options()), Err(Error::Parse { detail, .. }) if detail.contains("one source"))
    );
    assert!(matches!(phaseref::phaseref(scratch.0.join("none.fits"), &options()), Err(Error::Missing(_))));
}

/// Arrays that say nothing of scans or baselines: the scans the bootstrap would draw are found
/// from the times alone, and the result says so. Given the scans or the antennas, they are right.
#[test]
fn arrays_say_how_their_scans_were_found() {
    let mut run = array().nod(&Nodding { cycles: 8, ..plan() });
    run.add_noise(0.5, 2);
    let result = phaseref::calibrate(&data(&run), &options()).unwrap();
    let vis = &result.source(Role::Target).unwrap().vis;
    // each baseline stamps its integrations a little later than the one before
    let late = |i: usize| 0.01 * f64::from(vis.baseline[i].0 * 8 + vis.baseline[i].1);
    let time: Vec<f64> = (0..vis.len()).map(|i| vis.time[i] + late(i)).collect();
    let arrays = |scans| {
        image::visibilities_from_arrays(&vis.u, &vis.v, &vis.vis, Some(&vis.weight), Some(&time), scans).unwrap()
    };
    let (alone, warning) = arrays(image::ArrayScans::default());
    let warning = warning.unwrap();
    assert!(warning.contains("from the times alone: 96,") && warning.contains("give scan"), "{warning}");
    assert_eq!(alone.n_scans(), 96);
    let (given, warning) = arrays(image::ArrayScans { scan: Some(&vis.scan), ..Default::default() });
    assert_eq!((given.n_scans(), warning, given.scan == vis.scan), (8, None, true));
    let (with_antennas, warning) = arrays(image::ArrayScans { baseline: Some(&vis.baseline), ..Default::default() });
    assert_eq!((with_antennas.n_scans(), warning), (8, None));
    let (with_gap, warning) = arrays(image::ArrayScans { gap: Some(60.0), ..Default::default() });
    assert_eq!((with_gap.n_scans(), warning), (8, None));
    let short = image::visibilities_from_arrays(
        &vis.u,
        &vis.v,
        &vis.vis,
        None,
        None,
        image::ArrayScans { scan: Some(&[1, 2]), ..Default::default() },
    );
    assert!(short.is_err());
}

/// The file the Python tests read (`crates/doppio-py/tests/fixtures/nodding.fits`): four stations
/// nod for 36 minutes between a 5 Jy calibrator, a target 0.8 mas east and 0.5 mas south of its
/// phase center and a check source at its own, with clocks tens of ns off. Written anew with
/// `DOPPIO_WRITE_FIXTURES=1`. (`tools/scrub_personal_data.py` reads binary files too: the seed of
/// the noise is one whose bytes it takes for nothing.)
#[test]
fn the_fixture_of_the_python_tests() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../doppio-py/tests/fixtures/nodding.fits");
    let truth = [0.8 * MAS, -0.5 * MAS];
    if std::env::var_os("DOPPIO_WRITE_FIXTURES").is_some() {
        let mut plan = Nodding { cycles: 6, integration: 20.0, channels: 8, ..Default::default() };
        plan.sources[0].flux = 5.0;
        plan.sources[1].offset = truth;
        let mut run = Array::at(&[(19.8, -155.5), (35.8, -106.2), (17.8, -64.6), (48.1, -119.7)]).nod(&plan);
        run.corrupt(&StationErrors {
            clock: vec![0.0, 31e-9, -18e-9, 7e-9],
            clock_rate: vec![0.0, 9e-13, -4e-13, 2.5e-13],
            ..Default::default()
        });
        run.add_noise(0.1, 10);
        let (tables, vis) = phaseref::synthetic_idi(&run, &STATIONS[..4], start());
        std::fs::write(&path, idi::write(&tables, &vis)).unwrap();
    }
    let result = phaseref::phaseref(&path, &options()).unwrap();
    assert_eq!((result.stations.len(), result.intervals.len(), result.outcomes()), (4, 13, [13 * 2 * 3, 0, 0, 0]));
    // the file states where its stations are, and its projections agree with that
    assert!(result.warnings.is_empty() && result.notes.is_empty(), "{:?} {:?}", result.warnings, result.notes);
    assert_eq!(result.connection().connected, 12 * 2 * 3);
    let target = result.source(Role::Target).unwrap();
    assert_eq!((target.vis.len(), target.info.scans, target.left_out.uncalibrated()), (6 * 6 * 6 * 2, 6, 0));
    let found = fit(&result, Role::Target, 0);
    for (k, truth) in truth.iter().enumerate() {
        assert!(
            (found.offset[k] - *truth).abs() < 3.0 * found.fisher.sigma[k],
            "{:?} {:?}",
            found.offset,
            found.fisher
        );
    }
}

/// The other file the Python tests read (`short.fits`): three scans of the calibrator, too few to
/// check its turns. With all channels the lobe of the target is certain, with one channel alone it
/// is not. Written anew with `DOPPIO_WRITE_FIXTURES=1`.
#[test]
fn the_short_fixture_of_the_python_tests() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../doppio-py/tests/fixtures/short.fits");
    if std::env::var_os("DOPPIO_WRITE_FIXTURES").is_some() {
        let mut plan = Nodding { schedule: vec![0, 1, 0, 2, 0], integration: 20.0, channels: 8, ..Default::default() };
        plan.sources[0].flux = 5.0;
        plan.sources[1].dwell = 60.0;
        plan.sources[1].offset = [0.8 * MAS, -0.5 * MAS];
        let mut run = array().nod(&plan);
        run.add_noise(0.1, 1);
        let (tables, vis) = phaseref::synthetic_idi(&run, &STATIONS, start());
        std::fs::write(&path, idi::write(&tables, &vis)).unwrap();
    }
    let (image, fit) = (ImageOptions::default(), FitOptions::default());
    for (target_channels, withheld) in [(None, false), (Some((0, 1)), true)] {
        let result = phaseref::phaseref(&path, &Options { target_channels, ..options() }).unwrap();
        assert_eq!(result.intervals.len(), 3);
        let trust = &result.trusts(&result.locate_all(&image, &fit).unwrap())[1];
        assert_eq!(trust.withheld.is_some(), withheld, "{trust:?}");
        assert!(trust.unchecked.is_some() && trust.doubts.is_empty(), "{trust:?}");
    }
}
