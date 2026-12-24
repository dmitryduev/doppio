//! The bands and hands of a station fitted together (`doppio::phaseref` with `Options::combine`)
//! on a simulated calibrator too weak for one band in one hand
//! (`doppio::phaseref::weak_calibrator`): alignment on a bright source, feed rotation, the
//! combined fit, its coherence, and the errors of what comes out.

use std::f64::consts::{PI, TAU};
use std::path::{Path, PathBuf};

use doppio::align::COHERENCE_LIMIT;
use doppio::doppio_core::Vec3;
use doppio::doppio_fringe::antenna::{Outcome, Why};
use doppio::doppio_image::{Complex, ImageOptions, MAS};
use doppio::doppio_io::idi::{self, Idi, Visibilities};
use doppio::feed::{Kind, Mount};
use doppio::fringe::InputFile;
use doppio::image::{self, FitOptions, Polarization};
use doppio::linear::Known;
use doppio::phaseref::{
    self, CROSS_LIMIT, Combine, ConnectOptions, Data, Hands, Options, PhaseRef, Role, WeakRun, weak_bands,
    weak_calibrator, weak_run,
};
use rayon::prelude::*;

const BANDS: [usize; 4] = [0, 1, 2, 3];

fn input() -> InputFile {
    InputFile { path: "synthetic".into(), sha256: String::new() }
}

/// The tables and hands of a file as the reader takes them for what is fitted together: both
/// hands apart, or RR alone.
fn read(tables: &Idi, hands: &[Visibilities], combine: Combine, bands: &[usize]) -> Data {
    if combine.hands() {
        Data::from_idi_apart(tables, hands, bands, input()).unwrap()
    } else {
        Data::from_idi(tables, &hands[..1], Polarization::Product(-1), bands, input()).unwrap()
    }
}

fn data(weak: &WeakRun, combine: Combine) -> Data {
    let (tables, hands) = weak.file();
    read(&tables, &hands, combine, &BANDS)
}

fn options(combine: Combine) -> Options {
    Options { check: Some("CHECK".into()), combine, ..Options::new("CAL", "TARGET") }
}

fn calibrate(weak: &WeakRun, combine: Combine) -> PhaseRef {
    phaseref::calibrate(&data(weak, combine), &options(combine)).unwrap()
}

/// Every gap decided by its two scans alone, as it was before the whole run was asked.
fn by_two_scans(combine: Combine) -> Options {
    Options { connect: ConnectOptions { whole: false, ..Default::default() }, ..options(combine) }
}

/// The position of a source in the lobe of its phase center: an hour of three stations leaves
/// the lobes of the longest baseline, 4 mas apart, nearly as good as each other, and the field
/// that is searched is two thirds of one to either side.
fn fit(result: &PhaseRef, role: Role) -> image::PositionFit {
    let source = result.source(role).unwrap();
    let field = ImageOptions { n: 8, ..Default::default() };
    image::fit_position(&source.vis, &field, &FitOptions { bootstrap: 0, ..Default::default() }).unwrap()
}

fn wrap(x: f64) -> f64 {
    (x + PI).rem_euclid(TAU) - PI
}

/// Mean and rms of a list.
fn moments(values: &[f64]) -> (f64, f64) {
    let n = values.len() as f64;
    (values.iter().sum::<f64>() / n, (values.iter().map(|x| x * x).sum::<f64>() / n).sqrt())
}

fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    values[values.len() / 2]
}

/// The middle of band `band` of the run and of all four [Hz].
fn middle(weak: &WeakRun, band: usize) -> f64 {
    weak.run.frequency(band, 0) + weak.run.channel_width * (weak.run.channels - 1) as f64 / 2.0
}

fn center(weak: &WeakRun) -> f64 {
    (middle(weak, 0) + middle(weak, 3)) / 2.0
}

/// What the electronics of a station have in common over all bands and hands, against the first
/// station: the phase [rad] at the middle of the bands and the delay [s] that the solutions of
/// everything together hold on top of the clock (the mean delay, and the mean phase with it
/// taken out: `doppio::align::offsets_of`).
fn common(weak: &WeakRun, station: usize) -> (f64, f64) {
    let of = |w: usize, k: usize| weak.hands.electronics[station * 8 + w][k] - weak.hands.electronics[w][k];
    let delay = (0..8).map(|w| of(w, 1)).sum::<f64>() / 8.0;
    let left: Vec<f64> = (0..8).map(|w| of(w, 0) + TAU * (middle(weak, w % 4) - center(weak)) * delay).collect();
    let toward = left.iter().map(|x| Complex::from_polar(1.0, *x)).sum::<Complex<f64>>().arg();
    (toward + left.iter().map(|x| wrap(x - toward)).sum::<f64>() / 8.0, delay)
}

/// Median error of the phases of a station [rad], and how many solutions it has.
fn phases(result: &PhaseRef, station: usize) -> (f64, usize) {
    let of = result.solutions.iter().filter(|s| s.station == station).filter_map(|s| s.outcome.solved());
    let sigmas: Vec<f64> = of.map(|x| x.sigma_phase).collect();
    (if sigmas.is_empty() { f64::NAN } else { median(sigmas.clone()) }, sigmas.len())
}

struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Scratch {
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("combine-{name}-{}", std::process::id()));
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

/// Each band by itself, in one hand, the weak station is not detected and no gap is bridged by
/// its two scans (the whole run bridges those of the strong station: the test after this one).
/// Everything together, every station is solved in every scan, the strong station's gaps are
/// bridged, and the errors fall by sqrt(bands x hands).
#[test]
fn a_calibrator_too_weak_for_a_band_is_solved_with_all_of_them() {
    let weak = weak_calibrator(1);
    let apart = phaseref::calibrate(&data(&weak, Combine::None), &by_two_scans(Combine::None)).unwrap();
    // 11 scans x 4 bands, two stations against the reference AA
    assert_eq!((apart.reference, apart.intervals.len(), apart.solutions.len()), (0, 11, 11 * 4 * 3));
    let (bb, cc) = (phases(&apart, 1), phases(&apart, 2));
    println!(
        "per band: BB {} of 44 at {:.1} deg, CC {} of 44; {:?}",
        bb.1,
        bb.0.to_degrees(),
        cc.1,
        apart.connection()
    );
    assert!(bb.1 >= 40 && cc.1 <= 3, "{bb:?} {cc:?}");
    assert_eq!(apart.connection().connected, 0);
    assert!(apart.source(Role::Target).unwrap().vis.is_empty());
    assert!(apart.alignment.is_none() && apart.coherence.is_empty() && apart.mounts.is_empty());

    let all = calibrate(&weak, Combine::All);
    assert_eq!((all.outcomes(), all.failed.len(), all.groups.clone()), ([22, 0, 0, 0], 0, vec![vec![0, 1, 2, 3]]));
    assert!((all.reference_frequency[0] - center(&weak)).abs() < 1.0 && all.hands == [-1, -2]);
    let connection = all.connection();
    let bridged = |station: usize| {
        all.series[station].gaps.iter().filter(|g| g.link == doppio::doppio_fringe::transfer::Link::Connected).count()
    };
    println!("together: {connection:?}, BB {} and CC {} of 10 gaps bridged", bridged(1), bridged(2));
    assert_eq!((connection.gaps, bridged(1)), (20, 10));
    assert!(bridged(2) >= 3 && connection.jumps == 0);
    // the alignment: both scans of the bright source, which was not named
    let alignment = all.alignment.as_ref().unwrap();
    assert_eq!((alignment.source.as_str(), alignment.chosen, alignment.scans.len()), ("BRIGHT", true, 2));
    assert_eq!((alignment.aligned(3, &BANDS), alignment.measurements()), (vec![0, 1, 2], 2 * 8 * 2));
    assert!(alignment.moved().is_empty(), "{:?}", alignment.moved());
    assert_eq!(
        all.mounts,
        [("AA".to_string(), Mount::AltAz), ("BB".into(), Mount::AltAz), ("CC".into(), Mount::Equatorial)]
    );
    // bands and hands add up
    assert_eq!(all.coherence.len(), 2);
    for c in &all.coherence {
        println!("coherence {} {:.3}", all.stations[c.station], c.figure);
        assert!((0.97..1.03).contains(&c.figure) && c.offsets.iter().all(|x| x.unwrap().abs() < 0.25), "{c:?}");
    }
    assert!(all.warnings.is_empty(), "{:?}", all.warnings);
    assert!(all.notes.iter().any(|n| n.contains("aligned on BRIGHT (chosen")), "{:?}", all.notes);
    assert!(all.notes.iter().any(|n| n.contains("altaz AA BB, equatorial CC")), "{:?}", all.notes);
    // the sources: everything between two scans that are bridged, in both hands
    let (target, check) = (all.source(Role::Target).unwrap(), all.source(Role::Check).unwrap());
    assert!(target.vis.len() > 1200 && check.vis.len() > 1200, "{} {}", target.vis.len(), check.vis.len());
    assert_eq!(target.info.polarization, Polarization::I);

    // the gain: errors of the strong station per band and hand, over those of 2, 4 and 8 together
    let mut gain = [0.0; 3];
    let seeds = 6;
    for seed in 1..=seeds {
        let weak = weak_calibrator(seed);
        let one = phases(&calibrate(&weak, Combine::None), 1).0;
        for (k, combine) in [Combine::Hands, Combine::Bands, Combine::All].into_iter().enumerate() {
            gain[k] += one / phases(&calibrate(&weak, combine), 1).0 / seeds as f64;
        }
    }
    println!("gain: hands {:.2}, bands {:.2}, all {:.2}", gain[0], gain[1], gain[2]);
    for (gain, windows) in gain.iter().zip([2.0f64, 4.0, 8.0]) {
        assert!((gain / windows.sqrt() - 1.0).abs() < 0.08, "{gain} against sqrt({windows})");
    }
}

/// Over 120 realizations of the noise the solutions scatter about the clocks and the common part
/// of the electronics by their errors, and the positions of the target and of the check source
/// about where they are by theirs: those of the fit to the source with what the noise of the
/// calibration adds. Without the latter the errors are a half to a third of the scatter.
#[test]
fn errors_are_the_scatter() {
    let trials = 120;
    let clean = weak_calibrator(0);
    let truth = [(Role::Target, clean.run.sources[1].offset), (Role::Check, clean.run.sources[2].offset)];
    let expected: Vec<(f64, f64)> = (0..3).map(|s| common(&clean, s)).collect();
    let nu = center(&clean);
    let out: Vec<(Vec<[f64; 3]>, [f64; 8])> = (1..=trials)
        .into_par_iter()
        .map(|seed| {
            let weak = WeakRun { hands: Hands { seed, ..clean.hands.clone() }, ..clean.clone() };
            let result = calibrate(&weak, Combine::All);
            let mut normalized = Vec::new();
            for s in result.solutions.iter().filter(|s| s.station != result.reference) {
                let Outcome::Solved(x) = s.outcome else { panic!("{s:?}") };
                // the run starts an hour into the day
                let clock = weak.clocks.clock[s.station] + weak.clocks.clock_rate[s.station] * (s.time - 3600.0);
                let (phase, delay) = expected[s.station];
                normalized.push([
                    wrap(x.phase - phase + TAU * nu * clock) / x.sigma_phase,
                    (x.delay - clock - delay) / x.sigma_delay,
                    (x.rate - weak.clocks.clock_rate[s.station]) / x.sigma_rate,
                ]);
            }
            let mut positions = [0.0; 8];
            for (k, (role, truth)) in truth.iter().enumerate() {
                let fit = fit(&result, *role);
                let calibration = result.source(*role).unwrap().calibration_error().unwrap();
                for axis in 0..2 {
                    let miss = fit.offset[axis] - truth[axis];
                    positions[4 * k + axis] = miss / fit.fisher.sigma[axis].hypot(calibration[axis]);
                    positions[4 * k + 2 + axis] = miss / fit.fisher.sigma[axis];
                }
            }
            (normalized, positions)
        })
        .collect();
    for (k, name) in ["phase", "delay", "rate"].iter().enumerate() {
        let values: Vec<f64> = out.iter().flat_map(|o| o.0.iter().map(|x| x[k])).collect();
        let (mean, rms) = moments(&values);
        println!(
            "solutions, {name}: (fitted - true) / sigma over {} of them: mean {mean:+.3}, rms {rms:.3}",
            values.len()
        );
        // the delays hold the noise of the bright scan's delays too, which is the same for a whole run
        assert!(
            values.len() == 22 * trials as usize && mean.abs() < 0.1 && (0.92..1.12).contains(&rms),
            "{name}: {mean} {rms}"
        );
    }
    let names = ["target east", "target north", "check east", "check north"];
    for (k, name) in names.iter().enumerate() {
        let column = 4 * (k / 2) + k % 2;
        let (mean, rms) = moments(&out.iter().map(|o| o.1[column]).collect::<Vec<_>>());
        let (_, alone) = moments(&out.iter().map(|o| o.1[column + 2]).collect::<Vec<_>>());
        println!(
            "{name}: (fitted - true) / sigma over {trials} runs: mean {mean:+.3}, rms {rms:.3}; without the calibration's part {alone:.2}"
        );
        // the rms of 120 unit normal deviates is 1 +- 0.065, their mean 0 +- 0.09
        assert!(mean.abs() < 0.3 && (0.82..1.2).contains(&rms), "{name}: mean {mean:.3}, rms {rms:.3}");
        // the target is 0.3 Jy and its own noise counts as much as the calibration's; the check
        // source is 1 Jy, and the noise of the calibration is most of its error
        assert!(alone > if k < 2 { rms } else { 1.5 * rms }, "{name}: {alone}");
    }
}

/// The rows of `other` on every source but the bright one, in place of those of `hands`.
fn spliced(tables: &Idi, hands: &[Visibilities], other: &[Visibilities]) -> Vec<Visibilities> {
    let bright = tables.sources.iter().find(|s| s.name == "BRIGHT").unwrap().id;
    let mut out = hands.to_vec();
    for (hand, from) in out.iter_mut().zip(other) {
        let per_row = hand.n_band * hand.n_chan;
        for row in (0..hand.rows()).filter(|r| hand.source[*r] != bright) {
            hand.data[row * per_row..(row + 1) * per_row]
                .copy_from_slice(&from.data[row * per_row..(row + 1) * per_row]);
        }
    }
    out
}

/// A band and hand that is off on the calibrator by an angle, after an alignment that was right
/// on the bright source, lowers the figure by what the angle says: `|7 + exp(i e)| / 8`. Below
/// 0.9 the run says so and names it.
#[test]
fn a_band_that_is_off_lowers_the_coherence_by_what_the_angle_says() {
    let weak = weak_calibrator(3);
    let (tables, hands) = weak.file();
    for angle in [0.0f64, 60.0, 100.0, 180.0] {
        // band 2 of LL at the second station, after the bright source was observed
        let mut later = weak.clone();
        later.hands.electronics[(2 + 1) * 4 + 2][0] += angle.to_radians();
        let both = spliced(&tables, &hands, &later.file().1);
        let result = phaseref::calibrate(&read(&tables, &both, Combine::All, &BANDS), &options(Combine::All)).unwrap();
        let sum = Complex::new(7.0, 0.0) + Complex::from_polar(1.0, angle.to_radians());
        let (of, other) = (&result.coherence[0], &result.coherence[1]);
        println!("{angle} deg: BB {:.3} (predicted {:.3}), CC {:.3}", of.figure, sum.norm() / 8.0, other.figure);
        assert_eq!((of.station, other.station, result.outcomes()[0]), (1, 2, 22));
        assert!((of.figure - sum.norm() / 8.0).abs() < 0.02 && (other.figure - 1.0).abs() < 0.03, "{of:?} {other:?}");
        // the one that is off, against all eight together
        assert!(wrap(of.offsets[4 + 2].unwrap() - angle.to_radians() + sum.arg()).abs() < 0.1, "{:?}", of.offsets);
        let warned: Vec<&String> = result.warnings.iter().filter(|w| w.contains("add up to")).collect();
        assert_eq!(warned.len(), usize::from(sum.norm() / 8.0 < COHERENCE_LIMIT), "{warned:?}");
        if let Some(warning) = warned.first() {
            assert!(
                warning.contains("bands and hands of BB") && warning.contains("the furthest off is band 2 LL"),
                "{warning}"
            );
        }
    }
}

/// The parallactic angle of a station at latitude `lat` [rad]: the feed angle of an alt-azimuth
/// mount.
fn parallactic(lat: f64, dec: f64, hour: f64) -> f64 {
    (lat.cos() * hour.sin()).atan2(lat.sin() * dec.cos() - lat.cos() * dec.sin() * hour.cos())
}

/// The feeds turn the phase of a station by minus the feed angle in RR and plus in LL: on a
/// run without noise the two hands of the alt-azimuth station BB against AA part by twice the
/// difference of their parallactic angles, and those of the equatorial station CC by twice that
/// of AA alone. With the rotation taken out, by the mounts of the file, they stay together; with
/// a wrong mount they do not.
#[test]
fn feeds_turn_the_hands_apart_by_the_mount() {
    let mut weak = weak_calibrator(1);
    weak.hands.sigma = 1e-3;
    let (tables, hands) = weak.file();
    // RR and LL of the calibrator by themselves, band 0: the phases of the stations
    let one = |hand: usize, rotate: bool| {
        let product = Polarization::Product([-1, -2][hand]);
        let data = Data::from_idi(&tables, &hands[hand..hand + 1], product, &[0], input()).unwrap();
        phaseref::calibrate(&data, &Options { feed_rotation: Some(rotate), ..options(Combine::None) }).unwrap()
    };
    // RR minus LL of a station at every scan, against the first scan
    let apart = |rotate: bool, station: usize| -> Vec<(f64, f64)> {
        let (rr, ll) = (one(0, rotate), one(1, rotate));
        let of = |r: &PhaseRef| -> Vec<(f64, f64)> {
            let solved = r.solutions.iter().filter(|s| s.station == station);
            solved.map(|s| (s.time, s.outcome.solved().unwrap().phase)).collect()
        };
        let (rr, ll) = (of(&rr), of(&ll));
        rr.iter().zip(&ll).map(|(r, l)| (r.0, wrap(r.1 - l.1 - (rr[0].1 - ll[0].1)))).collect()
    };
    // the parallactic angle of the calibrator at a station, from its latitude and the hour angle
    // and declination of the date
    let place: Vec<_> = tables
        .antennas
        .iter()
        .map(|a| doppio::doppio_station::geodesy::geodetic_from_itrs(Vec3::new(a.xyz[0], a.xyz[1], a.xyz[2])))
        .collect();
    let sky = doppio::feed::Sky::new(weak.start.day(), 5400.0);
    let cal = &weak.run.sources[0];
    let angle = |station: usize, time: f64| {
        let toward = sky.toward(cal.ra, cal.dec, time);
        let hour = place[station].lon - toward.y.atan2(toward.x);
        if station == 2 { 0.0 } else { parallactic(place[station].lat, toward.z.asin(), hour) }
    };
    for station in [1, 2] {
        let seen = apart(false, station);
        let first = seen[0].0;
        let mut largest = 0.0f64;
        for (time, parted) in &seen {
            // minus chi in RR, plus in LL, the station minus the reference
            let turned = |t: f64| angle(station, t) - angle(0, t);
            let expected = -2.0 * (turned(*time) - turned(first));
            largest = largest.max(expected.abs());
            assert!(wrap(parted - expected).abs() < 0.01, "station {station} at {time}: {parted} against {expected}");
        }
        println!("station {station}: RR - LL goes by up to {:.0} deg over the run", largest.to_degrees());
        assert!(largest > 0.4, "{largest}");
        let held = apart(true, station);
        assert!(held.iter().all(|x| x.1.abs() < 1e-3), "{held:?}");
    }

    // hands fitted together: with the feeds left in or a wrong mount they do not add up
    let both = read(&tables, &hands, Combine::All, &BANDS);
    let figures = |opt: &Options| -> Vec<f64> {
        let result = phaseref::calibrate(&both, opt).unwrap();
        result.coherence.iter().map(|c| c.figure).collect()
    };
    let right = figures(&options(Combine::All));
    let left_in = figures(&Options { feed_rotation: Some(false), ..options(Combine::All) });
    let wrong = figures(&Options { mounts: vec![("cc".into(), Mount::AltAz)], ..options(Combine::All) });
    println!("coherence: {right:?}; feeds left in {left_in:?}; CC taken for alt-azimuth {wrong:?}");
    assert!(right.iter().all(|c| (c - 1.0).abs() < 1e-3), "{right:?}");
    assert!(left_in[0] < 0.9 && left_in[1] < 0.97, "{left_in:?}");
    assert!(wrong[1] < 0.5, "{wrong:?}");
    // and the alignment moves between the two bright scans
    let moved = |opt: &Options| phaseref::calibrate(&both, opt).unwrap().alignment.unwrap().moved().len();
    assert_eq!(moved(&options(Combine::All)), 0);
    assert!(moved(&Options { feed_rotation: Some(false), ..options(Combine::All) }) >= 8);
}

/// A mount that is not handled, a station without coordinates, one hand asked to be both: said,
/// not guessed. A mount that is named makes up for the file.
#[test]
fn what_cannot_be_combined_is_refused() {
    let weak = weak_calibrator(1);
    let (mut tables, hands) = weak.file();
    let run = |tables: &Idi, opt: &Options| {
        phaseref::calibrate(&read(tables, &hands, opt.combine, &BANDS), opt).map_err(|e| e.to_string())
    };
    tables.antennas[2].mount = 2;
    let refused = run(&tables, &options(Combine::All)).unwrap_err();
    assert!(
        refused.contains("station CC has mount orbiting (code 2)")
            && refused.contains("RR and LL are not fitted together"),
        "{refused}"
    );
    assert!(refused.contains("nasmyth-right"), "{refused}");
    tables.antennas[2].mount = 6;
    assert!(run(&tables, &options(Combine::Hands)).unwrap_err().contains("mount code 6"));
    // one hand: the bands can be fitted together with the feeds left in, and the run says how
    let refused = run(&tables, &options(Combine::Bands)).unwrap_err();
    assert!(refused.contains("--no-feed-rotation"), "{refused}");
    assert!(run(&tables, &Options { feed_rotation: Some(false), ..options(Combine::Bands) }).is_ok());
    // named, the mount is taken
    let named = Options { mounts: vec![("CC".into(), Mount::Equatorial)], ..options(Combine::All) };
    assert_eq!(run(&tables, &named).unwrap().outcomes()[0], 22);
    let unknown = Options { mounts: vec![("XX".into(), Mount::Equatorial)], ..options(Combine::All) };
    assert!(run(&tables, &unknown).unwrap_err().contains("station XX"));
    tables.antennas[2].mount = 1;
    tables.antennas[1].xyz = [0.0; 3];
    assert!(run(&tables, &options(Combine::All)).unwrap_err().contains("station BB has no coordinates"));

    let (tables, _) = weak.file();
    // hands that were read as one are not two
    let one = Data::from_idi(&tables, &hands[..1], Polarization::Product(-1), &BANDS, input()).unwrap();
    assert!(phaseref::calibrate(&one, &options(Combine::All)).unwrap_err().to_string().contains("RR and LL apart"));
    let two = Data::from_idi_apart(&tables, &hands, &BANDS, input()).unwrap();
    assert!(phaseref::calibrate(&two, &options(Combine::Bands)).unwrap_err().to_string().contains("read apart"));
    assert!(Data::from_idi_apart(&tables, &hands[..1], &BANDS, input()).is_err());
    // a source to align on that is not there, or that aligns nothing
    let named = |name: &str| Options { align: Some(name.into()), ..options(Combine::All) };
    assert!(phaseref::calibrate(&two, &named("3C84")).unwrap_err().to_string().contains("3C84"));
    let mut faint = weak.clone();
    faint.hands.sigma *= 100.0;
    let refused = phaseref::calibrate(&data(&faint, Combine::All), &named("BRIGHT")).unwrap_err().to_string();
    assert!(refused.contains("aligned on a bright source") && refused.contains("on BRIGHT"), "{refused}");
    // named, the bright source gives what it gives when chosen
    let result = phaseref::calibrate(&two, &named("bright")).unwrap();
    assert!(!result.alignment.as_ref().unwrap().chosen && result.outcomes()[0] == 22);
    assert!(result.notes.iter().any(|n| n.contains("aligned on BRIGHT (as named)")));
}

/// The run with its noise and the flux of the bright source times a factor each.
fn scaled(mut weak: WeakRun, noise: f64, bright: f64) -> WeakRun {
    weak.hands.sigma *= noise;
    let per_row = weak.run.freq.len() * weak.run.channels;
    for row in (0..weak.run.rows()).filter(|r| weak.run.source[*r] == 3) {
        weak.run.vis[row * per_row..(row + 1) * per_row].iter_mut().for_each(|v| *v *= bright);
    }
    weak
}

/// The mean amplitude of a calibrated source in every scan on every baseline.
fn amplitudes(result: &PhaseRef, role: Role) -> Vec<f64> {
    let vis = &result.source(role).unwrap().vis;
    let mut sums = std::collections::BTreeMap::new();
    for k in 0..vis.len() {
        let sum = sums.entry((vis.scan[k], vis.baseline[k])).or_insert((Complex::new(0.0, 0.0), 0.0));
        (sum.0, sum.1) = (sum.0 + vis.vis[k], sum.1 + 1.0);
    }
    sums.values().map(|(sum, n): &(Complex<f64>, f64)| sum.norm() / n).collect()
}

/// Bands far apart and a bright source that is not very bright: the common delay of each of its
/// two scans is the mean of noisy delays, and their difference turns the outer bands by more
/// than half a turn. The alignment of the second scan is still that of the first, since the
/// electronics did not move: no change above half a radian, and the check source keeps its
/// amplitude in every scan on every baseline. (Bands at 8.2, 8.4, 8.6 and 8.9 GHz, the bright
/// source at a signal-to-noise ratio of 23 in a band and hand on AA-BB and 8 on the others.)
#[test]
fn two_bright_scans_of_far_bands_agree() {
    let (mut largest, mut lowest, mut all) = (0.0f64, f64::INFINITY, Vec::new());
    for seed in 1..=24 {
        let weak = scaled(weak_bands(seed, &[8.2e9, 8.4e9, 8.6e9, 8.9e9], 32e6, 8, 20.0), 0.5, 0.1);
        let result = phaseref::calibrate(&data(&weak, Combine::All), &options(Combine::All)).unwrap();
        let alignment = result.alignment.as_ref().unwrap();
        assert_eq!((alignment.source.as_str(), alignment.scans.len()), ("BRIGHT", 2));
        for offsets in alignment.offsets.iter().filter(|o| o.len() == 2) {
            largest = largest.max(wrap(offsets[1].phase - offsets[0].phase).abs());
        }
        let amplitudes = amplitudes(&result, Role::Check);
        lowest = amplitudes.iter().copied().fold(lowest, f64::min);
        all.extend(amplitudes);
    }
    let middle = median(all.clone());
    println!(
        "largest change {largest:.2} rad; amplitude of the check source: median {middle:.3}, lowest {lowest:.3} of {}",
        all.len()
    );
    assert!(largest < 0.5 && middle > 0.95 && lowest > 0.8, "{largest} {middle} {lowest}");
}

/// A scan of the bright source that lacks one band of a station is used for that station with
/// the bands and hands it has, and the run says which it lacks. LL of BB drifts against RR by 90
/// deg an hour, and one band of RR is flagged at BB in the second bright scan: the drift is
/// seen, and the bands and hands of BB still add up on the calibrator. (Before, the whole
/// scan was dropped for BB without a word, and the drift went unseen.)
#[test]
fn a_bright_scan_that_lacks_a_band_is_used_for_the_rest() {
    let mut weak = weak_run(3, 8, 20.0);
    let rate = 90f64.to_radians() / 3600.0;
    weak.hands.drift = vec![[0.0; 2]; 3 * 2 * 4];
    (0..4).for_each(|band| weak.hands.drift[(2 + 1) * 4 + band][0] = rate);
    let (tables, mut hands) = weak.file();
    let whole = phaseref::calibrate(&read(&tables, &hands, Combine::All, &BANDS), &options(Combine::All)).unwrap();
    // band 2 of RR on the baselines of BB, in the last scan of BRIGHT
    let rr = &mut hands[0];
    let last = rr.rows() - rr.source.iter().rev().take_while(|s| **s == 4).count();
    for row in (last..rr.rows()).filter(|r| rr.baseline[*r].0 == 2 || rr.baseline[*r].1 == 2) {
        rr.weight[row * rr.n_band + 1] = 0.0;
    }
    let result = phaseref::calibrate(&read(&tables, &hands, Combine::All, &BANDS), &options(Combine::All)).unwrap();
    let alignment = result.alignment.as_ref().unwrap();
    let counts: Vec<usize> = (0..8).map(|w| alignment.of(1, w / 4, w % 4).len()).collect();
    assert_eq!(counts, [2, 1, 2, 2, 2, 2, 2, 2]);
    assert_eq!(alignment.missed(3, &BANDS), vec![(1, 1, vec![(0, 1)])]);
    let said: Vec<&String> = result.warnings.iter().filter(|w| w.contains("has no solution on BRIGHT")).collect();
    assert!(
        said.len() == 1 && said[0].starts_with("BB has no solution on BRIGHT in band 1 RR in its scan of"),
        "{:?}",
        result.warnings
    );
    // the seven that both scans have moved, as with the whole scan: LL forward, RR back
    let moved = alignment.moved();
    assert_eq!(moved.iter().filter(|m| m.station == 1).count(), 7, "{moved:?}");
    assert!(result.warnings.iter().any(|w| w.contains("the alignment of BB") && w.contains("moved by")));
    let gained = rate * (alignment.scans[1].0 - alignment.scans[0].0);
    for m in moved.iter().filter(|m| m.station == 1) {
        let expected = if m.hand == 1 { gained * 3.0 / 7.0 } else { -gained * 4.0 / 7.0 };
        assert!((m.phase - expected).abs() < 0.1, "{m:?} against {expected}");
    }
    let figure = |r: &PhaseRef| r.coherence.iter().find(|c| c.station == 1).unwrap().figure;
    println!(
        "coherence of BB: {:.3} with the whole scan, {:.3} with a band of it flagged",
        figure(&whole),
        figure(&result)
    );
    assert!(figure(&result) > 0.97 && (figure(&result) - figure(&whole)).abs() < 0.02);
    let flux = |r: &PhaseRef| fit(r, Role::Check).flux;
    println!("flux of the check source: {:.3} and {:.3}", flux(&whole), flux(&result));
    assert!((flux(&result) - flux(&whole)).abs() < 0.03);
}

/// The source to align on is chosen by the errors it gives every station in every band and
/// hand, not by how many stations it gives anything. With CC missing from the bright source the
/// bright source is still the one: the weak calibrator detects CC in a band and hand by itself
/// now and then, which counted as a third station aligned and made it the choice in most runs,
/// with every station's alignment at the errors of the calibrator. The
/// target is not a source to align on; and on the calibrator itself the run says that the
/// coherence checks nothing.
#[test]
fn the_source_to_align_on_is_chosen_by_its_errors() {
    let mut chosen = std::collections::BTreeMap::new();
    for seed in 1..=24 {
        let weak = weak_run(seed, 8, 20.0);
        let (tables, mut hands) = weak.file();
        // CC is off for the scans of BRIGHT
        for hand in &mut hands {
            for row in (0..hand.rows()).filter(|r| hand.source[*r] == 4 && hand.baseline[*r].1 == 3) {
                (0..hand.n_band).for_each(|band| hand.weight[row * hand.n_band + band] = 0.0);
            }
        }
        let read = read(&tables, &hands, Combine::All, &BANDS);
        let result = phaseref::calibrate(&read, &options(Combine::All)).unwrap();
        let alignment = result.alignment.as_ref().unwrap();
        *chosen.entry(alignment.source.clone()).or_insert(0) += 1;
        if seed > 1 {
            continue;
        }
        assert!(alignment.chosen && result.warnings.iter().any(|w| w.starts_with("CC has no scan of BRIGHT")));
        assert!(!result.notes.iter().any(|n| n.contains("by construction")));
        let named = |name: &str| Options { align: Some(name.into()), ..options(Combine::All) };
        let refused = phaseref::calibrate(&read, &named("TARGET")).unwrap_err().to_string();
        assert!(refused.contains("TARGET is the target"), "{refused}");
        let own = phaseref::calibrate(&read, &named("CAL")).unwrap();
        assert!(own.notes.iter().any(|n| n.contains("the coherence is then 1 by construction")), "{:?}", own.notes);
        let (worth_bright, worth_cal) = (alignment.worth(3, &BANDS), own.alignment.as_ref().unwrap().worth(3, &BANDS));
        println!("worth: BRIGHT {worth_bright:.2}, CAL {worth_cal:.2}");
        assert!(worth_bright > worth_cal);
    }
    println!("chosen: {chosen:?}");
    assert_eq!(chosen.get("BRIGHT"), Some(&24), "{chosen:?}");
}

/// A file can label the hands of linear feeds RR and LL. They are not one signal in two copies:
/// a source that is not polarized gives the parallel hands the cosine of the angle between the
/// feeds of two stations and the cross hands its sine, where circular feeds leave the cross
/// hands a few percent. The cross hands of the bright source tell the two apart before
/// anything is fitted together: the four products of linear feeds are made into circular hands
/// (`doppio::linear`), and without the cross hands the bands of one hand are still fitted
/// together.
#[test]
fn linear_feeds_under_circular_labels_are_told_by_their_cross_hands() {
    let mut weak = weak_run(1, 8, 20.0);
    weak.hands.leakage = 0.1;
    let with_cross = |weak: &WeakRun, combine: Combine| {
        let (tables, hands) = weak.file();
        let data = Data::from_idi_apart(&tables, &hands, &BANDS, input()).unwrap().with_cross(&weak.cross()).unwrap();
        phaseref::calibrate(&data, &options(combine))
    };
    // circular feeds that leak a tenth: measured, and fitted together
    let circular = with_cross(&weak, Combine::All).unwrap();
    let cross = circular.cross_hands.as_ref().unwrap();
    let ratios: Vec<f64> = cross.stations.iter().map(|s| s.unwrap().0).collect();
    println!("circular feeds, cross over parallel hands on {}: {ratios:.3?}", cross.source);
    // (the baselines to CC do not detect a tenth of what they have: nothing, for them)
    assert!(
        cross.source == "BRIGHT" && ratios[..2].iter().all(|r| (r - 0.1).abs() < 0.02) && ratios[2] < 0.12,
        "{ratios:?}"
    );
    assert!(circular.notes.iter().any(|n| n.starts_with("the feeds look circular: on BRIGHT")), "{:?}", circular.notes);
    assert_eq!(circular.outcomes()[0], 22);
    // without cross hands the labels are taken, and the run says so
    let plain = calibrate(&weak, Combine::All);
    assert!(plain.cross_hands.is_none() && plain.notes.iter().any(|n| n.contains("has no cross hands")));
    assert_eq!(plain.outcomes(), circular.outcomes());

    weak.hands.linear = true;
    for combine in [Combine::All, Combine::Hands] {
        let made = with_cross(&weak, combine).unwrap();
        let feeds = made.feeds.as_ref().unwrap();
        println!("{}", feeds.notes[0]);
        assert!(feeds.stations.iter().all(|s| s.kind == Kind::Linear && s.known == Known::CrossHands));
        // (the feeds of the run leak a tenth, which is what is left)
        assert!(feeds.source == "BRIGHT" && feeds.cross_as_labeled > CROSS_LIMIT && feeds.cross_converted < 0.15);
        assert!(made.coherence.iter().all(|c| c.figure > 0.9), "{:?}", made.coherence);
        // (a band by itself does not detect the calibrator in every scan)
        let solved = made.outcomes()[0];
        assert!(if combine == Combine::All { solved == 22 } else { solved > 40 }, "{solved}");
    }
    // the labels alone do not show it: the hands part, and the coherence says so after the fact
    let (tables, hands) = weak.file();
    let blind = phaseref::calibrate(&read(&tables, &hands, Combine::All, &BANDS), &options(Combine::All)).unwrap();
    let figures: Vec<f64> = blind.coherence.iter().map(|c| c.figure).collect();
    println!("linear feeds fitted together all the same: coherence {figures:.2?}");
    assert!(figures.iter().any(|f| *f < COHERENCE_LIMIT), "{figures:?}");
    // one hand: its bands are fitted together
    let bands = phaseref::calibrate(&read(&tables, &hands, Combine::Bands, &BANDS), &options(Combine::Bands)).unwrap();
    assert!(bands.cross_hands.is_none() && bands.outcomes()[0] > 0, "{:?}", bands.outcomes());
    // cross hands that are not the two of the file's rows are refused
    let data = Data::from_idi_apart(&tables, &hands, &BANDS, input()).unwrap();
    assert!(data.clone().with_cross(&hands).is_err() && data.with_cross(&weak.cross()[..1]).is_err());
    // a file with all four products is read with them
    let scratch = Scratch::new("linear");
    let path = scratch.0.join("linear.fits");
    let four: Vec<Visibilities> = hands.iter().cloned().chain(weak.cross()).collect();
    std::fs::write(&path, idi::write_products(&tables, &four)).unwrap();
    let read = phaseref::phaseref(&path, &options(Combine::All)).unwrap();
    assert_eq!(read.feeds.as_ref().map(|f| f.linear()), Some(vec![0, 1, 2]));
    assert!(phaseref::phaseref(&path, &options(Combine::Bands)).is_ok());
}

/// The gaps that two scans leave open, decided from the whole run. Per band in one hand the rates
/// of the strong station predict its phase 5 minutes on to 75 deg, and no gap is bridged by its
/// two scans; all eleven scans together know the rate far better, and every gap is bridged, with
/// the turns of the clock the run was made with. The solutions are the same either way, the
/// misses of the predictions of two scans are reported as they were, and the target, which had no
/// calibrated visibility, has those of the baseline to that station.
#[test]
fn the_whole_run_bridges_the_gaps_that_two_scans_leave_open() {
    let weak = weak_calibrator(1);
    let two = phaseref::calibrate(&data(&weak, Combine::None), &by_two_scans(Combine::None)).unwrap();
    let run = calibrate(&weak, Combine::None);
    assert_eq!(run.solutions, two.solutions);
    assert_eq!(run.misses(), two.misses());
    let (before, after) = (two.connection(), run.connection());
    println!("two scans: {before:?}\nthe whole run: {after:?}");
    assert_eq!((before.gaps, before.connected, before.not_unique, before.by_run), (40, 0, 40, 0));
    assert_eq!((after.gaps, after.connected, after.not_unique, after.jumps, after.by_run), (40, 40, 0, 0, 40));
    assert!(two.whole_run().is_none());
    let whole = run.whole_run().unwrap();
    println!("{}", whole.summary());
    assert_eq!((whole.tried, whole.bridged, whole.series, whole.too_few), (40, 40, 4, 0));
    assert!(
        whole.rest().is_none() && whole.scatter.to_degrees() <= 8.0 && whole.walk.to_degrees() <= 16.0,
        "{whole:?}"
    );
    assert!(run.notes.iter().any(|n| n.starts_with("the whole run bridges 40 of the 40 gaps")), "{:?}", run.notes);
    let report = run.report();
    assert_eq!(
        (&report["connection"]["whole_run"]["bridged"], &report["connection"]["connected"]),
        (&40.into(), &40.into())
    );
    assert!(two.report()["connection"]["whole_run"].is_null());
    // the turns are those of the clock: 3e-13 s/s late against the reference station, nothing else
    for band in 0..4 {
        let series = &run.series[4 + band];
        assert_eq!(series.gaps.len(), 10);
        for pair in series.points.windows(2) {
            let expected = -TAU * series.freq * 3e-13 * (pair[1].time - pair[0].time);
            assert!((pair[1].phase - pair[0].phase - expected).abs() < 1.0, "band {band}: {pair:?}");
        }
    }
    // what that is worth to the target
    let (none, some) = (two.source(Role::Target).unwrap(), run.source(Role::Target).unwrap());
    println!(
        "target: {} visibilities calibrated with two scans, {} with the whole run ({} in gaps that stay open)",
        none.vis.len(),
        some.vis.len(),
        some.left_out.unconnected
    );
    assert!(none.vis.is_empty() && some.vis.len() > 100 && some.left_out.unconnected == 0);
}

/// What the run says of the gaps between its solutions, bridged or not: how far the phases miss
/// what the rates predict, and when that is what random phases give. Per band in one hand the
/// calibrator of the run gives BB rates that predict the phase 5 minutes on to 75 deg: no gap is
/// bridged, and the misses, as large as those errors, say why. With all bands and hands together
/// they are a fraction of that. And where the phase of a station is anywhere on the circle from
/// one scan to the next (the atmosphere of a bad night, here a turn of its own for every scan),
/// the misses are the 104 deg rms of random phases, and the run says that no setting helps.
#[test]
fn the_misses_of_the_predictions_say_when_the_rates_carry_nothing() {
    let weak = weak_calibrator(1);
    let apart = phaseref::calibrate(&data(&weak, Combine::None), &by_two_scans(Combine::None)).unwrap();
    let (rms, ratio, gaps) = apart.misses().unwrap();
    println!(
        "per band: {} of {gaps} gaps bridged, misses {:.0} deg rms, {ratio:.2} times the errors",
        apart.connection().connected,
        rms.to_degrees()
    );
    assert_eq!((apart.connection().connected, gaps), (0, 40));
    assert!((1.0..1.6).contains(&rms) && (0.7..1.4).contains(&ratio) && !apart.misses_are_random(), "{rms} {ratio}");
    let report = apart.report();
    assert_eq!(
        (&report["connection"]["miss_is_random"], &report["connection"]["miss_gaps"]),
        (&false.into(), &40.into())
    );

    let all = calibrate(&weak, Combine::All);
    let (rms, ratio, gaps) = all.misses().unwrap();
    println!(
        "all together: {} of {gaps} gaps bridged, misses {:.0} deg rms, {ratio:.2} times the errors",
        all.connection().connected,
        rms.to_degrees()
    );
    assert!(gaps == 20 && rms < 1.0 && !all.misses_are_random());
    assert!(!all.warnings.iter().any(|w| w.contains("without any relation")));

    // every scan of the calibrator finds BB and CC at a phase of its own
    let (tables, mut hands) = weak.file();
    for hand in &mut hands {
        let per_row = hand.n_band * hand.n_chan;
        let start = hand.time[0];
        for row in 0..hand.rows() {
            let scan = (hand.time[row].since(start) / 150.0).floor();
            let turned = |station: i32| if station == 1 { 0.0 } else { 2.4 * scan * scan * f64::from(station) };
            let (sin, cos) = (turned(hand.baseline[row].1) - turned(hand.baseline[row].0)).sin_cos();
            for v in &mut hand.data[row * per_row..(row + 1) * per_row] {
                *v = [
                    (f64::from(v[0]) * cos - f64::from(v[1]) * sin) as f32,
                    (f64::from(v[0]) * sin + f64::from(v[1]) * cos) as f32,
                ];
            }
        }
    }
    let turned = phaseref::calibrate(&read(&tables, &hands, Combine::All, &BANDS), &options(Combine::All)).unwrap();
    let (rms, ratio, gaps) = turned.misses().unwrap();
    println!(
        "a phase of its own in every scan: {} of {gaps} gaps bridged, misses {:.0} deg rms, {ratio:.1} times the errors",
        turned.connection().connected,
        rms.to_degrees()
    );
    assert!(gaps >= 16 && (rms - phaseref::RANDOM_MISS).abs() < 0.35 && turned.misses_are_random(), "{rms}");
    // the whole run was asked about the gaps that two scans left open, and bridges none of them
    let run = turned.whole_run().unwrap();
    println!("{}\n{:?}", run.summary(), run.rest());
    assert!(run.tried >= 12 && run.bridged == 0 && run.jumps == 0 && turned.connection().by_run == 0, "{run:?}");
    assert!(run.scatter.to_degrees() >= 32.0 && run.summary().contains("bridges 0 of the"), "{run:?}");
    assert!(
        turned.warnings.iter().any(|w| w.contains("phases without any relation to the predictions")),
        "{:?}",
        turned.warnings
    );
    assert_eq!(turned.report()["connection"]["miss_is_random"], true);
}

/// A target that is not there has no position. The fit of noise gives a flux of a few of its
/// errors and a place that changes with every setting: below 5 of its errors the run says NOT
/// DETECTED. The check source of the same run, which is there, has its position.
#[test]
fn a_source_that_is_not_there_has_no_position() {
    let mut weak = weak_run(1, 8, 20.0);
    let per_row = weak.run.freq.len() * weak.run.channels;
    for row in (0..weak.run.rows()).filter(|r| weak.run.source[*r] == 1) {
        weak.run.vis[row * per_row..(row + 1) * per_row].iter_mut().for_each(|v| *v *= 0.0);
    }
    let result = calibrate(&weak, Combine::All);
    let (target, check) = (fit(&result, Role::Target), fit(&result, Role::Check));
    let (absent, there) = (phaseref::flux_in_errors(&target).unwrap(), phaseref::flux_in_errors(&check).unwrap());
    println!("flux over its error: target {absent:.1}, check source {there:.1}");
    let said = phaseref::not_detected(&target).unwrap();
    assert!(
        absent < 5.0 && said.starts_with("NOT DETECTED: the fit gives a flux of") && said.ends_with("no position"),
        "{said}"
    );
    assert!(there > 20.0 && phaseref::not_detected(&check).is_none());
    // the file of the Python tests (`crates/doppio-py/tests/fixtures/absent.fits`), written anew with
    // `DOPPIO_WRITE_FIXTURES=1`: the same run with 4 channels in a band
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../doppio-py/tests/fixtures/absent.fits");
    if std::env::var_os("DOPPIO_WRITE_FIXTURES").is_some() {
        let mut small = weak_run(1, 4, 30.0);
        let per_row = small.run.freq.len() * small.run.channels;
        for row in (0..small.run.rows()).filter(|r| small.run.source[*r] == 1) {
            small.run.vis[row * per_row..(row + 1) * per_row].iter_mut().for_each(|v| *v *= 0.0);
        }
        let (tables, hands) = small.file();
        std::fs::write(&path, idi::write_products(&tables, &hands)).unwrap();
    }
    let small = phaseref::phaseref(&path, &options(Combine::All)).unwrap();
    assert!(phaseref::not_detected(&fit(&small, Role::Target)).is_some());
    assert!(phaseref::not_detected(&fit(&small, Role::Check)).is_none());
}

/// Two bands 64 MHz apart leave a delay ambiguous by 1 / (96 MHz): the delay of a band by itself
/// settles it where the band is strong enough, and where it is not the station has no solution.
/// No solution is on another lobe.
#[test]
fn a_delay_between_bands_that_cannot_be_settled_is_refused() {
    let clean = weak_calibrator(0);
    let lobe = 1.0 / (3.0 * 32e6);
    let (mut solved, mut refused) = ([0usize; 2], [0usize; 2]);
    for seed in 1..=12 {
        let weak = WeakRun { hands: Hands { seed, ..clean.hands.clone() }, ..clean.clone() };
        let (tables, hands) = weak.file();
        let result =
            phaseref::calibrate(&read(&tables, &hands, Combine::All, &[0, 3]), &options(Combine::All)).unwrap();
        assert_eq!(result.groups, [vec![0, 1]]);
        assert!(result.notes.iter().any(|n| n.contains("ambiguous by one over their spacing")), "{:?}", result.notes);
        // the common delay of the electronics of the two bands that were read
        let own = |station: usize| {
            let of = |w: usize| weak.hands.electronics[station * 8 + w][1] - weak.hands.electronics[w][1];
            [0, 3, 4, 7].into_iter().map(of).sum::<f64>() / 4.0
        };
        for s in result.solutions.iter().filter(|s| s.station != 0) {
            match s.outcome {
                Outcome::Solved(x) => {
                    let clock = weak.clocks.clock[s.station] + weak.clocks.clock_rate[s.station] * (s.time - 3600.0);
                    let miss = x.delay - clock - own(s.station);
                    assert!(
                        miss.abs() < 0.3 * lobe,
                        "station {} seed {seed}: {} ns off, a lobe is {} ns",
                        s.station,
                        miss * 1e9,
                        lobe * 1e9
                    );
                    solved[s.station - 1] += 1;
                }
                Outcome::Unsure(Why::Delay | Why::Reference) => refused[s.station - 1] += 1,
                other => assert!(matches!(other, Outcome::Weak(_) | Outcome::Unsure(_)), "{other:?}"),
            }
        }
    }
    println!("two bands 64 MHz apart, 12 runs of 11 scans: solved {solved:?}, delay ambiguous {refused:?} (BB, CC)");
    // the strong station is settled nearly always, the weak one often not
    assert!(solved[0] > 110 && refused[1] > 10 && solved[1] > 10, "{solved:?} {refused:?}");
}

/// Electronics that drift between the two scans of the bright source: the alignment goes from one
/// to the other with them and says that it moved. With the first scan alone the hands part on the
/// calibrator, and the coherence says so.
#[test]
fn two_bright_scans_that_disagree_are_joined_and_reported() {
    let mut weak = weak_calibrator(2);
    // LL of the second station runs away from RR by 150 deg an hour, in every band
    let rate = 150f64.to_radians() / 3600.0;
    weak.hands.drift = vec![[0.0; 2]; 3 * 2 * 4];
    (0..4).for_each(|band| weak.hands.drift[(2 + 1) * 4 + band][0] = rate);
    let both = calibrate(&weak, Combine::All);
    let alignment = both.alignment.as_ref().unwrap();
    let moved = alignment.moved();
    println!(
        "moved: {:?}",
        moved
            .iter()
            .map(|m| (m.station, m.hand, m.band, m.phase.to_degrees().round(), m.sigmas.round()))
            .collect::<Vec<_>>()
    );
    // all eight of BB: LL forward and RR back by half of what LL gained on RR in 3270 s
    let gained = rate * (alignment.scans[1].0 - alignment.scans[0].0);
    assert_eq!(moved.iter().filter(|m| m.station == 1).count(), 8);
    for m in moved.iter().filter(|m| m.station == 1) {
        let expected = if m.hand == 1 { gained / 2.0 } else { -gained / 2.0 };
        assert!((m.phase - expected).abs() < 0.05 && m.sigmas > 10.0, "{m:?} against {expected}");
    }
    let warned: Vec<&String> = both.warnings.iter().filter(|w| w.contains("moved by")).collect();
    assert!(
        warned.len() == 1 && warned[0].contains("the alignment of BB") && warned[0].contains("7 more"),
        "{:?}",
        both.warnings
    );
    assert!(both.coherence.iter().all(|c| c.figure > 0.97), "{:?}", both.coherence);
    assert_eq!(both.outcomes()[0], 22);

    // without the second bright scan the alignment stays where the first put it
    let (tables, hands) = weak.file();
    let last = hands[0].rows() - hands[0].source.iter().rev().take_while(|s| **s == 4).count();
    let cut: Vec<Visibilities> = hands
        .iter()
        .map(|h| {
            let per_row = h.n_band * h.n_chan;
            Visibilities {
                time: h.time[..last].to_vec(),
                baseline: h.baseline[..last].to_vec(),
                source: h.source[..last].to_vec(),
                inttim: h.inttim[..last].to_vec(),
                uvw: h.uvw[..last].to_vec(),
                weight: h.weight[..last * h.n_band].to_vec(),
                data: h.data[..last * per_row].to_vec(),
                ..h.clone()
            }
        })
        .collect();
    let one = phaseref::calibrate(&read(&tables, &cut, Combine::All, &BANDS), &options(Combine::All)).unwrap();
    assert_eq!(one.alignment.as_ref().unwrap().scans.len(), 1);
    let figure = one.coherence.iter().find(|c| c.station == 1).unwrap().figure;
    println!("with one bright scan: coherence of BB {figure:.3}");
    assert!(
        figure < 0.9 && one.warnings.iter().any(|w| w.contains("bands and hands of BB add up to")),
        "{figure} {:?}",
        one.warnings
    );
    assert!(!one.warnings.iter().any(|w| w.contains("moved by")));
}

/// A carrier in two channels of one band: the solutions of everything together are applied to
/// those channels at their own frequency, in both hands, and the target is where it is.
#[test]
fn a_line_of_the_target_takes_the_combined_solutions() {
    let mut weak = weak_calibrator(4);
    let truth = weak.run.sources[1].offset;
    // the target again, as a line: 3 Jy in channels 20 and 21 of every band
    let clocks = weak.clocks.clone();
    let array = doppio::doppio_image::synth::Array::at(&[(36.0, -106.0), (31.0, -104.0), (40.0, -90.0)]);
    let mut line = weak.run.sources[1].clone();
    (line.flux, line.line) = (3.0, Some((20, 22)));
    let mut plan = doppio::doppio_image::synth::Nodding {
        sources: weak.run.sources.clone(),
        slew: 15.0,
        integration: 4.0,
        freq: weak.run.freq.clone(),
        channel_width: 1e6,
        channels: 32,
        sidereal_time: weak.run.sidereal_time,
        ..Default::default()
    };
    plan.sources[1] = line;
    plan.schedule = vec![3];
    (0..5).for_each(|_| plan.schedule.extend([0, 1, 0, 2]));
    plan.schedule.extend([0, 3]);
    let mut lines = array.nod(&plan);
    lines.corrupt(&clocks);
    let per_row = lines.freq.len() * lines.channels;
    for row in (0..lines.rows()).filter(|r| weak.run.source[*r] == 1) {
        weak.run.vis[row * per_row..(row + 1) * per_row]
            .copy_from_slice(&lines.vis[row * per_row..(row + 1) * per_row]);
    }
    weak.run.sources = plan.sources.clone();
    let opt = Options { target_channels: Some((20, 22)), ..options(Combine::All) };
    let result = phaseref::calibrate(&data(&weak, Combine::All), &opt).unwrap();
    let target = result.source(Role::Target).unwrap();
    // one visibility per band of 2 MHz at the frequency of the line
    assert!(
        (target.bands[2].freq - (weak.run.frequency(2, 20) + 0.5e6)).abs() < 1.0 && target.bands[2].bandwidth == 2e6
    );
    let fit = fit(&result, Role::Target);
    let calibration = target.calibration_error().unwrap();
    for axis in 0..2 {
        let sigma = fit.fisher.sigma[axis].hypot(calibration[axis]);
        println!("line, axis {axis}: {:+.3} mas off, +- {:.3}", (fit.offset[axis] - truth[axis]) / MAS, sigma / MAS);
        assert!((fit.offset[axis] - truth[axis]).abs() < 3.0 * sigma, "{:?} against {truth:?}", fit.offset);
    }
    assert!((fit.flux - 3.0).abs() < 0.3, "{}", fit.flux);
    // all channels of the band would hold a sixteenth of it
    let whole = phaseref::calibrate(&data(&weak, Combine::All), &options(Combine::All)).unwrap();
    assert!((self::fit(&whole, Role::Target).flux - 3.0 / 16.0).abs() < 0.05);
}

/// The file the Python tests read (`crates/doppio-py/tests/fixtures/weak.fits`): the run of
/// [`weak_calibrator`] with 8 channels of 4 MHz in each band and integrations of 20 s. Written
/// anew with `DOPPIO_WRITE_FIXTURES=1`.
#[test]
fn the_fixture_of_the_python_tests() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../doppio-py/tests/fixtures/weak.fits");
    if std::env::var_os("DOPPIO_WRITE_FIXTURES").is_some() {
        let (tables, hands) = phaseref::weak_run(1, 8, 20.0).file();
        std::fs::write(&path, idi::write_products(&tables, &hands)).unwrap();
    }
    let apart = phaseref::phaseref(&path, &by_two_scans(Combine::None)).unwrap();
    // the strong station in most bands and scans, the weak one in none; nothing is bridged by two
    // scans
    assert!((35..=45).contains(&apart.outcomes()[0]) && apart.connection().connected == 0, "{:?}", apart.outcomes());
    let all = phaseref::phaseref(&path, &options(Combine::All)).unwrap();
    println!(
        "{:?} {:?} {:?}",
        all.outcomes(),
        all.connection(),
        all.coherence.iter().map(|c| c.figure).collect::<Vec<_>>()
    );
    assert_eq!((all.outcomes(), all.warnings.len()), ([22, 0, 0, 0], 0));
    assert!(all.connection().connected >= 10 && all.coherence.iter().all(|c| (c.figure - 1.0).abs() < 0.03));
    let (target, truth) = (fit(&all, Role::Target), [0.8 * MAS, -0.5 * MAS]);
    let calibration = all.source(Role::Target).unwrap().calibration_error().unwrap();
    for axis in 0..2 {
        let sigma = target.fisher.sigma[axis].hypot(calibration[axis]);
        println!("axis {axis}: {:+.3} mas off, +- {:.3}", (target.offset[axis] - truth[axis]) / MAS, sigma / MAS);
        assert!((target.offset[axis] - truth[axis]).abs() < 3.0 * sigma);
    }
}

/// The run as a file with both hands: read back, the source to align on found among all of its
/// sources, and the report says what was done.
#[test]
fn a_file_with_both_hands_in_and_out() {
    let scratch = Scratch::new("file");
    let weak = weak_calibrator(1);
    let (tables, hands) = weak.file();
    let path = scratch.0.join("weak.fits");
    std::fs::write(&path, idi::write_products(&tables, &hands)).unwrap();
    let result = phaseref::phaseref(&path, &options(Combine::All)).unwrap();
    let direct = calibrate(&weak, Combine::All);
    assert_eq!((result.outcomes(), result.connection()), (direct.outcomes(), direct.connection()));
    assert!(result.parallel_hands && result.format == "FITS-IDI");
    for (a, b) in result.solutions.iter().zip(&direct.solutions) {
        let (Some(a), Some(b)) = (a.outcome.solved(), b.outcome.solved()) else { panic!("{a:?} {b:?}") };
        assert!(wrap(a.phase - b.phase).abs() < 1e-3 * b.sigma_phase.max(1e-3), "{a:?} {b:?}");
    }
    // the report and the table
    let report = result.report();
    assert_eq!(report["combined"]["what"], "all");
    assert_eq!(report["combined"]["hands"], serde_json::json!(["RR", "LL"]));
    assert_eq!(report["combined"]["fits_of_bands"], serde_json::json!([[0, 1, 2, 3]]));
    assert!((report["combined"]["gain_expected"].as_f64().unwrap() - 8f64.sqrt()).abs() < 1e-12);
    assert_eq!(report["feed_rotation"]["mounts"]["CC"], "equatorial");
    assert_eq!(
        (report["alignment"]["source"].as_str(), report["alignment"]["scans"].as_array().unwrap().len()),
        (Some("BRIGHT"), 2)
    );
    assert_eq!(report["alignment"]["offsets"].as_array().unwrap().len(), 32);
    assert_eq!(report["coherence"].as_array().unwrap().len(), 2);
    assert!(report["coherence"][0]["figure"].as_f64().unwrap() > 0.97);
    assert!(report["sources"][1]["calibration_position_sigma_mas"]["east"].as_f64().unwrap() > 0.0);
    assert_eq!(report["solutions"]["unsure_why"]["delay_ambiguous"], 0);
    let table = result.solutions_json();
    assert_eq!(table["combined"], "all");
    assert!(table["solutions"][0]["band"].is_null() && table["bands"][0]["bands"] == serde_json::json!([0, 1, 2, 3]));
    assert_eq!(table["alignment"]["offsets"][0]["hand"], "RR");
    // each band by itself the report is as it was, and one polarization is not two hands
    let apart = phaseref::phaseref(&path, &options(Combine::None)).unwrap();
    assert!(apart.report()["alignment"].is_null() && apart.solutions_json()["solutions"][0]["band"] == 0);
    assert!(apart.parallel_hands && apart.hands == [-1]);
    let product = Options { polarization: Some(Polarization::Product(-2)), ..options(Combine::All) };
    assert!(phaseref::phaseref(&path, &product).unwrap_err().to_string().contains("one or the other"));
    // the bands of one hand, and that hand LL
    let ll = Options { polarization: Some(Polarization::Product(-2)), ..options(Combine::Bands) };
    let bands = phaseref::phaseref(&path, &ll).unwrap();
    assert_eq!((bands.hands.clone(), bands.outcomes()[0], bands.mounts.len()), (vec![-2], 22, 3));
    // the calibrated sources go out as before
    let antennas = result.antennas();
    let out = scratch.0.join("TARGET.uvf");
    std::fs::write(&out, doppio::doppio_io::uvfits::write(&result.source(Role::Target).unwrap().uvfits(&antennas)))
        .unwrap();
    let (again, info) = image::read_visibilities(&out, &image::Selection::default()).unwrap();
    assert_eq!((again.len(), info.polarization), (result.source(Role::Target).unwrap().vis.len(), Polarization::I));
}

/// What the run says agrees with itself, and it says when the rates miss by more than their
/// errors. The weak calibrator's phases miss what two scans predict by 76 deg rms, which is what
/// the errors of the fits say (1.0 times them): no warning that the turns are not certain goes
/// with a run that bridges every gap. With a phase of every station that jitters by 32 deg from
/// one integration to the next (an atmosphere within the scans that no weight knows of), the
/// rates of the fits are off by twice their errors: the run finds that, in half of the bands or
/// more, takes the errors so, says it, and bridges no gap wrongly (none of 87 at all).
#[test]
fn rates_that_miss_by_more_than_their_errors_are_said() {
    let about_turns = |w: &String| w.contains("miss what the rates predict");
    let about_rates =
        |w: &String| w.contains("the rates of the calibrator's scans miss by more than their errors allow");
    let calm = calibrate(&weak_calibrator(1), Combine::None);
    let (_, ratio, _) = calm.misses().unwrap();
    let whole = calm.whole_run().unwrap();
    println!("as it is: misses {ratio:.2} times their errors; {}", whole.rule());
    assert_eq!((whole.tried, whole.bridged), (40, 40));
    assert!((0.9..1.2).contains(&ratio) && !calm.misses_are_beyond_the_errors());
    assert!(!calm.warnings.iter().any(|w| about_turns(w) || about_rates(w)), "{:?}", calm.warnings);
    assert!(!whole.rates_are_beyond_their_errors() && whole.rates[1] == 1.0, "{:?}", whole.rates);

    let (mut bridged, mut gaps) = (0, 0);
    for seed in 1..=3 {
        let mut weak = weak_calibrator(seed);
        let per_row = weak.run.freq.len() * weak.run.channels;
        for row in 0..weak.run.time.len() {
            // a normal number of every station and integration, the same in every channel
            let jitter = |station: u16| {
                let unit = |k: u64| {
                    let mut x = (1000 * u64::from(station) + (weak.run.time[row] * 8.0) as u64) * 2 + k;
                    x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
                    x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
                    ((x ^ (x >> 31)) >> 11) as f64 / (1u64 << 53) as f64
                };
                32f64.to_radians() * (-2.0 * (1.0 - unit(0)).ln()).sqrt() * (TAU * unit(1)).cos()
            };
            let (a, b) = weak.run.baseline[row];
            let turn = Complex::from_polar(1.0, jitter(b) - jitter(a));
            weak.run.vis[row * per_row..(row + 1) * per_row].iter_mut().for_each(|v| *v *= turn);
        }
        let run = calibrate(&weak, Combine::None);
        let whole = run.whole_run().unwrap();
        let c = run.connection();
        println!(
            "jitter, noise {seed}: rate errors found {:?} times the stated; {} of {} gaps bridged",
            whole.rates, c.connected, c.gaps
        );
        assert!(whole.rates_are_beyond_their_errors() && whole.rates[1] >= 1.5, "{:?}", whole.rates);
        assert_eq!(run.warnings.iter().filter(|w| about_rates(w)).count(), 1, "{:?}", run.warnings);
        assert_eq!(run.report()["connection"]["whole_run"]["rate_error_factor"]["median"], whole.rates[1]);
        // the turns of what is bridged are those of the clock
        for series in &run.series[4..8] {
            for (gap, pair) in series.gaps.iter().zip(series.points.windows(2)) {
                gaps += 1;
                if gap.link == doppio::doppio_fringe::transfer::Link::Connected {
                    bridged += 1;
                    let expected = -TAU * series.freq * 3e-13 * (pair[1].time - pair[0].time);
                    assert!((pair[1].phase - pair[0].phase - expected).abs() < 2.5, "noise {seed}: {pair:?}");
                }
            }
        }
    }
    println!("{bridged} of {gaps} gaps bridged with the jitter, none wrongly");
}
