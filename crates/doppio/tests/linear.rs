//! Linear feeds (`doppio::linear`): the four products of a simulated run made into circular hands.

use std::f64::consts::{PI, TAU};

use doppio::doppio_fringe::antenna::Outcome;
use doppio::doppio_image::ImageOptions;
use doppio::doppio_image::synth::{Array, Nodding, Pointing};
use doppio::doppio_image::{Complex, MAS};
use doppio::doppio_io::idi::{self, Idi, Visibilities};
use doppio::feed::{Feed, Kind, Mount, Sky};
use doppio::fringe::InputFile;
use doppio::image::{self, FitOptions, Polarization};
use doppio::linear::Known;
use doppio::phaseref::{self, Combine, Data, Options, PhaseRef, Role, WeakRun, synthetic_products, weak_run};
use rayon::prelude::*;

const BANDS: [usize; 4] = [0, 1, 2, 3];

fn input() -> InputFile {
    InputFile { path: "synthetic".into(), sha256: String::new() }
}

fn wrap(x: f64) -> f64 {
    (x + PI).rem_euclid(TAU) - PI
}

/// The four products of a run, under the labels of circular feeds or of linear ones.
fn four(weak: &WeakRun, linear_labels: bool) -> (Idi, Vec<Visibilities>) {
    let codes = if linear_labels { [-5, -6, -7, -8] } else { [-1, -2, -3, -4] };
    synthetic_products(&weak.run, &weak.hands, &weak.stations, weak.start, &codes)
}

fn data(weak: &WeakRun, linear_labels: bool) -> Data {
    let (tables, products) = four(weak, linear_labels);
    Data::from_idi_apart(&tables, &products[..2], &BANDS, input()).unwrap().with_cross(&products[2..]).unwrap()
}

fn options(combine: Combine) -> Options {
    Options { check: Some("CHECK".into()), combine, ..Options::new("CAL", "TARGET") }
}

/// Three stations with linear feeds on an X-Y, an equatorial and an alt-azimuth mount.
fn linear_run(seed: u64) -> WeakRun {
    let mut weak = weak_run(seed, 8, 20.0);
    weak.hands.mounts = vec![Mount::XyEast, Mount::Equatorial, Mount::AltAz];
    weak.hands.feeds = vec![Kind::Linear; 3];
    weak
}

fn amplitudes(result: &PhaseRef, role: Role) -> Vec<f64> {
    let vis = &result.source(role).unwrap().vis;
    let mut sums = std::collections::BTreeMap::new();
    for k in 0..vis.len() {
        let sum = sums.entry((vis.scan[k], vis.baseline[k])).or_insert((Complex::new(0.0, 0.0), 0.0));
        (sum.0, sum.1) = (sum.0 + vis.vis[k], sum.1 + 1.0);
    }
    sums.values().map(|(sum, n): &(Complex<f64>, f64)| sum.norm() / n).collect()
}

/// A run of `blocks` blocks of 54 minutes like that of [`weak_run`], each with a scan of BRIGHT
/// and five cycles of CAL, TARGET, CAL, CHECK, on sources that stay up: the feeds of the three
/// mounts turn against each other through most of a circle. The calibrator is `snr` times as
/// strong against the noise as that of the weak run.
fn long_run(blocks: usize, seed: u64, snr: f64) -> WeakRun {
    let template = weak_run(seed, 8, 20.0);
    let array = Array::at(&[(36.0, -106.0), (31.0, -104.0), (40.0, -90.0)]);
    let mut sources = vec![
        Pointing::new("CAL", 150.0, 62.0, 1.0, 60.0),
        Pointing::new("TARGET", 150.0, 63.5, 0.3, 210.0),
        Pointing::new("CHECK", 152.0, 61.0, 1.0, 210.0),
        Pointing::new("BRIGHT", 120.0, 70.0, 7.4, 180.0),
    ];
    sources[1].offset = [0.8 * MAS, -0.5 * MAS];
    // a scan of BRIGHT, then five cycles, `blocks` times, and BRIGHT once more
    let block = [&[3][..], &[0, 1, 0, 2].repeat(5)].concat();
    let schedule = [block.repeat(blocks), vec![3]].concat();
    let plan = Nodding {
        sources,
        schedule,
        slew: 15.0,
        integration: 20.0,
        freq: template.run.freq.clone(),
        channel_width: template.run.channel_width,
        channels: template.run.channels,
        // the calibrator is 4 hours east of the meridian of the first station when the run starts
        sidereal_time: (150.0f64 + 106.0 - 60.0).to_radians(),
        ..Default::default()
    };
    let mut run = array.nod(&plan);
    run.corrupt(&template.clocks);
    let mut hands = template.hands.clone();
    hands.sigma /= snr;
    hands.mounts = vec![Mount::XyEast, Mount::Equatorial, Mount::AltAz];
    hands.feeds = vec![Kind::Linear; 3];
    WeakRun { run, hands, ..template }
}

/// What the feeds leak and how the bright source is polarized in the runs that have it: a tenth
/// of each hand in the other, at phases of their own, and 4 % of the flux of BRIGHT.
fn imperfect(mut weak: WeakRun) -> WeakRun {
    let leak = |k: usize| [Complex::from_polar(0.1, 1.0 + k as f64), Complex::from_polar(0.1, -2.0 * k as f64)];
    weak.hands.leak = (0..3).map(leak).collect();
    weak.hands.polarization = vec![[0.0; 2], [0.0; 2], [0.0; 2], [0.03, -0.03]];
    weak
}

/// The phase [rad] and the delay [s] by which the Y feed of a station is ahead of its X feed in a
/// band, as the run was made.
fn between(weak: &WeakRun, station: usize, band: usize) -> [f64; 2] {
    let of = |hand: usize| weak.hands.electronics[(station * 2 + hand) * 4 + band];
    [of(1)[0] - of(0)[0], of(1)[1] - of(0)[1]]
}

/// How far the measured phases between X and Y are from the truth, in radians and in their
/// errors, the largest of each over all stations, bands and scans, and how many there are.
fn xy_misses(result: &PhaseRef, weak: &WeakRun) -> (f64, f64, usize) {
    let feeds = result.feeds.as_ref().unwrap();
    let (mut far, mut sigmas, mut n) = (0.0f64, 0.0f64, 0);
    for station in feeds.linear() {
        for band in 0..4 {
            for o in feeds.xy.of(station, 0, band) {
                let truth = between(weak, station, band);
                let miss = wrap(o.phase - truth[0]);
                far = far.max(miss.abs());
                sigmas = sigmas.max(miss.abs() / o.sigma_phase).max((o.delay - truth[1]).abs() / o.sigma_delay);
                n += 1;
            }
        }
    }
    (far, sigmas, n)
}

fn kinds(result: &PhaseRef) -> Vec<(Kind, Known, bool)> {
    result.feeds.as_ref().unwrap().stations.iter().map(|s| (s.kind, s.known, s.turned)).collect()
}

/// Linear feeds on an X-Y, an equatorial and an alt-azimuth mount for seven hours, under the
/// labels of circular feeds: the angle between the feeds of two stations goes through most of a
/// circle. Each feed leaks a tenth into the other and the bright source is polarized by 4 %.
/// The four products together hold the amplitude of the check source to 5 % in every scan on
/// every baseline. One labeled hand holds the cosine of the angle between the feeds.
#[test]
fn linear_feeds_keep_the_amplitude_at_every_angle() {
    let weak = imperfect(long_run(8, 1, 10.0));
    let result = phaseref::calibrate(&data(&weak, false), &options(Combine::All)).unwrap();
    assert_eq!(kinds(&result), vec![(Kind::Linear, Known::CrossHands, false); 3]);
    let feeds = result.feeds.as_ref().unwrap();
    let (far, sigmas, n) = xy_misses(&result, &weak);
    println!(
        "X-Y phases on {} in {} scans: {n} measurements, the furthest {:.1} deg and {sigmas:.1} of its errors from \
         the truth; cross hands {:.2} of the parallel hands as labeled, {:.2} after",
        feeds.source,
        feeds.xy.scans.len(),
        far.to_degrees(),
        feeds.cross_as_labeled,
        feeds.cross_converted
    );
    // a feed that takes a tenth of the other moves the phase by up to a few tenths of a radian
    assert!(feeds.source == "BRIGHT" && n >= 3 * 4 * 6 && far < 0.35 && sigmas < 8.0, "{n} {far} {sigmas}");
    assert!(feeds.cross_as_labeled > 0.5 && feeds.cross_converted < 0.2);
    let amplitudes = amplitudes(&result, Role::Check);
    let (low, high) = amplitudes.iter().fold((f64::INFINITY, 0.0f64), |(a, b), x| (a.min(*x), b.max(*x)));
    println!(
        "check source, all four products: {} scans and baselines, amplitude {low:.3} to {high:.3}",
        amplitudes.len()
    );
    assert!(amplitudes.len() == 39 * 3 && low > 0.95 && high < 1.05, "{low} {high}");
    assert_eq!((result.outcomes()[0], result.connection().connected), (160, 158));
    assert!(result.coherence.iter().all(|c| c.figure > 0.99));
    let cross = result.cross_hands.as_ref().unwrap();
    assert!(cross.stations.iter().all(|s| s.is_some_and(|s| s.0 > 0.05 && s.0 < 0.2)), "{cross:?}");

    // one labeled hand ("RR", which is XX), without noise, leakage or polarization: every
    // visibility of the check source has the cosine of the angle between the two feeds
    let mut clean = long_run(8, 1, 10.0);
    clean.hands.sigma = 0.0;
    let (tables, products) = four(&clean, false);
    let sky = Sky::new(clean.start.day(), 4.0 * 3600.0);
    let feed = |k: usize| Feed::new(clean.hands.mounts[k], tables.antennas[k].xyz).unwrap();
    let check = &tables.sources[2];
    let (mut worst, mut least, mut most) = (0.0f64, f64::INFINITY, 0.0f64);
    let per_row = 4 * 8;
    for row in (0..products[0].rows()).filter(|r| products[0].source[*r] == check.id) {
        let time = products[0].time[row].since(doppio::doppio_core::Epoch::new(clean.start.day(), 0.0));
        let toward = sky.toward(check.ra, check.dec, time);
        let (a, b) = products[0].baseline[row];
        let apart = feed(a as usize - 1).angle(toward) - feed(b as usize - 1).angle(toward);
        let cells = &products[0].data[row * per_row..(row + 1) * per_row];
        let amplitude = cells.iter().map(|c| f64::from(c[0]).hypot(f64::from(c[1]))).sum::<f64>() / per_row as f64;
        worst = worst.max((amplitude - apart.cos().abs()).abs());
        (least, most) = (least.min(amplitude), most.max(amplitude));
    }
    println!(
        "one labeled hand: amplitude {least:.3} to {most:.3}, within {worst:.4} of |cos| of the angle between the feeds"
    );
    assert!(worst < 2e-3 && least < 0.02 && most > 0.98, "{worst} {least} {most}");
}

/// What the electronics of a station have in common over the bands, against the first station:
/// the phase [rad] at the middle of the bands and the delay [s]. Both hands that are made of
/// linear feeds have the electronics of the X feed.
fn common(weak: &WeakRun, station: usize) -> (f64, f64) {
    let middle =
        |band: usize| weak.run.frequency(band, 0) + weak.run.channel_width * (weak.run.channels - 1) as f64 / 2.0;
    let center = (middle(0) + middle(3)) / 2.0;
    let of = |band: usize, k: usize| weak.hands.electronics[station * 8 + band][k] - weak.hands.electronics[band][k];
    let delay = (0..4).map(|band| of(band, 1)).sum::<f64>() / 4.0;
    let left: Vec<f64> = (0..4).map(|band| of(band, 0) + TAU * (middle(band) - center) * delay).collect();
    let toward = left.iter().map(|x| Complex::from_polar(1.0, *x)).sum::<Complex<f64>>().arg();
    (toward + left.iter().map(|x| wrap(x - toward)).sum::<f64>() / 4.0, delay)
}

fn moments(values: &[f64]) -> (f64, f64) {
    let n = values.len() as f64;
    (values.iter().sum::<f64>() / n, (values.iter().map(|x| x * x).sum::<f64>() / n).sqrt())
}

/// The weak calibrator of `doppio::phaseref::weak_calibrator` seen with linear feeds: with all
/// bands and both hands made of the four products, every station is solved in every scan, and
/// over 300 realizations of the noise the solutions are off the truth by their errors.
#[test]
fn station_solutions_of_linear_feeds_are_unbiased() {
    let trials = 300;
    let clean = linear_run(0);
    let expected: Vec<(f64, f64)> = (0..3).map(|s| common(&clean, s)).collect();
    let nu = (clean.run.frequency(0, 0) + clean.run.frequency(3, clean.run.channels - 1)) / 2.0;
    let truth = [(Role::Target, clean.run.sources[1].offset), (Role::Check, clean.run.sources[2].offset)];
    let out: Vec<(Vec<[f64; 4]>, [f64; 4])> = (1..=trials)
        .into_par_iter()
        .map(|seed| {
            let weak = linear_run(seed);
            let result = phaseref::calibrate(&data(&weak, false), &options(Combine::All)).unwrap();
            assert_eq!(kinds(&result), vec![(Kind::Linear, Known::CrossHands, false); 3], "{seed}");
            assert_eq!(result.reference, 0);
            let mut normalized = Vec::new();
            for s in result.solutions.iter().filter(|s| s.station != result.reference) {
                let Outcome::Solved(x) = s.outcome else { continue };
                // the run starts an hour into the day
                let clock = weak.clocks.clock[s.station] + weak.clocks.clock_rate[s.station] * (s.time - 3600.0);
                let (phase, delay) = expected[s.station];
                normalized.push([
                    wrap(x.phase - phase + TAU * nu * clock) / x.sigma_phase,
                    (x.delay - clock - delay) / x.sigma_delay,
                    (x.rate - weak.clocks.clock_rate[s.station]) / x.sigma_rate,
                    // the delay again, in seconds, and its error: for what a run has in common
                    s.station as f64,
                ]);
            }
            // the delays of a station against their mean over the run
            for station in 1..3 {
                let of: Vec<usize> = (0..normalized.len()).filter(|k| normalized[*k][3] == station as f64).collect();
                let mean = of.iter().map(|k| normalized[*k][1]).sum::<f64>() / of.len().max(1) as f64;
                of.iter().for_each(|k| normalized[*k][3] = normalized[*k][1] - mean);
            }
            let mut positions = [0.0; 4];
            for (k, (role, truth)) in truth.iter().enumerate() {
                let source = result.source(*role).unwrap();
                let field = ImageOptions { n: 8, ..Default::default() };
                let fit = image::fit_position(&source.vis, &field, &FitOptions { bootstrap: 0, ..Default::default() });
                let (fit, calibration) = (fit.unwrap(), source.calibration_error().unwrap());
                for axis in 0..2 {
                    positions[2 * k + axis] =
                        (fit.offset[axis] - truth[axis]) / fit.fisher.sigma[axis].hypot(calibration[axis]);
                }
            }
            (normalized, positions)
        })
        .collect();
    let solved: usize = out.iter().map(|o| o.0.len()).sum();
    println!("{solved} of {} station solutions", 22 * trials);
    assert!(solved >= 22 * trials as usize * 99 / 100, "{solved}");
    for (k, name) in ["phase", "delay", "rate"].iter().enumerate() {
        let values: Vec<f64> = out.iter().flat_map(|o| o.0.iter().map(|x| x[k])).collect();
        let (mean, rms) = moments(&values);
        println!(
            "solutions, {name}: (fitted - true) / sigma over {} of them: mean {mean:+.3}, rms {rms:.3}",
            values.len()
        );
        // The delays of a run have an error in common that is in no error bar of a solution: that
        // of the delays the bright scan gave, between bands and hands and between X and Y. It is
        // the same on the target, and gone from it.
        let limits = if k == 1 { 0.9..1.6 } else { 0.9..1.15 };
        assert!(mean.abs() < 0.1 && limits.contains(&rms), "{name}: {mean} {rms}");
    }
    let (mean, rms) = moments(&out.iter().flat_map(|o| o.0.iter().map(|x| x[3])).collect::<Vec<_>>());
    println!("solutions, delay against the mean of its run: mean {mean:+.3}, rms {rms:.3} (0.953 for 11 scans)");
    assert!((0.88..1.05).contains(&rms), "{rms}");
    for (k, name) in ["target east", "target north", "check east", "check north"].iter().enumerate() {
        let (mean, rms) = moments(&out.iter().map(|o| o.1[k]).collect::<Vec<_>>());
        println!("{name}: (fitted - true) / sigma over {trials} runs: mean {mean:+.3}, rms {rms:.3}");
        assert!(mean.abs() < 0.2 && (0.85..1.2).contains(&rms), "{name}: mean {mean:.3}, rms {rms:.3}");
    }
}

/// What a run keeps of the check source: the least and the most of its amplitude over the scans
/// and baselines, of a source of 1.
fn kept(result: &PhaseRef) -> (f64, f64) {
    amplitudes(result, Role::Check).iter().fold((f64::INFINITY, 0.0f64), |(a, b), x| (a.min(*x), b.max(*x)))
}

/// An array of two linear stations and a circular one, under circular labels throughout: the
/// linear ones are told by their cross hands, the circular one is left as it is labeled, and the
/// baselines between the two kinds are made of their four products like the others. The phases
/// between X and Y are those of the run and the amplitude is held to 5 % at every feed angle.
#[test]
fn a_circular_station_among_linear_ones() {
    let mut weak = long_run(8, 2, 10.0);
    weak.hands.feeds[2] = Kind::Circular;
    let weak = imperfect(weak);
    let result = phaseref::calibrate(&data(&weak, false), &options(Combine::All)).unwrap();
    let linear = (Kind::Linear, Known::CrossHands, false);
    assert_eq!(kinds(&result), vec![linear, linear, (Kind::Circular, Known::Labels, false)]);
    let (far, sigmas, n) = xy_misses(&result, &weak);
    let (low, high) = kept(&result);
    println!(
        "mixed array: {n} X-Y phases, the furthest {:.1} deg off; amplitude {low:.3} to {high:.3}",
        far.to_degrees()
    );
    // (the leakage, not the noise, is what the phases are off by: the two hands of the circular
    // station are one measurement, with the error of the noise alone)
    assert!(n >= 2 * 4 * 6 && far < 0.35 && sigmas > 8.0, "{n} {far} {sigmas}");
    assert!(low > 0.95 && high < 1.05, "{low} {high}");
    assert_eq!((result.outcomes()[0], result.connection().connected), (160, 158));
    // named, the same: nothing is asked of the cross hands but the phases
    let named = Options {
        feeds: vec![("aa".into(), Kind::Linear), ("BB".into(), Kind::Linear), ("CC".into(), Kind::Circular)],
        ..options(Combine::All)
    };
    let same = phaseref::calibrate(&data(&weak, false), &named).unwrap();
    assert_eq!(kinds(&same).iter().map(|k| k.1).collect::<Vec<_>>(), vec![Known::Named; 3]);
    assert_eq!(same.solutions, result.solutions);
    // the circular station named linear: its hands are not two feeds, nothing empties the cross
    // hands, and the run is refused
    let wrong = Options { feeds: vec![("CC".into(), Kind::Linear)], ..options(Combine::All) };
    let refused = phaseref::calibrate(&data(&weak, false), &wrong).unwrap_err().to_string();
    println!("{refused}");
    assert!(refused.contains("the linear ones (AA, BB, CC)") && refused.contains("feeds of another kind"), "{refused}");

    // a bright source polarized by 20 % moves the phase between X and Y by up to 2 atan 0.2 = 23 deg
    // in each hand of the circular station, by opposite amounts: the two as one leave nothing of it
    let mut polarized = long_run(8, 2, 10.0);
    polarized.hands.feeds[2] = Kind::Circular;
    polarized.hands.polarization = vec![[0.0; 2], [0.0; 2], [0.0; 2], [0.12, 0.16]];
    let result = phaseref::calibrate(&data(&polarized, false), &named).unwrap();
    let (far, _, n) = xy_misses(&result, &polarized);
    let (low, high) = kept(&result);
    println!(
        "mixed array, BRIGHT polarized by 20 %: {n} X-Y phases within {:.1} deg, amplitude {low:.3} to {high:.3}",
        far.to_degrees()
    );
    assert!(n >= 2 * 4 * 6 && far < 0.05 && low > 0.97 && high < 1.03, "{n} {far} {low} {high}");
}

/// Which feed a station calls X is its own matter: feeds a quarter turn from the axis of the
/// mount are found from the cross hands, said, and the run is as good as any.
#[test]
fn feeds_a_quarter_turn_on_are_found() {
    let mut weak = long_run(8, 3, 10.0);
    weak.hands.turned = vec![0.0, std::f64::consts::FRAC_PI_2, 0.0];
    let result = phaseref::calibrate(&data(&weak, false), &options(Combine::All)).unwrap();
    let turned: Vec<bool> = kinds(&result).iter().map(|k| k.2).collect();
    assert_eq!(turned, vec![false, true, false]);
    assert!(
        result.notes.iter().any(|n| n.starts_with("the feeds of BB are taken a quarter turn")),
        "{:?}",
        result.notes
    );
    let (low, high) = kept(&result);
    println!("BB a quarter turn on: amplitude {low:.3} to {high:.3}");
    assert!(low > 0.97 && high < 1.03, "{low} {high}");
    assert_eq!(result.report()["feeds"]["stations"][1]["quarter_turn"], true);
}

struct Scratch(std::path::PathBuf);

impl Scratch {
    fn new(name: &str) -> Scratch {
        let dir = std::env::temp_dir().join(format!("doppio-linear-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Scratch(dir)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// A file that says its feeds are linear, by the codes of its products (XX, YY, XY, YX) or by its
/// antenna table, is taken at its word, and gives what the same products give under the labels of
/// circular feeds.
#[test]
fn a_file_that_says_linear_is_believed() {
    let weak = linear_run(4);
    let labeled = phaseref::calibrate(&data(&weak, false), &options(Combine::All)).unwrap();
    let said = phaseref::calibrate(&data(&weak, true), &options(Combine::All)).unwrap();
    assert_eq!(kinds(&said), vec![(Kind::Linear, Known::File, false); 3]);
    assert_eq!(said.solutions, labeled.solutions);
    assert!(
        said.notes.iter().any(|n| n.starts_with("linear feeds at AA, BB, CC (as the file says)")),
        "{:?}",
        said.notes
    );
    let report = said.report();
    assert_eq!(report["feeds"]["stations"][0]["known_from"], "file");
    assert_eq!(report["feeds"]["source"], "BRIGHT");
    // (in the first of the two scans of BRIGHT the feeds of the three stations are parallel or
    // crossed to each other, and no phase is had from it)
    assert_eq!(report["feeds"]["xy"].as_array().map(Vec::len), Some(3 * 4));

    // through a file: the codes, and an antenna table that says X and Y under circular codes
    let scratch = Scratch::new("said");
    for linear_labels in [true, false] {
        let (mut tables, products) = four(&weak, linear_labels);
        if !linear_labels {
            tables.feeds = vec![(1, ['X', 'Y']), (2, ['X', 'Y']), (3, ['X', 'Y'])];
        }
        let path = scratch.0.join(format!("linear-{linear_labels}.fits"));
        std::fs::write(&path, idi::write_products(&tables, &products)).unwrap();
        let read = phaseref::phaseref(&path, &options(Combine::All)).unwrap();
        assert_eq!(kinds(&read), vec![(Kind::Linear, Known::File, false); 3]);
        assert_eq!(read.outcomes(), said.outcomes());
        // one hand of it is one feed, and the run says what that loses
        let one = phaseref::phaseref(&path, &options(Combine::Bands));
        if linear_labels {
            let one = one.unwrap();
            assert!(one.warnings.iter().any(|w| w.contains("linear feeds")), "{:?}", one.warnings);
        }
    }

    // products of linear feeds in a file whose antenna table says R and L everywhere: the products
    // are believed, and it is said
    let (mut tables, products) = four(&weak, true);
    tables.feeds = vec![(1, ['R', 'L']), (2, ['R', 'L']), (3, ['R', 'L'])];
    let path = scratch.0.join("linear-products.fits");
    std::fs::write(&path, idi::write_products(&tables, &products)).unwrap();
    let read = phaseref::phaseref(&path, &options(Combine::All)).unwrap();
    assert_eq!(kinds(&read), vec![(Kind::Linear, Known::File, false); 3]);
    assert!(read.warnings.iter().any(|w| w.contains("the products are believed")), "{:?}", read.warnings);

    // the phases between X and Y are measured on the source that is named, the check source too
    // (it is bright enough here): nothing is fitted with the products as they are
    let on_check = Options { align: Some("CHECK".into()), ..options(Combine::All) };
    match phaseref::calibrate(&data(&weak, true), &on_check) {
        Ok(result) => {
            let feeds = result.feeds.as_ref().expect("the products were converted");
            assert_eq!((feeds.source.as_str(), feeds.linear()), ("CHECK", vec![0, 1, 2]));
        }
        Err(why) => assert!(why.to_string().contains("is not determined on CHECK"), "{why}"),
    }
}

/// What cannot be done is refused, with the reason.
#[test]
fn what_cannot_be_done_with_linear_feeds_is_refused() {
    let weak = linear_run(5);
    let all = |station: Kind| -> Options {
        let feeds = ["AA", "BB", "CC"].map(|name| (name.to_string(), station)).to_vec();
        Options { feeds, ..options(Combine::All) }
    };
    let refused = |data: &Data, opt: &Options| phaseref::calibrate(data, opt).unwrap_err().to_string();

    // no cross products: named, or said by the file
    let (tables, products) = four(&weak, false);
    let parallel = Data::from_idi_apart(&tables, &products[..2], &BANDS, input()).unwrap();
    let why = refused(&parallel, &all(Kind::Linear));
    println!("{why}");
    assert!(why.contains("AA, BB, CC have linear feeds") && why.contains("has no cross products"), "{why}");
    let (tables, products) = four(&weak, true);
    let parallel = Data::from_idi_apart(&tables, &products[..2], &BANDS, input()).unwrap();
    assert!(refused(&parallel, &options(Combine::All)).contains("has no cross products"));

    // hands that are not fitted together
    let (tables, products) = four(&weak, false);
    let one = Data::from_idi(&tables, &products[..1], Polarization::Product(-1), &BANDS, input()).unwrap();
    let why = refused(&one, &Options { combine: Combine::Bands, ..all(Kind::Linear) });
    assert!(why.contains("combine hands (every band by itself) or all"), "{why}");

    // a station that is not in the data
    let unknown = Options { feeds: vec![("ZZ".into(), Kind::Linear)], ..options(Combine::All) };
    assert!(refused(&data(&weak, false), &unknown).contains("station ZZ, whose feeds are named"));

    // feeds that stay parallel (three equatorial mounts): the cross products are empty, nothing
    // says how far Y is ahead of X at any station, and nothing is assumed of it
    let mut parallel = linear_run(5);
    parallel.hands.mounts = vec![Mount::Equatorial; 3];
    let why = refused(&data(&parallel, false), &all(Kind::Linear));
    println!("{why}");
    assert!(why.contains("the phase between X and Y of the linear feeds (AA, BB, CC) is not determined"), "{why}");
    // (under circular labels such a file is a file of circular feeds for all it shows)
    assert!(phaseref::calibrate(&data(&parallel, false), &options(Combine::All)).unwrap().feeds.is_none());

    // a bright source that is polarized by more than the limit
    let mut polarized = long_run(2, 5, 10.0);
    polarized.hands.polarization = vec![[0.0; 2], [0.0; 2], [0.0; 2], [0.25, 0.25]];
    for opt in [options(Combine::All), all(Kind::Linear)] {
        let why = refused(&data(&polarized, false), &opt);
        println!("{why}");
        assert!(
            why.contains("do not look circular after the products of the linear ones (AA, BB, CC)")
                && why.contains("above the limit of 0.25")
                && why.contains("a source polarized by that much"),
            "{why}"
        );
    }
    // a tenth is taken
    polarized.hands.polarization[3] = [0.07, 0.07];
    let taken = phaseref::calibrate(&data(&polarized, false), &options(Combine::All)).unwrap();
    let (far, _, _) = xy_misses(&taken, &polarized);
    let (low, high) = kept(&taken);
    println!(
        "BRIGHT polarized by 10 %: X-Y phases within {:.1} deg, amplitude {low:.3} to {high:.3}",
        far.to_degrees()
    );
    assert!(far < 0.1 && low > 0.97 && high < 1.03, "{far} {low} {high}");
}

/// The file the Python tests read (`crates/doppio-py/tests/fixtures/linear.fits`): the weak run
/// with linear feeds on an X-Y, an equatorial and an alt-azimuth mount, all four products under
/// the labels of circular feeds. Written anew with `DOPPIO_WRITE_FIXTURES=1`.
#[test]
fn the_fixture_of_the_python_tests() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../doppio-py/tests/fixtures/linear.fits");
    if std::env::var_os("DOPPIO_WRITE_FIXTURES").is_some() {
        let (tables, products) = four(&linear_run(1), false);
        std::fs::write(&path, idi::write_products(&tables, &products)).unwrap();
    }
    let read = phaseref::phaseref(&path, &options(Combine::All)).unwrap();
    assert_eq!(kinds(&read), vec![(Kind::Linear, Known::CrossHands, false); 3]);
    assert_eq!(read.outcomes(), [22, 0, 0, 0]);
    let (low, high) = kept(&read);
    assert!(low > 0.9 && high < 1.1, "{low} {high}");
}
