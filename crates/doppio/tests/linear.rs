//! Linear feeds (`doppio::linear`): the four products of a simulated run made into circular hands.

use std::f64::consts::{PI, TAU};

use doppio::doppio_fringe::antenna::Outcome;
use doppio::doppio_image::ImageOptions;
use doppio::doppio_image::synth::{Array, Nodding, Pointing};
use doppio::doppio_image::{Complex, MAS};
use doppio::doppio_io::idi::{self, Idi, Visibilities};
use doppio::feed::{Feed, Hand, Kind, Mount, Sky};
use doppio::fringe::InputFile;
use doppio::image::{self, FitOptions, Polarization};
use doppio::linear::Known;
use doppio::phaseref::{self, Combine, Data, Options, PhaseRef, Reset, Role, WeakRun, synthetic_products, weak_run};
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
    assert!(
        refused.contains("with linear feeds at AA, BB, CC the cross hands are still above 0.25")
            && refused.contains("feeds of another kind than was taken (--feeds)"),
        "{refused}"
    );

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
        } else if let Ok(one) = one {
            // (under the label RR too, and nothing is turned as a circular hand would be)
            assert!(one.warnings.iter().any(|w| w.contains("it is read as it is")), "{:?}", one.warnings);
            assert!(!one.notes.iter().any(|n| n.contains("the rotation of the feeds is taken out")), "{:?}", one.notes);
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
    // (under circular labels such a file is a file of circular feeds for all it shows, and RR and
    // LL are XX and YY of feeds that stay parallel: the same result, and it is said)
    let as_labeled = phaseref::calibrate(&data(&parallel, false), &options(Combine::All)).unwrap();
    assert!(as_labeled.feeds.is_none());
    let told = "the cross hands do not tell circular feeds from linear ones";
    assert!(as_labeled.warnings.iter().any(|w| w.contains(told)), "{:?}", as_labeled.warnings);

    // a bright source that is polarized by more than the limit
    let mut polarized = long_run(2, 5, 10.0);
    polarized.hands.polarization = vec![[0.0; 2], [0.0; 2], [0.0; 2], [0.25, 0.25]];
    for opt in [options(Combine::All), all(Kind::Linear)] {
        let why = refused(&data(&polarized, false), &opt);
        println!("{why}");
        assert!(
            why.contains("with linear feeds at AA, BB, CC the cross hands are still above 0.25")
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

/// The data of a run without the rows that `gone` names (their weights are zero): by the product
/// (0 to 3: RR, LL, RL, LR as the file labels them), the two stations, the source and the seconds
/// since the first row.
fn without(weak: &WeakRun, gone: impl Fn(usize, (usize, usize), i32, f64) -> bool) -> Data {
    let (tables, mut products) = four(weak, false);
    for (product, vis) in products.iter_mut().enumerate() {
        let start = vis.time[0];
        for row in 0..vis.rows() {
            let pair = (vis.baseline[row].0 as usize - 1, vis.baseline[row].1 as usize - 1);
            if gone(product, pair, vis.source[row], vis.time[row].since(start)) {
                vis.weight[row * vis.n_band..(row + 1) * vis.n_band].fill(0.0);
            }
        }
    }
    Data::from_idi_apart(&tables, &products[..2], &BANDS, input()).unwrap().with_cross(&products[2..]).unwrap()
}

/// The weak run with one scan of BRIGHT, its first: the second, 55 minutes on, is taken out.
fn one_scan(weak: &WeakRun) -> Data {
    without(weak, |_, _, source, t| source == 4 && t > 1800.0)
}

fn with(seed: u64, mounts: [Mount; 3], feeds: [Kind; 3]) -> WeakRun {
    let mut weak = weak_run(seed, 8, 20.0);
    (weak.hands.mounts, weak.hands.feeds) = (mounts.to_vec(), feeds.to_vec());
    weak
}

fn named(feeds: [Kind; 3]) -> Options {
    let feeds = ["AA", "BB", "CC"].iter().zip(feeds).map(|(name, kind)| (name.to_string(), kind)).collect();
    Options { feeds, ..options(Combine::All) }
}

const L: Kind = Kind::Linear;
const C: Kind = Kind::Circular;

/// Linear feeds under the labels of circular ones are not passed as circular: with one scan of
/// the bright source they are found, or the run is refused and says why. (The gate on the cross
/// hands let a station through whose samples were above the limit in exactly half, which three
/// stations and one scan make the rule, and left out the baselines without parallel hands, which
/// crossed linear feeds are.)
#[test]
fn linear_feeds_do_not_pass_as_circular() {
    let refused = |data: &Data, opt: &Options| phaseref::calibrate(data, opt).unwrap_err().to_string();
    // three alt-azimuth mounts: found, and the same as named
    let weak = with(1, [Mount::AltAz; 3], [L; 3]);
    let found = phaseref::calibrate(&one_scan(&weak), &options(Combine::All)).unwrap();
    assert_eq!(kinds(&found), vec![(L, Known::CrossHands, false); 3]);
    let (low, high) = kept(&found);
    println!("three alt-azimuth mounts, one scan of BRIGHT: amplitude {low:.3} to {high:.3}");
    assert!(low > 0.95 && high < 1.05, "{low} {high}");
    assert_eq!(found.solutions, phaseref::calibrate(&one_scan(&weak), &named([L; 3])).unwrap().solutions);

    // an X-Y, an equatorial and an alt-azimuth mount, in the scan in which the feeds are parallel
    // or crossed: nothing measures a phase between X and Y, named or not, and that is said
    let weak = linear_run(1);
    for opt in [options(Combine::All), named([L; 3])] {
        let why = refused(&one_scan(&weak), &opt);
        assert!(why.contains("the phase between X and Y of the linear feeds (AA, BB, CC) is not determined"), "{why}");
    }

    // two X-Y mounts next to each other and an alt-azimuth one whose baselines do not count on
    // this scan: the cross hands are as empty as those of circular feeds, and RR and LL would be
    // XX and YY on the other sources. Nothing is taken from the labels
    let weak = with(1, [Mount::XyEast, Mount::XyEast, Mount::AltAz], [L; 3]);
    let why = refused(&one_scan(&weak), &options(Combine::All));
    println!("{why}");
    assert!(
        why.contains("the cross hands do not tell circular feeds from linear ones")
            && why.contains("--feeds AA=circular,BB=circular,CC=circular"),
        "{why}"
    );
    // (said circular, it is a run of circular feeds)
    assert!(phaseref::calibrate(&one_scan(&weak), &named([C; 3])).is_ok());
}

/// What naming the feeds makes work is found without it: the kinds are decided on the fringes
/// that are detected, and the many scans of a weak calibrator have no vote.
#[test]
fn what_naming_makes_work_is_found() {
    let weak = with(2, [Mount::XyEast, Mount::AltAz, Mount::AltAz], [L; 3]);
    let found = phaseref::calibrate(&one_scan(&weak), &options(Combine::All)).unwrap();
    assert_eq!(kinds(&found), vec![(L, Known::CrossHands, false); 3]);
    assert_eq!(found.solutions, phaseref::calibrate(&one_scan(&weak), &named([L; 3])).unwrap().solutions);
    let (low, high) = kept(&found);
    assert!(low > 0.95 && high < 1.05, "{low} {high}");
}

/// Kinds that fit the four products alike are not chosen: the run is refused, says which sets
/// fit and how to name them, and runs when one is named.
#[test]
fn kinds_that_fit_alike_are_asked_for() {
    let refused = |data: &Data, opt: &Options| phaseref::calibrate(data, opt).unwrap_err().to_string();
    // one scan: a linear station and two circular ones, or the other way round
    let feeds = [L, C, C];
    let weak = with(1, [Mount::XyEast, Mount::Equatorial, Mount::AltAz], feeds);
    let why = refused(&one_scan(&weak), &options(Combine::All));
    println!("{why}");
    assert!(
        why.contains("the four products do not tell what the feeds are")
            && why.contains("--feeds AA=linear,BB=circular,CC=circular")
            && why.contains("--feeds AA=circular,BB=linear,CC=linear"),
        "{why}"
    );
    let told = phaseref::calibrate(&one_scan(&weak), &named(feeds)).unwrap();
    let (low, high) = kept(&told);
    assert!(low > 0.95 && high < 1.05, "{low} {high}");
    // with the second scan, 55 minutes on, the phases between X and Y stay where they were for one
    // set alone: that one is taken, and it is said
    let both = phaseref::calibrate(&data(&weak, false), &options(Combine::All)).unwrap();
    assert_eq!(kinds(&both).iter().map(|k| k.0).collect::<Vec<_>>(), feeds.to_vec());
    assert!(both.warnings.iter().any(|w| w.contains("staying where they are from one scan to the next")));

    // two linear stations and a circular one on alt-azimuth mounts, one scan: found
    let feeds = [L, L, C];
    let weak = with(1, [Mount::AltAz; 3], feeds);
    let found = phaseref::calibrate(&one_scan(&weak), &options(Combine::All)).unwrap();
    assert_eq!(kinds(&found).iter().map(|k| k.0).collect::<Vec<_>>(), feeds.to_vec());
    let (low, high) = kept(&found);
    assert!(low > 0.95 && high < 1.05, "{low} {high}");

    // a station whose feeds are 30 deg from where its mount puts them looks circular among linear
    // ones: asked, not taken
    let mut weak = linear_run(1);
    weak.hands.turned = vec![0.0, 30f64.to_radians(), 0.0];
    let why = refused(&data(&weak, false), &options(Combine::All));
    assert!(why.contains("the four products do not tell what the feeds are"), "{why}");
    let told = phaseref::calibrate(&data(&weak, false), &named([L; 3])).unwrap();
    let (low, high) = kept(&told);
    assert!(low > 0.95 && high < 1.05, "{low} {high}");
}

/// A station with one feed dead has no circular hands to be made, and is not a circular station
/// either: the run is refused and names it.
#[test]
fn a_dead_feed_is_named() {
    let weak = linear_run(1);
    // the second feed of BB: LL and LR where it is the first station, LL and RL where the second
    let dead = |product: usize, pair: (usize, usize), _: i32, _: f64| {
        (pair.0 == 1 && (product == 1 || product == 3)) || (pair.1 == 1 && (product == 1 || product == 2))
    };
    for opt in [options(Combine::All), named([L; 3])] {
        let why = phaseref::calibrate(&without(&weak, dead), &opt).unwrap_err().to_string();
        println!("{why}");
        assert!(
            why.contains("BB has no product with its second (Y, or L as the file labels it) feed detected"),
            "{why}"
        );
    }
}

/// A phase between X and Y that changed where nothing measured it (a scan of the bright source
/// that measures none, and a calibrator too weak to show it) is seen in the cross hands it
/// leaves, scan by scan, and refused. A scan that measures none is said.
#[test]
fn a_phase_between_x_and_y_that_changed_is_refused() {
    // (in the first of the two scans of BRIGHT the feeds are parallel or crossed)
    let still = phaseref::calibrate(&data(&linear_run(1), false), &options(Combine::All)).unwrap();
    let said = still.warnings.iter().find(|w| w.contains("is not measured in the scan on BRIGHT of")).unwrap();
    println!("{said}");
    assert!(said.starts_with("the phase between X and Y of AA, BB, CC is not measured"), "{said}");

    // the Y feed of BB goes a quarter turn in the 55 minutes between the two scans
    let mut weak = linear_run(1);
    weak.hands.drift = vec![[0.0; 2]; 3 * 2 * 4];
    weak.hands.drift[(2 + 1) * 4..(2 + 2) * 4].fill([std::f64::consts::FRAC_PI_2 / 3300.0, 0.0]);
    for opt in [options(Combine::All), named([L; 3])] {
        let why = phaseref::calibrate(&data(&weak, false), &opt).unwrap_err().to_string();
        println!("{why}");
        assert!(
            why.contains("with linear feeds at AA, BB, CC the cross hands are still above 0.25")
                && why.contains("BB 0.")
                && why.contains("a phase between X and Y that changed where nothing measured it"),
            "{why}"
        );
    }
}

/// A bright source polarized by 20 % does not make linear feeds circular, and does not make a
/// choice between kinds that it cannot tell.
#[test]
fn a_polarized_source_does_not_choose_the_kinds() {
    let mut weak = linear_run(1);
    weak.hands.polarization = vec![[0.0; 2], [0.0; 2], [0.0; 2], [0.12, 0.16]];
    let found = phaseref::calibrate(&data(&weak, false), &options(Combine::All)).unwrap();
    assert_eq!(kinds(&found), vec![(L, Known::CrossHands, false); 3]);
    let (low, high) = kept(&found);
    println!("three linear stations, BRIGHT polarized by 20 %: amplitude {low:.3} to {high:.3}");
    assert!(low > 0.95 && high < 1.05, "{low} {high}");
    // what it leaves after the conversion is said, with what else leaves it
    assert!(found.warnings.iter().any(|w| w.contains("A source polarized by that much")), "{:?}", found.warnings);

    // a linear station and two circular ones: the other way round fits as well
    let feeds = [L, C, C];
    let mut weak = with(1, [Mount::XyEast, Mount::Equatorial, Mount::AltAz], feeds);
    weak.hands.polarization = vec![[0.0; 2], [0.0; 2], [0.0; 2], [0.2, 0.0]];
    let why = phaseref::calibrate(&data(&weak, false), &options(Combine::All)).unwrap_err().to_string();
    assert!(why.contains("the four products do not tell what the feeds are"), "{why}");
    let told = phaseref::calibrate(&data(&weak, false), &named(feeds)).unwrap();
    let (low, high) = kept(&told);
    assert!(low > 0.95 && high < 1.05, "{low} {high}");
}

/// What leakage costs: twelve runs of three linear stations on six sets of mounts whose feeds
/// leak a tenth each, at phases of their own, with the feeds named. Leakage is not taken out.
/// Every scan is made with the phase between X and Y of its own time, so that phases which
/// leakage moves from one scan to the next are no reason to refuse a run: the cost is in the
/// amplitude, a tenth at the most here, and a warning names the stations.
#[test]
fn what_leakage_costs() {
    use Mount::{AltAz, Equatorial, XyEast};
    let mounts = [
        [XyEast, Equatorial, AltAz],
        [AltAz, AltAz, AltAz],
        [XyEast, AltAz, AltAz],
        [Equatorial, AltAz, AltAz],
        [AltAz, XyEast, Equatorial],
        [AltAz, AltAz, Equatorial],
    ];
    let runs: Vec<Option<(f64, f64, bool)>> = (1..=12u64)
        .into_par_iter()
        .map(|seed| {
            let mut weak = with(seed, mounts[seed as usize % mounts.len()], [L; 3]);
            let turn = seed as f64;
            let leak = |k: usize| {
                let k = k as f64;
                [Complex::from_polar(0.1, 1.0 + k + 0.7 * turn), Complex::from_polar(0.1, 1.3 * turn - 2.0 * k)]
            };
            weak.hands.leak = (0..3).map(leak).collect();
            let result = phaseref::calibrate(&data(&weak, false), &named([L; 3])).ok()?;
            let warned = result.warnings.iter().any(|w| w.contains("Feeds that leak that much"));
            Some((xy_misses(&result, &weak).0, kept(&result).0, warned))
        })
        .collect();
    let made: Vec<(f64, f64, bool)> = runs.iter().flatten().copied().collect();
    let mut far: Vec<f64> = made.iter().map(|r| r.0.to_degrees()).collect();
    far.sort_by(f64::total_cmp);
    let least = made.iter().map(|r| r.1).fold(f64::INFINITY, f64::min);
    let warned = made.iter().filter(|r| r.2).count();
    println!(
        "feeds that leak a tenth: {} of {} runs made, the others refused; the worst phase between X and Y of a run \
         {:.0} deg off in the median and {:.0} deg at the most; the least amplitude {least:.3}; {warned} warned",
        made.len(),
        runs.len(),
        far[far.len() / 2],
        far[far.len() - 1]
    );
    assert!(made.len() >= 8 && far[far.len() - 1] < 25.0 && least > 0.88 && warned >= 6, "{made:?}");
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

/// Where the tone of the target is in the stepping run: the band and the channel.
const TONE: (usize, usize) = (1, 5);

/// A run with linear feeds whose phases between X and Y step and drift, a target that is a tone
/// in the hand R, and the same target in a zoom band of another correlation.
struct Stepping {
    weak: WeakRun,
    /// The zoom band about the tone: 8 channels of 31.25 kHz, the tone in the fourth.
    zoom: WeakRun,
    /// The stations whose Y feed is set anew, and when [s of the run].
    steps: [(usize, f64); 2],
}

/// A scan of BRIGHT, ten cycles of CAL, TARGET, CAL, CHECK and BRIGHT once more, with the weak
/// calibrator of [`long_run`] (`snr` times as strong) and the three mounts. TARGET is a tone of
/// 6 Jy in one channel of the second band, all of it in the hand R. The electronics of the Y
/// feed of AA are set anew in the fourth scan of CHECK (another phase in every band, and 1.5 ns)
/// and those of BB in the eighth scan of TARGET (another phase in every band); the Y feed of AA
/// drifts by -0.3 rad an hour and that of CC by 0.4.
fn stepping_run(seed: u64, snr: f64) -> Stepping {
    stepping(seed, snr, 1)
}

/// [`stepping_run`] with the target under `names` names, one after the other from cycle to cycle
/// (a spacecraft that the correlator has under one name per pointing): TARGET, TARGET-B and
/// TARGET-C, a few arc seconds apart.
fn stepping(seed: u64, snr: f64, names: usize) -> Stepping {
    let template = weak_run(seed, 8, 20.0);
    let array = Array::at(&[(36.0, -106.0), (31.0, -104.0), (40.0, -90.0)]);
    let mut sources = vec![
        Pointing::new("CAL", 150.0, 62.0, 1.0, 60.0),
        Pointing::new("TARGET", 150.0, 63.5, 6.0, 210.0),
        Pointing::new("CHECK", 152.0, 61.0, 1.0, 210.0),
        Pointing::new("BRIGHT", 120.0, 70.0, 7.4, 180.0),
    ];
    sources[1].offset = [0.8 * MAS, -0.5 * MAS];
    for (k, name) in ["TARGET-B", "TARGET-C"].into_iter().enumerate().take(names - 1) {
        let mut more = Pointing::new(name, 150.0 + 0.002 * (k + 1) as f64, 63.5 + 0.001 * (k + 1) as f64, 6.0, 210.0);
        more.offset = sources[1].offset;
        sources.push(more);
    }
    let tones: Vec<usize> = [1, 4, 5].into_iter().take(names).collect();
    let cycles: Vec<usize> = (0..10).flat_map(|k| [0, tones[k % names], 0, 2]).collect();
    let schedule = [vec![3], cycles, vec![3]].concat();
    let observe = |freq: Vec<f64>, channel_width: f64, tone: usize| {
        let plan = Nodding {
            sources: sources.clone(),
            schedule: schedule.clone(),
            slew: 15.0,
            integration: 20.0,
            channels: 8,
            sidereal_time: (150.0f64 + 106.0 - 60.0).to_radians(),
            freq,
            channel_width,
            ..Default::default()
        };
        let mut run = array.nod(&plan);
        run.corrupt(&template.clocks);
        // the target is a tone: nothing of it outside one channel
        let per_row = run.freq.len() * run.channels;
        for row in (0..run.rows()).filter(|r| tones.contains(&run.source[*r])) {
            let cells = run.vis[row * per_row..(row + 1) * per_row].iter_mut().enumerate();
            cells.filter(|(k, _)| *k != tone).for_each(|(_, v)| *v = Complex::new(0.0, 0.0));
        }
        run
    };
    let width = template.run.channel_width;
    let run = observe(template.run.freq.clone(), width, TONE.0 * 8 + TONE.1);
    // the middle of the n-th scan of a source [s of the run]
    let middle_of = |sources: &[usize], nth: usize| -> f64 {
        let of = |r: &usize| sources.contains(&run.source[*r]);
        let mut scans: Vec<u32> = (0..run.rows()).filter(of).map(|r| run.scan[r]).collect();
        scans.dedup();
        let times: Vec<f64> = (0..run.rows()).filter(|r| run.scan[*r] == scans[nth]).map(|r| run.time[r]).collect();
        (times[0] + times[times.len() - 1]) / 2.0
    };
    let steps = [(0, middle_of(&[2], 3)), (1, middle_of(&tones, 7))];
    let mut hands = template.hands.clone();
    hands.sigma /= snr;
    hands.mounts = vec![Mount::XyEast, Mount::Equatorial, Mount::AltAz];
    hands.feeds = vec![Kind::Linear; 3];
    hands.circular = vec![0.0, 1.0, 0.0, 0.0, 1.0, 1.0];
    hands.steps = vec![
        Reset { station: 0, hand: 1, time: steps[0].1, change: [2.0, -1.4, 2.6, 1.2].map(|x| [x, 1.5e-9]).to_vec() },
        Reset { station: 1, hand: 1, time: steps[1].1, change: [-1.7, 2.3, 1.3, -2.4].map(|x| [x, 0.0]).to_vec() },
    ];
    hands.drift = (0..24)
        .map(|k| match k / 4 {
            1 => [-0.3 / 3600.0, 0.0],
            5 => [0.4 / 3600.0, 0.0],
            _ => [0.0, 0.0],
        })
        .collect();
    // the zoom band: the electronics of the band the tone is in, where the tone is
    let narrow = 31.25e3;
    let tone = run.frequency(TONE.0, TONE.1);
    let zoom = observe(vec![tone - 3.0 * narrow], narrow, 3);
    let away = TAU * (tone + 0.5 * narrow - (run.frequency(TONE.0, 0) + 3.5 * width));
    let there = |x: [f64; 2]| [x[0] - away * x[1], x[1]];
    let of_band = |all: &[[f64; 2]]| -> Vec<[f64; 2]> { (0..6).map(|k| there(all[k * 4 + TONE.0])).collect() };
    let mut narrowed = hands.clone();
    narrowed.electronics = of_band(&hands.electronics);
    narrowed.drift = of_band(&hands.drift);
    narrowed.steps.iter_mut().for_each(|r| r.change = vec![there(r.change[TONE.0])]);
    // (a tone is as strong in a narrow channel as in a wide one, and the noise is less)
    narrowed.sigma = hands.sigma * (narrow / width).sqrt();
    Stepping {
        weak: WeakRun { run, hands, ..template.clone() },
        zoom: WeakRun { run: zoom, hands: narrowed, ..template },
        steps,
    }
}

/// The phase [rad] by which the Y feed of a station is ahead of its X feed in a band at a time
/// [s of the run], with the steps and the drifts of the run.
fn between_at(weak: &WeakRun, station: usize, band: usize, time: f64) -> f64 {
    let h = &weak.hands;
    let drift = |hand: usize| h.drift.get((station * 2 + hand) * 4 + band).map_or(0.0, |d| d[0]);
    let set_anew: f64 = h
        .steps
        .iter()
        .filter(|r| r.station == station && time >= r.time)
        .map(|r| if r.hand == 1 { r.change[band][0] } else { -r.change[band][0] })
        .sum();
    between(weak, station, band)[0] + (drift(1) - drift(0)) * time + set_anew
}

/// The seconds of the day at which the run starts: the times of the data count from there.
fn start_of(weak: &WeakRun) -> f64 {
    // A round trip through fractional MJD can move a midpoint across a step.
    weak.start.sec()
}

/// What the phases between X and Y that were followed keep of the calibrator: the least, over
/// its scans, baselines and bands, of the cosine of half the sum of the errors of the two
/// stations (a hand made with a phase that is off by `e` is `cos(e / 2)` of itself and the rest
/// of the other hand, and the two stations add up at worst); how many scans, stations and
/// bands there are, how many of them have no phase, and the largest error [rad].
fn kept_on_calibrator(result: &PhaseRef, weak: &WeakRun) -> (f64, usize, usize, f64) {
    let feeds = result.feeds.as_ref().unwrap();
    let run = &weak.run;
    let mut scans: Vec<u32> = (0..run.rows()).filter(|r| run.source[*r] == 0).map(|r| run.scan[r]).collect();
    scans.dedup();
    let (mut least, mut of, mut without, mut far) = (1.0f64, 0, 0, 0.0f64);
    for scan in scans {
        let times: Vec<f64> = (0..run.rows()).filter(|r| run.scan[*r] == scan).map(|r| run.time[r]).collect();
        let time = (times[0] + times[times.len() - 1]) / 2.0;
        for band in 0..4 {
            let off: Vec<Option<f64>> = (0..3)
                .map(|s| {
                    let at = feeds.track.at(s, band, start_of(weak) + time).ok().filter(|at| at.sigma <= 0.35)?;
                    Some(wrap(at.phase - between_at(weak, s, band, time)).abs())
                })
                .collect();
            of += 3;
            without += off.iter().filter(|x| x.is_none()).count();
            for (a, b) in [(0, 1), (0, 2), (1, 2)] {
                if let (Some(a), Some(b)) = (off[a], off[b]) {
                    least = least.min(((a + b) / 2.0).cos());
                    far = far.max(a).max(b);
                }
            }
        }
    }
    (least, of, without, far)
}

fn tone_options() -> Options {
    Options { target_circular: Some(Hand::Right), ..options(Combine::All) }
}

/// Linear feeds whose phases between X and Y step by more than a radian and drift, a weak
/// calibrator, and a target that is a circularly polarized tone: the feeds are told by their
/// cross hands without being named, the two steps are found at their stations and times and
/// not smoothed over, the bands without the tone follow the drift it shows, the phases that
/// were followed keep 0.95 or more of the calibrator in every scan, baseline and band, and over
/// 100 realizations of the noise the station solutions are off the truth by their errors, with
/// no bias.
#[test]
fn a_tone_follows_phases_between_x_and_y_that_step_and_drift() {
    let trials = 100;
    let clean = stepping_run(0, 1.0).weak;
    let expected: Vec<(f64, f64)> = (0..3).map(|s| common(&clean, s)).collect();
    let nu = (clean.run.frequency(0, 0) + clean.run.frequency(3, clean.run.channels - 1)) / 2.0;
    type Out = (f64, usize, usize, f64, Vec<[f64; 4]>, [usize; 4]);
    let out: Vec<Out> = (1..=trials)
        .into_par_iter()
        .map(|seed| {
            let stepping = stepping_run(seed, 1.0);
            let weak = &stepping.weak;
            let result = phaseref::calibrate(&data(weak, false), &tone_options()).unwrap();
            assert_eq!(kinds(&result), vec![(Kind::Linear, Known::CrossHands, false); 3], "{seed}");
            let feeds = result.feeds.as_ref().unwrap();
            let tone = feeds.tone.as_ref().unwrap();
            assert_eq!((tone.hand, tone.confirmed, tone.bands.len()), (Hand::Right, Some(true), 1), "{seed}");
            assert_eq!((tone.bands[0].0, tone.bands[0].1), (TONE.0, (TONE.1, TONE.1 + 1)), "{seed}");
            // the steps: one at each of the two stations, between the two times it is said to
            // be between, which are a measurement of the tone or two apart, or a scan
            let steps = &feeds.track.steps;
            assert_eq!(steps.iter().map(|s| s.station).collect::<Vec<_>>(), vec![0, 1], "{seed}: {steps:?}");
            for (step, (_, time)) in steps.iter().zip(stepping.steps) {
                let at = start_of(weak) + time;
                assert!(step.from <= at && at <= step.to && step.to - step.from < 400.0, "{seed}: {step:?} {at}");
            }
            // and no integration of any source has a phase of the wrong side of a step (they
            // are 1.2 rad and more): at every time of the data a phase that is given is right
            let mut times = weak.run.time.clone();
            times.dedup();
            for time in times {
                for (station, band) in (0..3).flat_map(|s| (0..4).map(move |b| (s, b))) {
                    let Ok(at) = feeds.track.at(station, band, start_of(weak) + time) else { continue };
                    let off = wrap(at.phase - between_at(weak, station, band, time)).abs();
                    assert!(at.sigma > 0.35 || off < 0.5, "{seed}: {station} {band} at {time}: {off} {at:?}");
                }
            }
            // the bands the tone is not in follow its drift, each at its own level
            let carried = &feeds.track.carried;
            assert!(carried.len() >= 9 && carried.iter().all(|c| c.from == TONE.0), "{seed}: {carried:?}");
            assert!(result.notes.iter().any(|n| n.contains("The size of a step is never taken from another band")));
            // what is said of the cross hands is what was measured: a cross hand that is not
            // detected is under a limit, not 0.00
            let said: Vec<&String> = result.notes.iter().filter(|n| n.contains("cross hands (RL, LR)")).collect();
            assert!(said.len() == 1 && !said[0].contains(" 0.00"), "{seed}: {said:?}");
            assert!(feeds.cross_of >= 12 && feeds.cross_as_labeled > 0.5 && feeds.cross_converted < 0.1, "{seed}");
            let (least, of, without, far) = kept_on_calibrator(&result, weak);
            let mut normalized = Vec::new();
            for s in result.solutions.iter().filter(|s| s.station != result.reference) {
                let Outcome::Solved(x) = s.outcome else { continue };
                let clock = weak.clocks.clock[s.station] + weak.clocks.clock_rate[s.station] * (s.time - 3600.0);
                let (phase, delay) = expected[s.station];
                // what the phase between X and Y that was used is off by, over the bands
                let off = |station: usize| -> f64 {
                    let of = |band: usize| {
                        let at = feeds.track.at(station, band, s.time).unwrap();
                        wrap(at.phase - between_at(weak, station, band, s.time - start_of(weak)))
                    };
                    (0..4).map(of).sum::<f64>() / 4.0
                };
                let half = (off(s.station) - off(result.reference)) / 2.0;
                let raw = wrap(x.phase - phase + TAU * nu * clock);
                normalized.push([
                    raw / x.sigma_phase,
                    (x.delay - clock - delay) / x.sigma_delay,
                    (x.rate - weak.clocks.clock_rate[s.station]) / x.sigma_rate,
                    (raw + half) / x.sigma_phase,
                ]);
            }
            assert_eq!(result.reference, 0);
            (least, of, without, far, normalized, result.outcomes())
        })
        .collect();
    let least = out.iter().map(|o| o.0).fold(f64::INFINITY, f64::min);
    let (of, without): (usize, usize) = out.iter().fold((0, 0), |(a, b), o| (a + o.1, b + o.2));
    let far = out.iter().map(|o| o.3).fold(0.0, f64::max);
    let solved: usize = out.iter().map(|o| o.5[0]).sum();
    let scans: usize = out.iter().map(|o| o.5.iter().sum::<usize>()).sum();
    println!(
        "stepping X-Y phases, {trials} runs: the calibrator keeps {least:.3} or more; {without} of {of} scans, \
         stations and bands without a phase; the phase furthest off by {:.1} deg; {solved} of {scans} station \
         solutions",
        far.to_degrees()
    );
    assert!(least >= 0.95 && 50 * without <= of, "{least} {without} {of}");
    assert!(solved * 20 >= scans * 19, "{solved} {scans}");
    for (k, name) in ["phase", "delay", "rate"].into_iter().enumerate() {
        let values: Vec<f64> = out.iter().flat_map(|o| o.4.iter().map(move |z| z[k])).collect();
        let (mean, rms) = moments(&values);
        println!("  {name}: {} solutions off by {mean:+.3} of their errors in the mean, {rms:.3} rms", values.len());
        // (the phase and the delay of a station hold half of what the phase and the delay
        // between its X and Y are off by, a few degrees here, beside their own noise: the
        // target is made with the same and loses it again. The level of the tone is from the
        // scans of the calibrator, to 2 deg, and that is in all of them)
        assert!(mean.abs() < 0.15 && (0.85..1.45).contains(&rms), "{name}: mean {mean:.3}, rms {rms:.3}");
    }
    // and that is all the phases have beyond their errors: with half of what the phases between
    // X and Y of the station and of the reference are off by taken out, they are their errors
    let values: Vec<f64> = out.iter().flat_map(|o| o.4.iter().map(|z| z[3])).collect();
    let (mean, rms) = moments(&values);
    println!(
        "  phase without half of what the phases between X and Y are off by: {mean:+.3} in the mean, {rms:.3} rms"
    );
    assert!(mean.abs() < 0.1 && (0.92..1.1).contains(&rms), "mean {mean:.3}, rms {rms:.3}");
}

/// The same run with nothing but its two scans of the bright source to say what the phases
/// between X and Y are: they differ across the run, that is taken for the step it is, and
/// nothing between the two scans is calibrated with a phase that nothing measures. The run
/// fails, and says why.
#[test]
fn two_bright_scans_do_not_carry_a_phase_that_steps() {
    let stepping = stepping_run(1, 1.0);
    let alone = Options { xy_calibrator: false, ..options(Combine::All) };
    let why = phaseref::calibrate(&data(&stepping.weak, false), &alone).unwrap_err().to_string();
    println!("{why}");
    for said in ["no visibility of CAL has a phase between X and Y", "the phases step, AA by", "BB by", "CC by"] {
        assert!(why.contains(said), "{said}: {why}");
    }
    // one labeled product of the same data, band by band together, is the way that is left
    let bands = Options { polarization: Some(Polarization::Product(-1)), ..options(Combine::Bands) };
    let (tables, products) = four(&stepping.weak, false);
    let one = Data::from_idi(&tables, &products[..1], Polarization::Product(-1), &BANDS, input()).unwrap();
    let result = phaseref::calibrate(&one, &bands).unwrap();
    println!("one labeled product, bands together: {:?} station solutions", result.outcomes());
    assert!(result.feeds.is_none() && result.outcomes()[0] >= 20);
}

/// The tone taken for the other hand: every phase between X and Y that it gives is half a turn
/// from what the scans of the calibrator give next to it in time, at every station. That is
/// said, with the hand to give, and taken out: the phases are what they are with the right hand.
#[test]
fn the_other_hand_of_the_tone_is_told_and_taken_out() {
    let stepping = stepping_run(1, 1.0);
    let other = Options { target_circular: Some(Hand::Left), ..options(Combine::All) };
    let result = phaseref::calibrate(&data(&stepping.weak, false), &other).unwrap();
    let feeds = result.feeds.as_ref().unwrap();
    let tone = feeds.tone.as_ref().unwrap();
    let said: Vec<&String> = result.warnings.iter().filter(|w| w.contains("it is the other one")).collect();
    println!("{said:?}");
    assert!(said.len() == 1 && said[0].contains("--target-circular R says it") && said[0].contains("half a turn"));
    assert_eq!((tone.hand, tone.confirmed), (Hand::Left, Some(false)));
    let levels: Vec<_> = tone.levels.iter().filter(|l| l.taken).collect();
    assert_eq!(levels.iter().map(|l| l.station).collect::<Vec<_>>(), vec![0, 1, 2], "{levels:?}");
    assert!(levels.iter().all(|l| wrap(l.offset - PI).abs() < 0.2 && l.measurements >= 10), "{levels:?}");
    assert_eq!(feeds.track.steps.iter().map(|s| s.station).collect::<Vec<_>>(), vec![0, 1]);
    let (least, of, without, far) = kept_on_calibrator(&result, &stepping.weak);
    println!(
        "the other hand: the calibrator keeps {least:.3} or more, {without} of {of} without a phase, {far:.2} rad"
    );
    assert!(least >= 0.95 && 50 * without <= of, "{least} {without} {of}");
}

/// A tone that is not all in one hand: an ellipse of axial ratio 2 (0.8 of it circular and 0.6
/// linear), which a spacecraft antenna gives off its axis. Taken as circular it gives every
/// station a phase between X and Y that is off by an amount of its own, up to 37 deg, and that
/// changes with the feed angle. The scans of the calibrator next to the tone say what each
/// station has of it: that is taken out and told per station, the steps are found where they
/// are, and the calibrator keeps 0.95 or more. With the hand at face value it does not.
#[test]
fn a_tone_that_is_not_all_in_one_hand_is_leveled_on_the_scans() {
    let mut low = (1.0f64, 1.0f64);
    for seed in 1..=4 {
        let mut stepping = stepping_run(seed, 1.0);
        let angle = 0.3 + seed as f64;
        stepping.weak.hands.circular[1] = 0.8;
        stepping.weak.hands.polarization = vec![[0.0; 2], [0.6 * (2.0 * angle).cos(), 0.6 * (2.0 * angle).sin()]];
        let weak = &stepping.weak;
        let result = phaseref::calibrate(&data(weak, false), &tone_options()).unwrap();
        let feeds = result.feeds.as_ref().unwrap();
        let tone = feeds.tone.as_ref().unwrap();
        let levels: Vec<_> = tone.levels.iter().filter(|l| l.taken).collect();
        println!(
            "seed {seed}: {:?}",
            levels
                .iter()
                .map(|l| (l.station, l.offset.to_degrees().round(), l.sigma.to_degrees().round()))
                .collect::<Vec<_>>()
        );
        assert_eq!(levels.iter().map(|l| l.station).collect::<Vec<_>>(), vec![0, 1, 2], "{seed}: {levels:?}");
        assert!(levels.iter().all(|l| l.offset.abs() < 0.75 && l.sigma < 0.2), "{seed}: {levels:?}");
        assert_eq!(feeds.track.steps.iter().map(|s| s.station).collect::<Vec<_>>(), vec![0, 1], "{seed}");
        for (step, (_, time)) in feeds.track.steps.iter().zip(stepping.steps) {
            let at = start_of(weak) + time;
            assert!(step.from <= at && at <= step.to && step.to - step.from < 400.0, "{seed}: {step:?} {at}");
        }
        let (least, of, without, _) = kept_on_calibrator(&result, weak);
        assert!(50 * without <= of, "{seed}: {without} {of}");
        low.0 = low.0.min(least);
        // the same with nothing taken out of the tone: what the scans are for
        let mut at_face = result.clone();
        let track = &feeds.track;
        let mut points: Vec<Vec<doppio::xy::Point>> = Vec::new();
        for (station, band) in (0..3).flat_map(|s| (0..4).map(move |b| (s, b))) {
            let level = levels.iter().find(|l| (l.station, l.band) == (station, band)).map_or(0.0, |l| l.offset);
            let back = |p: &doppio::xy::Point| doppio::xy::Point {
                phase: if p.offset != 0.0 { wrap(p.phase + level) } else { p.phase },
                ..*p
            };
            points.push(track.of(station, band).iter().map(back).collect());
        }
        at_face.feeds.as_mut().unwrap().track = doppio::xy::Track::new(3, 4, track.sources.clone(), points);
        low.1 = low.1.min(kept_on_calibrator(&at_face, weak).0);
    }
    println!(
        "a tone of axial ratio 2: the calibrator keeps {:.3} or more; with the tone at face value {:.3}",
        low.0, low.1
    );
    assert!(low.0 >= 0.95 && low.1 < 0.95, "{low:?}");
}

/// The target under three names, one per pointing, as a correlator has a spacecraft: every source
/// with the line of the target is the tone, whatever its name, so that the step in a scan of
/// the second name is found there. And without a word of a tone, a source whose power is in a
/// line is none to measure the feeds on as on a source that is not polarized.
#[test]
fn a_tone_under_several_names_is_one_tone() {
    let stepping = stepping(3, 1.0, 3);
    let weak = &stepping.weak;
    let result = phaseref::calibrate(&data(weak, false), &tone_options()).unwrap();
    let feeds = result.feeds.as_ref().unwrap();
    let tone = feeds.tone.as_ref().unwrap();
    assert_eq!(tone.sources, ["TARGET", "TARGET-B", "TARGET-C"]);
    assert_eq!((tone.confirmed, tone.bands.len(), tone.bands[0].0), (Some(true), 1, TONE.0));
    let said: Vec<&String> = result.notes.iter().filter(|n| n.contains("is taken as a tone")).collect();
    assert!(
        said.len() == 1 && said[0].contains("and 2 more sources with the same line: TARGET-B, TARGET-C"),
        "{said:?}"
    );
    // each name has its measurements, and they are of the tone: away from the middle of the band
    let on = feeds.measurements();
    for name in ["TARGET", "TARGET-B", "TARGET-C"] {
        assert!(on.iter().any(|(source, n)| source == name && *n >= 12), "{name}: {on:?}");
        let k = feeds.track.sources.iter().position(|s| s == name).unwrap();
        let all = (0..3).flat_map(|s| (0..4).flat_map(move |b| feeds.track.of(s, b).iter()));
        assert!(all.filter(|p| p.source == k).all(|p| p.offset != 0.0), "{name}");
    }
    assert_eq!(feeds.track.steps.iter().map(|s| s.station).collect::<Vec<_>>(), vec![0, 1], "{:?}", feeds.track.steps);
    for (step, (_, time)) in feeds.track.steps.iter().zip(stepping.steps) {
        let at = start_of(weak) + time;
        assert!(step.from <= at && at <= step.to && step.to - step.from < 400.0, "{step:?} {at}");
    }
    // (the second is in a scan of TARGET-B, and is found within that scan: a scan is 220 s)
    let within = feeds.track.steps[1].to - feeds.track.steps[1].from;
    assert!(within < 200.0 && feeds.track.sources[feeds.track.steps[1].before] == "TARGET-B", "{within}");
    let (least, of, without, far) = kept_on_calibrator(&result, weak);
    println!(
        "a tone under three names: the calibrator keeps {least:.3} or more, {without} of {of} without a phase, {far:.2} rad"
    );
    assert!(least >= 0.95 && 50 * without <= of, "{least} {without} {of}");
    // nobody says tone: the two other names are no sources to measure feeds on
    let silent = Options { xy_calibrator: true, ..options(Combine::All) };
    match phaseref::calibrate(&data(weak, false), &silent) {
        Ok(result) => {
            let feeds = result.feeds.as_ref().unwrap();
            let on = feeds.measurements();
            assert!(on.iter().all(|(source, _)| !source.starts_with("TARGET")), "{on:?}");
            assert!(result.notes.iter().any(|n| n.contains("TARGET-B, TARGET-C have their power in a line")));
        }
        // (with nothing to follow the steps on between the scans of the calibrator, that is said)
        Err(why) => assert!(!why.to_string().contains("TARGET-"), "{why}"),
    }
}

/// Stations that set their electronics anew for the scans of the bright source (another mode of
/// the backend for a fringe finder): at AA and BB the Y feed has another phase in every band
/// and 8 ns more on those scans than on the scans between them. The phases between X and Y of
/// the bright scans are then not those of the calibrator, and the calibrator has its own: every
/// step is at an end of a bright scan and is said to be between the scans of two sources, not
/// more than that; the calibrator is made with what its own scans show, phase and delay.
#[test]
fn scans_of_a_bright_source_in_another_state_are_told_apart() {
    let mut weak = long_run(2, 5, 4.0);
    let run = &weak.run;
    let mut bright: Vec<u32> = (0..run.rows()).filter(|r| run.source[*r] == 3).map(|r| run.scan[r]).collect();
    bright.dedup();
    assert_eq!(bright.len(), 3);
    let span = |scan: u32| -> (f64, f64) {
        let times: Vec<f64> = (0..run.rows()).filter(|r| run.scan[*r] == scan).map(|r| run.time[r]).collect();
        (times[0], times[times.len() - 1])
    };
    let spans: Vec<(f64, f64)> = bright.iter().map(|scan| span(*scan)).collect();
    let state = [[1.9, -1.2, 2.4, 1.4], [-2.2, 1.6, 1.1, -1.8]];
    let mut steps = Vec::new();
    for (station, phases) in state.iter().enumerate() {
        for (from, to) in &spans {
            let there = phases.map(|x| [x, 8e-9]).to_vec();
            let back = phases.map(|x| [-x, -8e-9]).to_vec();
            steps.push(Reset { station, hand: 1, time: from - 12.0, change: there });
            steps.push(Reset { station, hand: 1, time: to + 12.0, change: back });
        }
    }
    weak.hands.steps = steps;
    let result = phaseref::calibrate(&data(&weak, false), &options(Combine::All)).unwrap();
    let feeds = result.feeds.as_ref().unwrap();
    let start = start_of(&weak);
    // the steps: at the two stations, each at an end of a bright scan, between two sources
    let steps = &feeds.track.steps;
    for station in 0..2 {
        let own: Vec<_> = steps.iter().filter(|s| s.station == station).collect();
        assert_eq!(own.len(), 4, "{station}: {steps:?}");
        for step in own {
            let names = [step.before, step.after].map(|k| feeds.track.sources[k].as_str());
            assert!(names.contains(&"BRIGHT") && names.contains(&"CAL"), "{step:?} {names:?}");
            let edge = |t: f64| step.from - start <= t + 12.0 && t - 12.0 <= step.to - start;
            assert!(spans.iter().any(|(from, to)| edge(*from) || edge(*to)), "{step:?}");
        }
    }
    assert!(steps.iter().all(|s| s.station < 2), "{steps:?}");
    for name in ["AA", "BB"] {
        let said: Vec<&String> = result
            .warnings
            .iter()
            .filter(|w| w.contains(&format!("the phase between X and Y of {name} steps 4 times")))
            .collect();
        assert_eq!(said.len(), 1, "{:?}", result.warnings);
        println!("{}", said[0]);
        for part in [
            "(BRIGHT before, CAL after)",
            "(CAL before, BRIGHT after)",
            "4 of the 4 are between the scans of two sources (CAL and BRIGHT 4)",
            "the data do not say which",
        ] {
            assert!(said[0].contains(part), "{part}: {}", said[0]);
        }
    }
    // the calibrator with its own phases and its own delay, the bright source with its own
    let (least, of, without, far) = kept_on_calibrator(&result, &weak);
    println!(
        "bright scans in another state: the calibrator keeps {least:.3} or more, {without} of {of} without a phase, {far:.2} rad"
    );
    assert!(least >= 0.95 && 50 * without <= of, "{least} {without} {of}");
    let mut delays = (0.0f64, 0.0f64);
    for station in 0..2 {
        for band in 0..4 {
            let of_cal = feeds.track.at(station, band, start + (spans[0].1 + spans[1].0) / 2.0).unwrap();
            let of_bright = feeds.track.at(station, band, start + (spans[1].0 + spans[1].1) / 2.0).unwrap();
            let truth = between(&weak, station, band)[1];
            delays.0 = delays.0.max((of_cal.delay - truth).abs());
            delays.1 = delays.1.max((of_bright.delay - truth - 8e-9).abs());
            let off = wrap(of_bright.phase - between_at(&weak, station, band, (spans[1].0 + spans[1].1) / 2.0));
            assert!(off.abs() < 0.1, "{station} {band}: {off}");
        }
    }
    println!(
        "  delays between X and Y off by {:.2} ns on the calibrator and {:.2} ns on the bright scans at most",
        delays.0 * 1e9,
        delays.1 * 1e9
    );
    assert!(delays.0 < 3e-9 && delays.1 < 0.5e-9, "{delays:?}");
}

/// The tone in another file of the run, a zoom band about it, and none of it in the bands that
/// are calibrated: the phases are followed on that file, at the frequency of the tone in the
/// band it falls in, as well as on the tone in the data.
#[test]
fn the_tone_is_read_from_a_zoom_band_of_another_file() {
    let mut stepping = stepping_run(2, 1.0);
    // (nothing of the target in the data)
    let per_row = 4 * 8;
    for row in (0..stepping.weak.run.rows()).filter(|r| stepping.weak.run.source[*r] == 1) {
        stepping.weak.run.vis[row * per_row + TONE.0 * 8 + TONE.1] = Complex::new(0.0, 0.0);
    }
    let path = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("linear-zoom.fits");
    let (tables, products) = four(&stepping.zoom, false);
    std::fs::write(&path, idi::write_products(&tables, &products)).unwrap();
    let with = Options { tone_file: Some(path.clone()), ..tone_options() };
    let result = phaseref::calibrate(&data(&stepping.weak, false), &with).unwrap();
    std::fs::remove_file(&path).unwrap();
    let feeds = result.feeds.as_ref().unwrap();
    let tone = feeds.tone.as_ref().unwrap();
    assert_eq!((tone.confirmed, tone.bands.len(), tone.bands[0].0, tone.bands[0].1), (Some(true), 1, TONE.0, (3, 4)));
    assert!(tone.file.as_ref().is_some_and(|f| f.ends_with("linear-zoom.fits")));
    assert_eq!(feeds.track.steps.iter().map(|s| s.station).collect::<Vec<_>>(), vec![0, 1]);
    let (least, of, without, far) = kept_on_calibrator(&result, &stepping.weak);
    println!(
        "tone in a zoom band: the calibrator keeps {least:.3} or more, {without} of {of} without a phase, the phase \
         furthest off by {:.1} deg",
        far.to_degrees()
    );
    assert!(least >= 0.95 && without == 0, "{least} {without}");
    // without the hand of the tone the file is not asked, and the data have no tone
    let without = phaseref::calibrate(&data(&stepping.weak, false), &options(Combine::All)).unwrap();
    assert!(without.feeds.as_ref().unwrap().tone.is_none());
}

/// A narrow peak on BRIGHT leaves enough continuum to solve for the feeds. A tone alone
/// cannot play that role, and the refusal should say which source was left out.
#[test]
fn a_bad_channel_does_not_hide_a_bright_continuum() {
    let mut d = data(&linear_run(1), false);
    let bright = d.sources.iter().find(|s| s.name == "BRIGHT").unwrap().id;
    let mut opt = options(Combine::All);
    for only_line in [false, true] {
        for row in 0..d.rows() {
            if d.source[row] != bright {
                continue;
            }
            for h in 0..2 {
                let start = (row * 2 + h) * d.bands.len() * d.n_chan;
                for i in start..start + d.bands.len() * d.n_chan {
                    if i == start + 2 * d.n_chan + 3 {
                        d.vis[i] *= 4.0;
                        d.cross[i] *= 4.0;
                    } else if only_line {
                        d.vis[i] = Complex::default();
                        d.cross[i] = Complex::default();
                    }
                }
            }
        }
        if only_line {
            let why = phaseref::calibrate(&d, &opt).err().unwrap().to_string();
            assert!(why.contains("BRIGHT") && why.contains("line") && why.contains("--align"), "{why}");
        } else {
            for stated in [false, true] {
                if stated {
                    opt.feeds = d.antennas.iter().map(|(_, name)| (name.clone(), Kind::Linear)).collect();
                }
                let result = phaseref::calibrate(&d, &opt).unwrap();
                assert_eq!(result.feeds.unwrap().source, "BRIGHT");
            }
        }
    }
}

#[test]
fn a_step_in_x_puts_the_alignment_at_risk() {
    let mut weak = stepping_run(1, 1.0).weak;
    weak.hands.steps[0].hand = 0;
    let result = phaseref::calibrate(&data(&weak, false), &tone_options()).unwrap();
    assert!(
        result.warnings.iter().any(|w| w.contains("X feed") && w.contains("alignment") && w.contains("AA")),
        "{:?}",
        result.warnings
    );
}

#[test]
fn the_note_on_bands_that_follow_the_tone_has_normal_spacing() {
    let weak = stepping_run(1, 1.0).weak;
    let result = phaseref::calibrate(&data(&weak, false), &tone_options()).unwrap();
    let note = result.notes.iter().find(|n| n.contains("The size of a step is never taken")).unwrap();
    assert!(!note.contains("  "), "{note}");
}
#[test]
fn xy_audit_separates_native_frequencies_and_pointings() {
    let run = stepping(3, 1.0, 3);
    let result = phaseref::calibrate(&data(&run.weak, false), &tone_options()).unwrap();
    let json = result.report();
    let rows = json["feeds"]["measurements"].as_array().expect("unleveled X-Y samples");
    for method in ["products", "joint", "tone"] {
        assert!(rows.iter().any(|r| r["method"] == method), "missing {method}");
    }
    for source in ["TARGET", "TARGET-B", "TARGET-C"] {
        assert!(rows.iter().any(|r| r["source"] == source && r["method"] == "tone"));
    }
    for r in rows {
        assert!(r["feed_angle_deg"].is_number());
        assert!(r["elevation_deg"].as_f64().unwrap().abs() <= 90.);
        let delta = r["frequency_hz"].as_f64().unwrap() - r["band_center_hz"].as_f64().unwrap();
        if r["method"] == "tone" {
            assert!(delta.abs() > 1.);
            assert!(r["delay_ns"].is_null() && r["center_phase_deg"].is_null());
        } else {
            assert_eq!(delta, 0.);
            assert_eq!(r["phase_deg"], r["center_phase_deg"]);
        }
    }
}

#[test]
fn simultaneous_tone_pointings_keep_separate_measurements() {
    let run = stepping(3, 1.0, 3);
    let mut d = data(&run.weak, false);
    let times = |name| {
        let id = d.sources.iter().find(|s| s.name == name).unwrap().id;
        let rows: Vec<_> = (0..d.rows()).filter(|&r| d.source[r] == id).collect();
        let first = d.time[rows[0]];
        (first, rows)
    };
    let (first, _) = times("TARGET");
    let (second, rows) = times("TARGET-B");
    for i in rows {
        if d.time[i] - second < 210. {
            d.time[i] -= second - first;
        }
    }
    let result = phaseref::calibrate(&d, &tone_options()).unwrap();
    let feeds = result.feeds.unwrap();
    for name in ["TARGET", "TARGET-B"] {
        assert!(
            feeds.raw.iter().any(|r| r.method == "tone"
                && feeds.track.sources[r.point.source] == name
                && (r.point.time - first).abs() < 210.),
            "missing {name}"
        );
    }
}
