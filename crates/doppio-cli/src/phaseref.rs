//! `doppio phaseref`: a multi-source file of a phase-referenced observation to calibrated
//! visibilities of the target (and of a check source), the table of station solutions, and the
//! positions relative to the calibrator.

use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

use clap::Args;
use doppio::align::COHERENCE_LIMIT;
use doppio::doppio_image::{ImageOptions, MAS};
use doppio::doppio_io::text::{format_dec_vex, format_ra_vex};
use doppio::doppio_io::uvfits;
use doppio::feed::{Hand, Kind, Mount};
use doppio::image::{self, FitOptions, ImageProvenance, Polarization, PositionFit};
use doppio::phaseref::{self, Calibrated, Combine, ConnectOptions, Options, PhaseRef, Role};
use serde_json::{Value, json};

use crate::image::{decimals, mistake, polarization};
use crate::output::{self, Progress};
use crate::{Global, usage};

/// `A:B`: channels A to B - 1, counted from 0.
fn channels(text: &str) -> Result<(usize, usize), String> {
    let parsed = text.split_once(':').and_then(|(a, b)| Some((a.trim().parse().ok()?, b.trim().parse().ok()?)));
    match parsed {
        Some((a, b)) if a < b => Ok((a, b)),
        _ => Err("FIRST:END expected, channels counted from 0 and END not included, as in 12:14".to_string()),
    }
}

/// The hand of a circularly polarized tone.
fn hand(text: &str) -> Result<Hand, String> {
    Hand::parse(text).ok_or_else(|| "R or L expected".to_string())
}

/// What `--combine` fits together.
fn combine(text: &str) -> Result<Combine, String> {
    Combine::parse(text).ok_or_else(|| "one of bands, hands, all, none expected".to_string())
}

/// `NAME=TYPE`: the mount of a station.
fn mount(text: &str) -> Result<(String, Mount), String> {
    let kinds = || Mount::ALL.map(Mount::name).join(", ");
    let (name, kind) = text.split_once('=').ok_or_else(|| format!("STATION=TYPE expected, TYPE one of {}", kinds()))?;
    let kind = Mount::parse(kind).ok_or_else(|| format!("a mount is one of {}", kinds()))?;
    Ok((name.trim().to_string(), kind))
}

/// `NAME=KIND`: the feeds of a station.
fn feeds(text: &str) -> Result<(String, Kind), String> {
    let (name, kind) = text.split_once('=').ok_or("STATION=KIND expected, KIND linear or circular")?;
    let kind = Kind::parse(kind).ok_or("feeds are linear or circular")?;
    Ok((name.trim().to_string(), kind))
}

#[derive(Args)]
#[command(after_help = "\
Examples:
  doppio phaseref exp.FITS --calibrator J1232-0224 --target MEX --check J1243-0218
  doppio phaseref exp.FITS --calibrator WEAK --target SC --combine all --align 3C84
  doppio phaseref exp.FITS --calibrator CAL --target SC --target-channels 420:424 -o calibrated
  doppio position calibrated/SC.uvf --bootstrap 1000      the target again, with every option
  doppio phaseref exp.FITS --calibrator CAL --target SC --reference EF --solint 60 --json

In every scan of the calibrator (or every --solint seconds of it) the phase, delay and rate of
each station against the reference station are fitted to all baselines at once, each band on
its own; a station that is not detected has no solution there, not a guessed one. The solutions
are then joined in time: the rates measured in two neighboring scans say how many turns the phase
made between them. Where two scans do not settle that (the prediction is uncertain by a good
part of a turn), all scans of the station are fitted together with a phase that changes smoothly,
and a gap is bridged only where one number of turns stands clear of every other, however stiff
the run allows the phase to be (--no-connect-run leaves it out). A gap that stays open, or one
across which the phase jumps by more than --max-jump, is not bridged, and the visibilities in it
are left out and counted. The target and the check source are corrected with the solutions
interpolated to the time of each visibility and evaluated at the frequency of each channel:
the phase at the middle of the band, turned by 2 pi delay (nu - nu_mid). Then the channels of a
band are averaged. The target is never calibrated on itself.

A calibrator too weak for one band in one hand: --combine fits a station's bands (bands), the RR
and LL of each band (hands) or everything (all) at once, one phase at the middle of what is
fitted, one delay across it and one rate, with sqrt(bands x hands) the sensitivity. For that the
bands and hands are first aligned on a bright source (--align, or the source of the file whose
alignment has the smallest errors): in each of its scans every band and hand is fitted by itself,
and what each has apart from the others, a phase and a delay per station, is taken out of every
source. That is taken to be the same on every source, linear in time between two such scans and
constant outside them; a change beyond the errors is reported. The rotation of the feeds, which
turns RR and LL in opposite directions and differently on every source, is taken out first, by the
mount the file states for each station (--mount where the file is wrong; a mount that is not
handled is refused). The coherence line says what the bands and hands of a station add up to on
the calibrator against the sum of their amplitudes: 1 if the alignment holds. A delay across
bands that leave gaps is ambiguous by one over their spacing: it is settled by the delay each
band has by itself, or the station has no solution there (delay ambiguous). Not removed: the
curvature of the ionosphere's phase across the bands (0.002 deg per TEC unit over 128 MHz at
8.4 GHz, 0.011 at 5 GHz).

Linear feeds: RR and LL are one signal in two copies for circular feeds alone. One product of
linear feeds holds a source by the cosine of the angle between the feeds of its two stations,
and the rest is in the cross products. Where the hands are fitted together and the file has all
four products, those of every baseline of a linear station are made into circular hands first,
R = (X + i exp(-i d) Y) / sqrt 2 and L = (X - i exp(-i d) Y) / sqrt 2, d the phase by which the Y
feed of the station is ahead of its X feed: a phase and a delay per band. That phase drifts and
steps, and it is followed in time on the scans of the bright source, on the calibrator's own scans
(all its products searched together; --no-xy-calibrator leaves that out) and on a target that is
a circularly polarized tone (--target-circular R or L: a spacecraft carrier, in the file or in
--tone-file, a zoom band of the same run). A step is found and not smoothed over; what has no
phase is left out and counted. Which stations are linear: as --feeds says,
as the file says (products XX to YX, or X and Y in its antenna table), else the stations whose
cross hands are above 0.25 of the parallel hands, whatever the labels. Refused: linear feeds
without cross products; a phase between X and Y that nothing determines (it takes a baseline with
feeds 14.5 to 75.5 deg apart, or one to a circular station, in a scan of the bright source); a
tone taken for the wrong hand; phases that step with nothing between to say what they are; and
cross hands still above 0.25 after that, as a source polarized by that much leaves them (below
that its polarization does not move the phase between X and Y: docs/CLI.md says why).

A delay of a station is counted positive when its signal is late. What is removed is what the
calibrator and the source share: clocks, and the part of the troposphere and ionosphere that is
the same toward both. What differs between them stays, and no error bar knows of it: a check
source, a second calibrator treated as a target, shows how large it is.

The positions are offsets from each source's phase center, relative to the coordinates the
calibrator was correlated at, which is assumed a point there. A source whose fitted flux is below
5 of its errors is NOT DETECTED and has no position. FILE is a FITS-IDI file with channels, as
DiFX and SFXC write, or a multi-source UVFITS file.")]
pub struct Phaseref {
    /// A multi-source FITS-IDI or UVFITS file of the calibrator, the target and others
    #[arg(value_name = "FILE")]
    file: PathBuf,
    /// The source the station solutions are fitted on
    #[arg(long, value_name = "NAME")]
    calibrator: String,
    /// The source to calibrate and locate
    #[arg(long, value_name = "NAME")]
    target: String,
    /// A second calibrator treated as a target: its offset shows what the errors are worth
    #[arg(long, value_name = "NAME")]
    check: Option<String>,
    /// Reference station [default: the one in most visibilities of the calibrator, or another
    /// that has solutions in more of its scans]
    #[arg(long, value_name = "STATION")]
    reference: Option<String>,
    /// Seconds of calibrator per solution [default: a scan]
    #[arg(long, value_name = "S", value_parser = crate::products::positive)]
    solint: Option<f64>,
    /// One product (RR, LL, XX, YY, ...) or I, the mean of the parallel hands before the fit
    /// [default: I if the file has it, else its first parallel hand]
    #[arg(long, alias = "polarisation", value_name = "PRODUCT", value_parser = polarization)]
    polarization: Option<Polarization>,
    /// Bands (IFs) to read, counted from 0 [default: all]
    #[arg(long, value_delimiter = ',', value_name = "N")]
    band: Vec<usize>,
    /// Fit together: bands (all bands of one hand), hands (RR and LL of each band), all, or none
    #[arg(long, value_name = "WHAT", default_value = "none", value_parser = combine)]
    combine: Combine,
    /// The bright source the bands and hands are aligned on [default: the source of the file,
    /// other than the target and the check source, whose alignment has the smallest errors]
    #[arg(long, value_name = "NAME")]
    align: Option<String>,
    /// Take the rotation of the feeds out [default: with --combine]
    #[arg(long, overrides_with = "no_feed_rotation")]
    feed_rotation: bool,
    /// Leave the rotation of the feeds in
    #[arg(long)]
    no_feed_rotation: bool,
    /// The mount of a station where the file has it wrong, STATION=TYPE: altaz, equatorial,
    /// xy-east, xy-north, nasmyth-right, nasmyth-left
    #[arg(long, value_name = "STATION=TYPE", value_parser = mount)]
    mount: Vec<(String, Mount)>,
    /// The feeds of a station, STATION=linear or STATION=circular [default: as the file says,
    /// or linear where the cross hands show it]
    #[arg(long, value_name = "STATION=KIND", value_parser = feeds)]
    feeds: Vec<(String, Kind)>,
    /// The target is a circularly polarized tone of this hand, R or L (a spacecraft carrier,
    /// under every source name that has its line): the phase between X and Y of linear feeds is
    /// followed on it, at the level that the scans of unpolarized sources give it [default
    /// without a value: R]
    #[arg(long, value_name = "HAND", value_parser = hand, num_args = 0..=1, default_missing_value = "R")]
    target_circular: Option<Hand>,
    /// Another file of the run that has the tone of the target (a zoom band), read for the
    /// phase between X and Y alone, on every source with the tone; with --target-circular
    #[arg(long, value_name = "FILE", requires = "target_circular")]
    tone_file: Option<PathBuf>,
    /// Do not search the calibrator's scans, all products together, for the phase between X and
    /// Y of linear feeds (scans that are detected product by product are used all the same)
    #[arg(long)]
    no_xy_calibrator: bool,
    /// Seconds without data that end a scan [default: three integrations, 5 s or more]
    #[arg(long, value_name = "S", value_parser = crate::products::positive)]
    scan_gap: Option<f64>,
    /// Channels of the target to keep, FIRST:END from 0: those of a spacecraft carrier
    #[arg(long, value_name = "A:B", value_parser = channels)]
    target_channels: Option<(usize, usize)>,
    /// Detection significance a station needs for a solution
    #[arg(long, value_name = "X", value_parser = crate::products::positive)]
    detection: Option<f64>,
    /// A gap is bridged if the predicted phase is within half a turn at this many sigma
    #[arg(long, default_value_t = 3.0, value_name = "X", value_parser = crate::products::positive)]
    connect_sigma: f64,
    /// Largest miss of the predicted phase across a gap [deg]; more is a phase jump
    #[arg(long, default_value_t = 90.0, value_name = "DEG", value_parser = crate::products::positive)]
    max_jump: f64,
    /// Decide every gap from its two scans alone, not from the whole run where they leave it open
    #[arg(long)]
    no_connect_run: bool,
    /// Directory for the calibrated visibilities, NAME.uvf per source, and solutions.json
    #[arg(short, long, value_name = "DIR")]
    output: Option<PathBuf>,
    /// Write the table of station solutions and gaps as JSON
    #[arg(long, value_name = "FILE")]
    solutions: Option<PathBuf>,
    /// Calibrate only: fit no positions
    #[arg(long)]
    no_position: bool,
    /// Bootstrap replicates over scans for the position errors; 0: none
    #[arg(long, default_value_t = 200, value_name = "N")]
    bootstrap: usize,
    /// Seed of the bootstrap
    #[arg(long, default_value_t = 1, value_name = "N")]
    seed: u64,
    /// Pixels along one side of the image the fit starts from
    #[arg(long, default_value_t = 512, value_name = "N")]
    npix: usize,
    /// Pixel size [mas] [default: a sixth of the fringe spacing of the longest baseline]
    #[arg(long, value_name = "MAS", value_parser = crate::products::positive)]
    cell: Option<f64>,
}

/// A file name of a source name.
fn file_name(source: &str) -> String {
    let safe = |c: char| if c.is_ascii_alphanumeric() || "+-._".contains(c) { c } else { '_' };
    format!("{}.uvf", source.chars().map(safe).collect::<String>())
}

/// How far the check source is from where it is known to be, in units of its errors.
fn in_sigmas(fit: &PositionFit, source: &Calibrated) -> [f64; 2] {
    let total = total(fit, source);
    [0, 1].map(|k| fit.offset[k] / total[k])
}

/// The errors of an offset [rad], east and north: the larger of the Fisher and the bootstrap
/// error, with what the noise of the calibration adds.
fn total(fit: &PositionFit, source: &Calibrated) -> [f64; 2] {
    let calibration = source.calibration_error().unwrap_or([0.0; 2]);
    [0, 1].map(|k| {
        let own = fit.bootstrap.as_ref().map_or(fit.fisher.sigma[k], |b| b.sigma[k].max(fit.fisher.sigma[k]));
        own.hypot(calibration[k])
    })
}

/// The position of one calibrated source, or why there is none.
type Located = Result<(image::DirtyImage, PositionFit), String>;

fn located(
    result: &PhaseRef,
    source: &Calibrated,
    image_options: &ImageOptions,
    fit_options: &FitOptions,
) -> anyhow::Result<Located> {
    if source.vis.is_empty() {
        return Ok(Err("no visibilities are calibrated".to_string()));
    }
    match image::locate(&source.vis, image_options, fit_options) {
        // (a source that is not detected is told as that)
        Ok(found) if phaseref::not_detected(&found.1).is_some() => Ok(Ok(found)),
        Ok(found) => match result.lobe_not_certain(source, &found.1, image_options) {
            Some(reason) => Ok(Err(reason)),
            None => Ok(Ok(found)),
        },
        Err(e @ doppio::doppio_core::Error::OutOfRange { .. }) => Err(mistake(e)),
        Err(e) => Ok(Err(e.to_string())),
    }
}

fn describe(out: &mut impl Write, result: &PhaseRef) -> std::io::Result<()> {
    let ghz = |f: f64| f / 1e9;
    let (first, last) = (&result.bands[0], &result.bands[result.bands.len() - 1]);
    let combined = result.options.combine;
    writeln!(
        out,
        "data          {}, {}, {} stations, {} bands of {} channels, {:.4} to {:.4} GHz",
        result.format,
        if combined.hands() { "RR and LL" } else { result.polarization.name() },
        result.stations.len(),
        result.bands.len(),
        result.n_chan,
        ghz(first.freq),
        ghz(last.freq + last.ch_width * result.n_chan as f64)
    )?;
    let calibrator = &result.calibrator;
    writeln!(
        out,
        "calibrator    {}  {} {} ({}), taken for a point at these coordinates",
        calibrator.name,
        format_ra_vex(calibrator.ra, 7),
        format_dec_vex(calibrator.dec, 6),
        calibrator.equinox.trim()
    )?;
    let [solved, weak, unsure, absent] = result.outcomes();
    let [phase, delay, rate] = result.typical_errors();
    let per = match result.options.solint {
        Some(s) => format!("{s} s"),
        None => "scan".to_string(),
    };
    if let Some(f) = &result.feeds {
        let linear: Vec<&str> = f.linear().into_iter().map(|s| result.stations[s].as_str()).collect();
        let lacking = match f.undetermined.len() {
            0 => String::new(),
            n => format!("; {n} bands of a station without one"),
        };
        let on: Vec<String> = f.measurements().iter().map(|(name, n)| format!("{name} {n}")).collect();
        let steps = match f.track.steps.len() {
            0 => String::new(),
            1 => "; 1 step".to_string(),
            n => format!("; {n} steps"),
        };
        let left = match f.left_out_part() {
            part if part > 0.0 => format!("; {:.1} % of their visibilities left out", 100.0 * part),
            _ => String::new(),
        };
        let cross = match f.cross_of {
            0 => "cross hands not measured (no scan with two products detected)".to_string(),
            n => format!(
                "cross hands {:.2} of the parallel hands as labeled, {:.2} after (in {n} fringes with two products \
                 or more detected)",
                f.cross_as_labeled, f.cross_converted
            ),
        };
        writeln!(
            out,
            "feeds         linear at {}: X-Y phase followed on {} (measurements){steps}{lacking}{left}; delay first from \
             {}{}; {cross}",
            linear.join(", "),
            on.join(", "),
            f.source,
            if f.chosen { " (chosen)" } else { "" },
        )?;
    }
    if let Some(a) = &result.alignment {
        let stations = result.stations.len();
        let aligned = result.groups.iter().map(|g| a.aligned(stations, g).len()).min().unwrap_or(0);
        let whole = |s: &usize| *s == a.reference || result.groups.iter().all(|g| a.lacking(*s, g).is_empty());
        let partly = match aligned - (0..stations).filter(whole).count().min(aligned) {
            0 => String::new(),
            n => format!(" ({n} not in every band{})", if combined.hands() { " and hand" } else { "" }),
        };
        writeln!(
            out,
            "alignment     on {}{}, {} scan{}: {aligned} of {stations} stations aligned{partly}; median error {:.2} deg",
            a.source,
            if a.chosen { " (chosen)" } else { "" },
            a.scans.len(),
            if a.scans.len() == 1 { "" } else { "s" },
            a.typical_sigma().to_degrees()
        )?;
    }
    let fits = match (combined, result.bands.len()) {
        (Combine::None, n) => format!("{n} bands"),
        (Combine::Hands, n) => format!("{n} bands, RR and LL of each together"),
        (Combine::Bands, n) => format!("1 fit of all {n} bands"),
        (Combine::All, n) => format!("1 fit of all {n} bands, RR and LL together"),
    };
    writeln!(
        out,
        "solutions     reference {}; {} intervals (one per {per}) x {fits}: {solved} station solutions, \
         {weak} not detected, {absent} without data",
        result.stations[result.reference],
        result.intervals.len(),
    )?;
    if unsure > 0 {
        const WHY: [&str; 7] = [
            "with another rate that fits as well",
            "against baselines of their own",
            "not settled",
            "not determined",
            "where the reference has another rate or delay",
            "on baselines that do not lead to the reference",
            "with another delay across the bands that fits as well",
        ];
        let why: Vec<String> =
            result.unsure().iter().zip(WHY).filter(|(n, _)| **n > 0).map(|(n, text)| format!("{n} {text}")).collect();
        writeln!(out, "              {unsure} detected and NOT SOLVED: {}", why.join(", "))?;
    }
    if result.dropped > 0 {
        writeln!(
            out,
            "              {} detected baselines left out of their fits: they do not close with the others",
            result.dropped
        )?;
    }
    if !result.failed.is_empty() {
        writeln!(out, "              {} fits failed, the first: {}", result.failed.len(), result.failed[0].reason)?;
    }
    if solved > 0 {
        writeln!(
            out,
            "              median errors: phase {:.2} deg, delay {:.3} ns, rate {:.4} ps/s",
            phase.to_degrees(),
            delay * 1e9,
            rate * 1e12
        )?;
    }
    if !result.coherence.is_empty() {
        // of a station, the lowest of its fits
        let mut lowest: Vec<(usize, f64)> = Vec::new();
        for c in &result.coherence {
            match lowest.iter_mut().find(|l| l.0 == c.station) {
                Some(l) => l.1 = l.1.min(c.figure),
                None => lowest.push((c.station, c.figure)),
            }
        }
        let list = |below: bool| {
            let of = lowest.iter().filter(|l| (l.1 < COHERENCE_LIMIT) == below);
            of.map(|(s, figure)| format!("{} {figure:.2}", result.stations[*s])).collect::<Vec<_>>().join(", ")
        };
        let low = match list(true) {
            low if low.is_empty() => String::new(),
            low => format!("; BELOW {COHERENCE_LIMIT:.2}: {low}"),
        };
        // on the calibrator itself the alignment is fitted to these very data
        let own = result.alignment.as_ref().is_some_and(|a| a.source == result.calibrator.name);
        let own = if own { " (1 by construction: aligned on the calibrator itself)" } else { "" };
        writeln!(out, "coherence     together over one by one: {}{low}{own}", list(false))?;
    }
    let connection = result.connection();
    // what the file has that could be fitted together and is not
    let more = match (combined, result.bands.len() > 1, result.parallel_hands && result.format == "FITS-IDI") {
        (Combine::None, true, true) => "--combine bands, hands or all",
        (Combine::None, true, false) => "--combine bands",
        (Combine::None, false, true) => "--combine hands",
        _ => "",
    };
    if !more.is_empty() && (weak > 0 || connection.not_unique > 0) {
        writeln!(
            out,
            "              {more} fits the bands and hands of a station together: more is detected, and the \
             rates say more"
        )?;
    }
    let refused = match (connection.not_unique, connection.jumps) {
        (0, 0) => String::new(),
        (n, j) => format!("; NOT BRIDGED: {n} where the number of turns is not certain, {j} phase jumps"),
    };
    // (by two scans, or by those and the whole run)
    let how = match connection.by_run {
        0 => "with the rates".to_string(),
        n => format!("({} by the rates of two scans, {n} by the whole run)", connection.connected - n),
    };
    writeln!(
        out,
        "connection    {} of {} gaps between solutions bridged {how}{refused}",
        connection.connected, connection.gaps
    )?;
    if let Some(run) = result.whole_run() {
        // (the counts are in the line above)
        match run.too_few == run.series {
            true => writeln!(out, "              {}", run.summary())?,
            false => writeln!(out, "              the whole run takes {}", run.rule())?,
        }
        if let Some(rest) = run.rest() {
            writeln!(out, "              {rest}")?;
        }
    }
    if let Some((rms, ratio, gaps)) = result.misses() {
        writeln!(
            out,
            "              the phases miss the predictions by {:.1} deg rms, {ratio:.1} times the errors of the fits \
             ({gaps} gaps, bridged or not)",
            rms.to_degrees()
        )?;
        if result.misses_are_random() && result.misses_are_beyond_the_errors() {
            writeln!(
                out,
                "              THAT IS WHAT RANDOM PHASES GIVE ({:.0} deg rms): the rates carry nothing across the gaps",
                phaseref::RANDOM_MISS.to_degrees()
            )?;
        }
    }
    if let Some(run) = result.whole_run().filter(|run| run.rates_are_beyond_their_errors()) {
        writeln!(
            out,
            "              THE RATES MISS BY {:.1} TIMES THEIR ERRORS or more in half of the stations and bands: the \
             whole run takes the errors that much larger",
            run.rates[1]
        )?;
    }
    Ok(())
}

/// Why the position of the target is not to be trusted ([`phaseref::doubts`]); empty where nothing
/// speaks against it, or there is none.
fn doubts(result: &PhaseRef, positions: &[Option<Located>]) -> Vec<String> {
    let of = |role: Role| {
        let i = result.sources.iter().position(|s| s.role == role)?;
        let fit = &positions[i].as_ref()?.as_ref().ok()?.1;
        phaseref::not_detected(fit).is_none().then_some((&result.sources[i], fit))
    };
    let Some((_, target)) = of(Role::Target) else { return Vec::new() };
    let check = of(Role::Check).map(|(s, fit)| (s.info.source.as_str(), fit.offset, in_sigmas(fit, s)));
    phaseref::doubts(target, in_jy(target), check)
}

/// Whether the fluxes are in Jy and the weights variances: a correlator's file has correlation
/// coefficients, and weights that are no variances.
fn in_jy(fit: &PositionFit) -> bool {
    fit.flux.abs() >= 1e-3
}

fn source_lines(
    out: &mut impl Write,
    source: &Calibrated,
    position: Option<&Located>,
    doubts: &[String],
    unchecked: Option<&str>,
) -> std::io::Result<()> {
    let left = &source.left_out;
    writeln!(out)?;
    writeln!(
        out,
        "{:<13} {}  {} {} ({})",
        source.role.name(),
        source.info.source,
        format_ra_vex(source.info.ra, 7),
        format_dec_vex(source.info.dec, 6),
        source.info.frame
    )?;
    let why = match left.uncalibrated() {
        0 => String::new(),
        _ => format!(
            ": {} in gaps that are not bridged, {} outside the calibrator scans, {} of stations without solutions",
            left.unconnected, left.outside, left.unsolved
        ),
    };
    writeln!(
        out,
        "visibilities  {} calibrated in {} scans, {} left out{why}",
        source.vis.len(),
        source.info.scans,
        left.uncalibrated()
    )?;
    let Some(position) = position else { return Ok(()) };
    let (_, fit) = match position {
        Ok(found) => found,
        Err(reason) => return writeln!(out, "position      NONE: {reason}"),
    };
    if let Some(reason) = phaseref::not_detected(fit) {
        return writeln!(out, "position      {reason}");
    }
    let boot = fit.bootstrap.as_ref();
    let calibration = source.calibration_error();
    let doubts = if source.role == Role::Target { doubts } else { &[] };
    if !doubts.is_empty() {
        writeln!(out, "DO NOT TRUST  this position: {}", doubts.join("; "))?;
    }
    if let Some(unchecked) = unchecked {
        writeln!(out, "NOT CHECKED   {unchecked}")?;
    }
    for (k, axis) in ["east ", "north"].iter().enumerate() {
        let sigma = fit.fisher.sigma[k] / MAS;
        let d = decimals(sigma);
        let boot = boot.map_or(String::new(), |b| format!(", {:.d$} (bootstrap)", b.sigma[k] / MAS));
        let calibration = calibration.map_or(String::new(), |c| format!(", {:.d$} (calibration)", c[k] / MAS));
        // (errors that do not cover what is wrong are not put beside the offset as if they did)
        let errors = match doubts.is_empty() {
            true => format!("+- {sigma:.d$} (Fisher){boot}{calibration}"),
            false => format!("formal errors, too small: {sigma:.d$} (Fisher){boot}{calibration}"),
        };
        writeln!(out, "offset {axis}  {:+.d$} mas  {errors}", fit.offset[k] / MAS)?;
    }
    let (ra, dec) = image::sky_position(source.info.ra, source.info.dec, fit.offset[0], fit.offset[1]);
    writeln!(
        out,
        "position      {} {}  (the phase center plus the offset)",
        format_ra_vex(ra, 8),
        format_dec_vex(dec, 7)
    )?;
    let ambiguous = match fit.lobes.as_ref() {
        Some(search) if search.ambiguous => "; AMBIGUOUS: another lobe fits nearly as well",
        _ => "",
    };
    if in_jy(fit) {
        writeln!(
            out,
            "fit           {:.4} +- {:.4} Jy, reduced chi2 {:.3}, {} scans{ambiguous}",
            fit.flux, fit.fisher.flux, fit.chi2_reduced, fit.scans
        )?;
    } else {
        // a correlator's file: correlation coefficients, and weights that are no variances
        writeln!(
            out,
            "fit           {:.3e} +- {:.1e} in the units of the file, reduced chi2 {:.2e} of its weights, {} scans{ambiguous}",
            fit.flux, fit.fisher.flux, fit.chi2_reduced, fit.scans
        )?;
    }
    match source.role {
        Role::Check => {
            let [east, north] = in_sigmas(fit, source);
            let verdict = if east.abs().max(north.abs()) > 3.0 {
                "MORE THAN 3 SIGMA: its coordinates are off by this, or the errors do not cover what the \
                 calibrator leaves in"
            } else {
                "the errors cover it"
            };
            writeln!(
                out,
                "verdict       from its phase center: {east:+.1} sigma east, {north:+.1} sigma north; {verdict}"
            )
        }
        Role::Calibrator => {
            writeln!(out, "              (calibrated on itself: it sits at its phase center by construction)")
        }
        Role::Target => Ok(()),
    }
}

/// Refuse to write over a file that is read: `--solutions`, `-o` and the files in it, those of
/// `sources`.
fn check_outputs<'a>(global: &Global, args: &Phaseref, sources: impl Iterator<Item = &'a str>) -> anyhow::Result<()> {
    let inputs = [Some(args.file.as_path()), args.tone_file.as_deref()];
    let mut outputs: Vec<PathBuf> = args.solutions.iter().cloned().collect();
    if let Some(dir) = &args.output {
        let mut names: Vec<String> = sources.map(file_name).chain(["solutions.json".to_string()]).collect();
        names.sort();
        names.dedup();
        outputs.push(dir.clone());
        outputs.extend(names.iter().map(|name| dir.join(name)));
    }
    global.check_outputs(inputs.into_iter().flatten(), outputs.iter().map(PathBuf::as_path))
}

pub fn run(global: &Global, args: &Phaseref) -> anyhow::Result<u8> {
    let started = Instant::now();
    let options = Options {
        calibrator: args.calibrator.clone(),
        target: args.target.clone(),
        check: args.check.clone(),
        reference: args.reference.clone(),
        solint: args.solint,
        polarization: args.polarization,
        bands: args.band.clone(),
        scan_gap: args.scan_gap,
        target_channels: args.target_channels,
        limit: args.detection.unwrap_or(Options::new("", "").limit),
        connect: ConnectOptions {
            sigmas: args.connect_sigma,
            max_jump: args.max_jump.to_radians(),
            whole: !args.no_connect_run,
            ..Default::default()
        },
        combine: args.combine,
        align: args.align.clone(),
        feed_rotation: match (args.feed_rotation, args.no_feed_rotation) {
            (true, _) => Some(true),
            (_, true) => Some(false),
            _ => None,
        },
        mounts: args.mount.clone(),
        feeds: args.feeds.clone(),
        target_circular: args.target_circular,
        tone_file: args.tone_file.clone(),
        xy_calibrator: !args.no_xy_calibrator,
    };
    if args.feeds.iter().any(|f| f.1 == Kind::Linear) && !args.combine.hands() {
        return Err(usage(
            "--feeds: the products of linear feeds are put together where the hands are fitted together; give \
             --combine hands or --combine all",
        ));
    }
    if args.target_circular.is_some() && !args.combine.hands() {
        return Err(usage(
            "--target-circular: a tone of the target shows the phase between X and Y of linear feeds where their \
             products are put together; give --combine hands or --combine all",
        ));
    }
    if args.align.is_some() && args.combine == Combine::None {
        return Err(usage("--align: bands and hands are aligned where they are fitted together; give --combine"));
    }
    if args.max_jump >= 180.0 {
        return Err(usage("--max-jump: a miss of half a turn or more cannot be told from none; give less than 180"));
    }
    let asked = [Some(&args.calibrator), Some(&args.target), args.check.as_ref()];
    check_outputs(global, args, asked.into_iter().flatten().map(String::as_str))?;
    let name = args.file.file_name().map_or("file".into(), |n| n.to_string_lossy().into_owned());
    let result = {
        let _progress = Progress::start(global.quiet, format!("calibrating {name}"));
        phaseref::phaseref(&args.file, &options).map_err(mistake)?
    };

    // the positions: the target and the check source; the calibrator too, to show that it is one
    let image_options = ImageOptions { n: args.npix, cell: args.cell.map(|mas| mas * MAS), ..Default::default() };
    let fit_options = FitOptions { bootstrap: args.bootstrap, seed: args.seed, ..Default::default() };
    let mut positions: Vec<Option<Located>> = Vec::new();
    for source in &result.sources {
        let wanted = !args.no_position && source.role != Role::Calibrator;
        let _progress = Progress::start(global.quiet || !wanted, format!("fitting {}", source.info.source));
        positions.push(if wanted { Some(located(&result, source, &image_options, &fit_options)?) } else { None });
    }

    let doubts = doubts(&result, &positions);
    let distrust = (!doubts.is_empty())
        .then(|| format!("do not trust the position of {}: {}", result.options.target, doubts.join("; ")));
    let unchecked = result.unchecked_warning();

    // the files; checked again, as the file may spell a source in another case than asked for
    check_outputs(global, args, result.sources.iter().filter(|s| !s.vis.is_empty()).map(|s| s.info.source.as_str()))?;
    let mut written: Vec<(String, PathBuf)> = Vec::new();
    let write = |path: &PathBuf, bytes: Vec<u8>| {
        std::fs::write(path, bytes).map_err(|e| anyhow::anyhow!("cannot write {}: {e}", path.display()))
    };
    let table = || format!("{}\n", result.solutions_json()).into_bytes();
    if let Some(dir) = &args.output {
        std::fs::create_dir_all(dir).map_err(|e| anyhow::anyhow!("cannot create {}: {e}", dir.display()))?;
        let antennas = result.antennas();
        for source in result.sources.iter().filter(|s| !s.vis.is_empty()) {
            let path = dir.join(file_name(&source.info.source));
            write(&path, uvfits::write(&source.uvfits(&antennas)))?;
            written.push((source.info.source.clone(), path));
        }
        let path = dir.join("solutions.json");
        write(&path, table())?;
        written.push(("solutions".to_string(), path));
    }
    if let Some(path) = &args.solutions {
        write(path, table())?;
        written.push(("solutions".to_string(), path.clone()));
    }

    let mut out = output::stdout();
    if global.json {
        let mut report = result.report();
        for (i, source) in result.sources.iter().enumerate() {
            let entry = &mut report["sources"][i];
            entry["output"] = written.iter().find(|w| w.0 == source.info.source).map_or(Value::Null, |w| json!(w.1));
            match &positions[i] {
                None => {}
                Some(Err(reason)) => entry["position"] = json!({ "failed": reason }),
                Some(Ok((_, fit))) if phaseref::not_detected(fit).is_some() => {
                    let ratio = phaseref::flux_in_errors(fit).unwrap_or(0.0);
                    entry["position"] = json!({
                        "not_detected": true,
                        "is": "the flux of the fit is below the limit times its error: the fit follows the noise, \
                               and no position is given",
                        "flux": fit.flux,
                        "flux_sigma": if ratio > 0.0 { fit.flux / ratio } else { fit.fisher.flux },
                        "flux_over_sigma": ratio,
                        "limit": phaseref::POSITION_SIGMAS,
                    });
                }
                Some(Ok((dirty, fit))) => {
                    let provenance = ImageProvenance::new(Some(&source.info), format!("{options:?} {fit_options:?}"));
                    let full = image::position_report(Some(&source.info), &source.vis, dirty, fit, &provenance);
                    // the report of `doppio position`, without what this report already says once
                    let mut position = full;
                    for key in ["input", "provenance", "systematics"] {
                        position.as_object_mut().map(|fields| fields.remove(key));
                    }
                    let all = total(fit, source);
                    position["errors_with_calibration_mas"] = json!({ "east": all[0] / MAS, "north": all[1] / MAS });
                    if source.role == Role::Check {
                        let [east, north] = in_sigmas(fit, source);
                        position["offset_in_sigma"] = json!({ "east": east, "north": north });
                    }
                    if source.role == Role::Target {
                        position["do_not_trust"] = json!(!doubts.is_empty());
                        position["do_not_trust_because"] = json!(doubts);
                    }
                    position["turns_not_checked"] = json!(unchecked);
                    entry["position"] = position;
                }
            }
        }
        if let (Some(warning), Some(warnings)) = (&distrust, report["warnings"].as_array_mut()) {
            warnings.push(json!(warning));
        }
        let solutions = written.iter().rev().find(|w| w.0 == "solutions");
        report["solutions"]["output"] = solutions.map_or(Value::Null, |w| json!(w.1));
        writeln!(out, "{report}")?;
    } else {
        describe(&mut out, &result)?;
        for (source, position) in result.sources.iter().zip(&positions) {
            if source.role != Role::Calibrator {
                source_lines(&mut out, source, position.as_ref(), &doubts, unchecked.as_deref())?;
            }
        }
        if !args.no_position {
            writeln!(out)?;
            writeln!(
                out,
                "relative to   the calibrator {} as assumed above: an error of its coordinates moves every position",
                result.calibrator.name
            )?;
            writeln!(
                out,
                "              by as much. One-sigma statistical errors, the noise of the source (Fisher, bootstrap)"
            )?;
            writeln!(
                out,
                "              and that of the calibrator's solutions (calibration), which add in quadrature. What"
            )?;
            writeln!(
                out,
                "              differs between the calibrator and a source (troposphere, ionosphere) is not in them;"
            )?;
            writeln!(out, "              the check source shows its size.")?;
            if !doubts.is_empty() {
                writeln!(
                    out,
                    "DO NOT TRUST  the position of {} above: its errors are formal, and this run shows errors well \
                     beyond them",
                    result.options.target
                )?;
            }
        }
    }
    out.flush()?;
    if !global.quiet {
        result.notes.iter().for_each(|note| eprintln!("note: {note}"));
        result.warnings.iter().for_each(|warning| eprintln!("warning: {warning}"));
        for source in &result.sources {
            source.info.warnings.iter().for_each(|warning| eprintln!("warning: {warning}"));
        }
        distrust.iter().for_each(|warning| eprintln!("warning: {warning}"));
        for (i, position) in positions.iter().enumerate() {
            if let Some(Ok((_, fit))) =
                position.as_ref().filter(|p| !p.as_ref().is_ok_and(|p| phaseref::not_detected(&p.1).is_some()))
            {
                let name = &result.sources[i].info.source;
                image::position_warnings(None, fit).iter().for_each(|warning| eprintln!("warning: {name}: {warning}"));
            }
        }
        written.iter().for_each(|(_, path)| eprintln!("wrote {}", path.display()));
        eprintln!("{}: calibrated in {:.2} s", result.input.path, started.elapsed().as_secs_f64());
    }
    // a target that could not be calibrated or located is a failure, said after the report
    let target = result.sources.iter().position(|s| s.role == Role::Target);
    match target.map(|i| (&result.sources[i], &positions[i])) {
        Some((source, _)) if source.vis.is_empty() => {
            anyhow::bail!("no visibility of {} could be calibrated", source.info.source)
        }
        Some((source, Some(Err(reason)))) => anyhow::bail!("{}: no position: {reason}", source.info.source),
        Some((source, Some(Ok((_, fit))))) if phaseref::not_detected(fit).is_some() => {
            anyhow::bail!("{}: {}", source.info.source, phaseref::not_detected(fit).unwrap_or_default())
        }
        _ => Ok(0),
    }
}
