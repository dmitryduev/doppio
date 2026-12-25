//! `doppio fringe`: fringe fitting of correlated spectra, one baseline and source per directory,
//! or every baseline, source and band of a correlator's FITS-IDI file.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::{Args, ValueEnum};
use doppio::doppio_core::Error;
use doppio::doppio_fringe::flag::Flagging;
use doppio::doppio_fringe::legacy::{DEFECTS, FringeOptions};
use doppio::doppio_fringe::{Peak, RateSearch};
use doppio::doppio_io::Experiment;
use doppio::fringe::{self, BaselineFringes, InputFile};
use doppio::{Context, idi};

use crate::output::{self, Progress, Show};
use crate::products::{notes, positive, read_vex};
use crate::{Global, usage};

#[derive(Clone, Copy, ValueEnum)]
pub enum PeakArg {
    /// Parabola through the peak lag and its neighbors (frifit "continuum")
    Parabola,
    /// Quadratic fit to 9 lags around the peak (frifit "line", for a spacecraft tone)
    Poly9,
}

#[derive(Clone, Copy, ValueEnum)]
pub enum FlagArg {
    /// Drop points more than 5 robust standard deviations off a smooth curve
    Robust,
    /// Keep every point
    None,
}

#[derive(Args)]
#[command(after_help = "\
Examples:
  doppio fringe T6Zc.MEX.sub5 --vex gr035.vix --bandwidth 16e6
  doppio fringe T6Zc.*.sub5 --vex gr035.vix -o fringes/ --txt fringes/
  doppio fringe T6Zc.MEX.sub5 --vex gr035.vix --frifit all     frifit 2015, defects and all
  doppio fringe dir --vex gr035.vix --baseline T6-Zc --source MEX --peak poly9 --json
  doppio fringe exp.FITS -o fringes/                           every baseline, source and band
  doppio fringe exp.FITS --spacecraft mex --near-field 'MEX*' --model doppio --vex exp.vex

A spectra directory holds time.npy (UTC MJD), weight.npy and data.npy (complex, time x channels);
tools/frifit_npy.py writes it from a pickled frifit file. Its name, frifit style
(<st1><st2>.<source>.sub<k>), gives baseline and source unless --baseline/--source say otherwise.
Spectra are split into the scans of the VEX schedule in which both stations record.

A FITS-IDI file (correlator output) needs no schedule: its scans end where the source changes
or the data stop, and bandwidth, stations and sources are its own. --baseline, --source and
--band choose among them. --model doppio turns the visibilities from the correlator's delay
model (DiFX: INTERFEROMETER_MODEL and MODEL_COMPS) to doppio's before the fit; the column
model_shift is the change, station 2 - station 1. With --vex the stations are those of the
schedule and scans carry its names.")]
pub struct Fringe {
    /// Spectra directories, or FITS-IDI files
    #[arg(required_unless_present = "frifit_list", value_name = "DIR|FITS")]
    dirs: Vec<PathBuf>,
    /// The VEX schedule (directories need it)
    #[arg(long, value_name = "VEX")]
    vex: Option<PathBuf>,
    /// Baseline as ST1-ST2 (VEX codes) [default: from the directory name; of a file: all]
    #[arg(long, value_name = "ST1-ST2")]
    baseline: Option<String>,
    /// Source name [default: from the directory name; of a file: all]
    #[arg(long, value_name = "NAME")]
    source: Option<String>,
    /// Bandwidth of the sub-band [Hz] [default: 16e6; of a file: its own]
    #[arg(long, value_name = "HZ", value_parser = positive)]
    bandwidth: Option<f64>,
    /// Bands of a file to fit, counted from 0 [default: all]
    #[arg(long, value_delimiter = ',', value_name = "N")]
    band: Vec<usize>,
    /// Polarization product of a file: RR, LL, RL, LR, XX, YY, XY, YX [default: its first]
    #[arg(long, alias = "polarisation", value_name = "PRODUCT", value_parser = stokes)]
    polarization: Option<i32>,
    /// Sources of a file that are pointings at one spacecraft or planet, fitted as one source.
    /// A trailing `*` matches any ending; TARGET may be left out when there is one spacecraft
    #[arg(long, value_delimiter = ',', value_name = "PATTERN[=TARGET]")]
    near_field: Vec<String>,
    /// The delay model the visibilities of a file are fitted against
    #[arg(long, value_enum, default_value = "correlator")]
    model: ModelArg,
    /// Channels left out at each end of a spectrum [default: 25, or a tenth of a file's channels
    /// where that is fewer]
    #[arg(long, value_name = "N")]
    edge_channels: Option<usize>,
    /// Spectra averaged per fringe
    #[arg(long, default_value_t = 20, value_name = "N")]
    n_av: usize,
    /// Peak refinement
    #[arg(long, value_enum, default_value = "parabola")]
    peak: PeakArg,
    /// Outlier flagging [default: robust; frifit's with --frifit all or flag-tenth]
    #[arg(long, value_enum)]
    flagging: Option<FlagArg>,
    /// Flag fringes whose peak stands fewer than this many robust standard deviations above the
    /// lag background as not detected; 0 keeps all [default: 7; 0 with --frifit all or
    /// no-detection-limit]
    #[arg(long, value_name = "SIGMA", value_parser = not_negative)]
    detection: Option<f64>,
    /// Look for the fringe rate of a scan and remove it before averaging [default: auto; never
    /// with --frifit all or no-detection-limit]
    #[arg(long, value_enum, value_name = "WHEN")]
    rate_search: Option<RateArg>,
    /// Switch frifit defects back on: ids (see --frifit-list), or `all`
    #[arg(long, value_delimiter = ',', value_name = "ID")]
    frifit: Vec<String>,
    /// List frifit's defects and exit
    #[arg(long)]
    frifit_list: bool,
    /// Write <dir name>.parquet into this directory (zstd, provenance in the metadata)
    #[arg(short, long, value_name = "DIR")]
    output: Option<PathBuf>,
    /// Write frifit's .delay.txt and .phase.txt into this directory
    #[arg(long, value_name = "DIR")]
    txt: Option<PathBuf>,
    /// Rows to print per directory when neither --output nor --json is given (0 = all)
    #[arg(short = 'n', long, default_value_t = 20, value_name = "N")]
    rows: usize,
}

#[derive(Clone, Copy, PartialEq, ValueEnum)]
enum ModelArg {
    /// As the correlator made them
    Correlator,
    /// Re-referenced to doppio's model: needs the file's model tables and the data store
    Doppio,
}

/// Stokes code of a polarization product.
fn stokes(text: &str) -> Result<i32, String> {
    const NAMES: [&str; 8] = ["RR", "LL", "RL", "LR", "XX", "YY", "XY", "YX"];
    let at = NAMES.iter().position(|n| n.eq_ignore_ascii_case(text.trim()));
    at.map(|i| -(i as i32) - 1).ok_or_else(|| format!("one of {} expected", NAMES.join(", ")))
}

#[derive(Clone, Copy, ValueEnum)]
enum RateArg {
    /// Where a scan has an interval that is not detected; kept if more intervals are detected with it
    Auto,
    /// Every scan
    Always,
    /// Average the spectra as they are
    Never,
}

fn not_negative(text: &str) -> Result<f64, String> {
    match text.trim().parse::<f64>() {
        Ok(x) if x.is_finite() && x >= 0.0 => Ok(x),
        Ok(x) => Err(format!("{x} is not zero or a positive number")),
        Err(e) => Err(e.to_string()),
    }
}

/// Baseline and source from a frifit-style name: `T6Zc.MEX.sub5`.
fn from_name(dir: &Path) -> Option<(String, String, String)> {
    let name = dir.file_name()?.to_str()?;
    let mut parts = name.split('.');
    let bl = parts.next()?;
    let source = parts.next()?;
    (bl.len() == 4 && bl.is_ascii()).then(|| (bl[..2].to_string(), bl[2..].to_string(), source.to_string()))
}

pub fn run(global: &Global, args: &Fringe) -> anyhow::Result<u8> {
    let mut out = output::stdout();
    if args.frifit_list {
        for d in &DEFECTS {
            if global.json {
                let j = serde_json::json!({"id": d.id, "title": d.title, "location": d.location, "effect": d.effect});
                writeln!(out, "{j}")?;
            } else {
                writeln!(out, "{:<26} {}\n{:<26} frifit {}; {}\n", d.id, d.title, "", d.location, d.effect)?;
            }
        }
        return Ok(0);
    }
    if args.n_av == 0 {
        return Err(usage("--n-av 0: one spectrum or more per fringe"));
    }
    // the files are named after the directory or the file
    let mut names: Vec<_> = args.dirs.iter().map(|d| d.file_name()).collect();
    names.sort();
    if (args.output.is_some() || args.txt.is_some()) && names.windows(2).any(|w| w[0] == w[1]) {
        return Err(usage(
            "two directories of the same name would write the same files: run them into different -o / --txt",
        ));
    }
    // nothing is written over what is read: the files, those of a spectra directory, the VEX file
    let mut inputs: Vec<PathBuf> = args.vex.iter().cloned().collect();
    for dir in &args.dirs {
        match dir.is_file() {
            true => inputs.push(dir.clone()),
            false => inputs.extend(["time.npy", "weight.npy", "data.npy"].map(|name| dir.join(name))),
        }
    }
    for output in [&args.output, &args.txt].into_iter().flatten() {
        global.check_outputs(inputs.iter().map(PathBuf::as_path), [output.as_path()])?;
    }
    let exp = args.vex.as_deref().map(read_vex).transpose()?;
    let mut opt = FringeOptions::default();
    if args.frifit.iter().any(|i| i == "all") {
        opt = FringeOptions::legacy();
    } else {
        let ids: Vec<&str> = args.frifit.iter().map(String::as_str).collect();
        opt.enable_legacy(&ids)?;
    }
    opt.fit.bandwidth = args.bandwidth.unwrap_or(opt.fit.bandwidth);
    opt.fit.n_av = args.n_av;
    opt.fit.edge_channels = args.edge_channels.unwrap_or(opt.fit.edge_channels);
    opt.fit.peak = match args.peak {
        PeakArg::Parabola => Peak::Parabola,
        PeakArg::Poly9 => Peak::Poly9,
    };
    if let Some(limit) = args.detection {
        opt.min_detection = limit;
    }
    if let Some(when) = args.rate_search {
        opt.fit.rate_search = match when {
            RateArg::Auto => RateSearch::Auto,
            RateArg::Always => RateSearch::Always,
            RateArg::Never => RateSearch::Never,
        };
    }
    if let Some(f) = args.flagging {
        opt.flagging = match f {
            FlagArg::Robust => Flagging::default(),
            FlagArg::None => Flagging::None,
        };
    }
    for dir in &args.dirs {
        if dir.is_file() {
            run_idi(global, args, dir, &inputs, &opt, exp.as_ref(), &mut out)?;
            continue;
        }
        let exp = exp.as_ref().ok_or_else(|| usage(format!("{}: a spectra directory needs --vex", dir.display())))?;
        if args.model == ModelArg::Doppio {
            return Err(usage(format!(
                "{}: --model doppio needs the correlator's model, which a FITS-IDI file has and spectra do not",
                dir.display()
            )));
        }
        let named = from_name(dir);
        let (st1, st2) = match (&args.baseline, &named) {
            (Some(b), _) => {
                let (a, c) = b.split_once('-').ok_or_else(|| usage(format!("--baseline {b}: ST1-ST2 expected")))?;
                (a.to_string(), c.to_string())
            }
            (None, Some((a, c, _))) => (a.clone(), c.clone()),
            (None, None) => {
                return Err(usage(format!(
                    "{}: say --baseline ST1-ST2 (the name is not <st1><st2>.<source>...)",
                    dir.display()
                )));
            }
        };
        let source = args.source.clone().or(named.map(|n| n.2)).unwrap_or_else(|| "unknown".into());
        let started = Instant::now();
        let (spec, files) = fringe::read_spectra(dir)?;
        let b = fringe::fringe_baseline(&spec, exp, &st1, &st2, &source, &opt)
            .map_err(|e| anyhow::Error::new(e).context(dir.display().to_string()))?;
        let stem = dir.file_name().map_or("fringe".into(), |n| n.to_string_lossy().into_owned());
        report(global, args, &inputs, &mut out, &b, &stem, &files, &opt, started)?;
    }
    Ok(0)
}

/// Every baseline, source and band of a FITS-IDI file.
fn run_idi(
    global: &Global,
    args: &Fringe,
    path: &Path,
    inputs: &[PathBuf],
    opt: &FringeOptions,
    exp: Option<&Experiment>,
    out: &mut impl Write,
) -> anyhow::Result<()> {
    let started = Instant::now();
    let config = global.config()?;
    let near_field = args.near_field.iter().map(|entry| match (entry.split_once('='), config.spacecraft.as_slice()) {
        (Some((pattern, target)), _) => Ok((pattern.to_string(), target.to_string())),
        (None, [only]) => Ok((entry.clone(), only.name.clone())),
        // nothing to compute with: the pattern only says which sources are one
        (None, []) if args.model == ModelArg::Correlator => {
            Ok((entry.clone(), entry.trim_end_matches('*').to_string()))
        }
        (None, all) => Err(usage(format!(
            "--near-field {entry}: say which target (PATTERN=TARGET); the configuration has {} spacecraft",
            all.len()
        ))),
    });
    let baseline = match &args.baseline {
        Some(b) => Some(b.split_once('-').ok_or_else(|| usage(format!("--baseline {b}: ST1-ST2 expected")))?),
        None => None,
    };
    let select = idi::Selection {
        baseline: baseline.map(|(a, b)| (a.to_string(), b.to_string())),
        source: args.source.clone(),
        stokes: args.polarization,
        near_field: near_field.collect::<anyhow::Result<_>>()?,
        spacecraft: config.spacecraft.iter().map(|s| s.name.clone()).collect(),
    };
    let file = path.file_name().map_or("fringe".into(), |n| n.to_string_lossy().into_owned());
    let mut data = {
        let _progress = Progress::start(global.quiet, format!("reading {file}"));
        idi::read_idi(path, &select, exp)?
    };
    let bands: Vec<usize> = if args.band.is_empty() { (0..data.idi.bands.len()).collect() } else { args.band.clone() };
    if let Some(band) = bands.iter().find(|b| **b >= data.idi.bands.len()) {
        return Err(usage(format!("--band {band}: {file} has bands 0 to {}", data.idi.bands.len() - 1)));
    }
    if args.model == ModelArg::Doppio {
        // before any data is loaded: has the file a model to leave?
        idi::CorrelatorModel::new(&data.idi)?;
        let (t0, t1) = data.span()?;
        let ctx = {
            let _progress = Progress::start(
                global.quiet,
                format!("loading data for {} .. {}", output::stamp(t0), output::stamp(t1)),
            );
            Context::new(config, t0.shift(-60.0), t1.shift(60.0))?
        };
        if let Ok(store) = global.store(ctx.config()) {
            doppio::library::record_orbits(&ctx, &store);
        }
        {
            let _progress = Progress::start(global.quiet, "re-referencing to doppio's model".into());
            data.rereference(&ctx, exp)?;
        }
        notes(global, &ctx, &format!("{file}: stations {}", data.stations.join(", ")));
    }
    let files: Vec<InputFile> = if args.output.is_some() { vec![idi::input_file(path)?] } else { Vec::new() };
    let mut opt = opt.clone();
    if args.edge_channels.is_none() {
        opt.fit.edge_channels = opt.fit.edge_channels.min(data.idi.n_chan / 10);
    }
    if !global.quiet {
        eprintln!(
            "{file}: {} of {} visibilities, {} scans, {} bands of {} channels, model of {}",
            data.vis.rows(),
            data.idi.rows(),
            data.scans.len(),
            data.idi.bands.len(),
            data.idi.n_chan,
            if args.model == ModelArg::Doppio { "doppio" } else { "the correlator" }
        );
    }
    let stem = path.file_stem().map_or("fringe".into(), |n| n.to_string_lossy().into_owned());
    let (mut fitted, mut first_failure) = (0, None);
    for g in data.groups() {
        for &band in &bands {
            let started = if fitted == 0 { started } else { Instant::now() };
            let stem = format!("{stem}.{}{}.{}.sub{band}", g.st1, g.st2, g.source);
            match data.fringe(g.baseline, &g.source, band, &opt) {
                Ok(b) => {
                    report(global, args, inputs, out, &b, &stem, &files, &opt, started)?;
                    fitted += 1;
                }
                // a source too short on one baseline must not cost the others
                Err(e @ (Error::Missing(_) | Error::OutOfRange { .. })) => {
                    if !global.quiet {
                        eprintln!("{stem}: not fitted: {e}");
                    }
                    first_failure.get_or_insert(e);
                }
                Err(e) => return Err(e.into()),
            }
        }
    }
    match (fitted, first_failure) {
        (0, Some(e)) => Err(anyhow::Error::new(e).context(path.display().to_string())),
        (0, None) => Err(usage(format!("{}: no visibilities of the selected baseline and source", path.display()))),
        _ => Ok(()),
    }
}

/// Write, print and summarize the fringes of one baseline, source and band.
#[allow(clippy::too_many_arguments)]
fn report(
    global: &Global,
    args: &Fringe,
    inputs: &[PathBuf],
    out: &mut impl Write,
    b: &BaselineFringes,
    stem: &str,
    files: &[InputFile],
    opt: &FringeOptions,
    started: Instant,
) -> anyhow::Result<()> {
    let table = b.table()?;
    let parquet = args.output.iter().map(|o| o.join(format!("{stem}.parquet")));
    let texts = args.txt.iter().flat_map(|t| ["delay", "phase"].map(|kind| t.join(format!("{stem}.{kind}.txt"))));
    let outputs: Vec<PathBuf> = parquet.chain(texts).collect();
    global.check_outputs(inputs.iter().map(PathBuf::as_path), outputs.iter().map(PathBuf::as_path))?;
    if let Some(o) = &args.output {
        let prov = fringe::FringeProvenance {
            doppio_version: env!("CARGO_PKG_VERSION").into(),
            legacy: args.frifit.clone(),
            options: format!("{opt:?}"),
            inputs: files.to_vec(),
        };
        fringe::write_fringe_parquet(o.join(format!("{stem}.parquet")), &table, &prov)?;
    }
    if let Some(t) = &args.txt {
        std::fs::create_dir_all(t)?;
        let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0.0, |d| d.as_secs_f64());
        let stamp = output::stamp(doppio::doppio_core::Epoch::from_mjd(40587.0 + now / 86400.0));
        let (d, p) = b.frifit_text(&stamp);
        std::fs::write(t.join(format!("{stem}.delay.txt")), d)?;
        std::fs::write(t.join(format!("{stem}.phase.txt")), p)?;
    }
    if global.json {
        output::json_lines(out, &table)?;
    } else if args.output.is_none() {
        let mut show: Vec<Show> = vec![
            ("delay", "delay[ns]", 1e9, 3),
            ("phase", "phase[rad]", 1.0, 4),
            ("phase_connected", "connected[rad]", 1.0, 4),
            ("snr", "snr", 1.0, 1),
            ("detection", "detection", 1.0, 1),
            ("rate", "rate[Hz]", 1.0, 5),
            ("interval", "interval[s]", 1.0, 1),
        ];
        if !b.model_shift.is_empty() {
            show.push(("model_shift", "model[ns]", 1e9, 3));
        }
        output::human(out, &table, &show, args.rows)?;
    }
    out.flush()?;
    if !global.quiet {
        let flagged = b.keep.iter().filter(|k| !**k).count();
        let (low, high) =
            b.model_shift.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), x| (l.min(*x), h.max(*x)));
        let shift = match b.model_shift.is_empty() {
            true => String::new(),
            false => format!(", model changed by {:.3} .. {:.3} ns", low * 1e9, high * 1e9),
        };
        eprintln!(
            "{stem}: {}-{} {}, {} scans, {} fringes ({flagged} flagged, {} of them not detected), \
             {} scans skipped, {} spectra outside scans{shift}, {:.2} s",
            b.st1,
            b.st2,
            b.source,
            b.scans.len(),
            b.keep.len(),
            b.undetected,
            b.skipped.len(),
            b.outside,
            started.elapsed().as_secs_f64()
        );
        for (scan, why) in &b.skipped {
            eprintln!("  skipped {scan}: {why}");
        }
        if b.undetected == b.keep.len() {
            eprintln!(
                "  no fringe detected: no lag peak stands {} deviations above its background, with or without \
                 a fringe rate removed. A delay outside the lag window, or a rate beyond half a turn per \
                 spectrum, cannot be found here: it takes spectra made with a better delay model",
                opt.min_detection
            );
        }
    }
    Ok(())
}
