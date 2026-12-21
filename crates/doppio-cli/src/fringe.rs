//! `doppio fringe`: fringe fitting of correlated spectra, one baseline and source per directory.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::{Args, ValueEnum};
use doppio::doppio_fringe::flag::Flagging;
use doppio::doppio_fringe::legacy::{DEFECTS, FringeOptions};
use doppio::doppio_fringe::{Peak, RateSearch};
use doppio::fringe;

use crate::output::{self, Show};
use crate::products::{positive, read_vex};
use crate::{Global, usage};

#[derive(Clone, Copy, ValueEnum)]
pub enum PeakArg {
    /// Parabola through the peak lag and its neighbours (frifit "continuum")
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

A spectra directory holds time.npy (UTC MJD), weight.npy and data.npy (complex, time x channels);
tools/frifit_npy.py writes it from a pickled frifit file. Its name, frifit style
(<st1><st2>.<source>.sub<k>), gives baseline and source unless --baseline/--source say otherwise.
Spectra are split into the scans of the VEX schedule in which both stations record.")]
pub struct Fringe {
    /// Spectra directories
    #[arg(required_unless_present = "frifit_list", value_name = "DIR")]
    dirs: Vec<PathBuf>,
    /// The VEX schedule
    #[arg(long, value_name = "VEX", required_unless_present = "frifit_list")]
    vex: Option<PathBuf>,
    /// Baseline as ST1-ST2 (VEX codes) [default: from the directory name]
    #[arg(long, value_name = "ST1-ST2")]
    baseline: Option<String>,
    /// Source name [default: from the directory name]
    #[arg(long, value_name = "NAME")]
    source: Option<String>,
    /// Bandwidth of the sub-band [Hz]
    #[arg(long, default_value_t = 16e6, value_name = "HZ", value_parser = positive)]
    bandwidth: f64,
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
    // the files are named after the directory
    let mut names: Vec<_> = args.dirs.iter().map(|d| d.file_name()).collect();
    names.sort();
    if (args.output.is_some() || args.txt.is_some()) && names.windows(2).any(|w| w[0] == w[1]) {
        return Err(usage(
            "two directories of the same name would write the same files: run them into different -o / --txt",
        ));
    }
    let exp = read_vex(args.vex.as_deref().ok_or_else(|| usage("--vex is required"))?)?;
    let mut opt = FringeOptions::default();
    if args.frifit.iter().any(|i| i == "all") {
        opt = FringeOptions::legacy();
    } else {
        let ids: Vec<&str> = args.frifit.iter().map(String::as_str).collect();
        opt.enable_legacy(&ids)?;
    }
    opt.fit.bandwidth = args.bandwidth;
    opt.fit.n_av = args.n_av;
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
        let b = fringe::fringe_baseline(&spec, &exp, &st1, &st2, &source, &opt)
            .map_err(|e| anyhow::Error::new(e).context(dir.display().to_string()))?;
        let table = b.table()?;
        let stem = dir.file_name().map_or("fringe".into(), |n| n.to_string_lossy().into_owned());
        if let Some(o) = &args.output {
            let prov = fringe::FringeProvenance {
                doppio_version: env!("CARGO_PKG_VERSION").into(),
                legacy: args.frifit.clone(),
                options: format!("{opt:?}"),
                inputs: files,
            };
            fringe::write_fringe_parquet(o.join(format!("{stem}.parquet")), &table, &prov)?;
        }
        if let Some(t) = &args.txt {
            std::fs::create_dir_all(t)?;
            let now =
                std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0.0, |d| d.as_secs_f64());
            let stamp = output::stamp(doppio::doppio_core::Epoch::from_mjd(40587.0 + now / 86400.0));
            let (d, p) = b.frifit_text(&stamp);
            std::fs::write(t.join(format!("{stem}.delay.txt")), d)?;
            std::fs::write(t.join(format!("{stem}.phase.txt")), p)?;
        }
        if global.json {
            output::json_lines(&mut out, &table)?;
        } else if args.output.is_none() {
            let show: [Show; 7] = [
                ("delay", "delay[ns]", 1e9, 3),
                ("phase", "phase[rad]", 1.0, 4),
                ("phase_connected", "connected[rad]", 1.0, 4),
                ("snr", "snr", 1.0, 1),
                ("detection", "detection", 1.0, 1),
                ("rate", "rate[Hz]", 1.0, 5),
                ("interval", "interval[s]", 1.0, 1),
            ];
            output::human(&mut out, &table, &show, args.rows)?;
        }
        out.flush()?;
        if !global.quiet {
            let flagged = b.keep.iter().filter(|k| !**k).count();
            eprintln!(
                "{stem}: {st1}-{st2} {source}, {} scans, {} fringes ({flagged} flagged, {} of them not detected), \
                 {} scans skipped, {} spectra outside scans, {:.2} s",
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
    }
    Ok(0)
}
