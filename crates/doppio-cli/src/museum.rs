//! `doppio museum`: the legacy-defect registry, and what each defect is worth on an experiment.

use std::io::Write;
use std::path::PathBuf;

use clap::Args;
use doppio::legacy::{Affects, DEFECTS, Defect};
use doppio::{Config, Context, RecordBatch};
use serde_json::json;

use crate::output::{self, Progress};
use crate::products::{self, CountedLink, Select};
use crate::{Global, usage};

#[derive(Args)]
#[command(after_help = "\
Examples:
  doppio museum                           the 33 defects
  doppio museum double-shapiro            where it lives in pypride, its size, how to enable it
  doppio museum --experiment gr035.vix --spacecraft mex --near-field 'M36*,MEXFLYBY' \\
      --uplink ramp.mex --count 10
  doppio museum earth-shapiro --experiment n08c1.vix --step 300 --json

With an experiment every defect is switched on alone and the products are compared with the
default configuration: mean and largest change of the geocentric delays [ps] (near- and far-field
rows apart) and, with --uplink or --downlink, of the Doppler predictions [mHz]. A defect whose
inputs are not in the data store is reported as such, not skipped silently.")]
pub struct Museum {
    /// One defect by id [default: all]
    id: Option<String>,
    /// Measure on this VEX experiment
    #[arg(long, value_name = "VEX")]
    experiment: Option<PathBuf>,
    #[command(flatten)]
    select: Select,
    #[command(flatten)]
    link: CountedLink,
}

fn affects(a: Affects) -> &'static str {
    match a {
        Affects::Delay => "delay",
        Affects::Doppler => "Doppler",
        Affects::Both => "delay, Doppler",
    }
}

/// Mean and largest absolute change, and the number of rows left out because the change is not
/// finite (a legacy model without a solution gives NaN). `Err`: why there is no number.
type Change = Result<(f64, f64, usize), String>;

/// The change of `column`, scaled, over the rows where `keep` holds and both tables have a value.
fn change(base: &RecordBatch, other: &RecordBatch, column: &str, keep: &[bool], scale: f64) -> Change {
    let (a, b) = (
        output::floats(base, column).map_err(|e| e.to_string())?,
        output::floats(other, column).map_err(|e| e.to_string())?,
    );
    if a.len() != b.len() {
        return Err(format!("{} rows instead of {}", b.len(), a.len()));
    }
    let all: Vec<f64> = (0..a.len()).filter(|&i| keep[i]).filter_map(|i| Some((b[i]? - a[i]?) * scale)).collect();
    let diffs: Vec<f64> = all.iter().copied().filter(|d| d.is_finite()).collect();
    if diffs.is_empty() {
        return Err(if all.is_empty() {
            "no rows".into()
        } else {
            format!("{} rows, none with a finite value", all.len())
        });
    }
    let (mean, max) =
        (diffs.iter().sum::<f64>() / diffs.len() as f64, diffs.iter().fold(0.0f64, |m, d| m.max(d.abs())));
    Ok((mean, max, all.len() - diffs.len()))
}

/// One line of the measurement: a label and the three (mean, max) pairs, or why not.
struct Measured {
    id: String,
    near: Change,
    far: Change,
    doppler: Change,
}

fn measure(
    global: &Global,
    args: &Museum,
    vex: &std::path::Path,
    defects: &[&Defect],
) -> anyhow::Result<Vec<Measured>> {
    let mut exp = products::read_vex(vex)?;
    let base = global.config()?;
    let plan = args.select.plan(&mut exp, &base, 60.0)?;
    let link = args.link.link()?;
    // delays and, with a link, Doppler under one configuration
    let (t0, t1) = doppio::experiment_span(&exp)?;
    let tables = |config: Config| -> anyhow::Result<(RecordBatch, Option<RecordBatch>)> {
        let ctx = Context::new(config, t0, t1)?;
        let doppler = match &link {
            Some((link, count)) => Some(doppio::doppler(&ctx, &exp, &plan, link, *count)?),
            None => None,
        };
        Ok((doppio::delays(&ctx, &exp, &plan)?, doppler))
    };
    let (delays, doppler) = {
        let _progress = Progress::start(global.quiet, format!("{} with the default physics", exp.name));
        tables(base.clone())?
    };
    let near = output::bools(&delays, "near_field")?;
    let far: Vec<bool> = near.iter().map(|n| !n).collect();
    let everything = vec![true; doppler.as_ref().map_or(0, |d| d.num_rows())];
    // each defect alone, then (when all were asked for) all at once
    // ponytail: one context per defect, one after the other (GR035, 2 stations, 120 s: 8 s for
    // the registry). Run the cases on a rayon pool if the registry or the experiment grows.
    let mut cases: Vec<(String, Vec<&str>)> = defects.iter().map(|d| (d.id.to_string(), vec![d.id])).collect();
    if defects.len() == DEFECTS.len() {
        cases.push(("all at once".into(), DEFECTS.iter().map(|d| d.id).collect()));
    }
    let (mut out, n) = (Vec::new(), cases.len());
    for (k, (id, ids)) in cases.into_iter().enumerate() {
        let _progress = Progress::start(global.quiet, format!("{}/{n} {id}", k + 1));
        let mut config = base.clone();
        ids.iter().try_for_each(|id| config.enable_legacy(id))?;
        out.push(match tables(config) {
            Ok((d, f)) => Measured {
                id,
                near: change(&delays, &d, "delay", &near, 1e12),
                far: change(&delays, &d, "delay", &far, 1e12),
                doppler: match (&doppler, &f) {
                    (Some(a), Some(b)) => change(a, b, "frequency", &everything, 1e3),
                    _ => Err("no link given".into()),
                },
            },
            // inputs of this defect are not in the store, or the run failed: say why
            Err(e) => {
                let why = format!("{e:#}");
                Measured { id, near: Err(why.clone()), far: Err(why.clone()), doppler: Err(why) }
            }
        });
    }
    Ok(out)
}

pub fn run(global: &Global, args: &Museum) -> anyhow::Result<u8> {
    let defects: Vec<&Defect> = match &args.id {
        Some(id) => vec![doppio::legacy::defect(id)?],
        None => DEFECTS.iter().collect(),
    };
    let mut out = output::stdout();
    let Some(vex) = &args.experiment else {
        if args.link.link()?.is_some() {
            return Err(usage("--uplink / --downlink measure Doppler on an experiment: add --experiment VEX"));
        }
        if global.json {
            let all: Vec<_> = defects
                .iter()
                .map(|d| json!({ "id": d.id, "title": d.title, "pypride": d.location, "affects": affects(d.affects), "effect": d.effect }))
                .collect();
            writeln!(out, "{}", serde_json::to_string_pretty(&all)?)?;
        } else if let (Some(_), [d]) = (&args.id, defects.as_slice()) {
            writeln!(out, "{}\n  {}", d.id, d.title)?;
            writeln!(out, "  affects   {}", affects(d.affects))?;
            writeln!(out, "  pypride   {}", d.location)?;
            writeln!(out, "  measured  {}", d.effect)?;
            writeln!(
                out,
                "  enable    --legacy {}   or   [legacy] enable = [\"{}\"] in the configuration",
                d.id, d.id
            )?;
        } else {
            let rows: Vec<Vec<String>> = defects
                .iter()
                .map(|d| vec![d.id.to_string(), affects(d.affects).to_string(), d.title.to_string()])
                .collect();
            output::table(&mut out, &["id", "affects", "what pypride did"], &rows)?;
            writeln!(
                out,
                "\n{} defects. `doppio museum ID` shows where one lives and its measured size; `--legacy ID,...` (or \
                 `--legacy all`) switches defects on in any command; `doppio museum --experiment VEX` measures them.",
                rows.len()
            )?;
        }
        return Ok(0);
    };
    let measured = measure(global, args, vex, &defects)?;
    if global.json {
        let pair = |r: &Change| match r {
            Ok((mean, max, not_finite)) => json!({ "mean": mean, "max": max, "rows_not_finite": not_finite }),
            Err(why) => json!({ "unavailable": why }),
        };
        let all: Vec<_> = measured
            .iter()
            .map(|m| json!({ "id": m.id, "delay_near_field_ps": pair(&m.near), "delay_far_field_ps": pair(&m.far), "doppler_mhz": pair(&m.doppler) }))
            .collect();
        writeln!(out, "{}", serde_json::to_string_pretty(&all)?)?;
        return Ok(0);
    }
    let mut notes = Vec::new();
    let mut cells = |id: &str, what: &str, r: &Change, decimals: usize| -> [String; 2] {
        match r {
            Ok((_, max, 0)) if *max == 0.0 => ["0".into(), "0".into()],
            Ok((mean, max, not_finite)) => {
                if *not_finite > 0 {
                    notes.push(format!("{id}: {not_finite} {what} rows without a finite value are left out"));
                }
                [format!("{mean:+.decimals$}"), format!("{max:.decimals$}")]
            }
            Err(why) => {
                // "no rows" / "no link given" are not news; anything else is told once per defect
                if !why.starts_with("no ") && !notes.iter().any(|n: &String| n.starts_with(id)) {
                    notes.push(format!("{id}: {why}"));
                }
                ["-".into(), "-".into()]
            }
        }
    };
    let rows: Vec<Vec<String>> = measured
        .iter()
        .map(|m| {
            let mut row = vec![m.id.clone()];
            row.extend(cells(&m.id, "near-field", &m.near, 2));
            row.extend(cells(&m.id, "far-field", &m.far, 2));
            row.extend(cells(&m.id, "Doppler", &m.doppler, 3));
            row
        })
        .collect();
    let header = [
        "defect",
        "near mean[ps]",
        "near max[ps]",
        "far mean[ps]",
        "far max[ps]",
        "Doppler mean[mHz]",
        "Doppler max[mHz]",
    ];
    output::table(&mut out, &header, &rows)?;
    writeln!(
        out,
        "\nChange of the geocentric delays and of the Doppler predictions when the defect is switched on; `-` = no such rows."
    )?;
    out.flush()?;
    notes.iter().for_each(|n| eprintln!("note: {n}"));
    Ok(0)
}
