//! `doppio plan`: when to observe a spacecraft, with which calibrators, and a schedule for it.

use std::io::Write;
use std::path::PathBuf;

use clap::Args;
use doppio::doppio_core::{Epoch, Utc};
use doppio::plan::{Kind, ObservingPlan, Request, Snr, plan_observation};

use crate::output::{self, stamp};
use crate::{Global, usage};

const DEG: f64 = std::f64::consts::PI / 180.0;
const MAS: f64 = DEG / 3.6e6;

#[derive(Args)]
#[command(after_help = "\
Examples:
  doppio plan mex --network EVN --from 2013-12-28T18:00 --to 2013-12-29T18:00
  doppio plan juice --stations Ef,Mc,On,Ys,Hh --from 2027-03-01 --to 2027-03-02 --duration 6 \\
      -o juice.vex
  doppio plan mex --stations Hh,Ho,Ww --from 2013-12-28T18:00 --to 2013-12-29T06:00 \\
      --doppler-only --json | jq .windows

The spacecraft comes from the library (curated table and JPL Horizons index); its orbit is
fetched for the range (ESA SPICE kernels or a Horizons table). Any date works: beyond the IERS
predictions the Earth orientation is planning grade, and the notes say so. Windows are ranked by
baseline-hours; calibrators by separation and flux density together (see docs/CLI.md). The VEX
file carries a TEMPLATE frequency setup and was not validated against any field system.
Needs `doppio data fetch plan core` once; without the planner station catalog the SEFDs are
estimates from dish diameters and --network is not available.")]
pub struct Plan {
    /// Spacecraft of the library: slug, name, Horizons alias or id (mex, juice, -41)
    // a NAIF id of a spacecraft is negative: not an option
    #[arg(value_name = "SPACECRAFT", allow_negative_numbers = true)]
    craft: String,
    /// Stations: catalog names, aliases or two-letter codes
    #[arg(long, value_delimiter = ',', value_name = "NAME")]
    stations: Vec<String>,
    /// Every antenna of a network with a receiver in the band: EVN, VLBA, LBA, EAVN, ...
    #[arg(long, value_name = "NAME")]
    network: Option<String>,
    /// Start of the range to search (UTC)
    #[arg(long, value_name = "UTC", value_parser = epoch)]
    from: Epoch<Utc>,
    /// End of the range (UTC)
    #[arg(long, value_name = "UTC", value_parser = epoch)]
    to: Epoch<Utc>,
    /// Downlink band: S, X or Ka
    #[arg(long, default_value = "X")]
    band: String,
    /// Lowest elevation; a station's own limit applies where it is higher
    #[arg(long, default_value_t = 10.0, value_name = "DEG")]
    min_elevation: f64,
    /// Smallest angle between the target and the Sun
    #[arg(long, default_value_t = 10.0, value_name = "DEG")]
    min_sun: f64,
    /// Largest target-calibrator separation
    #[arg(long, default_value_t = 5.0, value_name = "DEG")]
    max_separation: f64,
    /// Smallest unresolved flux density of a phase calibrator
    #[arg(long, default_value_t = 0.05, value_name = "JY")]
    min_flux: f64,
    /// Longest phase-referencing cycle; fast slews shorten it [default: 300 s at X band, scaled
    /// with the wavelength]
    #[arg(long, value_name = "SEC")]
    cycle: Option<f64>,
    /// A window needs this many stations up together
    #[arg(long, default_value_t = 2, value_name = "N")]
    min_stations: usize,
    /// Longest observation to place: a window is at most this long [default: each window as
    /// long as it lasts]
    #[arg(long, value_name = "HOURS")]
    duration: Option<f64>,
    /// Schedule this phase calibrator instead of the best-ranked one
    #[arg(long, value_name = "NAME")]
    calibrator: Option<String>,
    /// Gap for a station without known slew rates (doubled around a fringe finder)
    #[arg(long, default_value_t = 30.0, value_name = "SEC")]
    slew: f64,
    /// Target scans only: no calibrators, no fringe finders
    #[arg(long)]
    doppler_only: bool,
    /// Write the schedule as VEX 1.5 (template frequency setup)
    #[arg(short, long, value_name = "FILE")]
    output: Option<PathBuf>,
    /// Rows of the calibrator and scan tables to print (0 = all)
    #[arg(short = 'n', long, default_value_t = 10, value_name = "N")]
    rows: usize,
}

/// A date or a date and time; the seconds may be left out.
fn epoch(text: &str) -> Result<Epoch<Utc>, String> {
    let full = match text.len() {
        10 => format!("{text}T00:00:00"),
        16 => format!("{text}:00"),
        _ => text.to_string(),
    };
    Epoch::parse(&full).map_err(|e| format!("{e} (expected e.g. 2027-03-01 or 2013-12-29T07:09)"))
}

fn minute(t: Epoch<Utc>) -> String {
    stamp(t)[..16].replace('T', " ")
}

/// `weakest / median / best`, with `~` where an SEFD is an estimate.
fn snr(s: &Option<Snr>) -> String {
    let one = |b: &doppio::plan::BaselineSnr| format!("{:.0}{}", b.snr, if b.estimated { "~" } else { "" });
    s.as_ref().map_or("-".into(), |s| format!("{} / {} / {}", one(&s.weakest), one(&s.median), one(&s.best)))
}

pub fn run(global: &Global, args: &Plan) -> anyhow::Result<u8> {
    global.check_outputs([], args.output.as_deref())?;
    let config = global.config()?;
    let store = global.store(&config)?;
    if args.to <= args.from {
        return Err(usage("--to must be later than --from"));
    }
    let request = Request {
        stations: args.stations.clone(),
        network: args.network.clone(),
        band: args.band.clone(),
        min_elevation: args.min_elevation * DEG,
        min_sun_separation: args.min_sun * DEG,
        max_calibrator_separation: args.max_separation * DEG,
        min_unresolved_flux: args.min_flux,
        cycle: args.cycle,
        min_stations: args.min_stations,
        duration: args.duration.map(|h| h * 3600.0),
        calibrator: args.calibrator.clone(),
        slew_allowance: args.slew,
        doppler_only: args.doppler_only,
        ..Request::new(&args.craft, args.from, args.to)
    };
    let progress = output::Progress::start(global.quiet, format!("planning {}", args.craft));
    let (_, plan) = plan_observation(config, &store, &request)?;
    drop(progress);
    let mut out = output::stdout();
    if global.json {
        writeln!(out, "{}", serde_json::to_string_pretty(&plan)?)?;
    } else {
        print(&mut out, &plan, if args.rows == 0 { usize::MAX } else { args.rows })?;
    }
    out.flush()?;
    if let Some(path) = &args.output {
        if plan.scans.is_empty() {
            return Err(anyhow::anyhow!("no schedule to write: {}", plan.notes.last().map_or("", String::as_str)));
        }
        std::fs::write(path, plan.vex())?;
        if !global.quiet {
            let (pattern, target) = &plan.near_field;
            eprintln!(
                "wrote {} ({} scans, TEMPLATE frequency setup, not validated against field systems); the \
                 spacecraft scans are --near-field '{pattern}={target}'",
                path.display(),
                plan.scans.len()
            );
        }
    }
    if !global.quiet {
        plan.notes.iter().for_each(|n| eprintln!("note: {n}"));
    }
    Ok(0)
}

fn print(out: &mut impl Write, plan: &ObservingPlan, rows: usize) -> anyhow::Result<()> {
    let s = &plan.setup;
    let carrier = if s.carrier_documented { "on record" } else { "band center" };
    let orbit = if plan.orbit_source.is_empty() { "the configuration" } else { &plan.orbit_source };
    writeln!(
        out,
        "{} ({}), {} band, carrier {:.3} MHz ({carrier}), orbit from {orbit}",
        plan.spacecraft,
        plan.slug,
        s.band,
        s.carrier / 1e6
    )?;
    let (first, last) = (&plan.track[0], &plan.track[plan.track.len() - 1]);
    writeln!(
        out,
        "target {} .. {}: {:.3} au, Sun {:.1} deg, {:.2} arcsec/min on the sky (geocentric)\n",
        minute(first.utc),
        minute(last.utc),
        first.distance.unwrap_or(f64::NAN) / 149_597_870_700.0,
        first.sun_separation / DEG,
        first.rate / DEG * 3600.0 * 60.0
    )?;

    let station = |st: &doppio::plan::PlannedStation| {
        let up =
            st.up.iter().map(|i| format!("{}-{}", &minute(i.start)[5..], &minute(i.stop)[11..])).collect::<Vec<_>>();
        vec![
            st.code.clone(),
            st.name.clone(),
            st.diameter.map_or("-".into(), |d| format!("{d:.0}")),
            st.sefd.map_or("-".into(), |v| format!("{v:.0}{}", if st.sefd_estimated { "~" } else { "" })),
            format!("{:.0}{}", st.min_elevation / DEG, if st.own_limits { "" } else { "*" }),
            st.slew.map_or("-".into(), |r| format!("{:.0}/{:.0}", r.0 / DEG * 60.0, r.1 / DEG * 60.0)),
            if up.is_empty() { "never".into() } else { up.join(", ") },
        ]
    };
    let header = ["code", "station", "dish[m]", "SEFD[Jy]", "el>[deg]", "slew[deg/min]", "target up (UTC)"];
    output::table(out, &header, &plan.stations.iter().map(station).collect::<Vec<_>>())?;
    writeln!(out, "(~ estimated from the dish diameter; * no limit of its own on record)\n")?;

    let window = |(i, w): (usize, &doppio::plan::Window)| {
        vec![
            (i + 1).to_string(),
            minute(w.span.start),
            minute(w.span.stop),
            format!("{:.1}", w.span.length() / 3600.0),
            format!("{}-{}", w.fewest, w.most),
            format!("{:.1}", w.baseline_hours),
            format!("{:.0}", w.max_baseline / 1e3),
            format!("{:.1}", w.min_sun_separation / DEG),
        ]
    };
    writeln!(out, "windows, by baseline-hours:")?;
    let header = ["#", "from", "to", "hours", "stations", "baseline-h", "longest[km]", "Sun[deg]"];
    output::table(out, &header, &plan.windows.iter().enumerate().map(window).collect::<Vec<_>>())?;

    if !plan.calibrators.is_empty() {
        let row = |(i, c): (usize, &doppio::plan::PhaseCalibrator)| {
            let mark = if plan.calibrator.as_ref() == Some(&c.name) { " <" } else { "" };
            vec![
                (i + 1).to_string(),
                format!("{}{mark}", c.name),
                c.separation.iter().map(|x| format!("{:.2}", x / DEG)).collect::<Vec<_>>().join(" "),
                format!("{:.3}", c.flux_unresolved),
                c.flux_total.map_or("-".into(), |f| format!("{f:.3}")),
                snr(&c.snr),
                format!("{:.2}", c.path_error * 1e3),
                [if c.in_beam { "in-beam" } else { "" }, if c.detectable { "" } else { "weak" }]
                    .join(" ")
                    .trim()
                    .to_string(),
            ]
        };
        let scan = plan.calibrators[0].snr.as_ref().map_or(0.0, |s| s.scan);
        writeln!(
            out,
            "\nphase calibrators along the track ({} found; < scheduled), SNR of one {scan:.0} s scan:",
            plan.calibrators.len()
        )?;
        let header = [
            "#",
            "source",
            "sep start mid end[deg]",
            "unres[Jy]",
            "total[Jy]",
            "SNR weakest stn/median/best",
            "path[mm]",
            "",
        ];
        output::table(out, &header, &plan.calibrators.iter().enumerate().take(rows).map(row).collect::<Vec<_>>())?;
    }
    if !plan.fringe_finders.is_empty() {
        let row = |f: &doppio::plan::FringeFinder| {
            vec![
                f.name.clone(),
                format!("{:.2}", f.flux_unresolved),
                f.compactness.map_or("-".into(), |c| format!("{c:.2}")),
                f.up.iter().map(|x| format!("{:.0}", x * 100.0)).collect::<Vec<_>>().join(" "),
                format!("{:.1}", f.separation / DEG),
                snr(&f.snr),
            ]
        };
        writeln!(out, "\nfringe finders:")?;
        let header = [
            "source",
            "unres[Jy]",
            "compact",
            "up start mid end[%]",
            "from target[deg]",
            "SNR weakest stn/median/best",
        ];
        output::table(out, &header, &plan.fringe_finders.iter().map(row).collect::<Vec<_>>())?;
    }

    if !plan.scans.is_empty() {
        let count = |k: Kind| plan.scans.iter().filter(|s| s.kind == k).count();
        let on_target: f64 = plan.scans.iter().filter(|s| s.kind == Kind::Target).map(|s| s.length).sum();
        let (a, b) = (&plan.scans[0], &plan.scans[plan.scans.len() - 1]);
        writeln!(
            out,
            "\nschedule {} .. {}: {} scans ({} fringe finder, {} calibrator, {} target), {:.1} h on the target",
            minute(a.start),
            minute(b.start.shift(b.length)),
            plan.scans.len(),
            count(Kind::FringeFinder),
            count(Kind::Calibrator),
            count(Kind::Target),
            on_target / 3600.0
        )?;
        let row = |sc: &doppio::plan::PlannedScan| {
            let lowest = sc.stations.iter().map(|st| st.el).fold(f64::INFINITY, f64::min);
            vec![
                sc.name.clone(),
                stamp(sc.start)[..19].replace('T', " "),
                format!("{:.0}", sc.length),
                sc.source.clone(),
                sc.stations.iter().map(|st| st.code.as_str()).collect::<Vec<_>>().join(" "),
                format!("{:.0}", lowest / DEG),
            ]
        };
        let header = ["scan", "start (UTC)", "sec", "source", "stations", "lowest el[deg]"];
        output::table(out, &header, &plan.scans.iter().take(rows).map(row).collect::<Vec<_>>())?;
        if plan.scans.len() > rows {
            writeln!(out, "... ({} more; -n 0 shows all, -o FILE writes the VEX file)", plan.scans.len() - rows)?;
        }
    }
    if let Some(p) = &plan.precision {
        writeln!(
            out,
            "\nRULE OF THUMB (Reid & Honma 2014, eqs. 8 and 13), position of the target relative to {}:\n  \
             beam {:.2} mas (longest baseline {:.0} km); systematic {:.0} uas (separation x 2 cm / baseline); thermal \
             {} uas (calibrator alone, SNR {:.0}; the spacecraft's own SNR is not known here)",
            plan.calibrator.as_deref().unwrap_or("the calibrator"),
            p.beam / MAS,
            p.max_baseline / 1e3,
            p.systematic / MAS * 1e3,
            p.thermal.map_or("-".into(), |t| format!("{:.2}", t / MAS * 1e3)),
            p.snr.unwrap_or(f64::NAN)
        )?;
    }
    Ok(())
}
