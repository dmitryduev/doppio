//! The product commands: `delay`, `doppler`, `pointing`, `uvw`, `sfxc`. Each parses a VEX file,
//! loads what its time span needs and prints (or writes) one table.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::{Args, ValueEnum};
use doppio::doppio_core::Ramp;
use doppio::doppio_io::{DelFormat, Experiment, UplinkTable};
use doppio::{Config, Context, Dispersive, DopplerLink, Plan, RecordBatch};

use crate::output::{self, Progress, Show};
use crate::{Global, usage};

const DEG: f64 = 180.0 / std::f64::consts::PI;
const PS: f64 = 1e12;

/// Which part of the experiment, and how.
#[derive(Args)]
pub struct Select {
    /// Stations to include: VEX codes or site names [default: all]
    #[arg(short, long, value_delimiter = ',', value_name = "STATION")]
    pub stations: Vec<String>,
    /// Scans to include [default: all]
    #[arg(long, value_delimiter = ',', value_name = "SCAN")]
    pub scan: Vec<String>,
    /// Seconds between rows [default: 1; museum: 60]
    #[arg(long, value_name = "SECONDS", value_parser = positive)]
    pub step: Option<f64>,
    /// VEX sources that are a spacecraft or a planet, not a far-field source. A trailing `*`
    /// matches any ending; TARGET may be left out when there is one spacecraft. A source named
    /// like the spacecraft needs no mapping. Use @target only when all VEX sources marked
    /// `source_type = target` refer to the same spacecraft
    #[arg(long, value_delimiter = ',', value_name = "PATTERN[=TARGET]")]
    pub near_field: Vec<String>,
    /// Frequency [Hz] of ionosphere and solar plasma [default: center of the station's channels]
    #[arg(long, value_name = "HZ", value_parser = positive)]
    pub frequency: Option<f64>,
}

/// A frequency, step or count interval: a positive, finite number (0 and NaN used to give NaN
/// rows with exit code 0).
pub(crate) fn positive(text: &str) -> Result<f64, String> {
    match text.trim().parse::<f64>() {
        Ok(x) if x.is_finite() && x > 0.0 => Ok(x),
        Ok(x) => Err(format!("{x} is not a positive number")),
        Err(e) => Err(e.to_string()),
    }
}

/// Where the table goes.
#[derive(Args)]
pub struct Output {
    /// Write the complete table as Parquet (zstd), with its provenance in the file metadata
    #[arg(short, long, value_name = "FILE")]
    output: Option<PathBuf>,
    /// Rows to print when neither --output nor --json is given (0 = all)
    #[arg(short = 'n', long, default_value_t = 20, value_name = "N")]
    rows: usize,
}

/// How the signal of a spacecraft is generated.
#[derive(Args)]
pub struct LinkArgs {
    /// One-way: the proper frequency [Hz] the spacecraft transmits
    #[arg(long, value_name = "HZ", conflicts_with_all = ["uplink", "tx"], value_parser = positive)]
    downlink: Option<f64>,
    /// Two-/three-way: a constant uplink frequency [Hz] (with --tx), or an uplink table with one
    /// line per ramp: start and stop (station UTC, `2013-12-29 03:21:27.0`), f0 [Hz], rate [Hz/s], station
    #[arg(long, value_name = "HZ|FILE")]
    uplink: Option<String>,
    /// The station that transmits a constant --uplink (catalog name); two-way where it also receives
    #[arg(long, value_name = "STATION", requires = "uplink")]
    tx: Option<String>,
    /// Transponder turnaround ratio (X/X 880/749, S/S 240/221, S/X 880/221)
    #[arg(long, default_value = "880/749", value_name = "RATIO", value_parser = ratio)]
    turnaround: f64,
}

/// The link of a Doppler prediction and its count interval.
#[derive(Args)]
pub struct CountedLink {
    #[command(flatten)]
    link: LinkArgs,
    /// Count interval [s]: the mean frequency over it, centered on the row epoch [default: instantaneous]
    #[arg(long, value_name = "SECONDS", value_parser = positive)]
    count: Option<f64>,
}

impl CountedLink {
    /// The link and the count interval, if a link was given.
    pub fn link(&self) -> anyhow::Result<Option<(DopplerLink, Option<f64>)>> {
        Ok(self.link.link()?.map(|link| (link, self.count)))
    }
}

fn ratio(text: &str) -> Result<f64, String> {
    let number = |x: &str| x.trim().parse::<f64>().map_err(|e| format!("{x:?}: {e}"));
    let value = match text.split_once('/') {
        Some((a, b)) => number(a)? / number(b)?,
        None => number(text)?,
    };
    if value.is_finite() && value > 0.0 { Ok(value) } else { Err(format!("{value} is not a positive ratio")) }
}

impl LinkArgs {
    /// The uplink table, if `--uplink` names one.
    pub fn table(&self) -> Option<&Path> {
        self.uplink.as_deref().filter(|text| text.parse::<f64>().is_err()).map(Path::new)
    }

    /// The link, if one was given.
    pub fn link(&self) -> anyhow::Result<Option<DopplerLink>> {
        let link = match (&self.downlink, &self.uplink) {
            (Some(frequency), _) => DopplerLink::OneWay { frequency: *frequency },
            (None, Some(uplink)) => match (uplink.parse::<f64>(), &self.tx) {
                (Ok(f), _) if !f.is_finite() || f <= 0.0 => {
                    return Err(usage("--uplink needs a positive, finite frequency [Hz] or a ramp table"));
                }
                (Ok(f), Some(tx)) => {
                    DopplerLink::Uplink { stations: vec![(tx.clone(), Ramp::constant(f))], turnaround: self.turnaround }
                }
                (Ok(_), None) => return Err(usage("a constant --uplink needs --tx STATION (who transmits it)")),
                (Err(_), Some(_)) => {
                    return Err(usage("--tx goes with a constant --uplink; a table names its stations"));
                }
                (Err(_), None) => {
                    let text = std::fs::read_to_string(uplink).map_err(|e| {
                        usage(format!("--uplink {uplink}: neither a frequency [Hz] nor a readable table ({e})"))
                    })?;
                    DopplerLink::from_table(&UplinkTable::parse(&text)?, self.turnaround)?
                }
            },
            (None, None) => return Ok(None),
        };
        Ok(Some(link))
    }
}

#[derive(Args)]
#[command(after_help = "\
Examples:
  doppio delay n08c1.vix                    first 20 rows, every station against the geocenter
  doppio delay n08c1.vix --scan No0005 --stations Ef,Mc --step 10 -n 0
  doppio delay n08c1.vix --reference Ef -o baselines.parquet
  doppio delay gr035.vix --spacecraft mex --near-field 'M36*,MEXFLYBY' --json | jq .delay

The row epoch is the UTC arrival of the wavefront at the reference; delay = t_station -
t_reference is the group delay without station clocks. With a reference station the rows are
its baselines in the scans it takes part in. Parquet and JSON carry every column in SI units.")]
pub struct Delay {
    /// VEX file of the experiment
    vex: PathBuf,
    #[command(flatten)]
    select: Select,
    /// Station 1 of every delay: `geocenter` (the SFXC convention) or a station of the VEX file
    #[arg(long, default_value = "geocenter", value_name = "geocenter|STATION")]
    reference: String,
    #[command(flatten)]
    output: Output,
}

#[derive(Args)]
#[command(after_help = "\
Examples:
  doppio doppler gr035.vix --spacecraft mex --near-field 'M36*,MEXFLYBY' \\
      --uplink ramp.mex --count 10
  doppio doppler gr035.vix --spacecraft mex --near-field 'M36*' \\
      --uplink 7166445042.992 --tx NWNORCIA
  doppio doppler exp.vex --spacecraft juice --near-field 'JUICE*' --downlink 8.4359e9 --step 10

Rows exist for the scans on near-field targets, at the UTC of reception (mid-count). Epochs that
no uplink reaches have no row. `frequency` is what the station receives, media included.")]
pub struct Doppler {
    /// VEX file of the experiment
    vex: PathBuf,
    #[command(flatten)]
    select: Select,
    #[command(flatten)]
    link: CountedLink,
    #[command(flatten)]
    output: Output,
}

#[derive(Args)]
#[command(after_help = "\
Examples:
  doppio pointing n08c1.vix --step 60
  doppio pointing gr035.vix --spacecraft mex --near-field 'M36*,MEXFLYBY' -o pointing.parquet

The row epoch is UTC at the station. az/el are the vacuum direction; point at el + refraction.")]
pub struct Pointing {
    /// VEX file of the experiment
    vex: PathBuf,
    #[command(flatten)]
    select: Select,
    /// Leave out the tropospheric bending (the `refraction` column is then empty)
    #[arg(long)]
    no_refraction: bool,
    #[command(flatten)]
    output: Output,
}

#[derive(Args)]
#[command(after_help = "\
Examples:
  doppio uvw n08c1.vix --step 60 -o uvw.parquet
  doppio uvw n08c1.vix --reference Ef --scan No0005 -n 0")]
pub struct Uvw {
    /// VEX file of the experiment
    vex: PathBuf,
    #[command(flatten)]
    select: Select,
    /// Start of every baseline: `geocenter` or a station of the VEX file
    #[arg(long, default_value = "geocenter", value_name = "geocenter|STATION")]
    reference: String,
    #[command(flatten)]
    output: Output,
}

#[derive(Clone, Copy, ValueEnum)]
enum Format {
    /// Current SFXC: scan names and padding rows before and after each scan
    V1,
    /// Scan names, no padding rows
    V0,
    /// As pypride wrote them: no scan names
    Legacy,
}

/// What the delay column of the tables does with ionosphere and solar plasma.
#[derive(Clone, Copy, ValueEnum)]
pub enum Ionosphere {
    /// Left out: geometry, troposphere and antenna terms only (no ionosphere maps are read)
    Off,
    /// Group sign: right for the sample shift, wrong for the fringe phase (what pypride wrote)
    Group,
    /// Phase sign: right for the fringe phase, wrong for the sample shift
    Phase,
}

#[derive(Args)]
#[command(after_help = "\
Examples:
  doppio sfxc n08c1.vix -d del                            del/N08C1_Ef.del, ... for every station
  doppio sfxc gr035.vix -d del --spacecraft mex --near-field 'M36*,MEXFLYBY'
  doppio sfxc gr035.vix -d del --stations Ef,Hh --format v0
  doppio sfxc gr035.vix -d del --ionosphere group         as pypride did (also with --legacy all)
  doppio sfxc gr035.vix -d del --spacecraft mex --near-field 'M36*,MEXFLYBY' \\
      --doppler-phase 8420769000 --uplink ramp.mex        the carrier held at 8420.769 MHz

One file per station: geocentric delay and (u, v, w) every second, phase 0, amplitude 1, no
station clock (SFXC applies the VEX $CLOCK itself). u, v, w have the station-to-geocenter
sign of SFXC's generator. The delay is geometry, troposphere and
antenna terms. Ionosphere and solar plasma are left out unless --ionosphere asks for them: a
correlator applies one delay to the sample shift and to the fringe phase, a dispersive delay
has opposite signs for the two, and calibration after correlation (TECOR) assumes a model
without it. --doppler-phase HZ fills the phase column of the spacecraft scans: 2 pi times the
integral, from the start of each scan, of HZ minus the frequency of the link (--downlink or
--uplink, as for `doppio doppler`) received at the geocenter. SFXC adds the column to its
fringe-stopping phase for the first phase center. A spacecraft at a later center is rejected.
A link must cover the whole scan at all
selected stations, including padding, or all of them keep phase zero for that source.
<EXPERIMENT>.provenance.json beside the tables records the configuration, every data file
that went in and what the tables were computed for.")]
pub struct Sfxc {
    /// VEX file of the experiment
    vex: PathBuf,
    #[command(flatten)]
    select: Select,
    /// Directory for <EXPERIMENT>_<St>.del (created if needed)
    #[arg(short, long, value_name = "DIR")]
    dir: PathBuf,
    /// Header flavor of the tables
    #[arg(long, value_enum, default_value_t = Format::V1)]
    format: Format,
    /// Padding rows [s] before and after each scan (v1 only)
    #[arg(long, default_value_t = 1, value_name = "SECONDS")]
    padding: u8,
    /// Ionosphere and solar plasma in the delay column
    /// [default: off; group with --legacy iono-group-sign-for-phase or all]
    #[arg(long, value_enum, value_name = "off|group|phase")]
    ionosphere: Option<Ionosphere>,
    /// Doppler phase of the spacecraft scans in the phase column, against this frequency [Hz]
    /// at which the carrier is to stand; needs --downlink or --uplink [default: phase 0]
    #[arg(long, value_name = "HZ", value_parser = positive)]
    doppler_phase: Option<f64>,
    #[command(flatten)]
    link: LinkArgs,
}

pub fn read_vex(path: &Path) -> anyhow::Result<Experiment> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| usage(format!("cannot read the VEX file {}: {e}", path.display())))?;
    Experiment::parse(&text).map_err(|e| anyhow::Error::new(e).context(format!("VEX file {}", path.display())))
}

/// The VEX code of a station given by code or site name, whatever the case.
fn station_code(exp: &Experiment, name: &str) -> anyhow::Result<String> {
    let found =
        exp.stations.iter().find(|s| s.code.eq_ignore_ascii_case(name) || s.site_name.eq_ignore_ascii_case(name));
    found.map(|s| s.code.clone()).ok_or_else(|| {
        let known: Vec<String> = exp.stations.iter().map(|s| format!("{} ({})", s.code, s.site_name)).collect();
        usage(format!("station {name:?} is not in the VEX file; it has {}", known.join(", ")))
    })
}

/// `None` for the geocenter, else the VEX code of the reference station.
fn reference(exp: &Experiment, name: &str) -> anyhow::Result<Option<String>> {
    let geocenter = ["geocenter", "geocentre"].iter().any(|g| g.eq_ignore_ascii_case(name));
    if geocenter { Ok(None) } else { station_code(exp, name).map(Some) }
}

impl Select {
    /// Keep the selected scans of `exp` and return the plan of its products.
    pub fn plan(&self, exp: &mut Experiment, config: &Config, default_step: f64) -> anyhow::Result<Plan> {
        if let Some(unknown) = self.scan.iter().find(|n| !exp.scans.iter().any(|s| &s.name == *n)) {
            let (first, last) = (exp.scans.first().map(|s| s.name.as_str()), exp.scans.last().map(|s| s.name.as_str()));
            return Err(usage(format!(
                "scan {unknown:?} is not in the VEX file; it has {} scans, {} .. {}",
                exp.scans.len(),
                first.unwrap_or("-"),
                last.unwrap_or("-")
            )));
        }
        if !self.scan.is_empty() {
            exp.scans.retain(|s| self.scan.contains(&s.name));
        }
        let near_field =
            self.near_field.iter().map(|entry| match (entry.split_once('='), config.spacecraft.as_slice()) {
                (Some((pattern, target)), _) => Ok((pattern.to_string(), target.to_string())),
                (None, [only]) => Ok((entry.clone(), only.name.clone())),
                (None, all) => Err(usage(format!(
                    "--near-field {entry}: say which target (PATTERN=TARGET); the configuration has {} spacecraft",
                    all.len()
                ))),
            });
        Ok(Plan {
            step: self.step.unwrap_or(default_step),
            stations: self.stations.iter().map(|s| station_code(exp, s)).collect::<anyhow::Result<_>>()?,
            frequency: self.frequency,
            near_field: near_field.collect::<anyhow::Result<_>>()?,
            ..Plan::default()
        })
    }
}

/// Load what the span of `exp` (widened by `margin` seconds) needs.
pub fn context(global: &Global, config: Config, exp: &Experiment, margin: f64) -> anyhow::Result<Context> {
    let (t0, t1) = doppio::experiment_span(exp)?;
    let _progress =
        Progress::start(global.quiet, format!("loading data for {} .. {}", output::stamp(t0), output::stamp(t1)));
    let ctx = Context::new(config, t0.shift(-margin), t1.shift(margin))?;
    // which upstream revision a spacecraft orbit is from: into the provenance of every product
    if let Ok(store) = global.store(ctx.config()) {
        doppio::library::record_orbits(&ctx, &store);
    }
    Ok(ctx)
}

/// What a user must know about a run that the numbers do not show: on stderr unless `--quiet`.
pub fn notes(global: &Global, ctx: &Context, summary: &str) {
    if global.quiet {
        return;
    }
    let p = ctx.provenance();
    let eop = p.eop_kinds;
    eprintln!(
        "{summary}; ephemeris {}, EOP rows final {} / rapid {} / predicted {}",
        p.ephemeris, eop.r#final, eop.rapid, eop.predicted
    );
    for (what, stations) in [
        ("without ocean loading (no coefficients)", &p.stations_without_ocean_loading),
        ("on the gridded VMF3 (not in the troposphere site product)", &p.stations_on_grid),
        ("on the GPT3 climatology (not in the troposphere site product)", &p.stations_on_gpt3),
        ("without axis offset and thermal deformation (mount unknown)", &p.stations_without_axis_offset),
    ] {
        if !stations.is_empty() {
            eprintln!("note: stations {what}: {}", stations.join(", "));
        }
    }
    for (station, origin) in p.station_coordinates.iter().filter(|(_, origin)| origin.starts_with("VEX")) {
        eprintln!("note: {station} is not in the station catalog: {origin}");
    }
    p.notes.iter().for_each(|note| eprintln!("note: {note}"));
}

/// Print or write one product table and say what it is.
fn deliver(
    global: &Global,
    ctx: &Context,
    table: &RecordBatch,
    show: &[Show],
    output: &Output,
    summary: String,
    why_empty: &str,
) -> anyhow::Result<u8> {
    let mut out = output::stdout();
    let rows = table.num_rows();
    match &output.output {
        Some(path) => {
            doppio::write_parquet(path, table, &ctx.provenance())?;
            match global.json {
                true => writeln!(out, "{}", serde_json::json!({ "file": path, "rows": rows }))?,
                false => writeln!(out, "{}: {rows} rows, {} columns", path.display(), table.num_columns())?,
            }
        }
        None if global.json => output::json_lines(&mut out, table)?,
        None => {
            let shown = output::human(&mut out, table, show, output.rows)?;
            if shown < rows && !global.quiet {
                out.flush()?;
                eprintln!("{shown} of {rows} rows; -n 0 prints all, -o FILE.parquet or --json give every column");
            }
        }
    }
    out.flush()?;
    notes(global, ctx, &summary);
    if rows == 0 && !global.quiet {
        eprintln!("note: no rows: {why_empty}");
    }
    Ok(0)
}

const NO_STATION: &str = "none of the selected stations takes part in the selected scans";

/// A spacecraft was configured but no VEX source was mapped to it: say so, with the source names.
/// Not where the schedule marks sources `source_type = target`: the library notes what became of
/// those.
pub fn near_field_note(global: &Global, ctx: &Context, exp: &Experiment, plan: &Plan, near: usize) {
    let marked = exp.scans.iter().flat_map(|s| &s.sources).any(|name| exp.source(name).is_ok_and(|s| s.is_target()));
    if near == 0 && !marked && plan.near_field.is_empty() && !ctx.spacecraft().is_empty() && !global.quiet {
        let mut sources: Vec<&str> = exp.scans.iter().flat_map(|s| &s.sources).map(String::as_str).collect();
        sources.sort_unstable();
        sources.dedup();
        eprintln!(
            "note: no scan source was taken as {}: every row is a far-field delay at the VEX coordinates. Map the \
             spacecraft pointings with --near-field 'PATTERN'; the sources are {}",
            ctx.spacecraft().join(" or "),
            sources.join(", ")
        );
    }
}

pub fn delay(global: &Global, args: &Delay) -> anyhow::Result<u8> {
    global.check_outputs([args.vex.as_path()], args.output.output.as_deref())?;
    let mut exp = read_vex(&args.vex)?;
    let config = global.config()?;
    let plan = args.select.plan(&mut exp, &config, 1.0)?;
    let reference = reference(&exp, &args.reference)?;
    let ctx = context(global, config, &exp, 0.0)?;
    let started = Instant::now();
    let table = {
        let _progress = Progress::start(global.quiet, format!("delays of {} scans", exp.scans.len()));
        match &reference {
            Some(code) => doppio::delays_against(&ctx, &exp, &plan, code)?,
            None => doppio::delays(&ctx, &exp, &plan)?,
        }
    };
    let near = output::bools(&table, "near_field")?.iter().filter(|&&n| n).count();
    let show: [Show; 6] = [
        ("delay", "delay[s]", 1.0, 15),
        ("troposphere", "tropo[ps]", PS, 1),
        ("ionosphere", "iono[ps]", PS, 1),
        ("axis_offset", "axis[ps]", PS, 1),
        ("thermal", "thermal[ps]", PS, 2),
        ("el", "el[deg]", DEG, 3),
    ];
    let summary = format!(
        "{}: {} delays ({near} near field) against {} in {:.1} s",
        exp.name,
        table.num_rows(),
        reference.as_deref().unwrap_or("the geocenter"),
        started.elapsed().as_secs_f64()
    );
    let code = deliver(global, &ctx, &table, &show, &args.output, summary, NO_STATION)?;
    near_field_note(global, &ctx, &exp, &plan, near);
    Ok(code)
}

pub fn doppler(global: &Global, args: &Doppler) -> anyhow::Result<u8> {
    let inputs = [Some(args.vex.as_path()), args.link.link.table()];
    global.check_outputs(inputs.into_iter().flatten(), args.output.output.as_deref())?;
    let Some((link, count)) = args.link.link()? else {
        return Err(usage(
            "say how the signal is generated: --downlink HZ (one-way), --uplink HZ --tx STATION or --uplink TABLE \
             (two-/three-way)",
        ));
    };
    let mut exp = read_vex(&args.vex)?;
    let config = global.config()?;
    let plan = args.select.plan(&mut exp, &config, 1.0)?;
    let ctx = context(global, config, &exp, 0.0)?;
    let started = Instant::now();
    let table = {
        let _progress = Progress::start(global.quiet, format!("Doppler of {} scans", exp.scans.len()));
        doppio::doppler(&ctx, &exp, &plan, &link, count)?
    };
    let show: [Show; 6] = [
        ("frequency", "frequency[Hz]", 1.0, 4),
        ("vacuum", "vacuum[Hz]", 1.0, 4),
        ("troposphere_down", "tropo[mHz]", 1e3, 3),
        ("ionosphere_down", "iono[mHz]", 1e3, 3),
        ("el", "el[deg]", DEG, 3),
        ("light_time_down", "light_time[s]", 1.0, 6),
    ];
    let summary = format!(
        "{}: {} Doppler predictions ({}) in {:.1} s",
        exp.name,
        table.num_rows(),
        count.map_or("instantaneous".into(), |c| format!("{c} s counts")),
        started.elapsed().as_secs_f64()
    );
    let why =
        "Doppler exists for scans on near-field targets (--spacecraft, --near-field), at epochs an uplink reaches";
    deliver(global, &ctx, &table, &show, &args.output, summary, why)
}

pub fn pointing(global: &Global, args: &Pointing) -> anyhow::Result<u8> {
    global.check_outputs([args.vex.as_path()], args.output.output.as_deref())?;
    let mut exp = read_vex(&args.vex)?;
    let config = global.config()?;
    let plan = args.select.plan(&mut exp, &config, 1.0)?;
    let ctx = context(global, config, &exp, 0.0)?;
    let started = Instant::now();
    let table = {
        let _progress = Progress::start(global.quiet, format!("pointings of {} scans", exp.scans.len()));
        doppio::pointings(&ctx, &exp, &plan, !args.no_refraction)?
    };
    let show: [Show; 5] = [
        ("ra", "ra[deg]", DEG, 6),
        ("dec", "dec[deg]", DEG, 6),
        ("az", "az[deg]", DEG, 4),
        ("el", "el[deg]", DEG, 4),
        ("refraction", "refraction[arcsec]", DEG * 3600.0, 1),
    ];
    let summary = format!("{}: {} pointings in {:.1} s", exp.name, table.num_rows(), started.elapsed().as_secs_f64());
    deliver(global, &ctx, &table, &show, &args.output, summary, NO_STATION)
}

pub fn uvw(global: &Global, args: &Uvw) -> anyhow::Result<u8> {
    global.check_outputs([args.vex.as_path()], args.output.output.as_deref())?;
    let mut exp = read_vex(&args.vex)?;
    let config = global.config()?;
    let plan = args.select.plan(&mut exp, &config, 1.0)?;
    let reference = reference(&exp, &args.reference)?;
    // uvw has no media: do not ask the store for troposphere and ionosphere products
    let config = without_media(config, true);
    let ctx = context(global, config, &exp, 0.0)?;
    let started = Instant::now();
    let table = match &reference {
        Some(code) => doppio::uvw_against(&ctx, &exp, &plan, code)?,
        None => doppio::uvw(&ctx, &exp, &plan)?,
    };
    let show: [Show; 3] = [("u", "u[m]", 1.0, 3), ("v", "v[m]", 1.0, 3), ("w", "w[m]", 1.0, 3)];
    let summary = format!(
        "{}: {} baselines from {} in {:.1} s",
        exp.name,
        table.num_rows(),
        reference.as_deref().unwrap_or("the geocenter"),
        started.elapsed().as_secs_f64()
    );
    deliver(global, &ctx, &table, &show, &args.output, summary, NO_STATION)
}

/// `config` for a product without media terms: ionosphere and solar plasma off, and with
/// `troposphere` that too, so that the store is not asked for their files. The legacy ids that
/// only choose those files go as well (`--legacy all` used to switch the media back on), which
/// keeps the recorded configuration loadable.
pub fn without_media(mut config: Config, troposphere: bool) -> Config {
    use doppio::config::{IonosphereModel, SolarPlasma, TroposphereModel};
    (config.media.ionosphere, config.media.solar_plasma) = (IonosphereModel::Off, SolarPlasma::Off);
    if troposphere {
        config.media.troposphere = TroposphereModel::Off;
    }
    config.legacy.enable.retain(|id| id != "ionex-igs" && !(troposphere && id == "tropo-vmf1"));
    config
}

/// What SFXC tables of a header flavor are computed with: its padding in the plan, the choice
/// for the dispersive terms, and a configuration without them when none goes into the tables.
pub fn for_tables(
    config: Config,
    plan: &mut Plan,
    format: DelFormat,
    ionosphere: Option<Ionosphere>,
) -> (Config, Dispersive) {
    plan.padding = if let DelFormat::V1 { n_padding } = format { n_padding.into() } else { 0.0 };
    let dispersive = match ionosphere {
        Some(Ionosphere::Off) => Dispersive::Off,
        Some(Ionosphere::Group) => Dispersive::Group,
        Some(Ionosphere::Phase) => Dispersive::Phase,
        None => Dispersive::of(&config),
    };
    // nothing dispersive goes into the tables: do not ask the store for ionosphere maps
    (if dispersive == Dispersive::Off { without_media(config, false) } else { config }, dispersive)
}

pub fn sfxc(global: &Global, args: &Sfxc) -> anyhow::Result<u8> {
    let mut exp = read_vex(&args.vex)?;
    let config = global.config()?;
    let mut plan = args.select.plan(&mut exp, &config, 1.0)?;
    let format = match args.format {
        Format::V1 if plan.step != 1.0 => return Err(usage("SFXC version-1 tables are on a 1 s grid: drop --step")),
        Format::V1 => DelFormat::V1 { n_padding: args.padding.into() },
        Format::V0 => DelFormat::V0,
        Format::Legacy => DelFormat::Legacy,
    };
    let phase = match (args.doppler_phase, args.link.link()?) {
        (Some(reference), Some(link)) => Some((reference, link)),
        (Some(_), None) => {
            return Err(usage(
                "--doppler-phase needs to know how the carrier is generated: --downlink HZ (one-way), --uplink HZ \
                 --tx STATION or --uplink TABLE (two-/three-way)",
            ));
        }
        (None, Some(_)) => {
            return Err(usage(
                "--downlink and --uplink go with --doppler-phase HZ (the frequency at which the carrier is to stand)",
            ));
        }
        (None, None) => None,
    };
    let (config, dispersive) = for_tables(config, &mut plan, format, args.ionosphere);
    let ctx = context(global, config, &exp, plan.padding)?;
    let started = Instant::now();
    let delays = {
        let _progress = Progress::start(global.quiet, format!("delays of {} scans", exp.scans.len()));
        doppio::delays(&ctx, &exp, &plan)?
    };
    let mut tables = doppio::del_tables(&delays, format, dispersive)?;
    // spacecraft scans whose phase stays 0: no uplink reaches them from the first to the last row
    let without = match &phase {
        Some((reference, link)) => {
            let _progress = Progress::start(global.quiet, "Doppler phase of the spacecraft scans".to_string());
            doppio::del_doppler_phase(&ctx, &exp, &plan, link, *reference, &mut tables)?
        }
        None => Vec::new(),
    };
    // every name of this run, before the first is written
    let mut names = vec![format!("{}.provenance.json", exp.name)];
    names.extend(tables.iter().map(|table| format!("{}_{}.del", exp.name, table.station)));
    let outputs =
        names.iter().map(|name| doppio::file_in(&args.dir, name)).collect::<doppio::doppio_core::Result<Vec<_>>>()?;
    let inputs = [Some(args.vex.as_path()), args.link.table()];
    global.check_outputs(inputs.into_iter().flatten(), outputs.iter().map(PathBuf::as_path))?;
    std::fs::create_dir_all(&args.dir)?;
    let mut rows = Vec::new();
    let mut files = Vec::new();
    for table in tables {
        let path = doppio::file_in(&args.dir, &format!("{}_{}.del", exp.name, table.station))?;
        std::fs::write(&path, table.to_bytes(ctx.config().legacy.del_negate_phase)?)?;
        let n: usize = table.scans.iter().map(|s| s.len()).sum();
        rows.push(vec![
            table.station.clone(),
            path.display().to_string(),
            table.scans.len().to_string(),
            n.to_string(),
        ]);
        files
            .push(serde_json::json!({ "station": table.station, "file": path, "scans": table.scans.len(), "rows": n }));
    }
    // a .del file cannot carry metadata: what the tables were computed for goes into the notes
    let mut record = ctx.provenance();
    // the tables of this experiment that an earlier run left in the directory look like part of
    // this one, and the record that described them is replaced below: name them
    let mine: Vec<String> = rows.iter().map(|row| format!("{}_{}.del", exp.name, row[0])).collect();
    let earlier = |name: &String| {
        name.starts_with(&format!("{}_", exp.name)) && name.ends_with(".del") && name.len() == exp.name.len() + 7
    };
    let mut stale: Vec<String> = std::fs::read_dir(&args.dir)?
        .filter_map(|entry| entry.ok()?.file_name().into_string().ok())
        .filter(|name| earlier(name) && !mine.contains(name))
        .collect();
    stale.sort();
    let stale = (!stale.is_empty()).then(|| format!("not from this run: {}", stale.join(", ")));
    record.notes.extend(stale.iter().map(|s| format!("{s} (an earlier run wrote them; this record is not theirs)")));
    let product = delays.schema_ref().metadata().get(doppio::PRODUCT_KEY).cloned().unwrap_or_default();
    record.notes.push(format!("SFXC delay tables {format:?}, dispersive terms {dispersive:?}, from: {product}"));
    if let Some((reference, link)) = &phase {
        let left = if without.is_empty() { String::new() } else { format!("; phase 0 in {}", without.join(", ")) };
        record
            .notes
            .push(format!("phase column: Doppler phase against {reference} Hz at the geocenter, {link:?}{left}"));
    }
    let provenance = doppio::file_in(&args.dir, &format!("{}.provenance.json", exp.name))?;
    std::fs::write(&provenance, serde_json::to_string_pretty(&record)?)?;
    let mut out = output::stdout();
    match global.json {
        true => {
            let mut value = serde_json::json!({ "tables": files, "provenance": provenance });
            if phase.is_some() {
                value["scans_without_doppler_phase"] = serde_json::json!(without);
            }
            writeln!(out, "{value}")?
        }
        false => output::table(&mut out, &["station", "file", "scans", "rows"], &rows)?,
    }
    out.flush()?;
    let near = output::bools(&delays, "near_field")?.iter().filter(|&&n| n).count();
    let summary = format!(
        "{}: {} SFXC delay tables ({} delays, {near} near field) in {:.1} s; provenance in {}",
        exp.name,
        rows.len(),
        delays.num_rows(),
        started.elapsed().as_secs_f64(),
        provenance.display()
    );
    notes(global, &ctx, &summary);
    if let (Some(stale), false) = (stale, global.quiet) {
        eprintln!(
            "note: {stale}: an earlier run left them in {}, and {} no longer describes them. Delete them, or run \
             their stations again",
            args.dir.display(),
            provenance.display()
        );
    }
    if rows.is_empty() && !global.quiet {
        eprintln!("note: no rows: {NO_STATION}");
    }
    if let (Some(_), false) = (&phase, global.quiet) {
        match (near, without.as_slice()) {
            (0, _) => eprintln!("note: no Doppler phase: no scan of the tables is on a near-field target"),
            (_, []) => {}
            (_, [first, rest @ ..]) => eprintln!(
                "note: the Doppler phase stays 0 in {} of the spacecraft scans, which the link does not reach from the \
                 first to the last row: {first}{}",
                without.len(),
                rest.last().map_or(String::new(), |last| format!(" ... {last}"))
            ),
        }
    }
    near_field_note(global, &ctx, &exp, &plan, near);
    Ok(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn turnaround_ratios() {
        assert_eq!(ratio("880/749"), Ok(880.0 / 749.0));
        assert_eq!(ratio(" 1.5 "), Ok(1.5));
        assert!(ratio("880/x").is_err());
        // 0, NaN and infinity are usage errors, not NaN rows
        assert!(ratio("0").is_err() && ratio("1/0").is_err() && ratio("nan").is_err());
        assert_eq!(positive(" 10 "), Ok(10.0));
        assert!(["0", "-1", "nan", "inf", "x"].iter().all(|x| positive(x).is_err()));
    }

    /// Regression: `--legacy all` (or `ionex-igs`, `tropo-vmf1`) switched the media of a
    /// product without media back on, and the store was asked for their files.
    #[test]
    fn products_without_media_stay_without() {
        let config = without_media(Config::legacy(), true);
        assert_eq!(format!("{:?} {:?}", config.media.troposphere, config.media.ionosphere), "Off Off");
        assert_eq!(config.legacy.enable.len(), doppio::legacy::DEFECTS.len() - 2);
        // what a context is built with, and what the provenance records, loads again as it is
        assert_eq!(Config::from_toml(&config.to_toml()).unwrap(), config);
        let dispersive_only = without_media(Config::legacy(), false);
        assert_eq!(format!("{:?}", dispersive_only.media.troposphere), "Vmf1");
        dispersive_only.validate().unwrap();
    }
}
