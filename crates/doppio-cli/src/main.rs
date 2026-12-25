//! `doppio`: the command line of the doppio pipeline. VEX in; delays, Doppler, pointings, uvw
//! (Parquet, JSON Lines or a table) and SFXC delay tables out; plus the data store, the
//! catalogs and the legacy-defect registry.
//!
//! Conventions: results on stdout, notes and progress on stderr (progress only on a terminal);
//! `--json` switches every command to machine output; exit codes are in [`EXIT_CODES`].

mod affogato;
mod cor_clock;
mod cor_reference;
mod correlate;
mod data;
mod fringe;
mod image;
mod info;
mod museum;
mod output;
mod phaseref;
mod plan;
mod products;

use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::builder::FalseyValueParser;
use clap::{Args, Parser, Subcommand};
use doppio::doppio_core::Error;
use doppio::doppio_data::{Store, esa};
use doppio::{Config, SpacecraftConfig, legacy};

const EXIT_CODES: &str = "\
Exit codes:
  0  success
  1  failure (computation, I/O, download)
  2  usage: bad arguments, configuration or input file
  3  not found: data missing from the store (`doppio data fetch`), unknown station, source or defect
  4  `doppio data verify` found missing or changed files

Environment: DOPPIO_DATA (data store), DOPPIO_OFFLINE=1, DOPPIO_CONFIG (configuration file),
DOPPIO_ORBIT_REFRESH=daily|never|always (when upstream is asked whether an orbit was revised:
`doppio data refresh --help`)";

#[derive(Parser)]
#[command(
    name = "doppio",
    version,
    about = "VLBI delays (far and near field), Doppler, pointings and uvw for spacecraft tracking",
    after_help = "\
Examples:
  doppio data fetch core                     what every run needs (42 MB), into the data store
  doppio data update                         later: Earth orientation, orbits, whatever went stale
  doppio info experiment gr035.vix           stations, sources and scans of a VEX file
  doppio sfxc gr035.vix -d del --spacecraft mex --near-field 'M36*,MEXFLYBY'
  doppio delay gr035.vix --stations Hh,Ur --scan No0122 -o delays.parquet
  doppio doppler gr035.vix --spacecraft mex --near-field 'M36*' --uplink ramp.mex --count 10
  doppio plan juice --network EVN --from 2027-03-01 --to 2027-03-02 -o juice.vex
  doppio fringe T6Zc.MEX.sub5 --vex gr035.vix   residual delays and phases of correlated spectra
  doppio image cal.uvf -o cal.fits           dirty image and beam of calibrated visibilities
  doppio position target.uvf                 where a compact source is, with its errors
  doppio phaseref exp.FITS --calibrator CAL --target SC   the target relative to its calibrator
  doppio museum                              what pypride got wrong, and how to switch it on

Results go to stdout, notes and progress to stderr. `doppio <command> --help` has more examples.",
    after_long_help = EXIT_CODES
)]
struct Cli {
    #[command(flatten)]
    global: Global,
    #[command(subcommand)]
    command: Command,
}

/// Options of every command.
#[derive(Args)]
#[command(next_help_heading = "Global options")]
pub struct Global {
    /// Configuration file (TOML); without it the defaults apply (see `doppio config init`)
    #[arg(short, long, global = true, env = "DOPPIO_CONFIG", hide_env_values = true, value_name = "FILE")]
    config: Option<PathBuf>,
    /// Data store directory [default: ~/.doppio]
    #[arg(long, global = true, env = "DOPPIO_DATA", hide_env_values = true, value_name = "DIR")]
    data_dir: Option<PathBuf>,
    /// Never touch the network: a file missing from the data store is an error
    #[arg(long, global = true, env = "DOPPIO_OFFLINE", hide_env_values = true, value_parser = FalseyValueParser::new())]
    offline: bool,
    /// Near-field target from the ESA SPICE Service: mex, vex, juice, mpo, tgo, rosetta
    /// (other spacecraft: a [[spacecraft]] table in the configuration)
    #[arg(long, global = true, value_name = "MISSION", value_delimiter = ',')]
    spacecraft: Vec<String>,
    /// Switch pypride defects back on: ids of `doppio museum`, or `all`
    #[arg(long, global = true, value_name = "ID", value_delimiter = ',')]
    legacy: Vec<String>,
    /// Machine output on stdout: JSON (product tables: JSON Lines, one object per row, SI units)
    #[arg(long, global = true)]
    pub json: bool,
    /// No notes and no progress on stderr
    #[arg(short, long, global = true)]
    pub quiet: bool,
}

impl Global {
    /// The configuration in force: defaults, then the file, then the command-line options.
    pub fn config(&self) -> anyhow::Result<Config> {
        let mut c = match &self.config {
            Some(path) => {
                let text = std::fs::read_to_string(path)
                    .map_err(|e| usage(format!("cannot read the configuration file {}: {e}", path.display())))?;
                Config::from_toml(&text)?
            }
            None => Config::default(),
        };
        if let Some(dir) = &self.data_dir {
            c.data.dir = dir.to_string_lossy().into_owned();
        }
        c.data.offline |= self.offline;
        for name in &self.spacecraft {
            if c.spacecraft.iter().any(|s| s.name.eq_ignore_ascii_case(name)) {
                continue;
            }
            let known = || esa::MISSIONS.iter().map(|m| m.name.to_lowercase()).collect::<Vec<_>>().join(", ");
            esa::mission(name).map_err(|_| {
                usage(format!(
                    "--spacecraft {name}: not a mission of the ESA SPICE Service ({}); for any other spacecraft put \
                     a [[spacecraft]] table with kernels, horizons or oem into the configuration",
                    known()
                ))
            })?;
            let name = name.to_lowercase();
            c.spacecraft.push(SpacecraftConfig { mission: Some(name.clone()), name, ..Default::default() });
        }
        for id in &self.legacy {
            match id.as_str() {
                "all" => legacy::DEFECTS.iter().try_for_each(|d| c.enable_legacy(d.id))?,
                id => c.enable_legacy(id)?,
            }
        }
        c.validate()?;
        Ok(c)
    }

    /// Refuse, before anything is written, an output that is one of `inputs` or the
    /// configuration file, or that is named twice.
    pub fn check_outputs<'a>(
        &'a self,
        inputs: impl IntoIterator<Item = &'a Path>,
        outputs: impl IntoIterator<Item = &'a Path>,
    ) -> anyhow::Result<()> {
        let inputs = inputs.into_iter().chain(self.config.as_deref());
        doppio::outputs::check_outputs("output", inputs, outputs).map_err(image::mistake)
    }

    /// The data store of a configuration, as `doppio::Context` opens it.
    pub fn store(&self, config: &Config) -> anyhow::Result<Store> {
        Ok(Store::configured(&config.data.dir, config.data.offline)?)
    }
}

#[derive(Subcommand)]
enum Command {
    /// The local data store: fetch, update, list, verify, refresh orbits, prune
    #[command(subcommand)]
    Data(data::Data),
    /// Delays of every station of a VEX experiment, each contribution in its own column
    Delay(products::Delay),
    /// Doppler predictions (1-, 2-, 3-way) for the spacecraft scans of a VEX experiment
    Doppler(products::Doppler),
    /// Where every station points: RA/Dec, azimuth/elevation, refraction
    Pointing(products::Pointing),
    /// Baseline coordinates (u, v, w) of every station
    Uvw(products::Uvw),
    /// The delay tables (.del) the SFXC correlator needs, one per station
    Sfxc(products::Sfxc),
    /// Experimental raw VLBI correlation and SFXC checks
    Correlate(correlate::Correlate),
    /// Affogato, shorthand for correlate fx. Add --live for a terminal monitor
    #[command(
        after_help = "Examples:\n  doppio fx scan.vix --scan N --start 2024-01-01T00:00:01 \\\n    --input Aa=a.vdif --input Bb=b.vdif --live -o fx.json"
    )]
    Fx(correlate::Fx),
    /// Fringe-fit correlated spectra: residual delays and phases per scan (frifit's successor)
    Fringe(fringe::Fringe),
    /// Dirty or restored image and beam of calibrated visibilities (UVFITS, FITS-IDI)
    Image(image::Image),
    /// Position of a compact source from its visibilities, with statistical errors
    Position(image::Position),
    /// Phase-reference a target to its calibrator: calibrated visibilities, solutions, position
    Phaseref(phaseref::Phaseref),
    /// Plan an observation of a spacecraft: windows, calibrators, a schedule, a VEX file
    Plan(plan::Plan),
    /// Look things up: a station, a source, a solar-system body, a VEX experiment, a delay table
    #[command(subcommand)]
    Info(info::Info),
    /// The legacy-defect registry: what pypride got wrong, and what each defect is worth
    Museum(museum::Museum),
    /// The configuration: write a commented reference, show what is in force
    #[command(subcommand)]
    Config(ConfigCommand),
}

#[derive(Subcommand)]
enum ConfigCommand {
    /// Write the commented reference configuration (every key with its default)
    #[command(after_help = "\
Examples:
  doppio config init                 writes ./doppio.toml
  doppio config init job.toml        then: doppio delay exp.vex --config job.toml
  doppio config init -               prints it")]
    Init {
        /// Where to write it; `-` prints to stdout
        #[arg(default_value = "doppio.toml", value_name = "FILE")]
        file: PathBuf,
        /// Overwrite an existing file
        #[arg(long)]
        force: bool,
    },
    /// Show the configuration in force: defaults, the file, then the command-line options
    #[command(after_help = "\
Examples:
  doppio config show                              the defaults
  doppio config show --config job.toml --legacy double-shapiro,eop-c04-14
  doppio config show --legacy all --json          pypride's configuration, as JSON")]
    Show,
}

/// A mistake in the arguments or in an input file: exit code 2.
#[derive(Debug)]
pub struct Usage(String);

impl std::fmt::Display for Usage {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for Usage {}

pub fn usage(message: impl Into<String>) -> anyhow::Error {
    anyhow::Error::new(Usage(message.into()))
}

/// Exit code of a failure (see [`EXIT_CODES`]).
pub fn exit_code(e: &anyhow::Error) -> u8 {
    for cause in e.chain() {
        match cause.downcast_ref::<Error>() {
            _ if cause.is::<Usage>() => return 2,
            Some(Error::Parse { .. }) => return 2,
            Some(Error::Missing(_)) => return 3,
            _ => {}
        }
    }
    1
}

/// What to do next, where the error itself does not say.
fn hint(e: &anyhow::Error) -> Option<&'static str> {
    match e.chain().find_map(|c| c.downcast_ref::<Error>())? {
        Error::Missing(m) if m.contains("data store") => Some(
            "`doppio data fetch <VEX>` with the same --config, --spacecraft and --legacy, and none of the \
             command's own options, fetches what a run needs (over the network); `doppio data ls` shows what \
             the store holds",
        ),
        Error::Missing(m) if m.starts_with("station") => Some(
            "`doppio info station` lists the catalog; in the configuration, map another name with \
             [stations.aliases], add coordinates with [[stations.override]] or read a station kernel with \
             [stations] kernels",
        ),
        Error::Missing(m) if m.starts_with("source") => {
            Some("`doppio info source` lists ICRF3; a spacecraft needs --spacecraft or a [[spacecraft]] table")
        }
        Error::Missing(m) if m.starts_with("legacy defect") => Some("`doppio museum` lists the defect ids"),
        Error::Parse { what, .. } if what.starts_with("configuration") => {
            Some("`doppio config init -` prints the reference configuration with every key")
        }
        _ => None,
    }
}

fn config_command(global: &Global, command: &ConfigCommand) -> anyhow::Result<u8> {
    use std::io::Write;
    let mut out = output::stdout();
    match command {
        ConfigCommand::Init { file, .. } if file.as_os_str() == "-" => {
            out.write_all(Config::REFERENCE_TOML.as_bytes())?
        }
        ConfigCommand::Init { file, force } => {
            if file.exists() && !force {
                return Err(usage(format!("{} exists; --force overwrites it", file.display())));
            }
            std::fs::write(file, Config::REFERENCE_TOML)?;
            writeln!(out, "wrote {} (the defaults; edit, then pass it with --config)", file.display())?;
        }
        ConfigCommand::Show => {
            let config = global.config()?;
            if global.json {
                writeln!(out, "{}", serde_json::to_string_pretty(&config)?)?;
            } else {
                out.write_all(config.to_toml().as_bytes())?;
            }
            out.flush()?;
            if !global.quiet {
                let file = global.config.as_ref().map_or("the defaults".into(), |p| p.display().to_string());
                eprintln!("configuration: {file} plus command-line options; sha256 {}", config.sha256());
            }
        }
    }
    Ok(0)
}

fn run(cli: &Cli) -> anyhow::Result<u8> {
    let global = &cli.global;
    match &cli.command {
        Command::Data(command) => data::run(global, command),
        Command::Delay(args) => products::delay(global, args),
        Command::Doppler(args) => products::doppler(global, args),
        Command::Pointing(args) => products::pointing(global, args),
        Command::Uvw(args) => products::uvw(global, args),
        Command::Sfxc(args) => products::sfxc(global, args),
        Command::Correlate(args) => correlate::run(global, args),
        Command::Fx(args) => correlate::run_fx(global, args),
        Command::Fringe(args) => fringe::run(global, args),
        Command::Image(args) => image::run_image(global, args),
        Command::Position(args) => image::run_position(global, args),
        Command::Phaseref(args) => phaseref::run(global, args),
        Command::Plan(args) => plan::run(global, args),
        Command::Info(command) => info::run(global, command),
        Command::Museum(args) => museum::run(global, args),
        Command::Config(command) => config_command(global, command),
    }
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    match run(&cli) {
        Ok(code) => ExitCode::from(code),
        Err(e) => {
            // `doppio ... | head`: the reader left, which is not a failure
            let closed = |c: &(dyn std::error::Error + 'static)| {
                c.downcast_ref::<std::io::Error>().is_some_and(|e| e.kind() == std::io::ErrorKind::BrokenPipe)
            };
            if e.chain().any(closed) {
                return ExitCode::SUCCESS;
            }
            eprintln!("error: {e:#}");
            if let Some(hint) = hint(&e) {
                eprintln!("hint: {hint}");
            }
            ExitCode::from(exit_code(&e))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn command_line_is_well_formed() {
        use clap::CommandFactory;
        Cli::command().debug_assert();
    }

    /// Every command that does something shows examples, in lines clap does not have to re-wrap.
    #[test]
    fn every_command_has_examples() {
        use clap::CommandFactory;
        fn walk(command: &clap::Command, leaves: &mut usize) {
            let help = command.get_after_help().map(|h| h.to_string()).unwrap_or_default();
            if command.get_subcommands().next().is_none() || command.get_name() == "doppio" {
                assert!(help.contains("Examples:"), "{} has no examples", command.get_name());
                *leaves += 1;
            }
            let long = help.lines().find(|l| l.chars().count() > 98);
            assert_eq!(long, None, "{}: help line too long", command.get_name());
            command.get_subcommands().for_each(|sub| walk(sub, leaves));
        }
        let mut leaves = 0;
        walk(&Cli::command(), &mut leaves);
        assert_eq!(leaves, 31);
    }

    #[test]
    fn exit_codes() {
        let code = |e: Error| exit_code(&anyhow::Error::new(e).context("while doing something"));
        assert_eq!(code(Error::Missing("x".into())), 3);
        assert_eq!(code(Error::parse("configuration", "x")), 2);
        assert_eq!(code(Error::Convergence("x".into())), 1);
        assert_eq!(exit_code(&usage("x")), 2);
        assert_eq!(exit_code(&anyhow::anyhow!("x")), 1);
    }
}
