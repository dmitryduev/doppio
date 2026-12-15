//! An experiment end to end: VEX in, Parquet tables (delays, uvw, pointings, Doppler) and SFXC
//! `.del` files out. Two jobs are built in: `gr035` (Mars Express, 2013-12-28/29) and `em081c`
//! (Venus Express, 2011-03-28), from the VEX files and uplink histories committed with doppio-io.
//!
//!     DOPPIO_DATA=/path/to/data cargo run -p doppio --example experiment -- gr035 [out_dir] [legacy]
//!
//! With `legacy` the configuration is `Config::legacy()`: every pypride defect switched on.

use std::path::PathBuf;
use std::time::Instant;

use doppio::{Config, Context, DopplerLink, Plan, SpacecraftConfig};
use doppio_core::{Error, Result};
use doppio_io::{DelFormat, Experiment, UplinkTable};

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let job = args.first().map(String::as_str).unwrap_or("gr035");
    // VEX file, spacecraft (ESA mission), the VEX sources that are the spacecraft, uplink history
    let (vex, mission, sources, ramps) = match job {
        "gr035" => ("GR035.vix", "mex", ["M36*", "MEXFLYBY"], "ramp.mex"),
        "em081c" => ("em081c.vex", "vex", ["V0*", "V1*"], "ramp.vex"),
        other => return Err(Error::Missing(format!("job {other:?} (known: gr035, em081c)"))),
    };
    let data = PathBuf::from(concat!(env!("CARGO_MANIFEST_DIR"), "/../doppio-io/tests/data"));
    let out = args.get(1).map_or_else(|| PathBuf::from("target/doppio-out").join(job), PathBuf::from);
    std::fs::create_dir_all(&out)?;

    let exp = Experiment::parse(&std::fs::read_to_string(data.join(vex))?)?;
    let mut config = if args.iter().any(|a| a == "legacy") { Config::legacy() } else { Config::default() };
    config.spacecraft.push(SpacecraftConfig {
        name: mission.into(),
        mission: Some(mission.into()),
        ..Default::default()
    });
    let (t0, t1) = doppio::experiment_span(&exp)?;
    let ctx = Context::new(config, t0, t1)?;
    let near_field: Vec<_> = sources.iter().map(|s| (s.to_string(), mission.to_string())).collect();
    let plan = |step: f64| Plan { step, near_field: near_field.clone(), ..Plan::default() };
    let (every_second, every_ten) = (plan(1.0), plan(10.0));

    let started = Instant::now();
    let delays = doppio::delays(&ctx, &exp, &every_second)?;
    let uvw = doppio::uvw(&ctx, &exp, &every_ten)?;
    let pointings = doppio::pointings(&ctx, &exp, &every_ten, true)?;
    // three-way Doppler with the real uplink history: 10-s counts
    let uplinks = UplinkTable::parse(&std::fs::read_to_string(data.join(ramps))?)?;
    let doppler =
        doppio::doppler(&ctx, &exp, &every_ten, &DopplerLink::from_table(&uplinks, 880.0 / 749.0)?, Some(10.0))?;
    let seconds = started.elapsed().as_secs_f64();

    let provenance = ctx.provenance();
    for (name, table) in [("delays", &delays), ("uvw", &uvw), ("pointings", &pointings), ("doppler", &doppler)] {
        doppio::write_parquet(out.join(format!("{name}.parquet")), table, &provenance)?;
        println!("{:>9} rows  {}", table.num_rows(), out.join(format!("{name}.parquet")).display());
    }
    // dispersive terms: left out, or at pypride's group sign with `legacy`
    let (dispersive, negate) = (doppio::Dispersive::of(ctx.config()), ctx.config().legacy.del_negate_phase);
    let del = doppio::write_del(out.join("del"), &exp.name, &delays, DelFormat::V0, dispersive, negate)?;
    println!("{:>9} SFXC delay tables in {}", del.len(), out.join("del").display());
    println!("{} ({t0} .. {t1}) computed in {seconds:.1} s; ephemeris {}", exp.name, provenance.ephemeris);
    println!("stations without ocean loading: {:?}", provenance.stations_without_ocean_loading);
    println!("stations on the gridded VMF3: {:?}", provenance.stations_on_grid);
    println!("stations on the GPT3 climatology: {:?}", provenance.stations_on_gpt3);
    println!("stations without axis offset: {:?}", provenance.stations_without_axis_offset);
    Ok(())
}
