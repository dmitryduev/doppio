//! Throughput of the delay pipeline on the GR035 schedule (Mars Express, 2013-12-28/29; 29
//! stations, 579 scans): delays per second on all cores and on one core.
//!
//!     DOPPIO_DATA=/path/to/data cargo run -p doppio --example throughput [step_s [one_core_step_s]]
//!
//! With a step of 1 s (the default) this is the complete job: 783 648 delays. The one-core run
//! uses a coarser grid (default 20 s) of the same job.

use std::time::Instant;

use doppio::{Config, Context, Plan, SpacecraftConfig};
use doppio_core::{Epoch, Result, Utc};
use doppio_io::Experiment;

fn main() -> Result<()> {
    let arg = |k: usize, default: f64| std::env::args().nth(k).and_then(|a| a.parse().ok()).unwrap_or(default);
    let vex = concat!(env!("CARGO_MANIFEST_DIR"), "/../doppio-io/tests/data/GR035.vix");
    let exp = Experiment::parse(&std::fs::read_to_string(vex)?)?;
    let mut config = Config::default();
    config.spacecraft.push(SpacecraftConfig { name: "mex".into(), mission: Some("mex".into()), ..Default::default() });
    let (t0, t1): (Epoch<Utc>, Epoch<Utc>) =
        (Epoch::parse("2013-12-28T17:40:00")?, Epoch::parse("2013-12-29T18:30:00")?);
    let started = Instant::now();
    let ctx = Context::new(config, t0, t1)?;
    println!("context for {t0} .. {t1} built in {:.2} s", started.elapsed().as_secs_f64());
    let plan = |step: f64| Plan {
        step,
        frequency: Some(8.42e9),
        near_field: vec![("M36*".into(), "mex".into()), ("MEXFLYBY".into(), "mex".into())],
        ..Plan::default()
    };
    let run = |label: &str, step: f64| -> Result<()> {
        let started = Instant::now();
        let table = doppio::delays(&ctx, &exp, &plan(step))?;
        let seconds = started.elapsed().as_secs_f64();
        let near = table.column_by_name("near_field").unwrap();
        let near = near.as_any().downcast_ref::<arrow_array::BooleanArray>().unwrap().true_count();
        println!(
            "{label}: {} delays ({near} near field) at a {step} s step in {seconds:.2} s = {:.0} delays/s",
            table.num_rows(),
            table.num_rows() as f64 / seconds
        );
        Ok(())
    };
    run(&format!("{} threads", rayon::current_num_threads()), arg(1, 1.0))?;
    let one = rayon::ThreadPoolBuilder::new().num_threads(1).build().expect("thread pool");
    one.install(|| run("1 thread", arg(2, 20.0)))
}
