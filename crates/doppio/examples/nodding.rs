//! A simulated phase-referenced run as a correlator would write it: five stations nod for three
//! hours between a calibrator, a target 2 deg away and a check source, with clocks that are tens
//! of ns off and run, thermal noise, and whatever is asked for on top.
//!
//! ```text
//! cargo run --release -p doppio --example nodding -- nodding.fits
//! cargo run --release -p doppio --example nodding -- wet.fits --zenith-delay-ps 200
//! doppio phaseref nodding.fits --calibrator CAL --target TARGET --check CHECK
//! ```
//!
//! The target is 0.8 mas east and 0.5 mas south of its phase center, the check source at its own.
//! `--zenith-delay-ps` is a zenith delay left in the model of the first station (Mauna Kea),
//! `--tec` a vertical electron content [TECU] left at it, `--wander-ps` the rms of a zenith delay
//! that walks at random at every station [ps per sqrt(hour)], `--noise` the thermal noise of one
//! channel of one integration [Jy], `--seed` its seed.

use doppio::doppio_core::{Epoch, Utc};
use doppio::doppio_image::MAS;
use doppio::doppio_image::synth::{Array, Nodding, StationErrors, Walk};
use doppio::doppio_io::idi;
use doppio::phaseref::synthetic_idi;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let usage = "usage: nodding OUT.fits [--zenith-delay-ps X] [--tec X] [--wander-ps X] [--noise JY] [--seed N]";
    let Some(out) = args.first().filter(|a| !a.starts_with('-')) else {
        eprintln!("{usage}");
        std::process::exit(2);
    };
    let value = |name: &str, default: f64| -> f64 {
        match args.iter().position(|a| a == name) {
            Some(i) => args.get(i + 1).and_then(|v| v.parse().ok()).unwrap_or_else(|| {
                eprintln!("{name} takes a number\n{usage}");
                std::process::exit(2);
            }),
            None => default,
        }
    };
    let (zenith, tec, wander) = (value("--zenith-delay-ps", 0.0), value("--tec", 0.0), value("--wander-ps", 0.0));
    let (noise, seed) = (value("--noise", 0.5), value("--seed", 1.0) as u64);

    let stations = ["MK", "LA", "SC", "BR", "FD"];
    let array = Array::at(&[(19.8, -155.5), (35.8, -106.2), (17.8, -64.6), (48.1, -119.7), (30.6, -103.9)]);
    let mut plan = Nodding { cycles: 24, ..Default::default() };
    plan.sources[0].flux = 2.0;
    plan.sources[1].offset = [0.8 * MAS, -0.5 * MAS];
    let mut run = array.nod(&plan);
    let duration = run.time.last().copied().unwrap_or(0.0);
    run.corrupt(&StationErrors {
        clock: vec![0.0, 31e-9, -18e-9, 7e-9, -42e-9],
        clock_rate: vec![0.0, 9e-13, -4e-13, 2.5e-13, -7e-13],
        zenith_delay: vec![zenith * 1e-12],
        vertical_tec: vec![tec],
        // a random walk that has gone `wander` ps after an hour, in steps of 30 s
        wander: (wander > 0.0).then(|| Walk::new(stations.len(), duration, 30.0, wander * 1e-12 / 60.0, seed + 1000)),
        ..Default::default()
    });
    run.add_noise(noise, seed);
    let (tables, vis) = synthetic_idi(&run, &stations, Epoch::<Utc>::from_ymd(2026, 3, 1, 3600.0));
    let bytes = idi::write(&tables, &vis);
    std::fs::write(out, &bytes).unwrap_or_else(|e| {
        eprintln!("cannot write {out}: {e}");
        std::process::exit(1);
    });
    println!(
        "{out}: {} visibilities of {} bands x {} channels, {} stations, {:.1} h, {:.1} MB",
        run.rows(),
        run.freq.len(),
        run.channels,
        stations.len(),
        duration / 3600.0,
        bytes.len() as f64 / 1e6
    );
}
