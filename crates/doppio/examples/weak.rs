//! A simulated run on a calibrator too weak for one band in one hand, as a correlator would
//! write it: what `doppio phaseref --combine` is for (`doppio::phaseref::weak_calibrator` says
//! what is in it).
//!
//! ```text
//! cargo run --release -p doppio --example weak -- weak.fits
//! doppio phaseref weak.fits --calibrator CAL --target TARGET --check CHECK
//! doppio phaseref weak.fits --calibrator CAL --target TARGET --check CHECK --combine all
//! ```
//!
//! Each band by itself, in RR, the third station is not detected and no gap between two
//! calibrator scans is bridged. All four bands and both hands together, every station has a
//! solution in every scan. `--seed` is that of the noise.

use doppio::doppio_io::idi;
use doppio::phaseref::weak_calibrator;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let usage = "usage: weak OUT.fits [--seed N]";
    let Some(out) = args.first().filter(|a| !a.starts_with('-')) else {
        eprintln!("{usage}");
        std::process::exit(2);
    };
    let seed = match args.iter().position(|a| a == "--seed") {
        Some(i) => args.get(i + 1).and_then(|v| v.parse().ok()).unwrap_or_else(|| {
            eprintln!("--seed takes a number\n{usage}");
            std::process::exit(2);
        }),
        None => 1,
    };
    let weak = weak_calibrator(seed);
    let (tables, hands) = weak.file();
    let bytes = idi::write_products(&tables, &hands);
    std::fs::write(out, &bytes).unwrap_or_else(|e| {
        eprintln!("cannot write {out}: {e}");
        std::process::exit(1);
    });
    println!(
        "{out}: {} visibilities of {} bands x {} channels in RR and LL, {} stations, {:.1} h, {:.1} MB",
        weak.run.rows(),
        weak.run.freq.len(),
        weak.run.channels,
        weak.stations.len(),
        weak.run.time.last().copied().unwrap_or(0.0) / 3600.0,
        bytes.len() as f64 / 1e6
    );
}
