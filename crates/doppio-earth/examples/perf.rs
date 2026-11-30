//! Throughput note: `cargo run -p doppio-earth --release --example perf`.
//!
//! Measured on an Apple M4 Max (one core, release profile):
//!   sofars xys06a (direct series)                    52 000 calls/s   (19 us)
//!   EarthModel::rotation, 1 s time steps            530 000 calls/s   (1.9 us)
//!   EarthModel::rotation, up/down legs 1.3 h apart  550 000 calls/s   (1.8 us)
//!   EarthModel::rotation, random epochs               7 500 calls/s   (130 us: 8 new X, Y, s nodes each)
use std::hint::black_box;
use std::time::Instant;

use doppio_core::{EarthOrientation, Epoch, Utc};
use doppio_earth::{EarthModel, EarthOptions, EopSeries};

fn rate(name: &str, n: usize, mut f: impl FnMut(usize)) {
    let t0 = Instant::now();
    (0..n).for_each(&mut f);
    let dt = t0.elapsed().as_secs_f64();
    println!("{name:40} {:>9.0} calls/s ({:.2} us/call)", n as f64 / dt, dt / n as f64 * 1e6);
}

fn main() {
    rate("sofars xys06a (direct series)", 20_000, |i| {
        black_box(sofars::pnp::xys06a(2_400_000.5, 56_000.0 + i as f64 * 0.37));
    });

    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/eop/eopc04_20.2016-2017.txt");
    let eop = EopSeries::parse_c04(&std::fs::read_to_string(path).unwrap()).unwrap();
    let earth = EarthModel::new(eop, EarthOptions::default());
    let t0 = Epoch::<Utc>::new(57_710, 0.0).to_tt();
    rate("EarthModel::rotation, 1 s time steps", 400_000, |i| {
        black_box(earth.rotation(t0 + i as f64).unwrap());
    });
    rate("EarthModel::rotation, up/down legs 1.3 h apart", 400_000, |i| {
        black_box(earth.rotation(t0 + (i / 2) as f64 - (i % 2) as f64 * 4_700.0).unwrap());
    });
    rate("EarthModel::rotation, random epochs", 5_000, |i| {
        black_box(earth.rotation(t0 + ((i * 7919) % 80) as f64 * 86_400.0 + 0.5).unwrap());
    });
}
