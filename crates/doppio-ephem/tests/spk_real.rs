//! SPK reader and kernel pool against CSPICE on real kernels: DE440/DE421/DE405, the ESA MEX/VEX
//! orbits of the 2012/2016 papers (types 18, 19), ROB's MEX orbit (type 13), MAR097 (type 3) and a
//! Juno reconstruction (type 1, big-endian). Needs the kernels under `$DOPPIO_DATA/kernels`; every
//! case whose files are absent is skipped with a note.
//! Oracle: `tools/oracle/ephem_real_spk.py` (spiceypy `spkgeo`, geometric, J2000).

mod common;

use common::{diff, external, fixture, samples};
use doppio_core::Body;
use doppio_ephem::Kernels;

/// Kernel pool of a fixture case (`load` = files in load order, optionally restricted to targets).
fn pool(case: &serde_json::Value) -> Option<Kernels> {
    let mut k = Kernels::new();
    for item in case["load"].as_array().unwrap() {
        let path = external(&format!("kernels/{}", item["file"].as_str().unwrap()))?;
        match item.get("targets") {
            Some(t) => {
                let targets: Vec<Body> =
                    t.as_array().unwrap().iter().map(|x| Body(x.as_i64().unwrap() as i32)).collect();
                k.load_targets(path, &targets).unwrap()
            }
            None => k.load(path).unwrap(),
        }
    }
    Some(k)
}

/// Tolerances. Epochs are exactly representable, so the only differences are rounding in two
/// different evaluation orders of the same polynomials, which scales with the magnitude of the
/// vectors (f64 spacing is 3e-5 m at 1 au and 1e-3 m at Neptune):
/// |dpos| < 1e-6 m + 2e-15 |r| and |dvel| < 1e-9 m/s + 4e-15 |v|.
/// Planetocentric spacecraft states (|r| < 1e8 m) therefore have to agree to 1e-6 m and 1e-9 m/s;
/// measured: <= 5e-8 m and 3e-10 m/s (types 13, 18, 19), and <= 9e-16 |r| for every chain.
#[test]
fn real_kernels_match_cspice() {
    let fx = fixture("real_spk.json");
    let per_s = fx["ticks_per_second"].as_i64().unwrap();
    let (mut done, mut skipped) = (0, 0);
    for case in fx["cases"].as_array().unwrap() {
        let name = case["name"].as_str().unwrap();
        let Some(k) = pool(case) else {
            skipped += 1;
            continue;
        };
        for (pair, rows) in case["pairs"].as_object().unwrap() {
            let (t, c) = pair.split_once(',').unwrap();
            let (target, center) = (Body(t.parse().unwrap()), Body(c.parse().unwrap()));
            let (mut dp, mut dv, mut rp, mut rv) = (0f64, 0f64, 0f64, 0f64);
            let rows = samples(rows, per_s);
            for &(t, expected) in &rows {
                let got = k.state(target, center, t).unwrap_or_else(|e| panic!("{name} {pair} at {t}: {e}"));
                let (p, v) = diff(got, expected);
                let (r, s) = (expected.pos.norm(), expected.vel.norm());
                (dp, dv, rp, rv) = (dp.max(p), dv.max(v), rp.max(p / r), rv.max(v / s));
                assert!(p < 1e-6 + 2e-15 * r, "{name} {pair} at {t}: |dpos| = {p:e} m (|r| = {r:e} m)");
                assert!(v < 1e-9 + 4e-15 * s, "{name} {pair} at {t}: |dvel| = {v:e} m/s (|v| = {s:e})");
            }
            eprintln!(
                "{name:50} {pair:>9} {:3} states  |dpos| {dp:.1e} m ({rp:.1e})  |dvel| {dv:.1e} m/s ({rv:.1e})",
                rows.len()
            );
            done += rows.len();
        }
    }
    eprintln!("{done} states compared, {skipped} cases skipped");
}
