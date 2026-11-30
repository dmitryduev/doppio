//! Real data, offline: small excerpts of the ESOC MEX (type 19) and VEX (type 18) orbits, a Juno
//! reconstruction (type 1, big-endian) and a Horizons small-body SPK (type 21), against CSPICE and
//! against JPL Horizons. Oracle: `tools/oracle/ephem_excerpts.py`.

mod common;

use std::sync::Arc;

use common::{diff, epoch, fixture, samples, test_data};
use doppio_core::{Body, Epoch, Tdb};
use doppio_ephem::{Kernels, Spk, TableOptions, TabulatedOrbit};

/// Tolerance as for the synthetic kernels (exactly representable epochs, rounding only):
/// 1e-6 m + 2e-15 |r| and 1e-9 m/s + 4e-15 |v|. Eros is 2e11 m from the Sun and Juno up to 4e9 m
/// from Jupiter's barycentre, hence the relative terms.
#[test]
fn real_excerpts_match_cspice() {
    let fx = fixture("excerpts.json");
    let per_s = fx["ticks_per_second"].as_i64().unwrap();
    for case in fx["cases"].as_array().unwrap() {
        let mut k = Kernels::new();
        k.load(test_data(case["kernel"].as_str().unwrap())).unwrap();
        let (target, center) =
            (Body(case["target"].as_i64().unwrap() as i32), Body(case["center"].as_i64().unwrap() as i32));
        let (mut dp, mut dv) = (0f64, 0f64);
        let rows = samples(&case["samples"], per_s);
        for &(t, expected) in &rows {
            let (p, v) = diff(k.state(target, center, t).unwrap(), expected);
            assert!(p < 1e-6 + 2e-15 * expected.pos.norm(), "{}: |dpos| {p:e} m at {t}", case["name"]);
            assert!(v < 1e-9 + 4e-15 * expected.vel.norm(), "{}: |dvel| {v:e} m/s at {t}", case["name"]);
            (dp, dv) = (dp.max(p), dv.max(v));
        }
        eprintln!(
            "{:50} {:3} states  max |dpos| {dp:.1e} m  |dvel| {dv:.1e} m/s",
            case["name"].as_str().unwrap(),
            rows.len()
        );
        assert!(rows.len() > 40);
    }
}

#[test]
fn excerpt_summaries() {
    let juno = Spk::open(test_data("juno_t1_excerpt.bsp")).unwrap();
    assert_eq!(
        (juno.segments()[0].data_type, juno.segments()[0].target, juno.segments()[0].center),
        (1, Body(-61), Body(5))
    );
    let eros = Spk::open(test_data("eros_433_horizons.bsp")).unwrap();
    let s = &eros.segments()[0];
    assert_eq!((s.data_type, s.target, s.center, s.frame), (21, Body(20_000_433), Body::SUN, 1));
    // 2013-12-01 .. 2014-02-01 TDB as requested from Horizons
    assert_eq!(s.coverage(), (Epoch::from_ymd(2013, 12, 1, 0.0), Epoch::from_ymd(2014, 2, 1, 0.0)));
}

/// The ESOC orbits as served by JPL Horizons (an independent reader of the same ESOC product):
/// MEX at 2013-12-29T00:00 TDB and VEX at 2011-03-28T00:00 TDB. Horizons prints 16 significant
/// digits, i.e. 1e-12 km on an 8000 km vector and 1e-11 km on VEX's 46000 km: tolerance 1e-7 m
/// and 1e-9 m/s.
#[test]
fn esoc_orbits_match_horizons() {
    let eph = Arc::new(Kernels::new());
    for (table, kernel, body, center, date) in [
        ("horizons_mex_20131229.txt", "mex_t19_excerpt.bsp", Body::MEX, Body::MARS, (2013, 12, 29)),
        ("horizons_vex_20110328.txt", "vex_t18_excerpt.bsp", Body::VEX, Body::VENUS, (2011, 3, 28)),
    ] {
        let text = std::fs::read_to_string(test_data(table)).unwrap();
        let horizons = TabulatedOrbit::from_horizons(&text, eph.clone(), TableOptions::default()).unwrap();
        assert_eq!(horizons.center, center);
        let mut k = Kernels::new();
        k.load(test_data(kernel)).unwrap();
        let t: Epoch<Tdb> = Epoch::from_ymd(date.0, date.1, date.2, 0.0);
        let (p, v) = diff(k.state(body, center, t).unwrap(), horizons.relative_state(t).unwrap());
        eprintln!("{body} at {t}: doppio - Horizons = {p:.1e} m, {v:.1e} m/s");
        assert!(p < 1e-7 && v < 1e-9, "{body}: {p:e} m, {v:e} m/s");
    }
    assert_eq!(epoch(441_547_200, 1), Epoch::from_ymd(2013, 12, 29, 0.0));
}
