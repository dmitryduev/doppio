//! Near-field delay: primary model against the 40-digit oracle, the Sekido-Fukushima closed form
//! and the far-field (consensus) limit.

mod common;
use common::*;
use doppio_core::constants::AU;
use doppio_core::{Body, Epoch, Tt, Vec3, Worldline};
use doppio_model::mock::MockFixed;
use doppio_model::*;

fn target<'a>(eph: &'a doppio_model::mock::MockEphemeris, v: &serde_json::Value) -> Box<dyn Worldline + 'a> {
    match v.get("fixed") {
        Some(p) => Box::new(MockFixed(vec3(p))),
        None => Box::new(EphemerisBody { eph, body: Body(v["body"].as_i64().unwrap() as i32) }),
    }
}

/// (c) primary model vs the arbitrary-precision solution of the same analytic scenario
/// (tools/oracle/model_nearfield.py: the two light-time equations and the event transformation
/// solved directly at 40 digits).
///
/// Tolerances: 1e-16 s wherever the target is far (deep space, "quasars" at 1e9 and 1e12 AU):
/// the differential evaluation leaves ~1e-17 s of rounding (required: 1e-15 s). For Earth
/// orbiters the `Worldline` interface itself limits the result: the target's BCRS position
/// carries 3e-5 m of f64 granularity, which maps into the delay as (baseline / distance):
/// 5e-7 m at lunar distance (tolerance 2e-15 s), 1e-5 m at GNSS altitude (tolerance 1e-13 s).
#[test]
fn primary_matches_mpmath() {
    let doc = fixture("nearfield.json");
    let mut worst = [0.0f64; 3];
    for case in doc["cases"].as_array().unwrap() {
        let name = case["name"].as_str().unwrap();
        let eph = fixture_system(&doc, case["system"].as_str().unwrap());
        let opts = options(&eph);
        let (s1, s2) = (fixture_site(&doc, &case["sta1"]), fixture_site(&doc, &case["sta2"]));
        let (t1, t2) = (Terrestrial::new(s1.as_ref(), &eph, &opts), Terrestrial::new(s2.as_ref(), &eph, &opts));
        let tgt = target(&eph, &case["target"]);
        let tt1 = Epoch::<Tt>::new(56655, f(&case["tt1"]));
        let nf = near_field_delay(tgt.as_ref(), &t1, &t2, tt1).unwrap();
        let exp = &case["expect"];
        let err = nf.total - f(&exp["tau"]);
        let (class, tol) = match name {
            n if n.starts_with("gnss") => (2, 1e-13),
            n if n.starts_with("lunar") => (1, 2e-15),
            _ => (0, 1e-16),
        };
        worst[class] = worst[class].max(err.abs());
        assert!(err.abs() < tol, "{name}: primary - mpmath = {err:e} s");
        // the pieces: TDB delay (same tolerance), light time of leg 1 (f64 granularity of
        // barycentric coordinates and of a 700-s number: 3e-13 s; scaled for the far cases)
        assert!((nf.tdb_delay - f(&exp["tdb_delay"])).abs() < tol, "{name}: TDB delay");
        let lt = f(&exp["lt1"]);
        assert!((nf.leg1.total - lt).abs() < 3e-13_f64.max(4.0 * f64::EPSILON * lt), "{name}: light time");
        // station event: TDB - TT to 1e-18 s; geocentric BCRS offset to 2e-8 m (the f64 rotation
        // angle of the mock site at 20 h is itself only good to 1e-15 rad = 6e-9 m)
        let ev = t1.at_tt(tt1).unwrap();
        assert!((ev.tdb_minus_tt - f(&exp["tdb_minus_tt1"])).abs() < 1e-18, "{name}: TDB-TT");
        assert!((ev.offset - vec3(&exp["offset1"])).norm() < 2e-8, "{name}: offset");
    }
    println!(
        "primary - mpmath, worst: deep space/far {:.1e} s, lunar {:.1e} s, GNSS {:.1e} s",
        worst[0], worst[1], worst[2]
    );
}

/// (a) primary vs Sekido-Fukushima: < 0.5 ps required; the closed form is good to ~0.1 ps
/// (it truncates the motion of station 2 during the delay at second order).
#[test]
fn primary_matches_sekido_fukushima() {
    let mut worst = 0.0f64;
    for (name, eph, sc) in [("MEX", mex_system(), Body::MEX), ("VEX", vex_system(), Body::VEX)] {
        let eph = with_earth_orbiters(eph);
        let opts = options(&eph);
        let sites = [site(57.0, 20.0), site(40.0, 100.0), site(-31.0, 116.0)];
        let gc = Terrestrial::new(&GeocenterSite, &eph, &opts);
        let sta: Vec<_> = sites.iter().map(|s| Terrestrial::new(s, &eph, &opts)).collect();
        for body in [sc, Body(-901), Body(-900)] {
            let tgt = EphemerisBody { eph: &eph, body };
            let mut w = 0.0f64;
            for i in 0..24 {
                let tt = epoch_tt() + 3600.0 * i as f64;
                for (a, b) in [(&gc, &sta[0]), (&gc, &sta[2]), (&sta[0], &sta[1]), (&sta[1], &sta[2]), (&sta[2], &gc)] {
                    let nf = near_field_delay(&tgt, a, b, tt).unwrap().total;
                    let sf = sekido_fukushima_delay(&tgt, a, b, tt).unwrap();
                    w = w.max((nf - sf).abs());
                }
            }
            println!("{name} system, target {body}: max |primary - Sekido-Fukushima| = {:.4} ps", w / PS);
            worst = worst.max(w);
        }
    }
    assert!(worst < 0.5 * PS, "{} ps", worst / PS);
}

/// (b) far-field convergence: a static source at 1e9..1e12 AU. The primary model must equal the
/// far-field model to < 1e-14 s. The strict IERS consensus formula differs from both by up to
/// 0.09 ps: exactly the three documented higher-order terms.
#[test]
fn far_field_limit() {
    let (mut worst_total, mut worst_consensus) = (0.0f64, 0.0f64);
    for eph in [mex_system(), vex_system()] {
        let opts = options(&eph);
        let sites = [site(57.0, 20.0), site(-31.0, 116.0)];
        let gc = Terrestrial::new(&GeocenterSite, &eph, &opts);
        let (t1, t2) = (Terrestrial::new(&sites[0], &eph, &opts), Terrestrial::new(&sites[1], &eph, &opts));
        // directions well away from the planets (a ray through a planet is treated differently
        // by the two models: body at reception epoch vs at closest approach)
        for (ra, dec) in [(0.3, 0.5), (2.0, -0.2), (4.0, 1.2), (5.5, -0.9)] {
            let k = Vec3::from_lon_lat(ra, dec);
            for hour in [3.3, 9.0, 15.0, 21.5] {
                let tt = epoch_tt() + hour * 3600.0;
                // parallax-free: the source is placed along k from the geocenter
                let origin = gc.at_tt(tt).unwrap().earth.pos;
                for dist in [1e9, 1e10, 1e11, 1e12] {
                    let src = MockFixed(origin + k * (dist * AU));
                    for (a, b) in [(&gc, &t2), (&t1, &t2), (&t2, &gc)] {
                        let nf = near_field_delay(&src, a, b, tt).unwrap();
                        let ff = far_field_delay(k, a, b, tt).unwrap();
                        // wavefront curvature b^2/(2 D c): 2e-15 s at 1e9 AU on a 12 000 km baseline
                        worst_total = worst_total.max((nf.total - ff.total).abs());
                        worst_consensus = worst_consensus.max((nf.total - ff.consensus).abs());
                    }
                }
            }
        }
    }
    println!(
        "far-field limit: max |primary - (consensus + higher order)| = {worst_total:.2e} s, |primary - consensus| = {worst_consensus:.2e} s"
    );
    assert!(worst_total < 1e-14, "{worst_total:e}");
    assert!(worst_consensus > 5e-14 && worst_consensus < 1.2e-13, "{worst_consensus:e}");
}
