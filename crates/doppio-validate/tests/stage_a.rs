//! Stage A: the consensus model fed with the vgosDB's own stored quantities reproduces Calc's
//! theoretical delay. Oracle: tools/oracle/validate_stage_a.py (independent numpy implementation).

mod common;

use common::f64s;
use doppio_core::Vec3;
use doppio_core::constants::{C, GM_SUN};
use doppio_validate::Session;
use doppio_validate::stage_a::{stage_a, stats, vacuum_delay};

/// Rust port == numpy oracle, observation by observation. Tolerance 1e-16 s: ~30 ulp of a 0.02 s
/// delay (the two implementations order the floating-point operations differently) and 100x below
/// the 1e-14 s level at which the model is compared with Calc.
#[test]
fn port_matches_numpy_oracle() {
    let fx = &common::fixture("stage_a.json")["i13363"];
    let s = Session::open(common::intensive()).unwrap();
    let a = stage_a(&s, true);
    for (got, key) in [(&a.vacuum, "geom"), (&a.atm1, "atm1"), (&a.axis, "axis"), (&a.model, "model")] {
        let want = f64s(&fx[key]);
        assert_eq!(got.len(), want.len());
        let worst = got.iter().zip(&want).map(|(g, w)| (g - w).abs()).fold(0.0, f64::max);
        assert!(worst < 1e-16, "{key}: max |rust - numpy| = {worst:e} s");
    }
    assert_eq!(stage_a(&s, false).atm1, vec![0.0; 31]);
}

/// The committed Intensive (Calc 11.00, DE405): Calc's theoretical is reproduced to 0.06 ps.
/// Thresholds are the measured values (rms 1.91e-14, max 5.76e-14 s) with ~30 % margin; a wrong
/// transpose, sign, time tag or baseline orientation gives 1e-9 .. 1e-2 s.
#[test]
fn intensive_reproduces_calc() {
    let s = Session::open(common::intensive()).unwrap();
    let (with, without) = (stats(&stage_a(&s, true).residual), stats(&stage_a(&s, false).residual));
    eprintln!("I13363 eq. 11.9 only: {without}\nI13363 with eq. 11.10: {with}");
    assert!(with.rms < 2.5e-14 && with.max < 8e-14, "{with}");
    assert!(without.rms > 4.5e-14 && without.rms < 5e-14 && without.max < 2e-13, "{without}");
    // each ingredient matters far above that level: drop it and the agreement is gone
    let a = stage_a(&s, true);
    let rms_without = |term: &[f64]| stats(&a.residual.iter().zip(term).map(|(r, t)| r + t).collect::<Vec<_>>()).rms;
    assert!(rms_without(&s.theo.bend.value) > 9e-11);
    assert!(rms_without(&s.theo.earth_tide.value) > 1e-10);
    assert!(rms_without(&s.theo.pole_tide.value) > 1.5e-12);
    assert!(rms_without(&a.axis) > 1.5e-10);
    // ... and the terms Calc stores but does not apply would spoil it
    assert!(rms_without(&s.theo.ocean_load.as_ref().unwrap().value) > 1e-11);
}

/// Every downloaded session (Calc 10.02 .. 11.02, DE405 and DE421, db2vgosDB and vgosDbCalc sign
/// conventions): statistics equal the oracle's, |residual| < 0.2 ps everywhere, and the eq. 11.10
/// atmosphere term lowers the rms of every session.
#[test]
fn downloaded_sessions_reproduce_calc() {
    let fx = &common::fixture("stage_a.json")["sessions"];
    for dir in common::downloaded_sessions() {
        let name = dir.file_name().unwrap().to_string_lossy().into_owned();
        let s = Session::open(&dir).unwrap();
        let (with, without) = (stats(&stage_a(&s, true).residual), stats(&stage_a(&s, false).residual));
        eprintln!(
            "{name:16} {:5} obs  Calc {:5} {:9}  eq. 11.9 only: {without}  | with eq. 11.10: {with}",
            with.n, s.calc_version, s.ephemeris
        );
        assert!(with.rms < 5e-14 && with.max < 2e-13, "{name}: {with}");
        assert!(without.rms < 8e-14 && without.max < 3e-13, "{name}: {without}");
        assert!(with.rms < 0.8 * without.rms, "{name}: the atmosphere term must help");
        if let Some(w) = fx.get(&name) {
            for (got, key) in [(with, "with_atm1"), (without, "without_atm1")] {
                let f = |k: &str| w[key][k].as_f64().unwrap();
                assert_eq!(w["nobs"].as_u64().unwrap() as usize, got.n);
                assert!(
                    (got.mean - f("mean")).abs() < 1e-16
                        && (got.rms - f("rms")).abs() < 1e-16
                        && (got.max - f("max")).abs() < 1e-16,
                    "{name} {key}: {got}"
                );
            }
        }
    }
}

/// The stored partials are what the model's derivatives say they are: pins the layout
/// `(obs, [delay, rate], component)`, the frame (crust-fixed) and the station (1) of `Part-XYZ`,
/// and the (RA, Dec) order of `Part-RaDec`.
#[test]
fn stored_partials_are_model_derivatives() {
    let s = Session::open(common::intensive()).unwrap();
    let (mut worst_site, mut worst_star, mut worst_rate) = (0.0f64, 0.0f64, 0.0f64);
    for i in 0..s.obs.len() {
        let scan = s.obs_scan[i];
        let rot = s.scans.rot[scan];
        let (st1, st2) = (&s.stations[s.obs.sta1[i]], &s.stations[s.obs.sta2[i]]);
        let src = &s.sources[s.obs.src[i]];
        let u = GM_SUN / s.scans.sun[scan].pos.norm();
        let tau = |x1_trf: Vec3, ra: f64, dec: f64| {
            vacuum_delay(
                Vec3::from_lon_lat(ra, dec),
                rot.m * x1_trf,
                rot.m * st2.xyz,
                rot.dm * st2.xyz,
                s.scans.earth[scan].vel,
                u,
            )
        };
        // central differences: the delay is linear in x1 (exact), smooth in (ra, dec) (h = 1e-6 rad)
        let h = 100.0;
        let d = |e: Vec3| (tau(st1.xyz + e * h, src.ra, src.dec) - tau(st1.xyz - e * h, src.ra, src.dec)) / (2.0 * h);
        let site = Vec3::new(d(Vec3::new(1.0, 0.0, 0.0)), d(Vec3::new(0.0, 1.0, 0.0)), d(Vec3::new(0.0, 0.0, 1.0)));
        worst_site = worst_site.max((site - s.partials.site_delay[i]).norm() * C);
        let e = 1e-6;
        let star = [
            (tau(st1.xyz, src.ra + e, src.dec) - tau(st1.xyz, src.ra - e, src.dec)) / (2.0 * e),
            (tau(st1.xyz, src.ra, src.dec + e) - tau(st1.xyz, src.ra, src.dec - e)) / (2.0 * e),
        ];
        let b = (rot.m * (st2.xyz - st1.xyz)).norm() / C;
        worst_star = worst_star.max(
            (star[0] - s.partials.radec_delay[i][0]).abs().max((star[1] - s.partials.radec_delay[i][1]).abs()) / b,
        );
        // rate partial: d/dt of (M^T k)/c, leading term
        let rate = rot.dm.transpose() * src.unit() / C;
        worst_rate = worst_rate.max((rate - s.partials.site_rate[i]).norm() / rate.norm());
    }
    eprintln!(
        "partials: site {worst_site:.1e} (x 1/c), source {worst_star:.1e} (x |b|/c), site rate {worst_rate:.1e} (relative)"
    );
    // Calc's analytical partials omit second-order terms: agreement at the 1e-8 level (site) and
    // 1e-7 (source) of the natural scale, far beyond what any mislabelled layout could give.
    assert!(worst_site < 1e-7 && worst_star < 1e-6 && worst_rate < 1e-3);
    // dtau/dr_1 is roughly +k/c in the crust-fixed frame
    let k_trf = s.scans.rot[0].m.transpose() * s.sources[s.obs.src[0]].unit();
    assert!((s.partials.site_delay[0] * C - k_trf).norm() < 2e-4);
}
