//! KeplerOrbit and TabulatedOrbit (Horizons tables, CCSDS OEM, raw ESOC nodes) against CSPICE.
//! Oracle: `tools/oracle/ephem_orbits.py`. All offline.

mod common;

use std::sync::Arc;

use common::{diff, epoch, fixture, samples, test_data};
use doppio_core::{Body, Ephemeris, Epoch, Error, State, Tdb, Vec3, Worldline};
use doppio_ephem::{Interp, KeplerElements, KeplerOrbit, Kernels, TableOptions, TabulatedOrbit, epoch_from_et};

fn eph() -> Arc<Kernels> {
    Arc::new(Kernels::new())
}

fn state(v: &serde_json::Value) -> State {
    let v: Vec<f64> = v.as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect();
    State { pos: Vec3::new(v[0], v[1], v[2]), vel: Vec3::new(v[3], v[4], v[5]) }
}

/// Two-body propagation against CSPICE `prop2b` and elements against `conics`. Both sides solve the
/// same Kepler problem with different universal-variable formulations, so they agree to rounding
/// amplified by the along-track sensitivity (dr ~ v * dt * 1e-16 * revolutions): 1e-11 relative
/// on position and velocity covers up to 1e6 s (40 revolutions of the MEX-like orbit).
#[test]
fn kepler_matches_cspice() {
    let fx = fixture("orbits.json");
    let t0: Epoch<Tdb> = Epoch::from_ymd(2013, 12, 29, 0.0);
    let (mut worst_p, mut worst_v) = (0f64, 0f64);
    for case in fx["kepler"]["states"].as_array().unwrap() {
        let s0 = state(&case["state0"]);
        let orbit = KeplerOrbit::from_state(Body::MARS, case["mu"].as_f64().unwrap(), t0, s0, eph()).unwrap();
        for row in case["rows"].as_array().unwrap() {
            let dt = row[0].as_f64().unwrap();
            let expected = state(&serde_json::Value::Array(row.as_array().unwrap()[1..].to_vec()));
            let (p, v) = diff(orbit.relative_state(t0 + dt).unwrap(), expected);
            let (rp, rv) = (p / expected.pos.norm(), v / expected.vel.norm());
            assert!(rp < 1e-11 && rv < 1e-11, "{} dt = {dt}: {rp:e} {rv:e}", case["name"]);
            (worst_p, worst_v) = (worst_p.max(rp), worst_v.max(rv));
        }
    }
    for case in fx["kepler"]["elements"].as_array().unwrap() {
        let f = |k: &str| case[k].as_f64().unwrap();
        let el = KeplerElements {
            a: f("a"),
            e: f("e"),
            i: f("i"),
            raan: f("raan"),
            argp: f("argp"),
            mean_anomaly: f("mean_anomaly"),
        };
        let orbit = KeplerOrbit::from_elements(Body::MARS, f("mu"), t0, el, eph()).unwrap();
        for row in case["rows"].as_array().unwrap() {
            let dt = row[0].as_f64().unwrap();
            let expected = state(&serde_json::Value::Array(row.as_array().unwrap()[1..].to_vec()));
            let (p, v) = diff(orbit.relative_state(t0 + dt).unwrap(), expected);
            let (rp, rv) = (p / expected.pos.norm(), v / expected.vel.norm());
            assert!(rp < 1e-11 && rv < 1e-11, "elements a = {} dt = {dt}: {rp:e} {rv:e}", f("a"));
            (worst_p, worst_v) = (worst_p.max(rp), worst_v.max(rv));
        }
    }
    eprintln!("Kepler vs CSPICE: max relative |dpos| {worst_p:.1e}, |dvel| {worst_v:.1e}");
    // invalid input fails loudly
    let el = KeplerElements { a: 1e7, e: 1.2, i: 0.0, raan: 0.0, argp: 0.0, mean_anomaly: 0.0 };
    assert!(KeplerOrbit::from_elements(Body::MARS, 4e13, t0, el, eph()).is_err());
    assert!(KeplerOrbit::from_state(Body::MARS, -1.0, t0, State::default(), eph()).is_err());
}

/// A Kepler orbit about the SSB is a complete offline worldline (no kernel files needed); about a
/// body without ephemeris it fails loudly.
#[test]
fn kepler_worldline() {
    let k = eph();
    let t0: Epoch<Tdb> = Epoch::from_ymd(2020, 1, 1, 0.0);
    let mu = k.gm(Body::SUN).unwrap();
    let s0 = State { pos: Vec3::new(1.5e11, 0.0, 0.0), vel: Vec3::new(0.0, (mu / 1.5e11).sqrt(), 0.0) };
    let orbit = KeplerOrbit::from_state(Body::SSB, mu, t0, s0, k.clone()).unwrap();
    let period = std::f64::consts::TAU * (1.5e11f64.powi(3) / mu).sqrt();
    let s = orbit.state(t0 + period).unwrap();
    assert!((s.pos - s0.pos).norm() < 1e-3 && (s.vel - s0.vel).norm() < 1e-9, "circular orbit closes after one period");
    let around_mars = KeplerOrbit::from_state(Body::MARS, 4.28e13, t0, s0, k).unwrap();
    assert!(matches!(around_mars.state(t0).unwrap_err(), Error::Missing(_)));
}

/// A 1-minute Horizons vector table of MEX through its 2013-12-29 pericenter, interpolated at 62
/// epochs between the nodes, against the ESOC kernel evaluated by CSPICE (Horizons serves the same
/// ESOC orbit). The truncation error of the default Hermite (6 nodes, degree 11) is < 1e-9 m here;
/// what is measured (7e-4 m, 2e-5 m/s) is the jitter of the ESOC product itself: its node epochs
/// are rounded by ~3e-8 s rms, i.e. 0.2 mm rms / 0.6 mm max along-track at 4.2 km/s (see
/// `esoc_node_epochs_are_jittery`), which a 60 s table cannot follow. Tolerances are 3x the measured
/// values. Position-only Lagrange (9 nodes) is limited by truncation instead (5 mm, 0.3 mm/s).
#[test]
fn horizons_table() {
    let fx = fixture("orbits.json");
    let per_s = fx["ticks_per_second"].as_i64().unwrap();
    let text = std::fs::read_to_string(test_data(fx["horizons"]["table"].as_str().unwrap())).unwrap();
    let orbit = TabulatedOrbit::from_horizons(&text, eph(), TableOptions::default()).unwrap();
    assert_eq!(orbit.center, Body::MARS);
    assert_eq!(orbit.name, "Mars Express (spacecraft) (-41)");
    assert_eq!(
        orbit.coverage(),
        (Epoch::from_ymd_hms(2013, 12, 29, 0, 50, 0.0), Epoch::from_ymd_hms(2013, 12, 29, 1, 55, 0.0))
    );
    let truth = samples(&fx["horizons"]["samples"], per_s);
    let worst = |o: &TabulatedOrbit| {
        truth.iter().fold((0f64, 0f64), |(p, v), &(t, expected)| {
            let d = diff(o.relative_state(t).unwrap(), expected);
            (p.max(d.0), v.max(d.1))
        })
    };
    let (p, v) = worst(&orbit);
    eprintln!("Horizons 60 s table, Hermite(6):  max |dpos| {p:.1e} m  |dvel| {v:.1e} m/s");
    assert!(p < 2e-3 && v < 6e-5, "{p:e} {v:e}");
    for (interp, tol_p, tol_v) in [
        (Interp::Hermite(4), 2e-3, 6e-5),
        (Interp::Lagrange(9), 1.5e-2, 1e-3),
        (Interp::LegacyLagrange(9), 1.5e-2, 6e-4),
    ] {
        let o = TabulatedOrbit::from_horizons(&text, eph(), TableOptions { interp, ..Default::default() }).unwrap();
        let (p, v) = worst(&o);
        eprintln!("Horizons 60 s table, {interp:?}: max |dpos| {p:.1e} m  |dvel| {v:.1e} m/s");
        assert!(p < tol_p && v < tol_v, "{interp:?}: {p:e} {v:e}");
    }
    // no extrapolation
    let before = Epoch::from_ymd_hms(2013, 12, 29, 0, 49, 59.0);
    assert!(matches!(orbit.relative_state(before).unwrap_err(), Error::OutOfRange { .. }));
    // the worldline needs Mars from the ephemeris: an empty pool fails loudly rather than returning the relative state
    assert!(matches!(orbit.state(Epoch::from_ymd_hms(2013, 12, 29, 1, 0, 0.0)).unwrap_err(), Error::Missing(_)));
}

/// Parser details on the other Horizons samples: an SSB-centered table is refused unless allowed,
/// and malformed input is an error.
#[test]
fn horizons_parser_guards() {
    let ssb = std::fs::read_to_string(test_data("horizons_earth_ssb.txt")).unwrap();
    let e = TabulatedOrbit::from_horizons(&ssb, eph(), TableOptions::default()).err().unwrap();
    assert!(e.to_string().contains("barycenter"), "{e}");
    let allowed = TableOptions { allow_ssb_center: true, ..Default::default() };
    let earth = TabulatedOrbit::from_horizons(&ssb, eph(), allowed).unwrap();
    assert_eq!(earth.center, Body::SSB);
    // Earth wrt SSB at 2011-03-28T00:00 TDB as printed by Horizons (DE441), km -> m
    let s = earth.state(Epoch::from_ymd(2011, 3, 28, 0.0)).unwrap();
    assert!((s.pos.x - -1.488_407_819_557_092e11).abs() < 1e-3 && (s.vel.x - 3.040_426_729_249_062e3).abs() < 1e-9);

    let mex = std::fs::read_to_string(test_data("horizons_mex_20131229.txt")).unwrap();
    assert!(TabulatedOrbit::from_horizons(&mex.replace("ICRF", "Ecliptic of J2000.0"), eph(), allowed).is_err());
    assert!(TabulatedOrbit::from_horizons(&mex.replace("GEOMETRIC", "LT-corrected"), eph(), allowed).is_err());
    // topocentric states (the center is a site on the body) are not states about its center
    let site = TabulatedOrbit::from_horizons(&mex.replace("BODY CENTER", "Mauna Kea"), eph(), allowed);
    assert!(site.err().unwrap().to_string().contains("Mauna Kea"));
    assert!(TabulatedOrbit::from_horizons(&mex.replace("JDTDB", "JDUT"), eph(), allowed).is_err());
    assert!(TabulatedOrbit::from_horizons(&mex.replace("$$SOE", ""), eph(), allowed).is_err());
    assert!(TabulatedOrbit::from_horizons(&mex.replace("2013-Dec-29 02", "2013-Dex-29 02"), eph(), allowed).is_err());
    // AU-D output is converted, not misread
    let au = mex.replace("KM-S", "AU-D");
    let o = TabulatedOrbit::from_horizons(&au, eph(), allowed).unwrap();
    let t = Epoch::from_ymd(2013, 12, 29, 0.0);
    let x = o.relative_state(t).unwrap().pos.x;
    assert!((x / (-7.974_431_194_157_139e3 * doppio_core::constants::AU) - 1.0).abs() < 1e-15);
}

/// CCSDS OEMs written from the ESOC VEX orbit (EM081c, 300 s and 180 s steps), against CSPICE on
/// that orbit.
/// * TDB-tagged segments (Hermite and Lagrange, degree 7, as prescribed in the file): truncation is
///   negligible on VEX's slow apocenter arc; the measured 1.3e-4 m and 1.4e-6 m/s are again the
///   along-track jitter of the ESOC nodes (0.1 mm rms, 0.5 mm max for VEX). Tolerance 1e-3 m, 1e-5 m/s.
///   The Lagrange segment interpolates the tabulated velocities (6e-9 m/s; the derivative of the
///   position polynomial, which carries that jitter, is 1.4e-6 m/s off): tolerance 1e-7 m/s.
/// * UTC-tagged segment: additionally the UTC -> TT -> TDB conversion of the node epochs (the
///   generator used ERFA for it). A wrong leap second or a TT/TDB mix-up would show as 2 km or 3 m.
#[test]
fn ccsds_oem() {
    let fx = fixture("orbits.json");
    let per_s = fx["ticks_per_second"].as_i64().unwrap();
    let case = &fx["oem"];
    let read = |key: &str| std::fs::read_to_string(test_data(case[key].as_str().unwrap())).unwrap();
    let tdb = TabulatedOrbit::from_oem(&read("tdb_file"), eph(), TableOptions::default()).unwrap();
    assert_eq!((tdb.center, tdb.name.as_str()), (Body::VENUS, "VENUS EXPRESS"));
    assert_eq!(
        tdb.coverage(),
        (Epoch::from_ymd_hms(2011, 3, 28, 9, 0, 0.0), Epoch::from_ymd_hms(2011, 3, 28, 11, 0, 0.0))
    );
    for (key, tol_p, tol_v) in [("tdb_hermite_segment", 1e-3, 1e-5), ("tdb_lagrange_segment", 1e-3, 1e-7)] {
        let (mut dp, mut dv) = (0f64, 0f64);
        for (t, expected) in samples(&case[key], per_s) {
            let (p, v) = diff(tdb.relative_state(t).unwrap(), expected);
            (dp, dv) = (dp.max(p), dv.max(v));
        }
        eprintln!("OEM {key}: max |dpos| {dp:.1e} m  |dvel| {dv:.1e} m/s");
        assert!(dp < tol_p && dv < tol_v, "{key}: {dp:e} {dv:e}");
    }
    // the 5-minute gap between the two segments is not bridged
    let gap = epoch(case["gap_ticks"].as_i64().unwrap(), per_s);
    assert!(matches!(tdb.relative_state(gap).unwrap_err(), Error::OutOfRange { .. }));

    let utc = TabulatedOrbit::from_oem(&read("utc_file"), eph(), TableOptions::default()).unwrap();
    let (mut dp, mut dv) = (0f64, 0f64);
    for (t, expected) in samples(&case["utc_segment"], per_s) {
        let (p, v) = diff(utc.relative_state(t).unwrap(), expected);
        (dp, dv) = (dp.max(p), dv.max(v));
    }
    eprintln!("OEM utc_segment: max |dpos| {dp:.1e} m  |dvel| {dv:.1e} m/s");
    assert!(dp < 1e-3 && dv < 1e-5, "{dp:e} {dv:e}");
    // the usable span (11:39 .. 12:51 UTC) is narrower than the nodes (11:30 .. 13:00 UTC)
    let unusable = epoch(case["unusable_ticks"].as_i64().unwrap(), per_s);
    assert!(matches!(utc.relative_state(unusable).unwrap_err(), Error::OutOfRange { .. }));
    let node0 = epoch_from_et(case["utc_node_et"][0].as_f64().unwrap());
    assert!(node0 < utc.coverage().0);
    // 11:39:00 UTC = 11:40:06.184 TT (TAI-UTC = 34 s in 2011) + TDB-TT
    let tt = Epoch::<doppio_core::Utc>::from_ymd_hms(2011, 3, 28, 11, 39, 0.0).to_tt();
    assert!((utc.coverage().0 - eph().tdb(tt)).abs() < 1e-9);

    // malformed or unsupported input is refused
    let text = read("tdb_file");
    let opts = TableOptions::default();
    for (from, to) in [
        ("REF_FRAME = EME2000", "REF_FRAME = ITRF2000"),
        ("TIME_SYSTEM = TDB", "TIME_SYSTEM = MET"),
        ("CENTER_NAME = VENUS", "CENTER_NAME = VULCAN"),
        ("CCSDS_OEM_VERS = 2.0", "CCSDS_OPM_VERS = 2.0"),
        ("INTERPOLATION = HERMITE", "INTERPOLATION = SPLINE"),
        ("2011-03-28T09:10:00.000", "2011-03-28T09:00:00.000"),
    ] {
        assert!(text.contains(from));
        assert!(TabulatedOrbit::from_oem(&text.replacen(from, to, 1), eph(), opts).is_err(), "{to}");
    }
    let ssb = text.replace("CENTER_NAME = VENUS", "CENTER_NAME = SOLAR SYSTEM BARYCENTER");
    assert!(TabulatedOrbit::from_oem(&ssb, eph(), opts).is_err());
    assert!(TabulatedOrbit::from_oem(&ssb, eph(), TableOptions { allow_ssb_center: true, ..opts }).is_ok());
}

/// The legacy pypride interpolation (9-point Lagrange applied independently to the six components
/// of the raw ESOC nodes, vintlib.py `load_slots` / Fortran `lagint`) against the ESOC/DDID scheme
/// that the orbit product is defined with (CSPICE on the type 18/19 packets: Hermite on (pos, vel)
/// for the position, a separate Hermite on (vel, acc) for the velocity), on the real nodes of the
/// two papers. Measured, in (position [m], velocity [m/s]):
///
/// | nodes                                   | Hermite(6), vel = d/dt | legacy Lagrange(9) |
/// |-----------------------------------------|------------------------|--------------------|
/// | VEX during EM081c (131-207 s steps)     | 5e-8, 2.3e-6           | 4.5e-5, 2.6e-9     |
/// | VEX short blocks incl. edges            | 1.1e-4, 4.4e-5         | 3.1e-4, 1.7e-8     |
/// | VEX pericenter (3-6 s steps)            | 5e-9, 2.6e-4           | 2.7e-4, 2.3e-7     |
/// | MEX pericenter, GR035 (1.5 s steps)     | 2e-9, 5.8e-4           | 1.3e-4, 9.7e-8     |
///
/// Reading: (1) the legacy scheme reproduced the ESOC velocity to < 3e-7 m/s (17 uHz two-way
/// X-band) and the position to the jitter level of the nodes (< 0.4 mm): no measurable contribution
/// to the residuals of the 2012/2016 papers. (2) The default table Hermite reproduces the ESOC
/// position exactly (same polynomial), but its velocity, being the derivative of that polynomial,
/// picks up the node jitter divided by the step: up to 0.58 mm/s (32 mHz two-way X-band) at MEX
/// pericenter. Velocities of ESOC orbits must come from their velocity records (as SPK types 18/19
/// and the legacy code do), never from differentiating positions.
#[test]
fn legacy_lagrange_on_real_esoc_nodes() {
    let fx = fixture("orbits.json");
    let per_s = fx["ticks_per_second"].as_i64().unwrap();
    let mut worst_legacy = (0f64, 0f64);
    for case in fx["esoc_nodes"].as_array().unwrap() {
        let center = Body(case["center"].as_i64().unwrap() as i32);
        let build = |interp: Interp| -> Vec<TabulatedOrbit> {
            let arcs = case["arcs"].as_array().unwrap().iter();
            arcs.map(|nodes| {
                let (epochs, states): (Vec<_>, Vec<_>) = samples(nodes, per_s).into_iter().unzip();
                TabulatedOrbit::from_states(
                    center,
                    &epochs,
                    &states,
                    eph(),
                    TableOptions { interp, ..Default::default() },
                )
                .unwrap()
            })
            .collect()
        };
        let truth = samples(&case["truth"], per_s);
        let worst = |orbits: &[TabulatedOrbit]| {
            truth.iter().fold((0f64, 0f64), |(p, v), &(t, expected)| {
                let arc = orbits
                    .iter()
                    .find(|o| o.coverage().0 <= t && t <= o.coverage().1)
                    .expect("truth epoch inside a block");
                let d = diff(arc.relative_state(t).unwrap(), expected);
                (p.max(d.0), v.max(d.1))
            })
        };
        let (hp, hv) = worst(&build(Interp::Auto));
        let (lp, lv) = worst(&build(Interp::LegacyLagrange(9)));
        eprintln!("{}:", case["name"].as_str().unwrap());
        eprintln!("    Hermite(6) default  max |dpos| {hp:.1e} m  |dvel| {hv:.1e} m/s");
        eprintln!(
            "    legacy Lagrange(9)  max |dpos| {lp:.1e} m  |dvel| {lv:.1e} m/s  (two-way X-band Doppler {:.1e} Hz)",
            lv * 2.0 * 8.4e9 / 299_792_458.0
        );
        // Hermite position: the ESOC polynomial itself away from block edges (rounding only); at
        // block edges CSPICE truncates its window where the table shifts it (jitter level)
        let edges = case["name"].as_str().unwrap().contains("edges");
        assert!(hp < if edges { 1e-3 } else { 2e-7 }, "{}: Hermite {hp:e} m", case["name"]);
        // 3x the largest measured values
        assert!(hv < 2e-3, "{}: Hermite {hv:e} m/s", case["name"]);
        assert!(lp < 1e-3 && lv < 1e-6, "{}: legacy {lp:e} m {lv:e} m/s", case["name"]);
        worst_legacy = (worst_legacy.0.max(lp), worst_legacy.1.max(lv));
    }
    // the switch does change the answer: it is not a no-op
    assert!(worst_legacy.0 > 1e-5 && worst_legacy.1 > 1e-8);
}

/// Why ESOC positions are jittery: consecutive nodes of the MEX orbit (2013-12-29 pericenter) are
/// compared with the integral of the node velocities (cubic Hermite quadrature on (vel, acc), exact
/// to 1e-10 m at 1.5 s steps). The mismatch is along the velocity and corresponds to node
/// epochs that are off by a few 1e-8 s: the time tags were rounded when the product was converted
/// (a double of TDB seconds past J2000 resolves 6e-8 s). Sizes: 0.2 mm rms, 0.6 mm max in position.
#[test]
fn esoc_node_epochs_are_jittery() {
    let fx = fixture("orbits.json");
    let case =
        fx["esoc_nodes"].as_array().unwrap().iter().find(|c| c["name"].as_str().unwrap().starts_with("MEX")).unwrap();
    // nodes as (et [s], state). The acceleration records are not in the fixture: the two-body field
    // of Mars is used instead, whose neglect of J2 leaves ~1e-5 m across-track in the quadrature. The
    // generator did the same analysis with ESOC's own acceleration records (`epoch_jitter` in the
    // fixture): across-track 3e-10 m, same along-track statistics.
    let gm = eph().gm(Body::MARS).unwrap();
    let nodes: Vec<(f64, State)> = case["arcs"][0]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| (r[0].as_f64().unwrap(), state(&serde_json::Value::Array(r.as_array().unwrap()[1..].to_vec()))))
        .collect();
    let acc = |s: &State| s.pos * (-gm / s.pos.norm().powi(3));
    let (mut sum2, mut max_dt, mut max_perp) = (0f64, 0f64, 0f64);
    for w in nodes.windows(2) {
        let ((t0, s0), (t1, s1)) = (w[0], w[1]);
        let h = t1 - t0;
        let integral = (s0.vel + s1.vel) * (h / 2.0) + (acc(&s0) - acc(&s1)) * (h * h / 12.0);
        let residual = (s1.pos - s0.pos) - integral;
        let v = (s0.vel + s1.vel) * 0.5;
        let along = residual.dot(v.unit());
        max_perp = max_perp.max((residual - v.unit() * along).norm());
        let dt = along / v.norm();
        (sum2, max_dt) = (sum2 + dt * dt, max_dt.max(dt.abs()));
    }
    let rms = (sum2 / (nodes.len() - 1) as f64).sqrt();
    eprintln!(
        "MEX node-to-node epoch inconsistency: rms {rms:.2e} s, max {max_dt:.2e} s; perpendicular residual {max_perp:.1e} m"
    );
    // differences of two rounding errors: rms 4.5e-8 s, never above ~1.5e-7 s; nothing across-track
    assert!((2e-8..8e-8).contains(&rms) && max_dt < 2e-7, "{rms:e} {max_dt:e}");
    assert!(max_perp < 5e-5, "{max_perp:e}");
    let oracle = &case["epoch_jitter"];
    assert!((rms / oracle["rms_s"].as_f64().unwrap() - 1.0).abs() < 0.05, "rms differs from the generator's");
    assert!(oracle["max_across_m"].as_f64().unwrap() < 1e-9);
    // the same statistics on every arc examined (pericenter or apocenter, MEX or VEX): a property of
    // the time tags, not of the dynamics
    for c in fx["esoc_nodes"].as_array().unwrap() {
        let r = c["epoch_jitter"]["rms_s"].as_f64().unwrap();
        assert!((3.5e-8..5.5e-8).contains(&r), "{}: {r:e}", c["name"]);
    }
}

/// Tables built from an exact (Kepler) orbit, MEX-like pericenter arc sampled every 30 s: here
/// the nodes are consistent, so the interpolation itself is tested. Hermite (6 nodes) reaches the
/// rounding floor (1e-7 m, 1e-8 m/s); position-only Lagrange (9 nodes) is limited by truncation
/// (1e-5 m, 1e-6 m/s), with the velocity from the derivative of the interpolant.
#[test]
fn tables_from_exact_states() {
    let k = eph();
    let t0: Epoch<Tdb> = Epoch::from_ymd(2013, 12, 29, 0.0);
    let s0 = State { pos: Vec3::new(-7.974e6, -4.921e6, 3.548e6), vel: Vec3::new(19.45, 1015.29, -1632.06) };
    let truth = KeplerOrbit::from_state(Body::MARS, k.gm(Body::MARS).unwrap(), t0, s0, k.clone()).unwrap();
    let epochs: Vec<Epoch<Tdb>> = (0..40).map(|i| t0 + 30.0 * i as f64).collect();
    let states: Vec<State> = epochs.iter().map(|&t| truth.relative_state(t).unwrap()).collect();
    let pos: Vec<Vec3> = states.iter().map(|s| s.pos).collect();
    let hermite =
        TabulatedOrbit::from_states(Body::MARS, &epochs, &states, k.clone(), TableOptions::default()).unwrap();
    let lagrange =
        TabulatedOrbit::from_positions(Body::MARS, &epochs, &pos, k.clone(), TableOptions::default()).unwrap();
    for i in 0..300 {
        let t = t0 + 3.9 * i as f64;
        let expected = truth.relative_state(t).unwrap();
        let (p, v) = diff(hermite.relative_state(t).unwrap(), expected);
        assert!(p < 1e-7 && v < 1e-8, "Hermite: {p:e} {v:e} at {t}");
        let (p, v) = diff(lagrange.relative_state(t).unwrap(), expected);
        assert!(p < 1e-5 && v < 1e-6, "Lagrange: {p:e} {v:e} at {t}");
    }
    // a table with fewer nodes than the window uses them all
    let short = TabulatedOrbit::from_states(Body::MARS, &epochs[..3], &states[..3], k.clone(), TableOptions::default())
        .unwrap();
    let (p, _) = diff(short.relative_state(t0 + 45.0).unwrap(), truth.relative_state(t0 + 45.0).unwrap());
    assert!(p < 1e-3, "{p:e}");
    // Hermite needs velocities; unordered epochs are rejected
    let opts = TableOptions { interp: Interp::Hermite(4), ..Default::default() };
    assert!(TabulatedOrbit::from_positions(Body::MARS, &epochs, &pos, k.clone(), opts).is_err());
    let mut shuffled = epochs.clone();
    shuffled.swap(3, 4);
    assert!(TabulatedOrbit::from_positions(Body::MARS, &shuffled, &pos, k, TableOptions::default()).is_err());
}
