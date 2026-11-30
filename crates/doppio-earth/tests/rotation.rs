//! The ITRS -> GCRS rotation against pyerfa, and its derivative against numerical differentiation.

mod common;

use common::{Rng, data, epoch, f, json, mat, max_abs, richardson, vec};
use doppio_core::constants::{ARCSEC, OMEGA_EARTH, R_EARTH};
use doppio_core::{EarthOrientation, Epoch, Mat3, Tt, Ut1, Utc, Vec3};
use doppio_earth::rotation::ERA_RATE;
use doppio_earth::{
    EarthModel, EarthOptions, EopSeries, NutationModel, OceanTideModel, Orientation, cip, itrs_to_gcrs, rotation_from,
};

const UAS: f64 = ARCSEC * 1e-6;

fn orientation(tt: Epoch<Tt>, ut1: Epoch<Ut1>, xp: f64, yp: f64, dx: f64, dy: f64) -> Orientation {
    Orientation { tt, ut1, ut1_rate: 0.0, xp, yp, xp_rate: 0.0, yp_rate: 0.0, dx, dy, dx_rate: 0.0, dy_rate: 0.0 }
}

fn model(file: &str, options: EarthOptions) -> EarthModel {
    EarthModel::new(EopSeries::parse_c04(&data(file)).unwrap(), options)
}

/// pyerfa (ERFA 2.0.1) at 120 random epochs 1990-2035 with realistic EOP: X, Y, s of both
/// precession-nutation models and the complete matrix (c2ixys + era00 + pom00/sp00 + c2tcio, and the
/// one-call c2t06a). Required: matrix elements < 5e-13. Achieved: 6e-14, which is entirely the
/// round-off of ERFA's own `era00` (see `earth_rotation_angle`): asserted at 1e-13. With ERFA's
/// rotation angle replaced by the exact one the agreement is 2.4e-15 (round-off of composing the
/// rotations), asserted at 5e-15, so that even the smallest term of the chain (the TIO locator
/// s' ~ 5e-11 rad) cannot go missing unnoticed.
#[test]
fn matrix_matches_erfa() {
    let fx = json(include_str!("fixtures/rotation.json"));
    let mut worst = [0.0f64; 6];
    for c in fx["cases"].as_array().unwrap() {
        let (tt, ut1) = (epoch::<Tt>(&c["tt"]), epoch::<Ut1>(&c["ut1"]));
        let (xp, yp, dx, dy) = (f(&c["xp"]), f(&c["yp"]), f(&c["dx"]), f(&c["dy"]));

        for (i, (model, key)) in
            [(NutationModel::Iau2006A, "xys06a"), (NutationModel::Iau2000A, "xys00a")].iter().enumerate()
        {
            let (xys, _) = cip(*model, tt);
            for (a, b) in xys.iter().zip(vec(&c[*key])) {
                worst[i] = worst[i].max((a - b).abs());
            }
        }
        let m = itrs_to_gcrs(tt, ut1, xp, yp, dx, dy);
        worst[2] = worst[2].max(max_abs(m - mat(&c["c2t_2006"]).transpose()));
        let m00 = rotation_from(NutationModel::Iau2000A, &orientation(tt, ut1, xp, yp, dx, dy)).m;
        worst[3] = worst[3].max(max_abs(m00 - mat(&c["c2t_2000"]).transpose()));
        let m0 = itrs_to_gcrs(tt, ut1, xp, yp, 0.0, 0.0);
        worst[4] = worst[4].max(max_abs(m0 - mat(&c["c2t06a"]).transpose()));
        // orthonormal to round-off
        assert!(max_abs(m * m.transpose() - Mat3::IDENTITY) < 1e-15);
        // take ERFA's rotation angle out of the comparison: R3(ERA_exact - ERA_erfa) applied to its matrix
        let d = f(&c["era_exact_turns"]) * std::f64::consts::TAU - f(&c["era00"]);
        let d = (d + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU) - std::f64::consts::PI;
        let pom = Mat3::rot_x(-yp) * Mat3::rot_y(-xp) * Mat3::rot_z(sofars::pnp::sp00(tt.jd2().0, tt.jd2().1));
        let fixed = pom * Mat3::rot_z(d) * pom.transpose() * mat(&c["c2t_2006"]);
        worst[5] = worst[5].max(max_abs(m - fixed.transpose()));
    }
    eprintln!(
        "max |rust - erfa|: X,Y,s 2006/2000A {:.1e} rad, 2000A {:.1e} rad; matrix {:.1e} (2006 + dX,dY), \
         {:.1e} (2000A), {:.1e} (c2t06a); with the exact ERA in the reference {:.1e}",
        worst[0], worst[1], worst[2], worst[3], worst[4], worst[5]
    );
    assert!(worst[0] < 1e-15 && worst[1] < 1e-15, "{worst:?}");
    assert!(worst[2] < 1e-13 && worst[3] < 1e-13 && worst[4] < 1e-13, "{worst:?}");
    assert!(worst[5] < 5e-15, "{worst:?}");
}

/// The Earth rotation angle against the defining expression evaluated in exact rational arithmetic
/// (Python `fractions`) and against ERFA `era00`. Exact: 3e-15 rad expected (five f64 additions of
/// terms < 2 turns and one multiplication by 2pi); asserted at 4e-15. ERFA: its own round-off is
/// 2-6e-14 rad (the product 0.0027378 Tu ~ 30 turns in one f64), so 1e-13 there - `sofars::era00`
/// is also compared with the exact value to show that this is the reference's noise, not ours.
#[test]
fn earth_rotation_angle() {
    let fx = json(include_str!("fixtures/rotation.json"));
    let wrap = |d: f64| (d + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU) - std::f64::consts::PI;
    let (mut exact, mut erfa, mut sofa) = (0.0f64, 0.0f64, 0.0f64);
    for c in fx["cases"].as_array().unwrap() {
        let ut1 = epoch::<Ut1>(&c["ut1"]);
        let truth = f(&c["era_exact_turns"]) * std::f64::consts::TAU;
        let era = doppio_earth::earth_rotation_angle(ut1);
        exact = exact.max(wrap(era - truth).abs());
        erfa = erfa.max(wrap(era - f(&c["era00"])).abs());
        let (u1, u2) = ut1.jd2();
        sofa = sofa.max(wrap(sofars::erst::era00(u1, u2) - truth).abs());
    }
    eprintln!(
        "ERA: max |ours - exact| = {exact:.1e} rad, |ours - erfa| = {erfa:.1e} rad, |sofars era00 - exact| = {sofa:.1e} rad"
    );
    assert!(exact < 4e-15, "{exact:e}");
    assert!(erfa < 1e-13, "{erfa:e}");
}

/// The X, Y, s interpolation layer against the direct series (sofars `xys06a` / `xys00a`) at 3000
/// random epochs 1990-2035 visited in random order (so every call rebuilds the node window), then
/// in a dense sweep across node boundaries. Required for a cache: < 1e-13 rad. Achieved: 3e-16 rad,
/// which is the round-off of the series itself. Rates against Richardson differences of the direct
/// series (h = 300 s): limited by that numerical derivative (1e-16 rad / 300 s).
#[test]
fn cip_interpolation() {
    let direct = |model: NutationModel, tt: Epoch<Tt>| {
        let (d1, d2) = tt.jd2();
        let (x, y, s) = match model {
            NutationModel::Iau2006A => sofars::pnp::xys06a(d1, d2),
            NutationModel::Iau2000A => sofars::pnp::xys00a(d1, d2),
        };
        [x, y, s]
    };
    let mut rng = Rng(3);
    let (mut worst, mut worst_rate) = (0.0f64, 0.0f64);
    let mut epochs: Vec<Epoch<Tt>> =
        (0..3000).map(|_| Epoch::new(47_892 + (rng.next() * 16_800.0) as i32, rng.next() * 86_400.0)).collect();
    // a sweep in 7-minute steps over two days, plus epochs exactly on and next to node boundaries
    epochs.extend((0..400).map(|i| Epoch::new(56_654, f64::from(i) * 420.0)));
    epochs.extend([0.0, 10_800.0, 10_799.999_999, 10_800.000_001, 86_399.999_999].map(|s| Epoch::new(57_754, s)));
    for (i, &tt) in epochs.iter().enumerate() {
        let model = if i % 5 == 0 { NutationModel::Iau2000A } else { NutationModel::Iau2006A };
        let (v, dv) = cip(model, tt);
        let d = direct(model, tt);
        let num: [f64; 3] = std::array::from_fn(|k| richardson(|dt| direct(model, tt + dt)[k], 300.0));
        for k in 0..3 {
            worst = worst.max((v[k] - d[k]).abs());
            worst_rate = worst_rate.max((dv[k] - num[k]).abs());
        }
    }
    eprintln!("X, Y, s interpolant vs direct series: max {worst:.1e} rad, rates {worst_rate:.1e} rad/s");
    assert!(worst < 1e-15, "{worst:e}");
    assert!(worst_rate < 2e-18, "{worst_rate:e}");

    // the grid is absolute: the result does not depend on what was evaluated before (other thread =
    // empty cache, this thread = warm cache)
    let tt = Epoch::<Tt>::new(56_654, 30_000.0);
    cip(NutationModel::Iau2006A, tt + 5000.0);
    let warm = cip(NutationModel::Iau2006A, tt);
    let cold = std::thread::spawn(move || cip(NutationModel::Iau2006A, tt)).join().unwrap();
    assert_eq!(warm, cold);
}

/// `dm` against a Richardson-extrapolated central difference of `m` (h = 30 s and 60 s; truncation
/// ~ W^5 h^4 / 30 = 6e-17 /s, round-off ~ 1e-16 / 30 s) for the complete model with real EOP (20 C04
/// through the 2016-12-31 leap second), all option paths that change the rates. Epochs within 3 h
/// of 0h UTC are skipped: the 4-point EOP interpolant switches nodes there, so its derivative jumps
/// (m itself is continuous) and a stencil across the switch is meaningless. Required: 1e-15 rad/s.
#[test]
fn dm_is_the_exact_derivative_of_m() {
    let variants = [
        ("default", EarthOptions::default()),
        ("IERS 2010 ocean tides", EarthOptions { ocean_tides: OceanTideModel::Iers2010, ..Default::default() }),
        (
            "IAU 2000A, no tides",
            EarthOptions {
                nutation: NutationModel::Iau2000A,
                ocean_tides: OceanTideModel::None,
                libration: false,
                ..Default::default()
            },
        ),
        ("legacy UT1-UTC interpolation", EarthOptions { legacy_ut1_utc_interpolation: true, ..Default::default() }),
    ];
    for (name, options) in variants {
        let earth = model("eop/eopc04_20.2016-2017.txt", options);
        let mut rng = Rng(5);
        let mut worst = 0.0f64;
        for _ in 0..150 {
            let day = 57_702 + (rng.next() * 96.0) as i32;
            if options.legacy_ut1_utc_interpolation && (57_751..=57_755).contains(&day) {
                continue; // the legacy interpolant is not even continuous around the leap second
            }
            let tt = Epoch::<Utc>::new(day, 10_800.0 + rng.next() * 64_800.0).to_tt();
            let r = earth.rotation(tt).unwrap();
            let num = richardson(|dt| earth.rotation(tt + dt).unwrap().m, 30.0);
            worst = worst.max(max_abs(r.dm - num));
        }
        eprintln!("{name}: max |dm - numerical derivative| = {worst:.1e} rad/s");
        assert!(worst < 1e-15, "{name}: {worst:e}");
    }
}

/// Size of each contribution to `dm`, as the velocity of a point on the equator (the terms that the
/// exact derivative must not drop). 2013-12-28/29 (GR035), real 14 C04 EOP.
#[test]
fn velocity_budget() {
    let earth = model("eop/eopc04_14.2013-12.cat", EarthOptions::default());
    let r = Vec3::new(R_EARTH, 0.0, 0.0);
    let mut budget = [0.0f64; 5];
    for i in 0..48 {
        let tt = Epoch::<Utc>::new(56_654, f64::from(i) * 3600.0 + 1800.0).to_tt();
        let o = earth.orientation(tt).unwrap();
        let full = rotation_from(NutationModel::Iau2006A, &o).dm * r;
        let without = |o: Orientation| (full - rotation_from(NutationModel::Iau2006A, &o).dm * r).norm();
        let daily = earth.eop_at(tt).unwrap();
        // LOD (rate of the daily UT1 series), sub-daily UT1 rate, polar-motion rate, pole-offset rate
        budget[0] = budget[0].max(without(Orientation { ut1_rate: o.ut1_rate - daily.ut1_rate, ..o }));
        budget[1] = budget[1].max(without(Orientation { ut1_rate: daily.ut1_rate, ..o }));
        budget[2] = budget[2].max(without(Orientation { xp_rate: 0.0, yp_rate: 0.0, ..o }));
        budget[3] = budget[3].max(without(Orientation { dx_rate: 0.0, dy_rate: 0.0, ..o }));
        // motion of the CIP in the GCRS (precession-nutation)
        let (_, dc) = cip(NutationModel::Iau2006A, tt);
        budget[4] = budget[4].max(dc[0].hypot(dc[1]) * R_EARTH);
    }
    let mhz = |v: f64| v / doppio_core::constants::C * 8.4e9 * 1e3;
    eprintln!("velocity of an equatorial point [m/s] (one-way X-band Doppler [mHz]) from:");
    for (name, v) in
        ["LOD", "sub-daily UT1 rate", "polar-motion rate", "dX, dY rate", "CIP motion (precession-nutation)"]
            .iter()
            .zip(budget)
    {
        eprintln!("  {name:34} {v:.2e} ({:.4})", mhz(v));
    }
    // LOD = 1.4 ms on these days: 1.6e-8 * 465 m/s
    assert!((6e-6..9e-6).contains(&budget[0]), "{budget:?}");
    // ocean tides: up to 7e-9 s/s
    assert!((5e-7..4e-6).contains(&budget[1]), "{budget:?}");
    // sub-daily polar motion: 300 uas at 1.5e-4 rad/s
    assert!((5e-7..5e-6).contains(&budget[2]), "{budget:?}");
    assert!(budget[3] < 1e-7, "{budget:?}");
    // 20"/yr of precession (3.1e-12 rad/s) plus the fortnightly nutation (up to 3e-12 rad/s)
    assert!((1e-5..6e-5).contains(&budget[4]), "{budget:?}");
    assert!((ERA_RATE - OMEGA_EARTH).abs() < 1e-11);
}

/// `legacy_frozen_eop_rate`: pypride's ter2cel differences the matrix over +-1 s with the EOP frozen.
/// Measured on 2013-12-28/29 (LOD = 1.4 ms): the velocity of an equatorial point is wrong by up to
/// ~8e-6 m/s (0.2 mHz of one-way X-band Doppler); the frozen EOP rates account for almost all of it,
/// the finite differencing itself for 4e-7 m/s (W^2 h^2 / 6 = 8.9e-10 of 465 m/s).
#[test]
fn legacy_frozen_eop_rate() {
    let exact = model("eop/eopc04_14.2013-12.cat", EarthOptions::default());
    let legacy =
        model("eop/eopc04_14.2013-12.cat", EarthOptions { legacy_frozen_eop_rate: true, ..Default::default() });
    let r = Vec3::new(R_EARTH, 0.0, 0.0);
    let (mut total, mut frozen, mut differencing) = (0.0f64, 0.0f64, 0.0f64);
    for i in 0..48 {
        let tt = Epoch::<Utc>::new(56_654, f64::from(i) * 3600.0 + 1800.0).to_tt();
        let (a, b) = (exact.rotation(tt).unwrap(), legacy.rotation(tt).unwrap());
        assert_eq!(a.m, b.m);
        total = total.max(((b.dm - a.dm) * r).norm());
        // the same defect without the finite differencing: analytic derivative with all EOP rates zero
        let o = exact.orientation(tt).unwrap();
        let no_rates = rotation_from(
            NutationModel::Iau2006A,
            &Orientation { ut1_rate: 0.0, xp_rate: 0.0, yp_rate: 0.0, dx_rate: 0.0, dy_rate: 0.0, ..o },
        );
        frozen = frozen.max(((no_rates.dm - a.dm) * r).norm());
        differencing = differencing.max(((b.dm - no_rates.dm) * r).norm());
    }
    let mhz = |v: f64| v / doppio_core::constants::C * 8.4e9 * 1e3;
    eprintln!(
        "legacy_frozen_eop_rate: velocity error {total:.2e} m/s ({:.3} mHz at X band) = frozen EOP {frozen:.2e} + differencing {differencing:.2e}",
        mhz(total)
    );
    assert!((6e-6..1.1e-5).contains(&total), "{total:e}");
    assert!((6e-6..1.1e-5).contains(&frozen), "{frozen:e}");
    assert!((4.0e-7..4.3e-7).contains(&differencing), "{differencing:e}");
}

/// `NutationModel::Iau2000A` (pypride) with celestial pole offsets referred to IAU 2006/2000A: the
/// pole is misplaced by the difference of the two models, read here from the third row of the
/// matrix. Expected from IERS Conventions Table 5.2f: (-12, -55) uas in 2010.6, (-29, -72) uas in
/// 2014.0, (-144, -140) uas in 2026.9.
#[test]
fn legacy_iau2000a_pole_offset() {
    let mut out = Vec::new();
    for (ymd, want) in [((2011, 3, 28), 60.0), ((2013, 12, 28), 77.0), ((2026, 11, 21), 200.0)] {
        let tt = Epoch::<Tt>::from_ymd(ymd.0, ymd.1, ymd.2, 43_200.0);
        let (a, _) = cip(NutationModel::Iau2006A, tt);
        let (b, _) = cip(NutationModel::Iau2000A, tt);
        let (dx, dy) = ((a[0] - b[0]) / UAS, (a[1] - b[1]) / UAS);
        // the same number seen in the rotation matrix (direction of the pole in the GCRS)
        let ut1 = Epoch::<Ut1>::new(tt.day(), tt.sec() - 68.0);
        let o = orientation(tt, ut1, 0.0, 0.0, 0.0, 0.0);
        let d = rotation_from(NutationModel::Iau2006A, &o).m - rotation_from(NutationModel::Iau2000A, &o).m;
        let pole = Vec3::new(d.0[0][2], d.0[1][2], d.0[2][2]).norm() / UAS;
        out.push(format!("{}-{:02}: ({dx:.0}, {dy:.0}) uas", ymd.0, ymd.1));
        assert!((dx.hypot(dy) - want).abs() < 12.0, "{dx} {dy}");
        assert!((pole - dx.hypot(dy)).abs() < 0.01, "{pole}");
    }
    eprintln!("X, Y (IAU 2006/2000A) - (IAU 2000A): {}", out.join(", "));
}

/// `legacy_no_ut1_libration`: the semidiurnal UT1 libration that pypride lacked. Measured over two
/// days: up to ~3 us of UT1, i.e. 1.3 mm at the equator and 2e-7 m/s.
#[test]
fn legacy_no_ut1_libration() {
    let full = model("eop/eopc04_14.2013-12.cat", EarthOptions::default());
    let legacy =
        model("eop/eopc04_14.2013-12.cat", EarthOptions { legacy_no_ut1_libration: true, ..Default::default() });
    let (mut dut1, mut drate) = (0.0f64, 0.0f64);
    for i in 0..96 {
        let tt = Epoch::<Utc>::new(56_654, f64::from(i) * 1800.0 + 60.0).to_tt();
        let (a, b) = (full.orientation(tt).unwrap(), legacy.orientation(tt).unwrap());
        assert_eq!((a.xp, a.yp), (b.xp, b.yp));
        dut1 = dut1.max((a.ut1 - b.ut1).abs());
        drate = drate.max((a.ut1_rate - b.ut1_rate).abs());
    }
    eprintln!(
        "legacy_no_ut1_libration: up to {:.2} us of UT1 = {:.2} mm at the equator; rate {:.1e} s/s = {:.1e} m/s",
        dut1 * 1e6,
        dut1 * OMEGA_EARTH * R_EARTH * 1e3,
        drate,
        drate * OMEGA_EARTH * R_EARTH
    );
    assert!((1.5e-6..3.5e-6).contains(&dut1), "{dut1:e}");
}

/// End to end: TT -> matrix through the real EOP files, against a chain assembled independently in
/// Python (`tools/oracle/earth_eop.py`: own interpolation, zonal tides, ocean tides and libration
/// with ERFA arguments, pyerfa for the matrix). Covers the wiring: UT1 = TAI + (UT1-TAI) + tides,
/// polar motion + tides, the leap second, and the complete legacy option set. Tolerance 1e-13: the
/// matrix elements depend on ERA, whose argument both sides build from UT1 - TAI ~ 36 s by different
/// sums of f64 terms (1e-14 s = 7e-19 rad) and from Lagrange weights (3e-14 s = 2e-18 rad).
#[test]
fn end_to_end_against_python_chain() {
    let fx = json(include_str!("fixtures/eop.json"));
    for (key, cases) in fx["chains"].as_object().unwrap() {
        let (file, mode) = key.split_once(':').unwrap();
        let options = if mode == "legacy" { EarthOptions::legacy() } else { EarthOptions::default() };
        let earth = model(&format!("eop/{file}"), options);
        let mut worst = 0.0f64;
        for c in cases.as_array().unwrap() {
            let tt = epoch::<Tt>(&c["tt"]);
            let o = earth.orientation(tt).unwrap();
            assert!((o.ut1 - epoch::<Ut1>(&c["ut1"])).abs() < 1e-10, "{key}: UT1 {}", o.ut1 - epoch::<Ut1>(&c["ut1"]));
            assert!((o.xp - f(&c["xp"])).abs() < 1e-17 && (o.yp - f(&c["yp"])).abs() < 1e-17, "{key}: polar motion");
            worst = worst.max(max_abs(earth.rotation(tt).unwrap().m - mat(&c["m"])));
            let (xp, yp) = earth.polar_motion(tt).unwrap();
            // the trait's polar motion is the daily value: the sub-daily terms (< 1 mas) are not in it
            assert!((xp - o.xp).abs() < 5e-9 && (yp - o.yp).abs() < 5e-9 && xp != o.xp);
        }
        eprintln!("{key}: max |m - python chain| = {worst:.1e}");
        assert!(worst < 1e-13, "{key}: {worst:e}");
    }
}

/// Every legacy switch of this crate, one at a time and all together, at the epochs of the two
/// papers (EM081c 2011-03-28, GR035 2013-12-28/29; pypride's own 14 C04 catalogue): the largest
/// displacement and velocity change of a point on the Earth's surface (equator at 0 and 90 deg
/// longitude, pole) over 48 h. Both dates are far from a leap second, so the UT1-UTC switch shows
/// only its missing zonal-tide regularisation here (see `leap_second_boundary` for the 356 m case).
#[test]
fn legacy_switches_at_the_paper_epochs() {
    let d = EarthOptions::default();
    let switches = [
        ("nutation = Iau2000A", EarthOptions { nutation: NutationModel::Iau2000A, ..d }),
        ("ocean_tides = Iers2010", EarthOptions { ocean_tides: OceanTideModel::Iers2010, ..d }),
        ("legacy_no_ut1_libration", EarthOptions { legacy_no_ut1_libration: true, ..d }),
        ("legacy_ut1_utc_interpolation", EarthOptions { legacy_ut1_utc_interpolation: true, ..d }),
        ("legacy_frozen_eop_rate", EarthOptions { legacy_frozen_eop_rate: true, ..d }),
        ("EarthOptions::legacy()", EarthOptions::legacy()),
    ];
    let points = [Vec3::new(R_EARTH, 0.0, 0.0), Vec3::new(0.0, R_EARTH, 0.0), Vec3::new(0.0, 0.0, R_EARTH)];
    for (file, day0) in [("eop/eopc04_14.2011-03.cat", 55_648), ("eop/eopc04_14.2013-12.cat", 56_654)] {
        let reference = model(file, d);
        eprintln!("MJD {day0}..{}: max |dr| [mm], max |dv| [m/s] (one-way X-band Doppler [mHz])", day0 + 2);
        let mut all = (0.0f64, 0.0f64);
        for (name, options) in switches {
            let earth = model(file, options);
            let (mut dr, mut dv) = (0.0f64, 0.0f64);
            for i in 0..96 {
                let tt = Epoch::<Utc>::new(day0, f64::from(i) * 1800.0 + 900.0).to_tt();
                let (a, b) = (reference.rotation(tt).unwrap(), earth.rotation(tt).unwrap());
                for p in points {
                    dr = dr.max(((b.m - a.m) * p).norm());
                    dv = dv.max(((b.dm - a.dm) * p).norm());
                }
            }
            eprintln!("  {name:30} {:8.3} {dv:10.2e} ({:.4})", dr * 1e3, dv / doppio_core::constants::C * 8.4e9 * 1e3);
            if name.starts_with("EarthOptions") {
                all = (dr, dv);
            }
        }
        // everything together: a few mm (60-80 uas of pole, 76 uas / 4 us of tide model, 3 us of
        // libration, 1 us of interpolation) and ~1e-5 m/s (the frozen EOP rates)
        assert!((1e-3..8e-3).contains(&all.0) && (5e-6..1.5e-5).contains(&all.1), "{all:?}");
    }
}
