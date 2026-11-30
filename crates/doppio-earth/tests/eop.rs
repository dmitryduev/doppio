//! EOP series: parsing of real IERS files, merging, interpolation, leap seconds.

mod common;

use common::{Rng, data, epoch, f, json, richardson};
use doppio_core::constants::{ARCSEC, OMEGA_EARTH, R_EARTH};
use doppio_core::{Epoch, Error, Utc};
use doppio_earth::{EopKind, EopRow, EopSeries};
use serde_json::Value;

fn fixture() -> Value {
    json(include_str!("fixtures/eop.json"))
}

fn parse(name: &str) -> EopSeries {
    let text = data(&format!("eop/{name}"));
    if name.starts_with("finals") { EopSeries::parse_finals(&text) } else { EopSeries::parse_c04(&text) }
        .unwrap_or_else(|e| panic!("{name}: {e}"))
}

/// `a` equals `b` to a relative 1e-14 (unit conversion by a different sequence of f64 operations),
/// or both are "not tabulated".
fn same(a: f64, b: &Value) -> bool {
    match b.as_f64() {
        Some(b) => (a - b).abs() <= 1e-14 * b.abs(),
        None => a.is_nan(),
    }
}

/// Every real-data excerpt parses to the records that independent readers produce: astropy's
/// IERS-B reader (20 C04), astropy's CDS fixed-column reader (finals2000A) and a minimal Python
/// reader (14 C04 layout), with TAI-UTC from ERFA. Comparison is exact up to unit conversion.
#[test]
fn real_files_parse_like_independent_readers() {
    let fx = fixture();
    for (name, want) in fx["files"].as_object().unwrap() {
        let eop = parse(name);
        assert_eq!(eop.len() as i64, want["n"].as_i64().unwrap(), "{name}");
        assert_eq!(i64::from(eop.mjd()[0]), want["first"].as_i64().unwrap(), "{name}");
        assert_eq!(i64::from(eop.mjd()[eop.len() - 1]), want["last"].as_i64().unwrap(), "{name}");
        for r in want["rows"].as_array().unwrap() {
            let i = (r["mjd"].as_i64().unwrap() - i64::from(eop.mjd()[0])) as usize;
            let row = eop.row(i);
            assert!(same(row.xp, &r["xp"]) && same(row.yp, &r["yp"]), "{name} MJD {} polar motion", row.mjd);
            assert!((row.ut1_tai - f(&r["ut1_tai"])).abs() < 1e-13, "{name} MJD {} UT1-TAI", row.mjd);
            assert!(same(row.lod, &r["lod"]), "{name} MJD {} LOD {}", row.mjd, row.lod);
            assert!(same(row.dx, &r["dx"]) && same(row.dy, &r["dy"]), "{name} MJD {} dX, dY", row.mjd);
            if let Some(kind) = r["kind"].as_str() {
                assert_eq!(format!("{:?}", row.kind), kind, "{name} MJD {}", row.mjd);
            }
        }
        let count = |k: EopKind| eop.kind().iter().filter(|&&x| x == k).count() as i64;
        if let Some(n) = want["n_predicted"].as_i64() {
            assert_eq!(count(EopKind::Predicted), n, "{name}");
        }
        if let Some(n) = want["n_rapid"].as_i64() {
            assert_eq!(count(EopKind::Rapid), n, "{name}");
        }
        if let Some(n) = want["n_no_pole_offsets"].as_i64() {
            assert_eq!(eop.dx().iter().filter(|v| v.is_nan()).count() as i64, n, "{name}");
        }
        if name.starts_with("eopc04_20") {
            assert!(eop.kind().iter().all(|&k| k == EopKind::Final), "{name}");
        }
        eprintln!("{name}: {} records, MJD {}..{}", eop.len(), eop.mjd()[0], eop.mjd()[eop.len() - 1]);
    }
    // pypride's bundled catalogue ends with 18 rapid days without dX, dY and 181 days of predictions
    let legacy = parse("eopc04_14.tail.cat");
    assert_eq!(legacy.row(58_098 - 57_700).kind, EopKind::Final);
    assert_eq!(legacy.row(58_099 - 57_700).kind, EopKind::Rapid);
    assert_eq!(legacy.row(58_117 - 57_700).kind, EopKind::Predicted);
    // UT1-TAI is continuous through the leap second of 2017-01-01 (UT1-UTC jumps by 1 s)
    let (a, b) = (legacy.row(53).ut1_tai, legacy.row(54).ut1_tai);
    assert_eq!(legacy.row(54).mjd, 57_754);
    assert!((a - b - 1.3e-3).abs() < 5e-4, "{a} {b}");
}

/// C04 takes precedence, finals2000A supplies rapid values and predictions beyond its end.
#[test]
fn merge_c04_with_finals() {
    let c04 = parse("eopc04_20.tail.txt");
    let finals = parse("finals2000A.tail.all");
    let mut merged = c04.merge(&finals).unwrap();
    assert_eq!(merged.len(), finals.len());
    assert_eq!((merged.mjd()[0], merged.mjd()[merged.len() - 1]), (61_200, 61_721));
    for i in 0..merged.len() {
        let want = if i < c04.len() { c04.row(i) } else { finals.row(i) };
        assert_eq!(format!("{:?}", merged.row(i)), format!("{want:?}")); // via Debug: NaN == NaN
    }
    let kinds = |k: EopKind| merged.kind().iter().filter(|&&x| x == k).count();
    assert_eq!((kinds(EopKind::Final), kinds(EopKind::Rapid), kinds(EopKind::Predicted)), (123, 18, 381));
    // the two series are independent solutions: they agree to the level of their noise where both exist
    let (mut dpm, mut dut) = (0.0f64, 0.0f64);
    for i in 0..c04.len() {
        dpm = dpm.max((c04.xp()[i] - finals.xp()[i]).abs().max((c04.yp()[i] - finals.yp()[i]).abs()));
        dut = dut.max((c04.ut1_tai()[i] - finals.ut1_tai()[i]).abs());
    }
    eprintln!(
        "20 C04 - finals2000A over MJD 61200..61322: polar motion <= {:.2} mas, UT1 <= {:.1} us",
        dpm / ARCSEC * 1e3,
        dut * 1e6
    );
    assert!(dpm < 0.5e-3 * ARCSEC && dut < 1e-4);

    // rapid data: fine; predictions with dX, dY: fine and flagged; beyond the nutation forecast: an error
    let at = |m: &EopSeries, mjd: i32| m.at(Epoch::<Utc>::new(mjd, 43_200.0));
    assert_eq!(at(&merged, 61_250).unwrap().kind, EopKind::Final);
    assert_eq!(at(&merged, 61_330).unwrap().kind, EopKind::Rapid);
    assert_eq!(at(&merged, 61_400).unwrap().kind, EopKind::Predicted);
    assert!(at(&merged, 61_400).unwrap().lod.is_nan()); // Bulletin A predicts no LOD
    assert!(matches!(at(&merged, 61_500), Err(Error::Missing(_))));
    // ... unless the caller explicitly accepts the bare precession-nutation model
    assert_eq!(merged.zero_missing_pole_offsets(), 291);
    let e = at(&merged, 61_500).unwrap();
    assert_eq!((e.dx, e.dy, e.kind), (0.0, 0.0, EopKind::Predicted));
    // merging in the other order keeps the finals where they exist
    assert_eq!(format!("{:?}", finals.merge(&c04).unwrap()), format!("{finals:?}"));
    // a gap between the two series is an error
    assert!(parse("eopc04_14.2011-03.cat").merge(&parse("eopc04_14.2013-12.cat")).is_err());
}

#[test]
fn bad_input_fails_loudly() {
    let c04 = data("eop/eopc04_20.2016-2017.txt");
    let lines: Vec<&str> = c04.lines().collect();
    let with = |edit: &dyn Fn(&mut Vec<String>)| {
        let mut l: Vec<String> = lines.iter().map(|s| s.to_string()).collect();
        edit(&mut l);
        EopSeries::parse_c04(&l.join("\n"))
    };
    assert!(with(&|_| ()).is_ok());
    assert!(with(&|l| drop(l.remove(20))).is_err(), "gap");
    assert!(with(&|l| l[20] = l[20].replace("57714.00", "57714.50")).is_err(), "not at 0h");
    assert!(with(&|l| l[20] = l[20].replace(" 57714.00", " 57715.00")).is_err(), "date and MJD disagree");
    assert!(with(&|l| l[20] = l[20].rsplit_once(' ').unwrap().0.to_string()).is_err(), "20 columns");
    assert!(with(&|l| l[20] = l[20].replace("0.26", "0.2x")).is_err(), "bad number");
    assert!(with(&|l| l.truncate(9)).is_err(), "three records");
    assert!(with(&|l| l.push("end of file".into())).is_err(), "trailing text");
    assert!(EopSeries::parse_c04("").is_err() && EopSeries::parse_finals("").is_err());
    // some other EOP product: the IERS Bulletin B / EOP2 style with a different column count
    assert!(EopSeries::parse_c04("2016 11 8 57700 0.17 0.27 -0.33\n2016 11 9 57701 0.17 0.27 -0.33\n").is_err());
    // a C04 file is not a finals file and vice versa
    assert!(EopSeries::parse_finals(&c04).is_err());
    assert!(EopSeries::parse_c04(&data("eop/finals2000A.2016-2017.all")).is_err());

    let finals = data("eop/finals2000A.tail.all");
    let lines: Vec<&str> = finals.lines().collect();
    let blank = format!("{:<187}", &lines[5][..15]);
    let mut holed = lines.clone();
    holed[5] = &blank;
    assert!(EopSeries::parse_finals(&holed.join("\n")).is_err(), "data after an empty record");
    let flag = lines[5].replacen(" I ", " X ", 1);
    let mut flagged = lines.clone();
    flagged[5] = &flag;
    assert!(EopSeries::parse_finals(&flagged.join("\n")).is_err(), "unknown flag");

    // pre-1972 UTC is not supported; rows must be consecutive
    let row =
        |mjd: i32| EopRow { mjd, xp: 0.0, yp: 0.0, ut1_tai: -30.0, lod: 0.0, dx: 0.0, dy: 0.0, kind: EopKind::Final };
    assert!(EopSeries::from_rows(&[row(41_000), row(41_001), row(41_002), row(41_003)]).is_err());
    assert!(EopSeries::from_rows(&[row(50_000), row(50_001), row(50_003), row(50_004)]).is_err());
    assert!(
        EopSeries::from_rows(&[row(50_000), row(50_001), row(50_002), EopRow { xp: f64::NAN, ..row(50_003) }]).is_err()
    );
    // a 1 s step in UT1-TAI: a leap second in the data that the leap-second table does not know
    assert!(
        EopSeries::from_rows(&[row(50_000), row(50_001), EopRow { ut1_tai: -29.0, ..row(50_002) }, row(50_003)])
            .is_err()
    );
    let ok = EopSeries::from_rows(&[row(50_000), row(50_001), row(50_002), row(50_003)]).unwrap();

    // outside the table: an error, never an extrapolation
    assert!(matches!(ok.at(Epoch::new(49_999, 86_399.0)), Err(Error::OutOfRange { .. })));
    assert!(matches!(ok.at(Epoch::new(50_003, 0.001)), Err(Error::OutOfRange { .. })));
    assert!(ok.at(Epoch::new(50_000, 0.0)).is_ok() && ok.at(Epoch::new(50_003, 0.0)).is_ok());
}

/// Interpolation against an independent implementation of the IERS recipe (Python floats, zonal
/// tides with ERFA arguments, leap seconds from ERFA) on three real series, 30+ epochs each,
/// including the ends of the table and epochs inside the leap second of 2016-12-31. Both sides do
/// the same arithmetic in a different order: 1e-12 s on UT1-TAI (~36 s, Lagrange weights up to 1.1
/// in magnitude) and 1e-12 relative on the angles. astropy's own UT1-UTC interpolation (linear, with
/// the leap-second jump taken out) bounds the result from a third implementation: a cubic and a
/// linear interpolant of UT1 differ by up to h^2 f''/8 ~ 4e-5 s, so 1e-4 s.
#[test]
fn interpolation_matches_independent_implementation() {
    let fx = fixture();
    for (name, set) in fx["interp"].as_object().unwrap() {
        let full = parse(name);
        let last = set["last"].as_i64().unwrap() as usize - full.mjd()[0] as usize;
        let rows: Vec<EopRow> = (0..=last).map(|i| full.row(i)).collect();
        let eop = EopSeries::from_rows(&rows).unwrap();
        let (mut worst, mut worst_astropy) = (0.0f64, 0.0f64);
        for c in set["cases"].as_array().unwrap() {
            // epochs inside a leap second are labelled 86400.x of that day: reach them through TAI
            // (Epoch::new would fold them into the next day)
            let (day, sec) = (c["utc"][0].as_i64().unwrap() as i32, f(&c["utc"][1]));
            let utc = if sec >= 86_400.0 { Epoch::<Utc>::new(day, 0.0).shift(sec) } else { epoch::<Utc>(&c["utc"]) };
            assert_eq!((i64::from(utc.day()), utc.sec()), (c["utc"][0].as_i64().unwrap(), f(&c["utc"][1])));
            let e = eop.at(utc).unwrap();
            for (got, key) in [(e.xp, "xp"), (e.yp, "yp"), (e.dx, "dx"), (e.dy, "dy"), (e.lod, "lod")] {
                let want = f(&c[key]);
                assert!((got - want).abs() < 1e-12 * want.abs().max(1e-9), "{name} {utc} {key}: {got} {want}");
            }
            worst = worst.max((e.ut1_tai - f(&c["ut1_tai"])).abs());
            let legacy = eop.at_legacy_ut1_utc(utc).unwrap();
            assert!((legacy.ut1_tai - f(&c["legacy_ut1_tai"])).abs() < 1e-12, "{name} {utc} legacy");
            if let Some(a) = c["astropy_ut1_tai"].as_f64() {
                worst_astropy = worst_astropy.max((e.ut1_tai - a).abs());
            }
        }
        eprintln!("{name}: max |UT1-TAI - oracle| = {worst:.1e} s");
        if name.starts_with("eopc04_20") {
            eprintln!("{name}: max |UT1-TAI - astropy linear interpolation| = {worst_astropy:.1e} s");
        }
        assert!(worst < 1e-12 && worst_astropy < 1e-4, "{name}");
    }
}

/// The leap second of 2016-12-31 with real 20 C04 data.
///
/// Default: UT1 - TAI and the rotation angle are smooth across 23:59:60 - the departure of UT1 - TAI
/// from a straight line through the two bracketing midnights stays below 60 us over the day, and the
/// rate is LOD-like everywhere, including inside the leap second.
///
/// `at_legacy_ut1_utc` (pypride): interpolating UT1 - UTC through the 1 s step gives an error that
/// grows over the leap-second day - 0.234 s at 06h, 0.5 s at 12h, 0.766 s at 18h (the documented
/// "0.77 s" case) and 1 s just before midnight - plus -/+0.0625 s on the neighbouring days:
/// 0.766 s of UT1 is 11.5 arcsec, or 356 m at the equator.
#[test]
fn leap_second_boundary() {
    let eop = parse("eopc04_20.2016-2017.txt");
    let at = |day: i32, sec: f64| {
        let utc = Epoch::<Utc>::new(day, 0.0).shift(sec); // through TAI: labels 23:59:60.x correctly
        (eop.at(utc).unwrap(), eop.at_legacy_ut1_utc(utc).unwrap())
    };
    let (a, b) = (at(57_753, 0.0).0.ut1_tai, at(57_754, 0.0).0.ut1_tai);
    let (mut bend, mut worst_rate, mut worst_legacy) = (0.0f64, 0.0f64, 0.0f64);
    for i in 0..=86_401 {
        let sec = f64::from(i);
        let (e, legacy) = at(57_753, sec);
        bend = bend.max((e.ut1_tai - (a + (b - a) * sec / 86_401.0)).abs());
        // d(UT1-TAI)/dt = -LOD/86400: LOD is 0.9 ms here, the zonal tides add up to +-0.4 ms
        worst_rate = worst_rate.max((e.ut1_rate + e.lod / 86_400.0).abs());
        worst_legacy = worst_legacy.max((legacy.ut1_tai - e.ut1_tai).abs());
    }
    eprintln!(
        "default: UT1-TAI within {:.1} us of a straight line over the leap-second day; |rate + LOD/86400| <= {worst_rate:.1e}",
        bend * 1e6
    );
    assert!(bend < 60e-6, "{bend}");
    assert!(worst_rate < 3e-9, "{worst_rate}");
    // inside the leap second itself
    let inside = Epoch::<Utc>::new(57_753, 0.0).shift(86_400.5);
    assert_eq!((inside.day(), inside.sec()), (57_753, 86_400.5));
    let e = eop.at(inside).unwrap();
    assert!((e.ut1_tai - (a + (b - a) * 86_400.5 / 86_401.0)).abs() < 1e-6);

    let legacy_error = |day: i32, sec: f64| {
        let (e, legacy) = at(day, sec);
        legacy.ut1_tai - e.ut1_tai
    };
    let table = [
        (57_752, 43_200.0, -0.0625),
        (57_753, 21_600.0, 0.234),
        (57_753, 43_200.0, 0.5),
        (57_753, 64_800.0, 0.766),
        (57_754, 43_200.0, 0.0625),
    ];
    for (day, sec, want) in table {
        let err = legacy_error(day, sec);
        assert!((err - want).abs() < 5e-4, "MJD {day} + {sec} s: {err}");
    }
    assert!((legacy_error(57_753, 86_399.0) - 1.0).abs() < 1e-4);
    assert!((worst_legacy - 1.0).abs() < 1e-4, "{worst_legacy}");
    assert!(legacy_error(57_755, 43_200.0).abs() < 5e-6 && legacy_error(57_751, 43_200.0).abs() < 5e-6);
    let err = legacy_error(57_753, 64_800.0);
    eprintln!(
        "legacy UT1-UTC interpolation: {err:.4} s at 18h UTC on 2016-12-31 = {:.1} arcsec = {:.0} m at the equator; up to {worst_legacy:.4} s at 24h",
        err * OMEGA_EARTH / ARCSEC,
        err * OMEGA_EARTH * R_EARTH
    );
}

/// Away from leap seconds the legacy interpolation differs from the default only by the missing
/// zonal-tide regularisation. Measured over 2013-12 (14 C04): up to ~1.5 us of UT1 (0.7 mm).
#[test]
fn legacy_interpolation_without_zonal_regularisation() {
    let eop = parse("eopc04_14.2013-12.cat");
    let (mut worst, mut worst_rate) = (0.0f64, 0.0f64);
    for i in 0..(49 * 24) {
        let utc = Epoch::<Utc>::new(56_631, f64::from(i) * 3600.0);
        let (e, legacy) = (eop.at(utc).unwrap(), eop.at_legacy_ut1_utc(utc).unwrap());
        worst = worst.max((e.ut1_tai - legacy.ut1_tai).abs());
        worst_rate = worst_rate.max((e.ut1_rate - legacy.ut1_rate).abs());
        assert_eq!((e.xp, e.yp, e.dx, e.dy), (legacy.xp, legacy.yp, legacy.dx, legacy.dy));
    }
    eprintln!(
        "no zonal regularisation: UT1 off by up to {:.2} us = {:.2} mm at the equator; rate {worst_rate:.1e} s/s",
        worst * 1e6,
        worst * OMEGA_EARTH * R_EARTH * 1e3
    );
    assert!((0.3e-6..5e-6).contains(&worst), "{worst}");
}

/// Rates returned by `at` are the derivative of the interpolant: Richardson differences with
/// h = 60 s (exact for a cubic up to round-off; the zonal tides add (w h)^4 ~ 1e-13 relative).
/// Epochs within 10 minutes of 0h UTC are avoided (the interpolant switches nodes there).
#[test]
fn rates_are_derivatives_of_the_interpolant() {
    let eop = parse("eopc04_20.2016-2017.txt");
    let mut rng = Rng(9);
    let mut worst = [0.0f64; 3];
    for _ in 0..300 {
        let utc = Epoch::<Utc>::new(57_700 + (rng.next() * 100.0) as i32, 600.0 + rng.next() * 85_200.0);
        let e = eop.at(utc).unwrap();
        let at = |dt: f64| eop.at(utc.shift(dt)).unwrap();
        worst[0] = worst[0].max((e.ut1_rate - richardson(|dt| at(dt).ut1_tai, 60.0)).abs());
        worst[1] = worst[1].max((e.xp_rate - richardson(|dt| at(dt).xp, 60.0)).abs());
        worst[1] = worst[1].max((e.yp_rate - richardson(|dt| at(dt).yp, 60.0)).abs());
        worst[2] = worst[2].max((e.dx_rate - richardson(|dt| at(dt).dx, 60.0)).abs());
        worst[2] = worst[2].max((e.dy_rate - richardson(|dt| at(dt).dy, 60.0)).abs());
    }
    eprintln!(
        "max |rate - numerical|: UT1 {:.1e} s/s, polar motion {:.1e} rad/s, dX/dY {:.1e} rad/s",
        worst[0], worst[1], worst[2]
    );
    // round-off of the differences: 1e-15 s / 60 s on UT1-TAI ~ 36 s; 1e-22 rad / 60 s on the angles
    assert!(worst[0] < 1e-15 && worst[1] < 1e-22 && worst[2] < 1e-23, "{worst:?}");
}

/// The complete current IERS files, if present under `$DOPPIO_DATA/eop/` (default: `data` at the
/// workspace root): `eopc04.1962-now` (20 C04) and `finals2000A.all`.
#[test]
fn full_iers_files_if_present() {
    let dir =
        std::env::var("DOPPIO_DATA").unwrap_or_else(|_| concat!(env!("CARGO_MANIFEST_DIR"), "/../../data").into());
    let read = |name: &str| std::fs::read_to_string(std::path::Path::new(&dir).join("eop").join(name)).ok();
    let (Some(c04), Some(finals)) = (read("eopc04.1962-now"), read("finals2000A.all")) else {
        eprintln!("SKIP full_iers_files_if_present: no eopc04.1962-now / finals2000A.all under {dir}/eop");
        return;
    };
    let c04 = EopSeries::parse_c04(&c04).unwrap();
    let finals = EopSeries::parse_finals(&finals).unwrap();
    assert_eq!(c04.mjd()[0], 41_317); // 1972-01-01
    assert_eq!(finals.mjd()[0], 41_684); // 1973-01-02
    let merged = c04.merge(&finals).unwrap();
    assert!(merged.len() > 19_000 && merged.kind()[..c04.len()].iter().all(|&k| k == EopKind::Final));
    eprintln!(
        "full files: C04 {} records to MJD {}, merged with finals to MJD {}",
        c04.len(),
        c04.mjd()[c04.len() - 1],
        merged.mjd()[merged.len() - 1]
    );
    // UT1-TAI has no 1 s steps anywhere: every leap second since 1972 is handled
    let worst = merged.ut1_tai().windows(2).map(|w| (w[1] - w[0]).abs()).fold(0.0, f64::max);
    assert!(worst < 5e-3, "{worst}");
}

/// The planning-grade series: UT1 = UTC and a pole at the origin on every day, labelled as a
/// prediction, with the same interpolator and range checks as a real series. Its distance from
/// the last 20 C04 record of the store on 2026-11-22 (2026-10-21: x 0.150146, y 0.318021 arcsec,
/// UT1 - UTC -0.0413560 s) is the cost quoted in the documentation.
#[test]
fn planning_series() {
    let eop = EopSeries::planning(61_700, 61_710).unwrap();
    assert_eq!((eop.len(), eop.mjd()[0], eop.kind()[5]), (11, 61_700, EopKind::Predicted));
    let t = Epoch::<Utc>::new(61_704, 43_200.0);
    let e = eop.at(t).unwrap();
    let ut1_utc = e.ut1_tai + doppio_core::time::tai_minus_utc(61_704);
    // the zonal tides are removed at the nodes and restored at the epoch: what is left of them is
    // the error of interpolating a 5-day term linearly-ish, far below a microsecond
    assert!(ut1_utc.abs() < 1e-7, "{ut1_utc:e}");
    assert_eq!((e.xp, e.yp, e.dx, e.dy, e.kind), (0.0, 0.0, 0.0, 0.0, EopKind::Predicted));
    assert!(matches!(eop.at(Epoch::new(61_711, 0.0)), Err(Error::OutOfRange { .. })));
    assert!(EopSeries::planning(61_700, 61_702).is_err()); // fewer than four days
    // the cost on 2026-10-21 [arcsec]: sidereal rotation in |UT1 - UTC|, and the pole offset
    let rotation = 0.041_356_0 * OMEGA_EARTH / ARCSEC;
    let pole = f64::hypot(0.150_146, 0.318_021);
    assert!((rotation - 0.62).abs() < 0.005 && (pole - 0.35).abs() < 0.005, "{rotation} {pole}");
}
