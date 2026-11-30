//! Size of each legacy-input switch of this crate, measured on real data. Reference values come
//! from `tools/oracle/data_legacy.py` (independent parsing, fixed-width slicing, system gzip).

mod common;

use std::collections::HashMap;
use std::fs;

use common::{Scratch, data, fixture};
use doppio_core::constants::{ARCSEC, C, K_ION, OMEGA_EARTH, R_EARTH};
use doppio_core::{Epoch, Utc};
use doppio_data::eop::{C04Series, c04};
use doppio_data::media::{IonexCenter, ionex, legacy_ionex};
use doppio_data::{Resource, Store};

/// (x ["], y ["], UT1-UTC [s]) by MJD from an excerpt of a C04 file. `new_format` is the
/// 21-column layout of 20 C04 (`Y M D H MJD x y UT1-UTC ...`); the older series are
/// `Y M D MJD x y UT1-UTC ...`.
fn c04_rows(name: &str, new_format: bool) -> HashMap<i32, [f64; 3]> {
    let text = fs::read_to_string(data(name)).unwrap();
    let mut rows = HashMap::new();
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.len() < 14 || f[0].len() != 4 || f[0].parse::<u32>().is_err() {
            continue; // header
        }
        let at = if new_format { 4 } else { 3 };
        let num = |i: usize| f[i].parse::<f64>().unwrap();
        rows.insert(num(at) as i32, [num(at + 1), num(at + 2), num(at + 3)]);
    }
    rows
}

/// `C04Series::Legacy*` versus the default 20 C04 on the observing dates of the two papers:
/// polar motion and UT1-UTC differences from the real series (excerpts fetched 2026-11-21).
/// Compared with the oracle to 1e-6 mas / us (both sides subtract the same 6-7 decimal numbers).
#[test]
fn legacy_c04_series_versus_20_c04() {
    // the switch selects the right file for each series
    let url = |s| c04(s).urls[0].clone();
    assert!(url(C04Series::C20).ends_with("/eop/eopc04/eopc04.1962-now"));
    assert!(url(C04Series::LegacyC14).ends_with("/eop/eopc04_14/eopc04_IAU2000.62-now"));
    assert!(url(C04Series::LegacyC08).ends_with("/eop/eopc04_08/eopc04_IAU2000.62-now"));
    assert!(url(C04Series::LegacyC05).ends_with("/eop/eopc04_05/eopc04_IAU2000.62-now"));
    assert!(c04(C04Series::C20).max_age.is_some() && c04(C04Series::LegacyC14).max_age.is_none());
    for (series, title) in [("05", "EOP (IERS) 05 C04"), ("08", "EOP (IERS) 08 C04"), ("14", "EOP (IERS) 14 C04")] {
        assert!(fs::read_to_string(data(&format!("c04_{series}_excerpt.txt"))).unwrap().contains(title));
    }

    let current = c04_rows("c04_20_excerpt.txt", true);
    let oracle = &fixture("legacy.json")["eop_minus_c04_20"];
    let dates = [
        ("2010-08-23", 55_431),
        ("2010-09-20", 55_459),
        ("2011-03-28", 55_648),
        ("2013-12-28", 56_654),
        ("2013-12-29", 56_655),
    ];
    let mut measured = HashMap::new();
    let mut compared = 0;
    for series in ["05", "08", "14"] {
        let legacy = c04_rows(&format!("c04_{series}_excerpt.txt"), false);
        for (date, mjd) in dates {
            let Some(old) = legacy.get(&mjd) else { continue }; // 05 C04 ends in 2012
            let new = current[&mjd];
            let (dx, dy, dut) = ((old[0] - new[0]) * 1e3, (old[1] - new[1]) * 1e3, (old[2] - new[2]) * 1e6);
            eprintln!("{series} C04 - 20 C04 on {date}: dx {dx:+.3} mas, dy {dy:+.3} mas, dUT1 {dut:+.1} us");
            let want = &oracle[format!("{series}@{date}")];
            for (got, key) in [(dx, "dx_mas"), (dy, "dy_mas"), (dut, "dut1_us")] {
                assert!((got - want[key].as_f64().unwrap()).abs() < 1e-6, "{series}@{date} {key}");
            }
            measured.insert((series, date), (dx, dy, dut));
            compared += 1;
        }
    }
    assert_eq!(compared, 3 + 5 + 5);

    // the headline numbers quoted in the documentation of `C04Series`
    let dut = |series, date| measured[&(series, date)].2;
    let close = |a: f64, b: f64| (a - b).abs() < 0.06;
    assert!(close(dut("14", "2010-08-23"), -40.7) && close(dut("14", "2010-09-20"), -50.3));
    assert!(close(dut("14", "2011-03-28"), 139.8), "the 14 C04 outlier on the EM081c day");
    assert!(close(dut("14", "2013-12-28"), -10.1) && close(dut("14", "2013-12-29"), -11.7));
    assert!(close(dut("08", "2013-12-28"), 4.3) && close(dut("08", "2013-12-29"), 3.4));
    assert!(close(dut("08", "2011-03-28"), -21.9) && close(dut("05", "2011-03-28"), 6.0));
    assert!(close(dut("05", "2010-08-23"), -44.2) && close(dut("05", "2010-09-20"), -49.9));
    // polar motion never differs by more than 0.12 mas on these dates
    assert!(measured.values().all(|&(dx, dy, _)| dx.abs() < 0.12 && dy.abs() < 0.12));

    // what 140 us of UT1 means: Earth rotation angle, displacement at the equator, delay
    let angle = 139.8e-6 * OMEGA_EARTH; // rad
    let shift = angle * R_EARTH; // m
    eprintln!(
        "14 C04 on 2011-03-28: {:.2} mas of rotation, {:.1} cm at the equator, {:.0} ps",
        angle / ARCSEC * 1e3,
        shift * 100.0,
        shift / C * 1e12
    );
    assert!((angle / ARCSEC * 1e3 - 2.10).abs() < 0.01 && (shift - 0.065).abs() < 0.001);
}

/// TEC maps of an IONEX file: one vector of grid values per epoch, in 0.1 TECU (EXPONENT -1).
fn ionex_maps(text: &str) -> Vec<Vec<i32>> {
    let mut maps = Vec::new();
    let mut inside = false;
    for line in text.lines() {
        let label = line.get(60..).unwrap_or("").trim();
        match label {
            "EXPONENT" => assert_eq!(line[..6].trim(), "-1"),
            "START OF TEC MAP" => {
                maps.push(Vec::new());
                inside = true;
            }
            "END OF TEC MAP" => inside = false,
            "EPOCH OF CURRENT MAP" | "LAT/LON1/LON2/DLON/H" => {}
            _ if inside => {
                // data lines are 16 I5 fields and may run into the label columns
                maps.last_mut().unwrap().extend(line.split_whitespace().map(|v| v.parse::<i32>().unwrap()));
            }
            _ => {}
        }
    }
    maps
}

/// `legacy_ionex` (IGS combined, pypride's choice) versus the default CODE map for 2013-12-28,
/// the first day of GR035: both real `.Z` files go through the store (as user files, inflated
/// on first use) and are differenced over the whole globe at the 13 common epochs.
#[test]
fn legacy_igs_ionosphere_versus_code() {
    let dir = Scratch::new("ionex");
    let mut store = Store::at(dir.path());
    store.offline = true;
    let day = Epoch::<Utc>::from_ymd(2013, 12, 28, 0.0);
    let (code, igs) = (ionex(IonexCenter::Code, false, day).unwrap(), legacy_ionex(day).unwrap());
    assert_eq!((code.path.as_str(), igs.path.as_str()), ("ionex/2013/codg3620.13i.Z", "ionex/2013/igsg3620.13i.Z"));
    let load = |r: &Resource, sample: &str| {
        let raw = dir.path().join(&r.path);
        fs::create_dir_all(raw.parent().unwrap()).unwrap();
        fs::copy(data(sample), raw).unwrap();
        ionex_maps(&fs::read_to_string(store.fetch(r).unwrap()).unwrap())
    };
    let (code, igs) = (load(&code, "CODG3620.13I.Z"), load(&igs, "igsg3620.13i.Z"));
    assert_eq!((code.len(), igs.len()), (13, 13));

    let mut diffs = Vec::new();
    for (a, b) in igs.iter().zip(&code) {
        assert_eq!((a.len(), b.len()), (71 * 73, 71 * 73), "2.5 x 5 degree grid");
        diffs.extend(a.iter().zip(b).filter(|(a, b)| **a != 9999 && **b != 9999).map(|(a, b)| (a - b) as f64 * 0.1));
    }
    let n = diffs.len() as f64;
    let mean = diffs.iter().sum::<f64>() / n;
    let rms = (diffs.iter().map(|d| d * d).sum::<f64>() / n).sqrt();
    let max = diffs.iter().fold(0.0f64, |m, d| m.max(d.abs()));
    // zenith group delay per TECU at 8.4 GHz [ps]
    let ps_per_tecu = K_ION * 1e16 / 8.4e9f64.powi(2) * 1e12;
    eprintln!(
        "IGS - CODE, 2013-12-28: mean {mean:+.2} TECU, rms {rms:.2} TECU ({:.0} ps at 8.4 GHz), max {max:.1} TECU ({:.0} ps)",
        rms * ps_per_tecu,
        max * ps_per_tecu
    );

    let oracle = &fixture("legacy.json")["ionex_igs_minus_code_2013_362"];
    assert_eq!(diffs.len() as u64, oracle["points"].as_u64().unwrap());
    // same integers, same formula: 1e-9 relative leaves room for summation order only
    for (got, key) in [(mean, "mean_tecu"), (rms, "rms_tecu"), (max, "max_tecu"), (ps_per_tecu, "ps_per_tecu_8400mhz")]
    {
        let want = oracle[key].as_f64().unwrap();
        assert!((got - want).abs() < 1e-9 * want.abs(), "{key}: {got} vs {want}");
    }
    // the numbers quoted in the documentation of `legacy_ionex`
    assert!((mean - 0.65).abs() < 0.01 && (rms - 1.68).abs() < 0.01 && (max - 10.9).abs() < 0.01);
    assert!((rms * ps_per_tecu - 32.0).abs() < 0.5 && (max * ps_per_tecu - 208.0).abs() < 0.5);
}
