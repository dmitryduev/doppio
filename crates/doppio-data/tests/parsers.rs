//! The parsers against independent oracles: ERFA and the NAIF LSK for leap seconds, SPICE's own
//! text-kernel reader for meta-kernels, SPICE's DAF routines for SPK summaries. Fixtures are
//! produced by `tools/oracle/data_{leapsec,metakernel,daf}.py`.

mod common;

use std::fs;

use common::{Scratch, big_data, data, fixture, read_data};
use doppio_core::{Body, Epoch, Tdb, Utc};
use doppio_data::daf::{SpkSegment, spk_segments};
use doppio_data::esa::{self, Mission, index_links, orbit_spks, select_by_name};
use doppio_data::{Store, eop, parse_leap_seconds, parse_meta_kernel};
use serde_json::Value;

// ---------------------------------------------------------------------------------------------
// leap seconds

/// The real IERS file (fetched 2026-11-21) against ERFA's built-in table at 335 dates around
/// every possible leap-second date since 1972, and against the 28 rows of NAIF's naif0012.tls.
/// Tolerance: none (TAI-UTC is an integer number of seconds).
#[test]
fn leap_seconds_list_matches_erfa_and_naif() {
    let table = parse_leap_seconds(&fs::read_to_string(data("leap-seconds.list")).unwrap()).unwrap();
    let oracle = fixture("leapsec.json");
    let pairs = |key: &str| -> Vec<(i32, f64)> {
        let rows = oracle[key].as_array().unwrap().iter();
        rows.map(|r| (r[0].as_i64().unwrap() as i32, r[1].as_f64().unwrap())).collect()
    };
    let erfa = pairs("erfa_dat");
    assert_eq!(erfa.len(), 335);
    for &(mjd, dtai) in &erfa {
        assert_eq!(table.tai_minus_utc(mjd), dtai, "MJD {mjd}");
        // the table built into doppio-core must agree as well
        assert_eq!(doppio_core::time::tai_minus_utc(mjd), dtai, "doppio-core, MJD {mjd}");
    }
    assert_eq!(table.table, pairs("naif0012"));

    // the validity stamps, against Python's datetime arithmetic on the same NTP numbers
    assert_eq!(&format!("{}", table.updated)[..19], oracle["updated_utc"].as_str().unwrap());
    assert_eq!(&format!("{}", table.expires)[..19], oracle["expires_utc"].as_str().unwrap());
    assert_eq!(table.expires, Epoch::<Utc>::from_ymd(2027, 6, 28, 0.0));
    assert!(table.ensure_covers(Epoch::from_ymd(2026, 11, 21, 0.0)).is_ok());
    assert!(table.ensure_covers(Epoch::from_ymd(2027, 6, 27, 86_399.0)).is_ok());
    let expired = table.ensure_covers(Epoch::from_ymd(2027, 6, 28, 0.0)).unwrap_err().to_string();
    assert!(expired.contains("expiry") && expired.contains("2027-06-28"), "{expired}");

    // installing it feeds doppio-core (same content as the built-in table, so this is safe to do
    // while other tests run)
    table.install().unwrap();
    assert_eq!(doppio_core::time::tai_minus_utc(57_753), 36.0);
    assert_eq!(doppio_core::time::tai_minus_utc(57_754), 37.0);
    assert_eq!(Epoch::<Utc>::from_ymd(2013, 12, 29, 0.0).to_tai().sec(), 35.0);
}

#[test]
fn leap_seconds_list_rejects_bad_input() {
    let good = "#$\t3992312697\n#@\t4023129600\n2272060800\t10\t# 1 Jan 1972\n2287785600\t11\t# 1 Jul 1972\n";
    let table = parse_leap_seconds(good).unwrap();
    assert_eq!(table.table, [(41_317, 10.0), (41_499, 11.0)]);
    // a negative leap second is legal
    let negative = format!("{good}2303683200 10 # 1 Jan 1973\n");
    assert_eq!(parse_leap_seconds(&negative).unwrap().table.last(), Some(&(41_683, 10.0)));

    let err = |text: &str| parse_leap_seconds(text).unwrap_err().to_string();
    assert!(err("").contains("empty"));
    assert!(err(&good.replace("#@\t4023129600\n", "")).contains("expiry"));
    assert!(err(&good.replace("#$\t3992312697\n", "")).contains("update"));
    assert!(err(&format!("{good}2272060800 12\n")).contains("ascending"));
    assert!(err(&format!("{good}2303683200 13\n")).contains("steps of one second"));
    assert!(err(&format!("{good}2303683201 12\n")).contains("0h UTC"));
    assert!(err(&format!("{good}2303683200 twelve\n")).contains("TAI-UTC"));
    assert!(err(&format!("{good}<html>\n")).contains("bad line"));
    // absurd time stamps are errors, not an overflow of the MJD (expiry line and data line)
    assert!(err(&good.replace("4023129600", "185542587100800")).contains("bad number"));
    assert!(err(&format!("{good}185542587100800 12\n")).contains("bad number"));
}

/// `update_leap_seconds` on a store that already holds the file (offline, so no network).
#[test]
fn update_leap_seconds_from_the_cache() {
    let dir = Scratch::new("leap");
    let mut store = Store::at(dir.path());
    store.offline = true;
    let now = Epoch::<Utc>::from_ymd(2026, 11, 21, 0.0);
    assert!(matches!(eop::update_leap_seconds(&store, now), Err(doppio_core::Error::Missing(_))), "offline, no copy");
    let file = store.path_of(&eop::leap_seconds());
    fs::create_dir_all(file.parent().unwrap()).unwrap();
    fs::copy(data("leap-seconds.list"), &file).unwrap();
    let table = eop::update_leap_seconds(&store, now).unwrap();
    assert_eq!(table.table.len(), 28);
    // past the expiry of the cached file, and unable to get a newer one: an error, not a guess
    let err = eop::update_leap_seconds(&store, Epoch::from_ymd(2028, 1, 1, 0.0)).unwrap_err();
    assert!(matches!(err, doppio_core::Error::OutOfRange { .. }), "{err}");
}

// ---------------------------------------------------------------------------------------------
// meta-kernels

/// Three real ESA meta-kernels against SPICE's kernel pool (`ldpool` + `gcpool`): the complete
/// ordered KERNELS_TO_LOAD list with path symbols substituted, MK_IDENTIFIER and SKD_VERSION.
#[test]
fn meta_kernels_match_the_spice_kernel_pool() {
    let oracle = fixture("metakernel.json");
    for (name, count) in [("VEX_OPS.TM", 53), ("MEX_OPS.TM", 361), ("juice_ops.tm", 139)] {
        let mk = parse_meta_kernel(&fs::read_to_string(data(name)).unwrap()).unwrap();
        let expected: Vec<&str> =
            oracle[name]["kernels"].as_array().unwrap().iter().map(|k| k.as_str().unwrap()).collect();
        assert_eq!(expected.len(), count);
        assert_eq!(mk.kernels, expected, "{name}");
        assert_eq!(mk.id.as_deref(), oracle[name]["id"].as_str(), "{name}");
        assert_eq!(mk.skd_version.as_deref(), oracle[name]["skd_version"].as_str(), "{name}");
    }
    let mex = parse_meta_kernel(&fs::read_to_string(data("MEX_OPS.TM")).unwrap()).unwrap();
    assert_eq!(mex.names_in("lsk").collect::<Vec<_>>(), ["NAIF0012.TLS"]);
    assert_eq!(mex.names_in("spk").filter(|n| n.starts_with("ORMM_T19_")).count(), 275);
    assert_eq!(mex.entries().next(), Some(("ck", "ATNM_PTR01456_260926_001.BC")));
}

// ---------------------------------------------------------------------------------------------
// SPK summaries

/// Returns the larger of the two |Epoch<Tdb> - SPICE| differences [s].
fn check_segment(seg: &SpkSegment, want: &Value, what: &str) -> f64 {
    // read from the same bytes: exact equality is the right tolerance
    assert_eq!(seg.start_et, want["start_et"].as_f64().unwrap(), "{what}");
    assert_eq!(seg.stop_et, want["stop_et"].as_f64().unwrap(), "{what}");
    assert_eq!(i64::from(seg.target.0), want["target"].as_i64().unwrap(), "{what}");
    assert_eq!(i64::from(seg.center.0), want["center"].as_i64().unwrap(), "{what}");
    assert_eq!(i64::from(seg.frame), want["frame"].as_i64().unwrap(), "{what}");
    assert_eq!(i64::from(seg.data_type), want["type"].as_i64().unwrap(), "{what}");
    assert_eq!(seg.name, want["name"].as_str().unwrap(), "{what}");
    // ET -> Epoch<Tdb> against SPICE's TDB calendar string. Tolerance 3 us: the string is
    // rounded to 1 us, and an f64 of seconds past J2000 resolves 1 us only (ulp 0.95 us in 2150).
    let mut worst = 0.0f64;
    for (epoch, key) in [(seg.start(), "start_tdb"), (seg.stop(), "stop_tdb")] {
        let spice = Epoch::<Tdb>::parse(want[key].as_str().unwrap()).unwrap();
        assert!((epoch - spice).abs() < 3e-6, "{what} {key}: {epoch:.6} vs {spice:.6}");
        worst = worst.max((epoch - spice).abs());
    }
    worst
}

fn check_file(segments: &[SpkSegment], want: &Value, what: &str) {
    assert_eq!((want["nd"].as_i64(), want["ni"].as_i64()), (Some(2), Some(6)));
    assert_eq!(segments.len() as u64, want["count"].as_u64().unwrap(), "{what}");
    let mut worst = 0.0f64;
    if let Some(all) = want["segments"].as_array() {
        for (seg, w) in segments.iter().zip(all) {
            worst = worst.max(check_segment(seg, w, what));
        }
    } else {
        for i in 0..3 {
            worst = worst.max(check_segment(&segments[i], &want["first"][i], what));
            worst = worst.max(check_segment(&segments[segments.len() - 3 + i], &want["last"][i], what));
        }
    }
    eprintln!("{what}: {} segments, summaries exact, max |Epoch<Tdb> - SPICE| = {worst:.1e} s", segments.len());
    // Python's sum() is compensated, a plain Rust sum is not: 1e-12 relative
    for (key, sum) in [
        ("sum_start_et", segments.iter().map(|s| s.start_et).sum::<f64>()),
        ("sum_stop_et", segments.iter().map(|s| s.stop_et).sum::<f64>()),
    ] {
        let w = want[key].as_f64().unwrap();
        assert!((sum - w).abs() <= 1e-12 * w.abs(), "{what} {key}: {sum} vs {w}");
    }
}

/// Small real kernels against SPICE (`dafgs`/`dafus`/`dafgn`): a little-endian file with the
/// old `NAIF/DAF` id word, and the head of ESA's DE405.BSP, a big-endian pre-N0052 file with
/// no byte-order string at all.
#[test]
fn spk_summaries_match_spice() {
    let oracle = fixture("daf.json");
    let estrack = spk_segments(&data("ESTRACK_V07.BSP")).unwrap();
    check_file(&estrack, &oracle["tests/data/ESTRACK_V07.BSP"], "ESTRACK_V07");
    assert_eq!(estrack.len(), 18);
    assert!(estrack.iter().all(|s| s.center == Body::EARTH && s.data_type == 8));

    let raw = read_data("DE405_first11records.BSP");
    assert_eq!((&raw[..8], &raw[88..96]), (&b"NAIF/DAF"[..], &[0u8; 8][..]));
    let de405 = spk_segments(&data("DE405_first11records.BSP")).unwrap();
    check_file(&de405, &oracle["tests/data/DE405_first11records.BSP"], "DE405");
    let targets: Vec<i32> = de405.iter().map(|s| s.target.0).collect();
    assert_eq!(targets, [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 301, 399, 199, 299, 499]);

    // the same file with the byte-order string that newer big-endian files carry
    let dir = Scratch::new("daf");
    let mut tagged = raw.clone();
    tagged[88..96].copy_from_slice(b"BIG-IEEE");
    fs::write(dir.path().join("big.bsp"), &tagged).unwrap();
    assert_eq!(spk_segments(&dir.path().join("big.bsp")).unwrap(), de405);

    // coverage predicates
    let seg = &estrack[0];
    let t = |y| Epoch::<Tdb>::from_ymd(y, 1, 1, 0.0);
    assert!(seg.covers(t(1950), t(2050)) && !seg.covers(t(1949), t(2000)) && !seg.covers(t(2000), t(2051)));
    assert!(seg.intersects(t(1900), t(1950)) && seg.intersects(t(2050), t(2100)));
    assert!(!seg.intersects(t(1900), t(1949)) && !seg.intersects(t(2051), t(2100)));
}

#[test]
fn spk_reader_rejects_what_is_not_an_spk() {
    let dir = Scratch::new("notspk");
    let write = |name: &str, bytes: &[u8]| {
        fs::write(dir.path().join(name), bytes).unwrap();
        spk_segments(&dir.path().join(name)).unwrap_err().to_string()
    };
    let spk = read_data("ESTRACK_V07.BSP");
    assert!(write("page.bsp", &[b'<'; 4096]).contains("not an SPK"));
    assert!(write("short.bsp", &spk[..500]).contains("record 1"));
    assert!(write("headless.bsp", &spk[..1024]).contains("record 12"));
    let mut pck = spk.clone();
    pck[..8].copy_from_slice(b"DAF/PCK ");
    assert!(write("earth.bpc", &pck).contains("not an SPK"));
    let mut odd = spk.clone();
    odd[12..16].copy_from_slice(&5i32.to_le_bytes()); // NI of a binary PCK
    assert!(write("ni5.bsp", &odd).contains("NI = 5"));
    let mut looped = spk;
    looped[11 * 1024..11 * 1024 + 8].copy_from_slice(&12f64.to_le_bytes()); // NEXT points at itself
    assert!(write("loop.bsp", &looped).contains("loop"));
    let mut far = read_data("ESTRACK_V07.BSP");
    far[11 * 1024..11 * 1024 + 8].copy_from_slice(&1e300f64.to_le_bytes()); // NEXT far outside the file
    assert!(write("far.bsp", &far).contains("beyond the end"));
    assert!(spk_segments(&dir.path().join("absent.bsp")).is_err());
}

/// Full-size kernels (skipped when not under `$DOPPIO_DATA`): DE440s (type 2, 14 segments), the
/// ESOC orbits of GR035 and EM081c as type 19 (one segment) and type 18 (1814 segments, i.e.
/// 73 chained summary records).
#[test]
fn big_spk_summaries_match_spice() {
    let oracle = fixture("daf.json");
    for rel in [
        "kernels/de440s.bsp",
        "esa/MARS-EXPRESS/spk/ORMM_T19_131201000000_01033.BSP",
        "esa/VENUS-EXPRESS/spk/ORVV_T19_110301000000_00357.BSP",
        "esa/VENUS-EXPRESS/spk/ORVV__110301000000_00357.BSP",
    ] {
        let Some(path) = big_data(rel) else { continue };
        check_file(&spk_segments(&path).unwrap(), &oracle[rel], rel);
    }
}

// ---------------------------------------------------------------------------------------------
// which orbit files for a time span

fn day(y: i32, m: u32, d: u32) -> i32 {
    doppio_core::time::mjd_from_ymd(y, m, d)
}

/// Selection by file name on the real MEX meta-kernel (361 kernels, 287 SPKs).
#[test]
fn select_mex_spks_for_gr035_by_name() {
    let mk = parse_meta_kernel(&fs::read_to_string(data("MEX_OPS.TM")).unwrap()).unwrap();
    let spks: Vec<&str> = mk.names_in("spk").collect();
    assert_eq!(spks.len(), 287);
    // GR035: 2013-12-28 18 UT .. 2013-12-29 19 UT
    let picked = select_by_name(&spks, day(2013, 12, 28), day(2013, 12, 29));
    assert_eq!(
        picked,
        [
            "DE405.BSP",
            "EARTHSTNS_ITRF93_050714.BSP",
            "ESTRACK_V07.BSP",
            "EARTHSTNS_RU_20210706.BSP",
            "MAR097_030101_300101_V0001.BSP",
            "MEX_ASPERA_STRUCT_V12.BSP",
            "MEX_RELAY_LOCATIONS_V03.BSP",
            "MEX_PFS_ROIS_V01.BSP",
            "MEX_STRUCT_V01.BSP",
            "C2013A1_S105_MERGED.BSP",
            "ORHM_______________00038.BSP",
            "ORMM_T19_131201000000_01033.BSP",
        ]
    );
    let orbit = |first, last| -> Vec<&str> {
        select_by_name(&spks, first, last).into_iter().filter(|n| n.starts_with("ORMM_T19_")).collect()
    };
    // across the turn of the year both monthly files are needed
    assert_eq!(
        orbit(day(2013, 12, 31), day(2014, 1, 1)),
        ["ORMM_T19_131201000000_01033.BSP", "ORMM_T19_140101000000_01041.BSP"]
    );
    // the first file of the series starts on 2003-12-22: nothing before
    assert!(orbit(day(2003, 6, 2), day(2003, 6, 3)).is_empty());
    assert_eq!(orbit(day(2003, 12, 25), day(2003, 12, 25)), ["ORMM_T19_031222180906_00052.BSP"]);
    // the last one is open-ended (it carries a short prediction): the DAF check has the last word
    assert_eq!(orbit(day(2030, 1, 1), day(2030, 1, 2)), ["ORMM_T19_261101000000_01981.BSP"]);
}

/// The name-based choice must be a superset of the truth: on every day that SPICE says a
/// monthly ESOC file covers, that file is among the candidates (coverage from `daf.json`).
#[test]
fn name_selection_contains_the_real_coverage() {
    let oracle = fixture("daf.json");
    let index_url = "https://spiftp.esac.esa.int/data/SPICE/VENUS-EXPRESS/kernels/spk/";
    let vex_index = index_links(&fs::read_to_string(data("vex_spk_index.html")).unwrap(), index_url);
    let vex: Vec<&str> = vex_index.iter().map(String::as_str).filter(|n| n.starts_with("ORVV_T19_")).collect();
    assert_eq!(vex.len(), 105, "monthly VEX orbit files in the directory listing");
    let mk = parse_meta_kernel(&fs::read_to_string(data("MEX_OPS.TM")).unwrap()).unwrap();
    let mex: Vec<&str> = mk.names_in("spk").collect();

    for (names, rel, file) in [
        (&mex, "esa/MARS-EXPRESS/spk/ORMM_T19_131201000000_01033.BSP", "ORMM_T19_131201000000_01033.BSP"),
        (&vex, "esa/VENUS-EXPRESS/spk/ORVV_T19_110301000000_00357.BSP", "ORVV_T19_110301000000_00357.BSP"),
    ] {
        let seg = &oracle[rel]["segments"][0];
        let start = Epoch::<Tdb>::parse(seg["start_tdb"].as_str().unwrap()).unwrap();
        let stop = Epoch::<Tdb>::parse(seg["stop_tdb"].as_str().unwrap()).unwrap();
        // the real coverage starts hours before the date in the name
        assert!(start.day() < esa_start_day(file), "{file}");
        for d in start.day()..=stop.day() {
            assert!(select_by_name(names, d, d).contains(&file), "{file} on MJD {d}");
        }
    }
    // the observing days of the 2012 paper select exactly the files of the vex-em081 pack
    for (date, file) in [
        (day(2010, 8, 23), "ORVV_T19_100801000000_00320.BSP"),
        (day(2010, 9, 20), "ORVV_T19_100901000000_00327.BSP"),
        (day(2011, 3, 28), "ORVV_T19_110301000000_00357.BSP"),
    ] {
        assert_eq!(select_by_name(&vex, date, date), [file]);
    }
}

fn esa_start_day(name: &str) -> i32 {
    match esa::name_coverage(name) {
        Some(esa::NameCoverage::Start { day, .. }) => day,
        other => panic!("{name}: {other:?}"),
    }
}

/// `orbit_spks` end to end without network: a store holding a meta-kernel and a real kernel as
/// user files, driven through a made-up mission whose "spacecraft" is the Kiruna antenna.
#[test]
fn orbit_spks_from_a_populated_store() {
    let dir = Scratch::new("orbit");
    let kiruna = Mission {
        name: "KIRUNA",
        dir: "TEST",
        mk: "test.tm",
        body: Body(399_500),
        orbit_prefixes: &["ESTRACK_"],
        orbit_from_index: false,
    };
    fs::create_dir_all(dir.path().join("esa/TEST/mk")).unwrap();
    fs::create_dir_all(dir.path().join("esa/TEST/spk")).unwrap();
    fs::write(
        dir.path().join("esa/TEST/mk/test.tm"),
        "KPL/MK\n\\begindata\nPATH_VALUES = ( '..' )\nPATH_SYMBOLS = ( 'KERNELS' )\n\
         KERNELS_TO_LOAD = ( '$KERNELS/lsk/NAIF0012.TLS'\n '$KERNELS/spk/DE405.BSP'\n\
         '$KERNELS/spk/ESTRACK_V07.BSP' )\n\\begintext\n",
    )
    .unwrap();
    fs::copy(data("ESTRACK_V07.BSP"), dir.path().join("esa/TEST/spk/ESTRACK_V07.BSP")).unwrap();
    let mut store = Store::at(dir.path());
    store.offline = true;

    let t = |y, m, d| Epoch::<Utc>::from_ymd(y, m, d, 0.0);
    let paths = orbit_spks(&store, &kiruna, t(2013, 12, 28), t(2013, 12, 29)).unwrap();
    assert_eq!(paths, [dir.path().join("esa/TEST/spk/ESTRACK_V07.BSP")]);
    // the file ends on 2050-01-01 TDB: a span reaching beyond is not covered
    let err = orbit_spks(&store, &kiruna, t(2049, 12, 31), t(2050, 1, 2)).unwrap_err();
    assert!(matches!(err, doppio_core::Error::OutOfRange { .. }), "{err}");
    // a body the file does not contain
    let mex = Mission { body: Body::MEX, ..kiruna };
    assert!(orbit_spks(&store, &mex, t(2013, 12, 28), t(2013, 12, 29)).is_err());
    // a kernel that is not in the store cannot be fetched offline
    let other = Mission { orbit_prefixes: &["DE405"], ..kiruna };
    let err = orbit_spks(&store, &other, t(2013, 12, 28), t(2013, 12, 29)).unwrap_err();
    assert!(matches!(err, doppio_core::Error::Missing(_)), "{err}");

    assert_eq!(esa::mission("mex").unwrap().body, Body::MEX);
    assert_eq!(esa::mission("VENUS-EXPRESS").unwrap().body, Body::VEX);
    assert!(esa::mission("voyager").is_err());
}
