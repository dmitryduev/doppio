//! NGS card reader: against an independent fixed-column parse (tools/oracle/validate_vgosdb.py)
//! and against the vgosDB form of the same sessions.

mod common;

use std::io::Read;

use common::{f64s, strs};
use doppio_validate::{NgsFile, Observations, Session};

fn committed() -> NgsFile {
    NgsFile::parse(&std::fs::read_to_string(common::data("13DEC29XU_N003.ngs")).unwrap()).unwrap()
}

/// |a - b| <= tol for every pair; NaN matches NaN. Returns the largest difference.
#[track_caller]
fn close(a: &[f64], b: &[f64], tol: f64, what: &str) -> f64 {
    assert_eq!(a.len(), b.len(), "{what}: length");
    let mut worst = 0.0f64;
    for (i, (x, y)) in a.iter().zip(b).enumerate() {
        assert!((x.is_nan() && y.is_nan()) || (x - y).abs() <= tol, "{what}[{i}]: {x:e} vs {y:e} (tol {tol:e})");
        worst = worst.max((x - y).abs());
    }
    worst
}

#[test]
fn committed_file_matches_oracle() {
    let fx = &common::fixture("vgosdb_i13363.json")["ngs"];
    let f = committed();
    assert_eq!(f.header.lines().next().unwrap(), fx["title"].as_str().unwrap());
    assert_eq!(f.header.lines().nth(1).unwrap(), "Observed delays and rates in card #2, modified errors in card #9");
    for (s, w) in f.sites.iter().zip(fx["sites"].as_array().unwrap()) {
        assert_eq!(
            (s.name.as_str(), s.xyz.to_array().to_vec(), s.axis_offset),
            (w["name"].as_str().unwrap(), f64s(&w["xyz"]), w["offset"].as_f64().unwrap())
        );
        assert_eq!(s.axis_type, doppio_validate::AxisType::from_ngs(w["axis"].as_str().unwrap()).unwrap());
    }
    assert_eq!((f.sites.len(), f.sources.len()), (2, 9));
    for (s, w) in f.sources.iter().zip(fx["sources"].as_array().unwrap()) {
        // sexagesimal -> rad: different operation order in the oracle, a few ulp (1e-15 rad = 0.2 nas)
        assert_eq!(s.name, w["name"].as_str().unwrap());
        assert!((s.ra - w["ra"].as_f64().unwrap()).abs() < 2e-15 && (s.dec - w["dec"].as_f64().unwrap()).abs() < 2e-15);
    }
    assert_eq!(
        (f.ref_freq, f.delay_type.as_str(), f.rate_type.as_str()),
        (fx["ref_freq"].as_f64().unwrap(), "GR", "PH")
    );
    let (o, w) = (&f.obs, &fx["obs"]);
    let n = o.len();
    assert_eq!(n, 31);
    assert_eq!((0..n).map(|i| o.station(i, 0).to_string()).collect::<Vec<_>>(), strs(&w["sta1"]));
    assert_eq!((0..n).map(|i| o.station(i, 1).to_string()).collect::<Vec<_>>(), strs(&w["sta2"]));
    assert_eq!((0..n).map(|i| o.source(i).to_string()).collect::<Vec<_>>(), strs(&w["src"]));
    let epochs: Vec<f64> = o.epoch.iter().flat_map(|e| [e.day() as f64, e.sec()]).collect();
    assert_eq!(epochs, w["epoch"].as_array().unwrap().iter().flat_map(f64s).collect::<Vec<_>>());
    // same decimal strings, same single IEEE conversion on both sides: exact
    for (got, key) in [
        (&o.delay, "delay"),
        (&o.delay_sigma, "delay_sigma"),
        (&o.rate, "rate"),
        (&o.rate_sigma, "rate_sigma"),
        (&o.iono_delay, "iono_delay"),
        (&o.iono_delay_sigma, "iono_delay_sigma"),
        (&o.iono_rate, "iono_rate"),
        (&o.iono_rate_sigma, "iono_rate_sigma"),
        (&o.cable[0], "cable1"),
        (&o.cable[1], "cable2"),
        (&o.temperature[0], "t1"),
        (&o.temperature[1], "t2"),
        (&o.pressure[0], "p1"),
        (&o.pressure[1], "p2"),
        (&o.humidity[0], "h1"),
        (&o.humidity[1], "h2"),
        (&f.delay_sigma_mod, "sigma_mod"),
        (&f.rate_sigma_mod, "rate_sigma_mod"),
    ] {
        close(got, &f64s(&w[key]), 0.0, key);
    }
    close(&o.delay_flag.iter().map(|&v| v as f64).collect::<Vec<_>>(), &f64s(&w["delay_flag"]), 0.0, "delay_flag");
    close(&o.iono_flag.iter().map(|&v| v as f64).collect::<Vec<_>>(), &f64s(&w["iono_flag"]), 0.0, "iono_flag");
    assert!(o.ambiguity.iter().all(|a| a.is_nan()), "dbngs leaves the ambiguity spacing blank");
    // concrete values of observation 1, read off the cards
    assert_eq!((o.epoch[0].ymd(), o.epoch[0].sec()), ((2013, 12, 29), 6.0 * 3600.0 + 14.9999870371));
    assert_eq!((o.delay[0], o.rate[0]), (10429890.50211793 / 1e9, -206014.2607117245 / 1e12));
    assert_eq!((o.delay_flag[2], f.sites[0].axis_offset, f.ref_freq), (8, 0.5188, 8212.99 * 1e6));
}

/// What must agree between the two formats of one session, and how well.
struct Agreement {
    /// For every NGS observation, the index of the same observation in the vgosDB.
    index: Vec<usize>,
    delay: f64,
    rate: f64,
    iono: f64,
    nflag: usize,
}

/// `v` reordered to NGS observation order.
fn pick(v: &[f64], index: &[usize]) -> Vec<f64> {
    index.iter().map(|&j| v[j]).collect()
}

/// NGS vs vgosDB of the same session; observations are matched by (epoch, baseline, source) because
/// the two formats order the baselines of a scan differently. Tolerances = print resolution of the
/// cards + 1 ulp of the value: delay F20.8 ns -> 0.5e-17 s + 3.5e-18 (ulp of 0.02 s);
/// seconds F14.10 -> 0.5e-10 s; rate F20.10 ps/s -> 0.5e-22, but the s/s -> ps/s -> s/s round trip
/// costs up to ~2 ulp of 2e-6 (4e-22): 1e-21; iono F20.10 ns -> 0.5e-19 s (asserted by the callers).
fn compare(ngs: &Observations, db: &Observations) -> Agreement {
    let n = ngs.len();
    assert_eq!(n, db.len());
    let key = |o: &Observations, i: usize| {
        (
            o.epoch[i].day(),
            (o.epoch[i].sec() * 1e6).round() as i64,
            o.station(i, 0).to_string(),
            o.station(i, 1).to_string(),
            o.source(i).to_string(),
        )
    };
    let by_key: std::collections::HashMap<_, _> = (0..n).map(|j| (key(db, j), j)).collect();
    assert_eq!(by_key.len(), n, "vgosDB observations are unique in (epoch, baseline, source)");
    let index: Vec<usize> = (0..n)
        .map(|i| *by_key.get(&key(ngs, i)).unwrap_or_else(|| panic!("NGS obs {i} {:?} not in the vgosDB", key(ngs, i))))
        .collect();
    for (i, &j) in index.iter().enumerate() {
        assert!((ngs.epoch[i].sec() - db.epoch[j].sec()).abs() < 0.6e-10, "obs {i} epoch");
    }
    Agreement {
        delay: close(&ngs.delay, &pick(&db.delay, &index), 1e-17, "delay"),
        rate: close(&ngs.rate, &pick(&db.rate, &index), 1e-21, "rate"),
        // only where the analyst kept the observation: for unusable ones (delay flag 8) the vgosDB
        // has iono = 0 with flag -1 while the cards keep a stale non-zero value with flag 0
        iono: (0..n)
            .filter(|&i| ngs.delay_flag[i] == 0 && db.delay_flag[index[i]] == 0)
            .map(|i| (ngs.iono_delay[i] - db.iono_delay[index[i]]).abs())
            .fold(0.0, f64::max),
        nflag: (0..n).filter(|&i| ngs.delay_flag[i] != db.delay_flag[index[i]]).count(),
        index,
    }
}

/// The committed Intensive in both formats: NGS card 02 delay == vgosDB GroupDelayFull, card 08 ==
/// Cal-SlantPathIonoGroup, card 05 == Cal-Cable, card 06 == Met (to the cards' print resolution).
#[test]
fn ngs_equals_vgosdb_intensive() {
    let f = committed();
    let s = Session::open(common::intensive()).unwrap();
    let a = compare(&f.obs, &s.obs);
    eprintln!(
        "13DEC29XU: max |NGS - vgosDB| delay {:.1e} s, rate {:.1e}, iono {:.1e} s; {} of 31 delay flags differ",
        a.delay, a.rate, a.iono, a.nflag
    );
    // NGS is database version 3, the vgosDB version 6: two observations were re-flagged in between
    assert_eq!(a.nflag, 2);
    // ... and the ionosphere calibration was recomputed: it moved by up to 1.4e-19 s
    assert!(a.iono < 2e-19, "{:e}", a.iono);
    assert!(a.index.iter().enumerate().all(|(i, &j)| i == j), "single baseline: same order");
    close(&f.obs.delay_sigma, &s.obs.delay_sigma, 0.6e-14, "delay sigma");
    close(&f.obs.rate_sigma, &s.obs.rate_sigma, 0.6e-17, "rate sigma");
    for k in 0..2 {
        close(&f.obs.cable[k], &s.obs.cable[k], 0.6e-14, "cable"); // F10.5 ns
        close(&f.obs.temperature[k], &s.obs.temperature[k], 0.6e-3, "temperature"); // F10.3 C
        close(&f.obs.pressure[k], &s.obs.pressure[k], 0.06, "pressure"); // F10.3 mbar
        close(&f.obs.humidity[k], &s.obs.humidity[k], 0.6e-5, "humidity"); // F10.3 %
    }
    assert_eq!(
        f.ref_freq,
        s.file("Observables", "RefFreq", Some("X")).unwrap().unwrap().var("RefFreq").unwrap().f64s().unwrap()[0] * 1e6
    );
}

/// The 24-h R1 of 2013-12-30 (3161 observations, 7 stations) in both formats.
#[test]
fn ngs_equals_vgosdb_r1() {
    let root = common::validation_dir();
    let (gz, db) = (root.join("ngs/13DEC30XA_N004.gz"), root.join("vgosdb/20131230-r1618_x/20131230-r1618"));
    if !gz.is_file() || !db.is_dir() {
        common::absent(&format!("{} or {} absent", gz.display(), db.display()));
        return;
    }
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(gz).unwrap()).read_to_string(&mut text).unwrap();
    let f = NgsFile::parse(&text).unwrap();
    let s = Session::open(db).unwrap();
    assert_eq!((f.obs.len(), f.sites.len()), (3161, 7));
    let a = compare(&f.obs, &s.obs);
    eprintln!(
        "13DEC30XA: max |NGS - vgosDB| delay {:.1e} s, rate {:.1e}, iono {:.1e} s; {} of 3161 delay flags differ",
        a.delay, a.rate, a.iono, a.nflag
    );
    // same database version in both: catalogue and flags agree as well
    assert_eq!(a.nflag, 0);
    assert!(a.iono < 0.6e-19, "{:e}", a.iono);
    close(&f.obs.delay_sigma, &pick(&s.obs.delay_sigma, &a.index), 0.6e-14, "delay sigma");
    let good: Vec<usize> = (0..3161).filter(|&i| f.obs.delay_flag[i] == 0).collect();
    close(
        &pick(&f.obs.iono_delay_sigma, &good),
        &good.iter().map(|&i| s.obs.iono_delay_sigma[a.index[i]]).collect::<Vec<_>>(),
        0.6e-14,
        "iono sigma",
    );
    // the card-08 flag cannot be trusted: 130 observations carry a non-zero value with flag 0 where
    // the vgosDB says "missing" (-1); all of them are unweighted by the delay flag
    let stale = (0..3161)
        .filter(|&i| f.obs.iono_flag[i] == 0 && s.obs.iono_flag[a.index[i]] == -1 && f.obs.iono_delay[i] != 0.0)
        .count();
    assert_eq!(stale, 130);
    assert!((0..3161).all(|i| s.obs.iono_flag[a.index[i]] == 0 || f.obs.delay_flag[i] != 0));
    for site in &f.sites {
        let st = s.stations.iter().find(|st| st.name == site.name).unwrap();
        assert_eq!((st.xyz, st.axis_offset, st.axis_type), (site.xyz, site.axis_offset, site.axis_type));
    }
}

/// Every downloaded NGS file (2011-2020, Intensives and 24-h sessions, AZEL and EQUA mounts) parses,
/// and what must hold for any file holds.
#[test]
fn downloaded_ngs_files_parse() {
    let dir = common::validation_dir().join("ngs");
    let mut files: Vec<_> = std::fs::read_dir(&dir)
        .into_iter()
        .flatten()
        .flatten()
        .map(|e| e.path())
        .filter(|p| p.extension().is_some_and(|x| x == "gz"))
        .collect();
    files.sort();
    if files.is_empty() {
        common::absent(&format!("no NGS files under {}", dir.display()));
    }
    for path in files {
        let mut text = String::new();
        flate2::read::GzDecoder::new(std::fs::File::open(&path).unwrap()).read_to_string(&mut text).unwrap();
        let f = NgsFile::parse(&text).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        let o = &f.obs;
        let n = o.len();
        assert!(
            n > 0
                && [
                    o.delay.len(),
                    o.rate.len(),
                    o.iono_delay.len(),
                    o.cable[1].len(),
                    o.humidity[0].len(),
                    f.delay_sigma_mod.len()
                ]
                .iter()
                .all(|&l| l == n)
        );
        // delays are bounded by the Earth's diameter / c plus clock offsets; sigmas positive; epochs ordered
        assert!(o.delay.iter().all(|d| d.abs() < 0.0426) && o.delay_sigma.iter().all(|&s| s > 0.0 && s < 1e-6));
        assert!(o.epoch.windows(2).all(|w| w[0] <= w[1]) && (0..n).all(|i| o.sta1[i] != o.sta2[i]));
        assert!(f.sites.iter().all(|s| (6.3e6..6.4e6).contains(&s.xyz.norm())) && (f.ref_freq - 8.2e9).abs() < 0.3e9);
        let equa = f.sites.iter().filter(|s| s.axis_type == doppio_validate::AxisType::Equatorial).count();
        let (good, no_met) =
            (o.delay_flag.iter().filter(|&&q| q == 0).count(), o.pressure[0].iter().filter(|p| p.is_nan()).count());
        eprintln!(
            "{:20} {n:5} obs ({good} good) {:2} sites ({equa} EQUA) {:3} sources, {no_met} obs without site-1 pressure",
            path.file_name().unwrap().to_string_lossy(),
            f.sites.len(),
            f.sources.len()
        );
    }
}
