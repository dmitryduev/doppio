//! SFXC delay tables: a real `.del` file against an independent `struct` decode, and the writer against
//! bytes produced the way pypride and SFXC produce them (tools/oracle/io_del.py).

mod common;
use common::*;
use doppio_io::del::{DelFormat, DelScan, DelTable};
use serde_json::Value;

fn unhex(v: &Value) -> Vec<u8> {
    let h = s(v).as_bytes();
    h.chunks(2).map(|c| u8::from_str_radix(std::str::from_utf8(c).unwrap(), 16).unwrap()).collect()
}

/// Byte-for-byte equality without dumping kilobytes on failure.
#[track_caller]
fn same_bytes(ours: &[u8], theirs: &[u8]) {
    let first = ours.iter().zip(theirs).position(|(a, b)| a != b);
    assert!(ours == theirs, "lengths {} / {}, first difference at byte {first:?}", ours.len(), theirs.len());
}

fn table(format: DelFormat, o: &Value) -> DelTable {
    let scans = arr(&o["scans"]).iter().map(|sc| {
        let col = |k: usize| arr(&sc["rows"]).iter().map(|r| f(&r[k])).collect::<Vec<f64>>();
        DelScan {
            scan: s(&sc["scan"]).into(),
            source: s(&sc["source"]).into(),
            mjd: sc["mjd"].as_i64().unwrap() as i32,
            time: col(0),
            u: col(1),
            v: col(2),
            w: col(3),
            delay: col(4),
            phase: col(5),
            amplitude: col(6),
        }
    });
    DelTable { format, station: s(&o["station"]).into(), source_pad: b' ', scans: scans.collect() }
}

/// EC094A_Ef.del (written by the `pride` package, 10-s rows): every number must be bit-identical to
/// the oracle's decode - it is the same 8 bytes read by two programs - and writing the table back
/// must reproduce the file byte for byte.
#[test]
fn real_file() {
    let bytes = data("EC094A_Ef.del");
    let t = DelTable::parse(&bytes).unwrap();
    let fx = fixture("del.json");
    let o = &fx["real"];
    assert_eq!((t.format, t.station.as_str(), t.source_pad), (DelFormat::V0, "Ef", 0));
    assert_eq!((o["header_size"].as_i64(), o["version"].as_i64(), s(&o["station"])), (Some(11), Some(0), "Ef"));
    assert_eq!(t.scans.len(), o["n_scans"].as_u64().unwrap() as usize);
    assert_eq!(t.scans.iter().map(DelScan::len).sum::<usize>(), o["n_rows"].as_u64().unwrap() as usize);
    for (sc, osc) in t.scans.iter().zip(arr(&o["scans"])) {
        assert_eq!(
            (sc.scan.as_str(), sc.source.as_str(), sc.mjd as i64),
            (s(&osc["scan"]), s(&osc["source"]), osc["mjd"].as_i64().unwrap())
        );
        assert_eq!(sc.len(), osc["n"].as_u64().unwrap() as usize);
        let row = |i: usize| [sc.time[i], sc.u[i], sc.v[i], sc.w[i], sc.delay[i], sc.phase[i], sc.amplitude[i]];
        for (ours, theirs) in [(row(0), &osc["first"]), (row(sc.len() - 1), &osc["last"])] {
            for k in 0..7 {
                assert_eq!(ours[k].to_bits(), f(&theirs[k]).to_bits(), "{} column {k}", sc.scan);
            }
        }
    }
    // same doubles summed in the same order: exact
    assert_eq!(t.scans.iter().flat_map(|sc| sc.delay.iter()).sum::<f64>(), f(&o["delay_sum"]));

    // values read off a hex dump: first scan No0001 on J1800+3848, MJD 60236, first row at 14:00:00 UTC,
    // Effelsberg receives 19.77 ms *before* the geocentre (delay = t_station - t_geocentre < 0)
    let first = &t.scans[0];
    assert_eq!(
        (first.scan.as_str(), first.source.as_str(), first.mjd, first.len()),
        ("No0001", "J1800+3848", 60236, 13)
    );
    assert_eq!(
        (first.time[0], first.delay[0], first.phase[0], first.amplitude[0]),
        (50400.0, -0.019767380813595314, 0.0, 1.0)
    );
    assert_eq!(format!("{}", first.epoch(0)), "2023-10-19T14:00:00.000 UTC");
    assert!(first.delay[0].abs() < 6_378_137.0 / 299_792_458.0); // within one Earth radius of light time

    same_bytes(&t.to_bytes(false).unwrap(), &bytes);
    // ... and re-reading what was written gives the same table
    assert_eq!(DelTable::parse(&t.to_bytes(false).unwrap()).unwrap(), t);
}

/// The writer against the two other writers (bytes built in Python exactly as pypride's `bindel.dump`
/// and SFXC's `generate_delay_model_calc.c` build them), for both header variants.
#[test]
fn writer_is_bit_compatible() {
    let fx = fixture("del.json");
    let legacy = table(DelFormat::Legacy, &fx["synthetic"]["legacy"]);
    let expected = unhex(&fx["synthetic"]["legacy"]["hex"]);
    assert_eq!(&expected[..7], [3, 0, 0, 0, b'H', b't', 0]); // int32 3, "Ht", NUL
    same_bytes(&legacy.to_bytes(false).unwrap(), &expected);
    assert_eq!(DelTable::parse(&expected).unwrap(), legacy);
    // the scan that starts at 23:59:58 runs past midnight: t keeps growing, the epoch rolls over
    let sc = &legacy.scans[1];
    assert_eq!((sc.time[0], sc.time[5]), (86398.0, 86403.0));
    assert_eq!((sc.epoch(5).day(), sc.epoch(5).sec()), (sc.mjd + 1, 3.0));

    let v1 = table(DelFormat::V1 { n_padding: 1 }, &fx["synthetic"]["v1"]);
    let expected = unhex(&fx["synthetic"]["v1"]["hex"]);
    assert_eq!(&expected[..15], [11, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, b'U', b'r', 0]);
    same_bytes(&v1.to_bytes(false).unwrap(), &expected);
    assert_eq!(DelTable::parse(&expected).unwrap(), v1);
    assert_eq!(v1.scans[0].scan, "No0001");
}

/// LEGACY B29: pypride's `bindel.dump` writes the phase column with the opposite sign.
#[test]
fn legacy_negate_phase() {
    let fx = fixture("del.json");
    let t = table(DelFormat::Legacy, &fx["synthetic"]["legacy"]);
    let bytes = t.to_bytes(true).unwrap();
    same_bytes(&bytes, &unhex(&fx["synthetic"]["legacy"]["hex_negated_phase"]));
    let back = DelTable::parse(&bytes).unwrap();
    let mut worst: f64 = 0.0;
    for (a, b) in t.scans.iter().zip(&back.scans) {
        assert_eq!((&a.time, &a.delay, &a.u, &a.amplitude), (&b.time, &b.delay, &b.u, &b.amplitude));
        for (p, q) in a.phase.iter().zip(&b.phase) {
            assert_eq!(*q, -*p);
            worst = worst.max((q - p).abs());
        }
    }
    // effect: twice the phase correction (here up to ~6 rad, i.e. a full turn of fringe phase)
    let largest = t.scans.iter().flat_map(|sc| sc.phase.iter()).fold(0.0f64, |m, p| m.max(p.abs()));
    println!("legacy phase sign: largest phase error {worst:.3} rad = 2 x {largest:.3} rad");
    assert_eq!(worst, 2.0 * largest);
    assert!(worst > 1.0);
}

#[test]
fn refuses_what_cannot_be_represented() {
    let fx = fixture("del.json");
    let good = table(DelFormat::Legacy, &fx["synthetic"]["legacy"]);
    let broken = |edit: &dyn Fn(&mut DelTable)| {
        let mut t = good.clone();
        edit(&mut t);
        t.to_bytes(false)
    };
    assert!(broken(&|_| {}).is_ok());
    // a data row that the reader would take for the end-of-scan marker
    assert!(broken(&|t| (t.scans[0].time[0], t.scans[0].delay[0]) = (0.0, 0.0)).is_err());
    assert!(broken(&|t| t.scans[0].time[0] = 0.0).is_ok()); // t = 0 alone is fine
    assert!(broken(&|t| t.scans[0].time[2] = 0.0).is_err()); // out of order
    assert!(broken(&|t| t.scans[0].phase[1] = f64::NAN).is_err());
    assert!(broken(&|t| t.station = "Eff".into()).is_err());
    assert!(broken(&|t| t.scans[0].source = "x".repeat(81)).is_err());
    assert!(broken(&|t| t.scans[0].source = "x".repeat(80)).is_ok());
    assert!(broken(&|t| t.scans[0].scan = "No0001".into()).is_err()); // legacy has no scan-name field
    assert!(broken(&|t| t.scans[0].phase.pop().map(|_| ()).unwrap()).is_err()); // ragged columns
    assert!(broken(&|t| t.format = DelFormat::V1 { n_padding: -1 }).is_err()); // a header `parse` refuses
    // unsupported headers
    assert!(DelTable::parse(&[5, 0, 0, 0, 0, 0, 0, 0, 0]).is_err());
    assert!(DelTable::parse(&[11, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, b'E', b'f', 0]).is_err());
    // header only: a valid, empty table
    assert!(DelTable::parse(&[3, 0, 0, 0, b'E', b'f', 0]).unwrap().scans.is_empty());
}
