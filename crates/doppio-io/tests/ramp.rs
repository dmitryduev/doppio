//! Legacy ramp tables against a literal Python re-implementation of the legacy reader and lookup
//! (tools/oracle/io_ramp.py), the GR035 uplink history around the Phobos fly-by, and the
//! cross-check of `ramp.mex` against the ramp group of the real DSN ODF of the same pass.

// number literals below are copied digit for digit from the data files
#![allow(clippy::excessive_precision)]

mod common;
use common::*;
use doppio_core::{Epoch, Tdb, Utc};
use doppio_io::Odf;
use doppio_io::ramp::{CarrierKind, OnboardRamp, UplinkTable, parse_sc_freq};

fn utc(text: &str) -> Epoch<Utc> {
    Epoch::parse(text).unwrap()
}

/// Seconds of day: the oracle builds them from `datetime` fields (`second + microsecond * 1e-6`),
/// the parser reads the decimal seconds directly; both are within 1 ulp(86400) = 1.5e-11 s of the
/// text, so 1e-10 s is a strict bound (a microsecond of ramp time is 0.5 mHz at 500 Hz/s).
const T_TOL: f64 = 1e-10;

#[test]
fn rows_match_legacy_reader() {
    let fx = fixture("ramp.json");
    for (name, n, stations) in [
        ("ramp.mex", 187, vec!["NWNORCIA", "MALARGUE", "DSS63", "DSS14", "CEBREROS"]),
        ("ramp.vex", 167, vec!["CEBREROS", "NWNORCIA"]),
    ] {
        let t = UplinkTable::parse(&text(name)).unwrap();
        let rows = arr(&fx[name]["rows"]);
        assert_eq!((t.rows.len(), rows.len()), (n, n), "{name}");
        assert_eq!(t.stations(), stations);
        for (r, o) in t.rows.iter().zip(rows) {
            same_epoch(r.segment.start, &o["start"], T_TOL, name);
            same_epoch(r.segment.end, &o["end"], T_TOL, name);
            // 17-significant-digit decimals: the same double on both sides
            assert_eq!(
                (r.segment.f0, r.segment.rate, r.station.as_str()),
                (f(&o["f0"]), f(&o["rate"]), s(&o["station"]))
            );
        }
    }
}

/// The uplink history around the Phobos closest approach, received at DSS-63 at 07:09 UTC on
/// 2013-12-29 and transmitted one round-trip light time (23 min 09 s) earlier.
#[test]
fn gr035_uplink_around_flyby() {
    let t = UplinkTable::parse(&text("ramp.mex")).unwrap();

    // transmit time of the two-way sample received 07:09:00.5 (MaRS level-2, column 6)
    let row = t.row_at(utc("2013-12-29T06:45:51.274"), false).unwrap();
    assert_eq!((row.station.as_str(), row.segment.f0, row.segment.rate), ("DSS63", 7_166_485_744.0, 0.0));
    assert_eq!((row.segment.start, row.segment.end), (utc("2013-12-29T03:25:03"), utc("2013-12-29T07:03:36")));

    // 07:04:00 UTC: DSS-63 leaves the track frequency for the start frequency of its next acquisition
    // sweep, 43.78 kHz lower, and stays there until 07:52:30 (the coherent downlink is lost meanwhile:
    // the DSN two-way Doppler and the Ht detections both stop at 07:25 and resume after 08:16)
    let row = t.row_at(utc("2013-12-29T07:09:00"), false).unwrap();
    assert_eq!((row.station.as_str(), row.segment.f0, row.segment.rate), ("DSS63", 7.1664419636242456e+09, 0.0));
    assert_eq!((row.segment.start, row.segment.end), (utc("2013-12-29T07:04:00"), utc("2013-12-29T07:52:30")));
    close(row.segment.f0 - 7_166_485_744.0, -43_780.375_754, 2e-6, "retune step [Hz]");

    // the same through doppio_core::Ramp, one per uplink station
    let dss63 = t.ramp("DSS63").unwrap();
    assert_eq!(dss63.segments().len(), 26);
    assert_eq!(dss63.freq(utc("2013-12-29T06:45:51.274")).unwrap(), 7_166_485_744.0);
    assert_eq!(dss63.freq(utc("2013-12-29T07:09:00")).unwrap(), 7.1664419636242456e+09);
    // exactly on a boundary the later segment wins
    assert_eq!(dss63.freq(utc("2013-12-29T07:04:00")).unwrap(), 7.1664419636242456e+09);
    assert_eq!(t.row_at(utc("2013-12-29T07:04:00"), false).unwrap().segment.start, utc("2013-12-29T07:04:00"));
    // New Norcia was the uplink before the DSS-63 sweep of 03:21:27
    let nno = t.row_at(utc("2013-12-29T01:00:00"), false).unwrap();
    assert_eq!((nno.station.as_str(), nno.segment.f0), ("NWNORCIA", 7.1664450429921780e+09));
    assert!(t.ramp("DSS63").unwrap().freq(utc("2013-12-29T01:00:00")).is_err());
    assert!(t.ramp("PARKES").is_err());
    assert_eq!(t.ramp("NWNORCIA").unwrap().segments().len(), 59);

    // The 03:21-03:25 acquisition sweep is continuous: each segment starts where the previous one
    // ends. Tolerance 1e-5 Hz: the rate is tabulated to 1e-9 Hz/s over at most 96 s (1e-7 Hz) and the
    // frequencies are doubles near 7.2e9 (ulp 9.5e-7 Hz).
    let sweep: Vec<_> = dss63
        .segments()
        .iter()
        .filter(|g| g.start >= utc("2013-12-29T03:21:27") && g.end <= utc("2013-12-29T07:03:36"))
        .collect();
    assert_eq!(sweep.len(), 8);
    for w in sweep.windows(2) {
        assert_eq!(w[0].end, w[1].start);
        close(w[0].f0 + w[0].rate * w[1].start.since(w[0].start), w[1].f0, 1e-5, "sweep continuity");
    }
    assert_eq!(
        sweep.iter().map(|g| g.rate).collect::<Vec<_>>(),
        [-1000.0, 0.0, 0.0, 0.0, 500.0, -499.999999999, -496.693965447, 0.0]
    );
    // cycles transmitted during the sweep = exact integral of the piecewise-linear frequency:
    // compare with the trapezoid over each segment (same formula, independent bookkeeping).
    // 216 s x 7.2e9 Hz = 1.5e12 cycles, ulp 2.4e-4: allow 1e-2 cycle.
    let (a, b) = (utc("2013-12-29T03:21:27"), utc("2013-12-29T03:25:03"));
    let trapezoid: f64 =
        sweep[..7].iter().map(|g| (g.f0 + 0.5 * g.rate * g.end.since(g.start)) * g.end.since(g.start)).sum();
    close(dss63.cycles(a, b).unwrap(), trapezoid, 1e-2, "cycles over the sweep");
}

/// Default lookup vs LEGACY B14 (first match in file order, closed intervals).
#[test]
fn lookup_and_legacy_first_match() {
    let t = UplinkTable::parse(&text("ramp.mex")).unwrap();
    let fx = fixture("ramp.json");
    let mut ambiguous = 0;
    for p in arr(&fx["ramp.mex"]["probes"]) {
        let (what, when) = (s(&p["text"]), utc(s(&p["text"])));
        let covering = arr(&p["stations_covering"]);
        let legacy = t.row_at(when, true);
        match p["legacy"].as_object() {
            None => assert!(legacy.is_err(), "{what}"),
            Some(o) => {
                let row = legacy.as_ref().unwrap();
                assert_eq!(
                    (row.station.as_str(), row.segment.f0, row.segment.rate),
                    (s(&o["station"]), f(&o["f0"]), f(&o["rate"])),
                    "{what}"
                );
                same_epoch(row.segment.start, &o["start"], T_TOL, what);
                // the legacy instantaneous frequency f0 + df * (t - t_start); both sides are the same
                // double expression up to the rounding of (t - t_start): 1 ulp at 7.2e9 Hz = 9.5e-7 Hz
                let freq = row.segment.f0 + row.segment.rate * when.since(row.segment.start);
                close(freq, f(&o["freq"]), 2e-6, what);
            }
        }
        let default = t.row_at(when, false);
        match covering.len() {
            0 => assert!(default.is_err(), "{what}"),
            1 => assert_eq!(default.unwrap().station, s(&covering[0]), "{what}"),
            _ => {
                // two stations claim the instant: the default refuses, the legacy rule picks one silently
                let message = default.unwrap_err().to_string();
                assert!(
                    message.contains("ambiguous") && message.contains("NWNORCIA") && message.contains("CEBREROS"),
                    "{message}"
                );
                assert_eq!(t.row_at(when, true).unwrap().station, "NWNORCIA");
                ambiguous += 1;
            }
        }
    }
    assert_eq!(ambiguous, 1);

    // size of the legacy defect: the one inter-station overlap of the table, `ramp.mex` lines 75-76
    let overlaps = arr(&fx["ramp.mex"]["overlaps"]);
    assert_eq!(overlaps.len(), 1);
    let (a, b) = (&overlaps[0]["a"], &overlaps[0]["b"]);
    assert_eq!((s(&a[0]), s(&b[0])), ("NWNORCIA", "CEBREROS"));
    // 2014-07-21 23:00:06 .. 2014-07-22 17:00:00: 17 h 59 min 54 s during which the legacy lookup
    // silently assumes New Norcia; the two rows carry the same frequency, so the error is "only"
    // the uplink station (New Norcia vs Cebreros: ~12,700 km apart)
    let seconds = (f(&a[2][0]) - f(&a[1][0])) * 86_400.0 + f(&a[2][1]) - f(&a[1][1]);
    println!("legacy first-match: {seconds} s of ambiguous uplink, frequency difference {} Hz", f(&a[3]) - f(&b[3]));
    assert_eq!((seconds, f(&a[3]) - f(&b[3])), (64_794.0, 0.0));
    // at a boundary with a frequency step the two rules differ by the step: 07:04:00, -43.78 kHz
    let (new, old) =
        (t.row_at(utc("2013-12-29T07:04:00"), false).unwrap(), t.row_at(utc("2013-12-29T07:04:00"), true).unwrap());
    close(new.segment.f0 - old.segment.f0, -43_780.375_754, 2e-6, "boundary rule");
}

/// `ramp.mex` vs the DSN's own record: the DSS-63 rows are the ramp group of the ODF of that pass.
#[test]
fn ramp_mex_is_the_odf_ramp_group() {
    let table = UplinkTable::parse(&text("ramp.mex")).unwrap();
    let mex: Vec<_> = table.rows.iter().filter(|r| r.station == "DSS63").map(|r| r.segment).collect();
    let odf = Odf::parse(&data("m00odf0l1a_odf_133630350_00.trimmed.dat")).unwrap();
    let group = &odf.ramps[0];
    assert_eq!((group.station, group.segments.len(), mex.len()), (63, 27, 26));
    // ODF segment 5 (00:45:32 - 03:21:27, exciter parked at the sweep start frequency while New
    // Norcia was the uplink) is the only one without a DSS63 row in ramp.mex
    let parked = group.segments[5];
    assert_eq!((parked.start, parked.end), (utc("2013-12-29T00:45:32"), utc("2013-12-29T03:21:27")));
    close(parked.f0, 7_166_543_426.620_683, 1e-6, "parked frequency");
    let rest: Vec<_> = group.segments.iter().enumerate().filter(|(i, _)| *i != 5).map(|(_, g)| *g).collect();
    for (k, (a, b)) in rest.iter().zip(&mex).enumerate() {
        assert_eq!(a.start, b.start, "segment {k}");
        // ODF: integer Hz + 1e-9 Hz fraction; table: 17-digit decimal. Same number to 1 ulp (9.5e-7 Hz).
        close(a.f0, b.f0, 1e-6, "f0");
        close(a.rate, b.rate, 1e-9, "rate");
        match k {
            // the last table row is cut at the hand-over to DSS-14 (11:02:25); the ODF runs to 11:25:55
            25 => assert_eq!((b.end, a.end), (utc("2013-12-29T11:02:25"), utc("2013-12-29T11:25:55"))),
            _ => assert_eq!(a.end, b.end, "segment {k}"),
        }
    }
    // the ODF group is a valid, gap-free ramp over the whole pass
    let ramp = odf.ramp(63).unwrap();
    assert_eq!(ramp.freq(utc("2013-12-29T06:45:51.274")).unwrap(), 7_166_485_744.0);
    assert!(odf.ramp(14).is_err());
}

#[test]
fn one_way_tables() {
    let fx = fixture("ramp.json");
    let t = OnboardRamp::parse(&text("ramp1w.vex")).unwrap();
    let o = &fx["ramp1w.vex"];
    assert_eq!(t.len(), o["n"].as_u64().unwrap() as usize);
    let rows = arr(&o["rows"]);
    for (i, row) in (0..5).chain(t.len() - 5..t.len()).zip(rows) {
        same_epoch(t.start[i], &row["start"], T_TOL, "start");
        same_epoch(t.end[i], &row["end"], T_TOL, "end");
        assert_eq!((t.f0[i], t.rate[i]), (f(&row["f0"]), f(&row["rate"])));
    }
    // first row: 2008-01-05 03:21:42.886 TDB, Venus Express X-band downlink
    let t0: Epoch<Tdb> = Epoch::parse("2008-01-05T03:21:42.886").unwrap();
    assert!((t.start[0] - t0).abs() < T_TOL);
    assert_eq!(t.f0[0], 8.4190811645199556e+09);
    close(t.freq(t0 + 0.05).unwrap(), t.f0[0] + 4.7e-5 * 0.05, 2e-6, "freq inside the first row");
    assert!(t.freq(t0 - 1.0).is_err());
    assert!(t.freq(t.end[299] + 1.0).is_err()); // the sample has a gap after the first 300 rows

    // DATA DEFECT (legacy B14): the rate column is 10x smaller than the slope of the f0 series,
    // 4.7e-5 vs 4.7e-4 Hz/s (the column is a per-0.1-s increment). Using it as a rate gives a
    // saw-tooth of (4.7e-4 - 4.7e-5) Hz/s x 0.1 s = 4.2e-5 Hz at every row boundary (measured with
    // 1.9e-6 Hz of double rounding on top) - far below the mHz level of 1-way Doppler noise.
    let slope = (t.f0[299] - t.f0[0]) / (t.start[299] - t.start[0]);
    close(slope, f(&o["f0_slope_hz_per_s"]), 1e-9, "slope of the f0 series");
    close(slope / t.rate[0], 10.0, 0.01, "slope / rate column");
    let sawtooth =
        (0..299).map(|i| (t.f0[i] + t.rate[i] * (t.end[i] - t.start[i]) - t.f0[i + 1]).abs()).fold(0.0, f64::max);
    println!("ramp1w.vex: f0 slope {slope:.3e} Hz/s, rate column {:.1e} Hz/s, saw-tooth {sawtooth:.2e} Hz", t.rate[0]);
    close(sawtooth, 4.23e-5, 4e-6, "saw-tooth of the rate column");
    // ... and the converter repeated f0 in the last row
    assert_eq!(t.f0[t.len() - 1], t.f0[t.len() - 2]);

    // ramp1w.mex is a placeholder: the MALARGUE uplink row of ramp.mex relabelled as TDB
    let mex = OnboardRamp::parse(&text("ramp1w.mex")).unwrap();
    let up = UplinkTable::parse(&text("ramp.mex")).unwrap();
    assert_eq!((mex.len(), mex.f0[0]), (1, up.rows[1].segment.f0));
    assert_eq!(up.rows[1].station, "MALARGUE");
    assert_eq!(
        (mex.start[0].day(), mex.start[0].sec()),
        (up.rows[1].segment.start.day(), up.rows[1].segment.start.sec())
    );
}

#[test]
fn sc_freq() {
    let carriers = parse_sc_freq(&text("sc.freq")).unwrap();
    assert_eq!(carriers.len(), 35); // the commented-out RA 8.4 GHz and VEX lines are skipped
    assert_eq!((carriers[0].name.as_str(), carriers[0].freq, carriers[0].kind), ("RA", 15.0e9, CarrierKind::Proper));
    let pr12 = carriers.iter().find(|c| c.name == "PR12").unwrap();
    assert_eq!((pr12.freq, pr12.kind), (1_601_437_500.0, CarrierKind::Geocentric));
    assert!(parse_sc_freq("RA 15e9 sideways\n").is_err());
    assert!(parse_sc_freq("RA 15e9\n").is_err());
}

#[test]
fn malformed() {
    let good = "2013-12-29 03:21:27.000000  2013-12-29 03:21:37.000000   7.1665434266206827e+09  -1.0e+03  DSS63\n";
    assert_eq!(UplinkTable::parse(good).unwrap().rows.len(), 1);
    for (from, to) in [
        ("  DSS63", ""),                                // station missing
        ("03:21:27.000000", "03:21:67.000000"),         // bad seconds
        ("2013-12-29 03:21:37", "2013-12-28 03:21:37"), // ends before it starts
        ("7.1665434266206827e+09", "-7.1e9"),           // negative frequency
        ("-1.0e+03", "fast"),
        ("2013-12-29 03:21:27", "2013-13-29 03:21:27"),
        ("2013-12-29 03:21:27", "2013-11-31 03:21:27"), // no such day: not rolled to 1 December
    ] {
        assert!(UplinkTable::parse(&good.replace(from, to)).is_err(), "{from} -> {to}");
    }
    assert!(UplinkTable::parse("# only a comment\n").is_err());
    // overlapping segments of one station cannot become a Ramp
    let overlap = format!("{good}{}", good.replace("03:21:27", "03:21:30").replace("03:21:37", "03:21:40"));
    assert!(UplinkTable::parse(&overlap).unwrap().ramp("DSS63").is_err());
    // unsorted 1-way table
    let one = "2008-01-05 03:21:43.0  2008-01-05 03:21:44.0  8.4e+09  0.0\n2008-01-05 03:21:42.0  2008-01-05 03:21:43.0  8.4e+09  0.0\n";
    assert!(OnboardRamp::parse(one).is_err());
}
