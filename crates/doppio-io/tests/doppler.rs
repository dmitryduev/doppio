//! DSN ODF and MaRS level-2 Doppler: each reader against an independent Python decode
//! (tools/oracle/io_odf.py, io_mars_l2.py), and the two real products of the same DSS-63 pass
//! (GR035 Phobos fly-by, 2013-12-29) against each other.

mod common;
use common::*;
use doppio_core::{Epoch, Utc};
use doppio_io::odf::{BAND_X, ONE_WAY, THREE_WAY, TWO_WAY};
use doppio_io::{MarsL2, Odf};

const MRO: &str = "mromagr2013_107_1605xmmmv1.odf";
const MEX: &str = "m00odf0l1a_odf_133630350_00.trimmed.dat";
const MRO_DSS43: &str = "mromagr2016_024_1515x43mv1.trimmed.odf";
const L2_DSN: &str = "m63odfxl02_dpx_133630348_00.tab";
const L2_NNO: &str = "m32icl1l02_d1x_133630120_00.tab";

fn utc(text: &str) -> Epoch<Utc> {
    Epoch::parse(text).unwrap()
}

/// Every Doppler record and every ramp of both samples. All quantities are integers of the file
/// scaled by a power of ten with one correctly rounded operation on both sides, so the comparison
/// is exact (bit-for-bit), not within a tolerance.
#[test]
fn odf_matches_oracle() {
    let fx = fixture("odf.json");
    for name in [MRO, MEX, MRO_DSS43] {
        let (odf, o) = (Odf::parse(&data(name)).unwrap(), &fx[name]);
        let l = &o["label"];
        assert_eq!(
            (odf.label.system_id.as_str(), odf.label.program_id.as_str()),
            (s(&l["system_id"]), s(&l["program_id"]))
        );
        assert_eq!(odf.label.spacecraft_id as u64, l["spacecraft_id"].as_u64().unwrap());
        assert_eq!(
            (odf.label.creation_date as u64, odf.label.creation_time as u64),
            (l["creation_date"].as_u64().unwrap(), l["creation_time"].as_u64().unwrap())
        );

        let d = &odf.doppler;
        assert_eq!(d.len(), arr(&o["doppler"]).len(), "{name}");
        for (i, r) in arr(&o["doppler"]).iter().enumerate() {
            same_epoch(d.time[i], &r["time"], 0.0, "time tag");
            assert_eq!(d.observable[i], f(&r["observable"]), "{name} record {i}");
            assert_eq!((d.count_time[i], d.ref_freq[i]), (f(&r["count_time"]), f(&r["ref_freq"])), "{name} record {i}");
            let ids = [
                d.data_type[i],
                d.rx_station[i],
                d.tx_station[i],
                d.network[i],
                d.downlink_band[i],
                d.uplink_band[i],
                d.exciter_band[i],
            ];
            let keys = ["data_type", "rx", "tx", "network", "dl_band", "ul_band", "exciter_band"];
            assert_eq!(ids.map(u64::from), keys.map(|k| r[k].as_u64().unwrap()), "{name} record {i}");
            assert_eq!(d.valid[i], r["valid"].as_bool().unwrap());
            assert_eq!((d.downlink_delay[i], d.uplink_delay[i]), (f(&r["dl_delay"]), f(&r["ul_delay"])));
        }

        assert_eq!(odf.ramps.len(), arr(&o["ramps"]).len());
        for (g, og) in odf.ramps.iter().zip(arr(&o["ramps"])) {
            assert_eq!(g.station as u64, og["station"].as_u64().unwrap());
            assert_eq!(g.segments.len(), arr(&og["segments"]).len());
            for (seg, os) in g.segments.iter().zip(arr(&og["segments"])) {
                same_epoch(seg.start, &os["start"], 0.0, "ramp start");
                same_epoch(seg.end, &os["end"], 0.0, "ramp end");
                assert_eq!((seg.f0, seg.rate), (f(&os["f0"]), f(&os["rate"])));
            }
        }
        let other: Vec<(u64, u64)> =
            arr(&o["other_data"]).iter().map(|x| (x[0].as_u64().unwrap(), x[1].as_u64().unwrap())).collect();
        assert_eq!(odf.other_data.iter().map(|&(t, n)| (t as u64, n as u64)).collect::<Vec<_>>(), other);
        let groups: Vec<(i64, u64)> =
            arr(&o["other_groups"]).iter().map(|x| (x[0].as_i64().unwrap(), x[1].as_u64().unwrap())).collect();
        assert_eq!(odf.other_groups.iter().map(|&(k, n)| (k as i64, n as u64)).collect::<Vec<_>>(), groups);
    }
}

/// Values read off the label files and a hex dump.
#[test]
fn odf_concrete_values() {
    // --- the smallest ODF of the MRO archive (complete file): one-way X-band Doppler at DSS-15 and DSS-34
    let odf = Odf::parse(&data(MRO)).unwrap();
    assert_eq!(
        (odf.label.system_id.as_str(), odf.label.program_id.as_str(), odf.label.spacecraft_id),
        ("TDDS", "AMMOS", 74)
    );
    assert_eq!((odf.label.creation_date, odf.label.creation_time), (1_130_418, 154_031)); // 2013-04-18 15:40:31
    let d = &odf.doppler;
    assert_eq!(d.len(), 111);
    assert_eq!(d.time[0], utc("2013-04-17T16:05:04.5"));
    assert_eq!((d.observable[0], d.ref_freq[0], d.count_time[0]), (134_222.609_068_871, 2_301_696_667.09, 1.0));
    assert_eq!(
        (d.data_type[0], d.rx_station[0], d.tx_station[0], d.downlink_band[0], d.valid[0]),
        (ONE_WAY, 15, 0, BAND_X, true)
    );
    assert_eq!(d.rx_station.iter().filter(|&&st| st == 34).count(), 94);
    // 1-way: K = 11/3 times the S-band-level reference lands on MRO's X-band downlink (8439.4 MHz)
    close(d.sky_frequency(0).unwrap(), 8.439_42e9, 1e4, "MRO one-way sky frequency");
    assert_eq!((odf.ramps[0].station, odf.ramps[0].segments.len()), (34, 4));
    assert_eq!(odf.ramps[0].segments[0].f0, 7_183_166_560.0);
    assert_eq!(odf.ramps[0].segments[3].end, utc("2013-04-18T05:21:46"));
    assert_eq!(odf.ramp(34).unwrap().freq(utc("2013-04-18T04:00:00")).unwrap(), 7_183_166_560.0);

    // --- MRO two-way at DSS-43, 2016-01-24 (trimmed): the ramp group ends with a zero-length record
    let odf = Odf::parse(&data(MRO_DSS43)).unwrap();
    let d = &odf.doppler;
    assert_eq!(
        (d.len(), d.time[0], d.observable[0], d.ref_freq[0]),
        (60, utc("2016-01-24T15:15:07.5"), -303.457_261_085, 7_183_619_303.0)
    );
    assert_eq!((d.data_type[0], d.rx_station[0], d.tx_station[0]), (TWO_WAY, 43, 43));
    let group = &odf.ramps[0];
    let last = group.segments[93];
    assert_eq!(
        (group.station, group.segments.len(), last.start, last.end),
        (43, 94, utc("2016-01-24T16:46:11"), utc("2016-01-24T16:46:11"))
    );
    // the Ramp keeps the 93 real intervals and refuses to say anything about the open-ended one
    let ramp = odf.ramp(43).unwrap();
    assert_eq!(ramp.segments().len(), 93);
    assert_eq!(ramp.freq(utc("2016-01-24T13:30:00")).unwrap(), 7_182_685_584.0);
    assert!(ramp.freq(utc("2016-01-24T16:46:12")).is_err());

    // --- Mars Express at DSS-63, 2013-12-29 (trimmed)
    let odf = Odf::parse(&data(MEX)).unwrap();
    let d = &odf.doppler;
    assert_eq!(odf.label.spacecraft_id, 41);
    let count = |kind: u8| d.data_type.iter().filter(|&&t| t == kind).count();
    assert_eq!((count(THREE_WAY), count(TWO_WAY), count(ONE_WAY)), (10, 699, 5));
    assert_eq!(odf.other_data, [(37, 3)]); // three sequential-range records, counted but not decoded
    // first record: three-way, received at DSS-63, transmitted by station 74 (not a DSN number;
    // New Norcia was the uplink then)
    assert_eq!(d.time[0], utc("2013-12-29T01:30:06.5"));
    assert_eq!((d.observable[0], d.ref_freq[0]), (-113.176_218_032, 7_167_470_114.0));
    assert_eq!(
        (d.data_type[0], d.rx_station[0], d.tx_station[0], d.uplink_band[0], d.downlink_band[0]),
        (THREE_WAY, 63, 74, BAND_X, BAND_X)
    );
    // two-way block around the fly-by: 1-s counts tagged at the half second
    let i = d.data_type.iter().position(|&t| t == TWO_WAY).unwrap();
    assert_eq!(d.time[i], utc("2013-12-29T07:03:50.5"));
    assert_eq!(
        (d.rx_station[i], d.tx_station[i], d.count_time[i], d.ref_freq[i], d.valid[i]),
        (63, 63, 1.0, 7_167_264_888.0, true)
    );
    // the reference is 749/880 of a round downlink number: 880/749 * 7167264888 Hz = 8420818560 Hz exactly
    assert_eq!(7_167_264_888u64 * 880 % 749, 0);
    assert_eq!(7_167_264_888u64 * 880 / 749, 8_420_818_560);
    // the last five records are one-way (transmitter off)
    assert!(d.data_type[d.len() - 5..].iter().all(|&t| t == ONE_WAY));
    assert_eq!(d.time[d.len() - 1], utc("2013-12-29T11:25:54.5"));
}

#[test]
fn mars_l2_matches_oracle() {
    let fx = fixture("mars_l2.json");
    for name in [L2_DSN, L2_NNO] {
        let (t, o) = (MarsL2::parse(&text(name)).unwrap(), &fx[name]);
        let n = t.len();
        assert_eq!(n as u64, o["n"].as_u64().unwrap());
        for (i, key) in [(0, "first"), (n / 2, "middle"), (n - 1, "last")] {
            let r = &o[key];
            same_epoch(t.utc[i], &r["utc"], 0.0, "utc"); // x.500 s: exact
            // file ET (microseconds) vs our two-part TDB epoch: seconds past J2000 to 1e-6 s
            let et = (t.tdb[i].day() - 51_544) as f64 * 86_400.0 + t.tdb[i].sec() - 43_200.0;
            close(et, f(&r["et"]), 1e-6, "ephemeris time");
            match t.tx_time[i] {
                // millisecond tags are not exact binary fractions: 1 ulp(86400) = 1.5e-11 s
                Some(tx) => same_epoch(tx, &r["tx_time"], 1e-10, "tx_time"),
                None => assert!(r["tx_time"].is_null()),
            }
            let columns = [
                (t.distance[i] / 1e3, "distance_km"),
                (t.tx_freq[i], "tx_freq"),
                (t.tx_rate[i], "tx_rate"),
                (t.observed[i], "observed"),
                (t.predicted[i], "predicted"),
                (t.atmosphere[i], "atmosphere"),
                (t.residual[i], "residual"),
                (t.signal_level[i], "signal_level"),
                (t.diff_doppler[i], "diff_doppler"),
            ];
            for (ours, col) in columns {
                match r[col].as_f64() {
                    // same decimal text -> same double; km -> m -> km costs one rounding
                    Some(v) => close_rel(ours, v, if col == "distance_km" { 3e-16 } else { 0.0 }, col),
                    None => assert!(ours.is_nan(), "{name} {col}: flagged value must be NaN"),
                }
            }
        }
        // Column sums over all rows: the oracle's are exactly rounded (math.fsum), ours are naive
        // left-to-right sums of n <= 601 terms of one sign, so they agree to n * 1.1e-16 < 1e-13
        // relative. The residual column changes sign: bound its sum absolutely instead
        // (601 terms below 1 Hz: 601 * ulp(1) = 1.3e-13 Hz).
        let sum = |v: &[f64]| v.iter().filter(|x| !x.is_nan()).sum::<f64>();
        close_rel(sum(&t.observed), f(&o["sums"]["observed"]), 1e-13, "sum of observed");
        close_rel(sum(&t.predicted), f(&o["sums"]["predicted"]), 1e-13, "sum of predicted");
        close(sum(&t.residual), f(&o["sums"]["residual"]), 2e-13, "sum of residual");
        close_rel(sum(&t.distance) / 1e3, f(&o["sums"]["distance_km"]), 1e-13, "distance sum");
        let missing = |v: &[f64]| v.iter().filter(|x| x.is_nan()).count() as u64;
        for (col, key) in [
            (&t.tx_rate, "tx_rate"),
            (&t.atmosphere, "atmosphere"),
            (&t.signal_level, "signal_level"),
            (&t.diff_doppler, "diff_doppler"),
            (&t.observed, "observed"),
        ] {
            assert_eq!(missing(col), o["missing"][key].as_u64().unwrap(), "{name} {key}");
        }

        // The file's ET column vs UTC -> TDB by astropy/ERFA: the oracle measured at most 7.6e-6 s
        // (SPICE's two-term TDB-TT formula vs ERFA dtdb, plus the 1e-6 s print resolution). Here: our
        // UTC tag converted with doppio-core's leap seconds (TAI-UTC = 35 s) must sit within the
        // 1.7 ms amplitude of the periodic TDB-TT term of the file's TDB tag.
        for i in [0, n / 2, n - 1] {
            let tt = t.utc[i].to_tt();
            let tdb_minus_tt = (t.tdb[i].day() - tt.day()) as f64 * 86_400.0 + (t.tdb[i].sec() - tt.sec());
            assert!(tdb_minus_tt.abs() < 1.7e-3, "{name}: TDB - TT = {tdb_minus_tt}");
        }
        assert!(f(&o["astropy_tdb_minus_file_et_max_abs_s"]) < 1e-5);
    }
}

/// Rows as printed in the files.
#[test]
fn mars_l2_concrete_values() {
    // New Norcia IFMS two-way, first row:
    // 00001  2013-12-29T01:20:45.500  363.0560821759  441552112.683838  10105.225172  2013-12-29T00:57:33.913
    //        7166445042.992178  -99999.999999  8421021254.437600  8421021254.369053  -9.999999  0.068547  -66.7 ...
    let t = MarsL2::parse(&text(L2_NNO)).unwrap();
    assert_eq!(
        (t.len(), t.utc[0], t.tx_time[0]),
        (100, utc("2013-12-29T01:20:45.5"), Some(utc("2013-12-29T00:57:33.913")))
    );
    assert_eq!(
        (t.tx_freq[0], t.observed[0], t.predicted[0], t.residual[0], t.signal_level[0]),
        (7_166_445_042.992_178, 8_421_021_254.437_6, 8_421_021_254.369_053, 0.068_547, -66.7)
    );
    assert!(t.tx_rate[0].is_nan() && t.atmosphere[0].is_nan() && t.diff_doppler[0].is_nan());
    assert_eq!(t.atmosphere[1], -0.010_965);
    close(t.distance[0], 10_105_225.172, 1e-8, "distance [m]");
    // the uplink frequency is the NWNORCIA row of the legacy ramp table valid at the transmit time
    let ramp = doppio_io::UplinkTable::parse(&text("ramp.mex")).unwrap();
    assert_eq!(ramp.row_at(t.tx_time[0].unwrap(), false).unwrap().segment.f0, t.tx_freq[0]);
    // two-way X/X: observed / uplink = 880/749 times the two-way Doppler factor (1 - 2 v/c); here
    // +1.385e-4, i.e. Mars Express approaching at 20.8 km/s (Earth closing in on Mars before the
    // April 2014 opposition, plus the orbital motion around Mars)
    close((t.observed[0] / t.tx_freq[0]) / (880.0 / 749.0) - 1.0, 1.385e-4, 1e-7, "two-way Doppler factor");

    // DSS-63 (from the ODF), rows 07:04:00.5 .. 07:14:00.5 around the Phobos closest approach
    let t = MarsL2::parse(&text(L2_DSN)).unwrap();
    assert_eq!((t.len(), t.utc[0], t.utc[600]), (601, utc("2013-12-29T07:04:00.5"), utc("2013-12-29T07:14:00.5")));
    let i = t.utc.iter().position(|&e| e == utc("2013-12-29T07:09:00.5")).unwrap();
    close(t.distance[i], 61_600.655, 1e-10, "distance [m]: 61.600655 km, one rounding in the km -> m conversion");
    assert_eq!(
        (t.tx_time[i], t.tx_freq[i], t.tx_rate[i]),
        (Some(utc("2013-12-29T06:45:51.274")), 7_166_485_744.0, 0.0)
    );
    assert_eq!(
        (t.observed[i], t.predicted[i], t.atmosphere[i], t.residual[i]),
        (8_420_874_823.277_081, 8_420_874_823.241_217, -0.001_673, 0.035_864)
    );
    assert!(t.signal_level.iter().all(|x| x.is_nan()));
    // closest approach to Phobos' centre of mass in this product: 60.78 km in the row tagged 07:09:03.5
    let (k, d) = t.distance.iter().enumerate().fold((0, f64::MAX), |m, (k, &d)| if d < m.1 { (k, d) } else { m });
    assert_eq!(t.utc[k], utc("2013-12-29T07:09:03.5"));
    close(d, 60_778.643, 1e-10, "closest approach [m]");
    // round-trip light time of every row: 23 min 09 s
    for j in 0..t.len() {
        let rtlt = t.utc[j].since(t.tx_time[j].unwrap());
        assert!((1389.0..1389.5).contains(&rtlt), "RTLT {rtlt}");
    }
}

/// The MaRS level-2 DSS-63 product is `880/749 * f_ref - Observable` of the ODF it was made from -
/// but each row carries the time tag of the ODF record **plus one second**.
#[test]
fn odf_vs_l2_identity_and_one_second_shift() {
    let odf = Odf::parse(&data(MEX)).unwrap();
    let l2 = MarsL2::parse(&text(L2_DSN)).unwrap();
    let d = &odf.doppler;
    let two_way: Vec<usize> = (0..d.len()).filter(|&i| d.data_type[i] == TWO_WAY).collect();
    let record_at = |t: Epoch<Utc>| two_way.iter().copied().find(|&i| d.time[i] == t);

    let (mut worst, mut same_tag, mut plus_one) = (0.0f64, Vec::new(), Vec::new());
    for row in 0..l2.len() {
        // ODF record tagged one second EARLIER than the level-2 row
        let i = record_at(l2.utc[row].shift(-1.0)).expect("ODF record for every level-2 row");
        assert!(d.valid[i] && d.count_time[i] == 1.0);
        worst = worst.max((d.sky_frequency(i).unwrap() - l2.observed[row]).abs());
        // what one would naturally do: pair equal tags (and, for symmetry, the record one second later)
        same_tag.push((d.sky_frequency(record_at(l2.utc[row]).unwrap()).unwrap() - l2.observed[row]).abs());
        plus_one.push((d.sky_frequency(record_at(l2.utc[row].shift(1.0)).unwrap()).unwrap() - l2.observed[row]).abs());
    }
    let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    println!(
        "ODF vs MaRS L2 (601 rows around the fly-by): tags - 1 s: max {worst:.2e} Hz; same tags: mean {:.2} Hz; tags + 1 s: mean {:.2} Hz",
        mean(&same_tag),
        mean(&plus_one)
    );
    // Identity. Tolerance 4e-6 Hz = 2 ulp of a double at 8.42 GHz (1.9e-6 Hz): one rounding in our
    // evaluation, one in the MaRS software, plus the 6-decimal print. Measured: 2.9e-6 Hz here and over
    // the whole pass (12820 rows, oracle); in exact rational arithmetic the difference is 1.45e-6 Hz.
    assert!(worst < 4e-6, "{worst}");
    // With equal tags the two products disagree by the Doppler drift over one second: tens of Hz
    // during the fly-by (6.5 Hz mean over the whole pass), i.e. 1e4 times the measurement noise.
    assert!(mean(&same_tag) > 10.0 && mean(&plus_one) > 2.0 * mean(&same_tag) * 0.95);
    let fx = fixture("odf.json");
    if let Some(full) = fx.get("full_pass_odf_vs_l2") {
        assert_eq!(full["shift_-1s"]["matched"].as_u64(), Some(12_820));
        assert!(f(&full["shift_-1s"]["max_abs_hz"]) < 4e-6 && f(&full["shift_-1s"]["max_abs_hz_exact"]) < 1.5e-6);
        close(f(&full["shift_+0s"]["mean_abs_hz"]), 6.48, 0.01, "same-tag mean over the whole pass");
    }

    // The level-2 uplink column is the ODF ramp group evaluated at the transmit time ...
    let ramp = odf.ramp(63).unwrap();
    for row in 0..l2.len() {
        assert_eq!(ramp.freq(l2.tx_time[row].unwrap()).unwrap(), l2.tx_freq[row]);
    }
    // ... and its ET column agrees with its (late) UTC column, so the offset is in the tags
    // themselves, not between the two columns (checked in `mars_l2_matches_oracle`).
}
