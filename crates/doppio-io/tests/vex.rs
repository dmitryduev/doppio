//! VEX: the four real files against the regex + astropy oracle (tools/oracle/io_vex.py), plus
//! concrete values read off the files by eye.

mod common;
use common::*;
use doppio_core::{Epoch, Utc};
use doppio_io::experiment::{AxisType, ClockRateUnit, Experiment, Sideband};
use doppio_io::vex::Vex;

const FILES: [&str; 4] = ["em081c.vex", "n11x1.vex", "n08c1.vix", "GR035.vix"];

/// Relative tolerance for unit conversions: the oracle (astropy.units) and the parser apply one
/// multiplication by a conversion factor that may differ by one rounding (m/yr -> m/s, asec -> rad),
/// i.e. at most 2 ulp = 4.4e-16; 1e-15 leaves a margin and is 6 orders below any physical relevance.
const REL: f64 = 1e-15;

#[test]
fn typed_view_matches_oracle() {
    let fx = fixture("vex.json");
    for (file, o) in FILES.iter().zip(arr(&fx)) {
        assert_eq!(s(&o["file"]), *file);
        let vex = Vex::parse(&text(file)).unwrap();
        assert_eq!(vex.rev, "1.5");

        // generic tree: same blocks in the same order, same number of defs/scans in each
        let blocks: Vec<&str> = vex.blocks.iter().map(|b| b.name.as_str()).collect();
        let expected: Vec<&str> = arr(&o["blocks"]).iter().map(s).collect();
        assert_eq!(blocks, expected, "{file}");
        for b in &vex.blocks {
            assert_eq!(b.defs.len() as u64, o["n_defs"][&b.name].as_u64().unwrap(), "{file} ${}", b.name);
        }

        let e = Experiment::from_vex(&vex, ClockRateUnit::default()).unwrap();
        assert_eq!(e.name, s(&o["name"]));
        assert_eq!(e.description.as_deref(), o["description"].as_str());
        for (ours, key) in [(e.nominal_start, "nominal_start"), (e.nominal_stop, "nominal_stop")] {
            match ours {
                Some(t) => same_epoch(t, &o[key], 0.0, key),
                None => assert!(o[key].is_null(), "{file} {key}"),
            }
        }

        assert_eq!(e.stations.len(), arr(&o["stations"]).len());
        for (st, os) in e.stations.iter().zip(arr(&o["stations"])) {
            let what = format!("{file} station {}", st.code);
            assert_eq!(
                (st.code.as_str(), st.site_name.as_str(), st.site_id.as_str()),
                (s(&os["code"]), s(&os["site_name"]), s(&os["site_id"]))
            );
            for (k, x) in st.position.to_array().iter().enumerate() {
                assert_eq!(*x, f(&os["position"][k]), "{what} position"); // metres as written: exact
            }
            match st.velocity {
                Some(v) => (0..3).for_each(|k| close_rel(v.to_array()[k], f(&os["velocity"][k]), REL, &what)),
                None => assert!(os["velocity"].is_null(), "{what}"),
            }
            assert_eq!(st.position_epoch.map(|t| t.mjd()), os["position_epoch_mjd"].as_f64(), "{what}");
            let axis = match &st.axis_type {
                AxisType::AzEl => "az:el",
                AxisType::HaDec => "ha:dec",
                other => panic!("{what}: unexpected mount {other:?}"),
            };
            assert_eq!(axis, s(&os["axis_type"]), "{what}");
            assert_eq!(st.axis_offset, f(&os["axis_offset"]), "{what}");
            assert_eq!(st.clocks.len(), arr(&os["clocks"]).len(), "{what}");
            for (c, oc) in st.clocks.iter().zip(arr(&os["clocks"])) {
                same_epoch(c.valid_from.unwrap(), &oc["valid_from"], 0.0, &what);
                same_epoch(c.epoch.unwrap(), &oc["epoch"], 0.0, &what);
                close_rel(c.offset, f(&oc["offset"]), REL, &what);
                close_rel(c.rate, f(&oc["rate"]), REL, &what);
            }
        }

        assert_eq!(e.sources.len(), arr(&o["sources"]).len());
        for (src, os) in e.sources.iter().zip(arr(&o["sources"])) {
            assert_eq!((src.name.as_str(), src.frame.as_str()), (s(&os["name"]), s(&os["frame"])));
            assert_eq!(src.source_type.as_deref(), os["source_type"].as_str());
            // Tolerance 3e-15 rad (0.6 nano-arcsec): sexagesimal sum plus one conversion factor that
            // astropy forms as pi/12 and we form as 15 * pi/180; a few ulp of an angle < 2 pi.
            close(src.ra, f(&os["ra"]), 3e-15, &src.name);
            close(src.dec, f(&os["dec"]), 3e-15, &src.name);
        }

        assert_eq!(e.modes.len(), arr(&o["modes"]).len());
        for (m, om) in e.modes.iter().zip(arr(&o["modes"])) {
            assert_eq!(m.name, s(&om["name"]));
            assert_eq!(m.setups.len(), arr(&om["setups"]).len());
            for (su, osu) in m.setups.iter().zip(arr(&om["setups"])) {
                assert_eq!(su.name, s(&osu["name"]));
                assert_eq!(su.stations, arr(&osu["stations"]).iter().map(s).collect::<Vec<_>>());
                assert_eq!(su.sample_rate, f(&osu["sample_rate"]));
                assert_eq!(su.channels.len(), arr(&osu["channels"]).len());
                for (c, oc) in su.channels.iter().zip(arr(&osu["channels"])) {
                    assert_eq!((c.id.as_str(), c.bbc.as_str()), (s(&oc["id"]), s(&oc["bbc"])));
                    assert_eq!(if c.sideband == Sideband::Upper { "U" } else { "L" }, s(&oc["sideband"]));
                    close_rel(c.sky_freq, f(&oc["sky_freq"]), REL, "sky_freq");
                    close_rel(c.bandwidth, f(&oc["bandwidth"]), REL, "bandwidth");
                }
            }
        }

        assert_eq!(e.scans.len(), arr(&o["scans"]).len());
        for (sc, osc) in e.scans.iter().zip(arr(&o["scans"])) {
            assert_eq!((sc.name.as_str(), sc.mode.as_str()), (s(&osc["name"]), s(&osc["mode"])));
            same_epoch(sc.start, &osc["start"], 0.0, &sc.name);
            assert_eq!(sc.sources, arr(&osc["sources"]).iter().map(s).collect::<Vec<_>>());
            assert_eq!(sc.stations.iter().map(|x| x.code.as_str()).collect::<String>(), s(&osc["stations"]));
            for (k, x) in sc.stations.iter().enumerate() {
                assert_eq!(
                    (x.data_good, x.data_stop),
                    (f(&osc["data_good"][k]), f(&osc["data_stop"][k])),
                    "{}",
                    sc.name
                );
            }
        }

        // every station of every scan is a known station with a frequency setup in the scan's mode,
        // and every scan source is defined
        for sc in &e.scans {
            for x in &sc.stations {
                assert!(
                    e.station(&x.code).is_ok() && e.setup(&sc.mode, &x.code).is_ok(),
                    "{file} {} {}",
                    sc.name,
                    x.code
                );
                assert!(x.data_good <= x.data_stop);
            }
            assert!(sc.sources.iter().all(|name| e.source(name).is_ok()), "{file} {}", sc.name);
        }

        assert_eq!(e.eop.len(), arr(&o["eop"]).len());
        for (eop, oe) in e.eop.iter().zip(arr(&o["eop"])) {
            assert_eq!(eop.name, s(&oe["name"]));
            assert_eq!((eop.tai_utc, eop.interval), (f(&oe["tai_utc"]), f(&oe["interval"])));
            same_epoch(eop.ref_epoch, &oe["ref_epoch"], 0.0, "eop_ref_epoch");
            let series = [(&eop.ut1_utc, "ut1_utc"), (&eop.x_wobble, "x_wobble"), (&eop.y_wobble, "y_wobble")];
            for (ours, key) in series.into_iter().chain([(&eop.delta_psi, "delta_psi"), (&eop.delta_eps, "delta_eps")])
            {
                assert_eq!(ours.len(), arr(&oe[key]).len());
                ours.iter().zip(arr(&oe[key])).for_each(|(a, b)| close_rel(*a, f(b), REL, key));
            }
        }
    }
}

/// Values read off the files (not via the oracle).
#[test]
fn concrete_values() {
    let utc = |text: &str| Epoch::<Utc>::parse(text).unwrap();

    // --- EM081C: Venus Express, 2011-03-28 (Duev et al. 2012)
    let e = Experiment::parse(&text("em081c.vex")).unwrap();
    assert_eq!((e.name.as_str(), e.description.as_deref()), ("EM081C", Some("Venus Express tracking test")));
    assert_eq!(e.nominal_start, Some(utc("2011-03-28T08:45:00")));
    assert_eq!(e.nominal_stop, Some(utc("2011-03-28T11:29:10")));
    let (first, last) = (&e.scans[0], e.scans.last().unwrap());
    assert_eq!(
        (first.name.as_str(), first.start, first.sources[0].as_str()),
        ("No0001", utc("2011-03-28T08:45:00"), "J2225-0457")
    );
    assert_eq!((last.name.as_str(), last.start, last.stations.len()), ("No0079", utc("2011-03-28T11:24:10"), 11));
    // second scan: Hh comes on source 14 s late and everybody stops at 110 s
    let hh = e.scans[1].stations.iter().find(|x| x.code == "Hh").unwrap();
    assert_eq!((hh.data_good, hh.data_stop), (14.0, 110.0));
    let on = e.station("On").unwrap();
    assert_eq!(on.site_name, "ONSALA60");
    assert_eq!(on.position.to_array(), [3370605.98130, 711917.52750, 5349830.76890]);
    // -0.013830 m/yr; 1 Julian year = 31557600 s
    close_rel(on.velocity.unwrap().x, -0.013830 / 31_557_600.0, 1e-15, "On vx");
    assert_eq!(on.position_epoch.unwrap().day(), 51544);
    assert_eq!((on.axis_type.clone(), on.axis_offset), (AxisType::AzEl, -0.00770));
    assert!(on.clocks.is_empty() && e.eop.is_empty());
    // the Venus Express phase centre of the first target scan: -11d43'44.1" must stay negative
    let v = e.source("V0853").unwrap();
    assert!(v.dec < 0.0 && (v.dec.to_degrees() + 11.728916666666667).abs() < 1e-12);
    // two frequency setups, same sky frequencies, different BBC patching
    let (a, b) = (e.setup("vex.x", "On").unwrap(), e.setup("vex.x", "Wz").unwrap());
    assert_eq!((a.name.as_str(), b.name.as_str()), ("8411.99MHz4x16MHz", "8411.99MHz4x16MHz#03"));
    assert_eq!((a.channels[0].sky_freq, a.channels[0].bandwidth, a.sample_rate), (8411.99e6, 16e6, 32e6));
    assert_eq!((a.channels[0].bbc.as_str(), b.channels[0].bbc.as_str()), ("BBC01", "BBC05"));
    assert!(e.setup("vex.x", "Xx").is_err());

    // --- GR035: Mars Express Phobos fly-by, 2013-12-28/29 (Duev et al. 2016), CRLF line ends
    let raw = text("GR035.vix");
    assert!(raw.contains("\r\n"));
    let vex = Vex::parse(&raw).unwrap();
    let e = Experiment::from_vex(&vex, ClockRateUnit::default()).unwrap();
    assert_eq!((e.name.as_str(), e.scans.len(), e.stations.len(), e.sources.len()), ("GR035", 579, 29, 132));
    assert_eq!(e.nominal_start, Some(utc("2013-12-28T17:40:00")));
    assert_eq!(e.nominal_stop, Some(utc("2013-12-29T18:30:00")));
    assert_eq!((e.scans[0].start, e.scans[0].sources[0].as_str()), (utc("2013-12-28T17:40:00"), "J1230+1223"));
    // the scans bracketing the Phobos closest approach (07:09 UTC at DSS-63)
    let i = e.scans.iter().position(|sc| sc.start == utc("2013-12-29T07:08:30")).unwrap();
    assert_eq!(e.scans[i].sources, ["J1232-0224"]);
    assert_eq!((e.scans[i + 1].start, e.scans[i + 1].sources[0].as_str()), (utc("2013-12-29T07:11:00"), "M363-0700"));
    assert_eq!(e.source("M363-0700").unwrap().source_type.as_deref(), Some("target"));
    assert!(e.source("M363-0700").unwrap().is_target() && !e.source("J1232-0224").unwrap().is_target());
    // the VEX 1.5 parameter tables put the experiment type second, after the generic type
    let two_fields = raw.replacen("source_type = target;", "source_type = star : target;", 1);
    assert_eq!(Experiment::parse(&two_fields).unwrap().sources.iter().filter(|s| s.is_target()).count(), 128);
    // phase-reference calibrator: 12h32m00.0160120s, -02d24'04.794880"
    let cal = e.source("J1232-0224").unwrap();
    close(cal.ra, 3.281_220_158_174_838_4, 3e-15, "J1232-0224 ra");
    close(cal.dec, -0.041_911_148_282_096_69, 3e-15, "J1232-0224 dec");
    assert_eq!(e.station("Cd").unwrap().position.to_array(), [-3753443.4548, 3912709.7984, -3348066.7616]);
    assert!(e.station("Cd").unwrap().velocity.is_none());
    assert_eq!(e.station("Wb").unwrap().axis_type, AxisType::HaDec);
    // HART15M (the "Ht" of the Fdets files) is not a station of this correlator file
    assert!(e.station("Ht").is_err());

    // clocks: `clock_early = 2013y362d17h40m00s : 216.2818 usec : 2013y363d06h16m00s : 9.183409810066223e-7`
    let zc = &e.station("Zc").unwrap().clocks[0];
    assert_eq!(zc.valid_from, Some(utc("2013-12-28T17:40:00")));
    assert_eq!(zc.epoch, Some(utc("2013-12-29T06:16:00")));
    close_rel(zc.offset, 216.2818e-6, 1e-15, "Zc offset");
    close_rel(zc.rate, 9.183409810066223e-13, 1e-15, "Zc rate");
    close_rel(e.station("Hh").unwrap().clocks[0].rate, 4.58e-13, 1e-15, "Hh rate");
    close_rel(e.station("Ur").unwrap().clocks[0].offset, 1.000_005_857, 1e-15, "Ur offset"); // 1 s off + 5.857 us
    // clock model at the fly-by, 53 min after the reference epoch: offset + rate * 3180 s
    let zc_station = e.station("Zc").unwrap();
    let at_flyby = zc_station.clock(utc("2013-12-29T07:09:00")).unwrap().at(utc("2013-12-29T07:09:00"));
    close(at_flyby, 216.2818e-6 + 9.183409810066223e-13 * 3180.0, 1e-18, "Zc clock at 07:09");
    assert!(zc_station.clock(utc("2013-12-28T17:00:00")).is_none()); // before the entry becomes valid
    // a maser 9.2e-13 fast shifts a topocentric X-band frequency by 7.7 mHz
    close(zc.rate * 8.42e9, 7.73e-3, 1e-5, "Zc clock rate in Hz at X band");
    // the same file read with the letter of the VEX definition (s/s): 1e6 larger, absurd for a maser
    let strict = Experiment::from_vex(&vex, ClockRateUnit::SecPerSec).unwrap();
    close_rel(strict.station("Zc").unwrap().clocks[0].rate, 9.183409810066223e-7, 1e-15, "Zc rate, s/s reading");

    // $EOP: `TAI-UTC = 35 sec; eop_ref_epoch = 2013y361d00h00m00s; num_eop_points = 4; eop_interval = 24 hr`
    let eop = &e.eop[0];
    assert_eq!((eop.name.as_str(), eop.tai_utc, eop.interval, eop.ut1_utc.len()), ("EOP361", 35.0, 86400.0, 4));
    assert_eq!(eop.ref_epoch, utc("2013-12-27T00:00:00"));
    assert_eq!(eop.ut1_utc, [-0.0905274, -0.0919526, -0.0933477, -0.0946578]);
    close_rel(eop.x_wobble[0], 0.041045 * std::f64::consts::PI / 648_000.0, 1e-15, "x_wobble");

    // blocks the typed view does not use are still there
    assert_eq!(vex.block("TAPELOG_OBS").unwrap().defs.len(), 29);
    assert_eq!(vex.def("TAPELOG_OBS", "MK").unwrap().first("VSN").unwrap().fields[1], "NRAO-184");
    assert_eq!(vex.block("BITSTREAMS").unwrap().defs.len(), 2);
    // station-qualified links of the mode: Wz has its own 4-channel setup
    let mode = &vex.def("MODE", "flybyMASTERv2.x").unwrap().statements;
    assert_eq!(vex.resolve(mode, "FREQ", Some("Wz")).unwrap()[0].name, "8396.00MHz4x16MHz");
    assert_eq!(vex.resolve(mode, "IF", Some("Hh")).unwrap()[0].name, "LO@8080MHzRPolNoTone#05");

    // --- N08C1 (.vix with $CLOCK and $EOP, clock lines edited by hand, the old ones commented out)
    let e = Experiment::parse(&text("n08c1.vix")).unwrap();
    let ef = e.station("Ef").unwrap();
    assert_eq!(ef.clocks.len(), 1);
    close_rel(ef.clocks[0].offset, 11.567e-6, 1e-15, "Ef offset");
    close_rel(ef.clocks[0].rate, -3.09e-12, 1e-15, "Ef rate");
    close_rel(e.station("Wb").unwrap().clocks[0].offset, 1055.6046e-6, 1e-15, "Wb offset (edited line)");
    assert_eq!((e.eop[0].tai_utc, e.eop[0].ut1_utc.len()), (33.0, 3));
    assert_eq!(e.station("Wb").unwrap().axis_offset, 4.95);

    // --- N11X1: two modes
    let e = Experiment::parse(&text("n11x1.vex")).unwrap();
    assert_eq!(e.modes.iter().map(|m| m.name.as_str()).collect::<Vec<_>>(), ["kvsr.X512", "X1024rcp"]);
    assert_eq!(e.scans.len(), 17);
}

/// LEGACY B30: one frequency per mode for all stations and for the spacecraft carrier.
#[test]
fn legacy_mode_frequency() {
    let e = Experiment::parse(&text("GR035.vix")).unwrap();
    let mode = "flybyMASTERv2.x";
    let legacy = e.legacy_mode_frequency(mode).unwrap();
    assert_eq!(legacy, 8332.00e6); // first chan_def of `ref $FREQ = 8332.00MHz8x16MHz#02:Cd`
    // per-station truth: the VLBA and Wettzell do not even record that channel
    assert_eq!(e.setup(mode, "Sc").unwrap().channels[0].sky_freq, 8380.00e6);
    assert_eq!(e.setup(mode, "Wz").unwrap().channels[0].sky_freq, 8396.00e6);
    assert_eq!(e.setup(mode, "Cd").unwrap().channels[0].sky_freq, legacy);
    // the MEX carrier sits near 8420.77 MHz (first Ht detection of the Fdets file), in the channel
    // that starts at 8412 MHz for every station
    let carrier = doppio_io::Fdets::parse(&text("Fdets.mex2013.12.28.Ht.complete.r2i.txt")).unwrap().sky_frequency(0);
    for st in ["Cd", "Sc", "Wz", "Hh"] {
        let chans = &e.setup(mode, st).unwrap().channels;
        assert!(
            chans.iter().any(|c| c.sky_freq == 8412.00e6 && c.sky_freq < carrier && carrier < c.sky_freq + c.bandwidth),
            "{st}"
        );
    }
    // ionospheric delay ~ 1/f^2: evaluated at the legacy frequency it is 2.14 % larger than at the carrier
    let excess = (carrier / legacy).powi(2) - 1.0;
    println!(
        "legacy mode frequency {legacy:.0} Hz vs carrier {carrier:.0} Hz: ionospheric delay x {:.4}",
        1.0 + excess
    );
    close(excess, 0.0214, 2e-4, "legacy ionospheric scale error");
}
