//! `doppio::idi` on FITS-IDI files made here: three antennas with known delays, a calibrator and a
//! spacecraft that the correlator followed with two phase centers, an upper and a lower sideband.
//! No context: the visibilities are fitted as the correlator made them. Re-referencing to doppio's
//! model is in `offline.rs`, which has a context.

use std::f64::consts::TAU;
use std::path::PathBuf;

use arrow_array::{Array, Float64Array, Int32Array, StringArray};
use doppio::doppio_core::{Epoch, Error, Utc};
use doppio::doppio_fringe::flag::Flagging;
use doppio::doppio_fringe::legacy::FringeOptions;
use doppio::doppio_io::idi::{Antenna, Band, Idi, Source, Visibilities, write};
use doppio::idi::{Selection, read_idi};

/// Delay of each antenna against the geocenter that the correlator's model missed [s].
const LEFT: [f64; 3] = [0.0, 10e-9, -25e-9];
/// What it missed on top of that for the spacecraft, at the third antenna.
const EXTRA: f64 = 5e-9;

fn rdate() -> Epoch<Utc> {
    Epoch::from_ymd(2020, 1, 2, 0.0)
}

/// (source id, first second, seconds): a calibrator scan, the spacecraft under two names without a
/// pause between them, and the spacecraft again after one.
const SCANS: [(i32, u32, u32); 4] = [(1, 3600, 60), (2, 3690, 60), (3, 3750, 60), (3, 3900, 60)];

fn synthetic() -> (Idi, Visibilities) {
    let mut idi = Idi::new("DIFX", "SYNTH", rdate());
    idi.stokes = vec![-1];
    idi.n_chan = 64;
    idi.bands = vec![
        Band { freq: 8.4e9, ch_width: 250e3, bandwidth: 16e6, sideband: 1 },
        // stored from the top down
        Band { freq: 8.432e9, ch_width: 250e3, bandwidth: 16e6, sideband: -1 },
    ];
    idi.antennas = ["AA", "BB", "CC"]
        .iter()
        .zip(1..)
        .map(|(name, no)| Antenna {
            no,
            name: name.to_string(),
            xyz: [0.0; 3],
            velocity: [0.0; 3],
            mount: 0,
            axis_offset: 0.0,
        })
        .collect();
    idi.sources = ["CAL", "SC0100", "SC0200"]
        .iter()
        .zip(1..)
        .map(|(name, id)| Source { id, name: name.to_string(), ra: 1.0, dec: 0.5, equinox: "J2000".into() })
        .collect();
    let mut vis = Visibilities {
        stokes: -1,
        n_band: 2,
        n_chan: 64,
        time: Vec::new(),
        baseline: Vec::new(),
        source: Vec::new(),
        inttim: Vec::new(),
        uvw: Vec::new(),
        weight: Vec::new(),
        data: Vec::new(),
    };
    let mut seed = 7u64;
    let mut noise = move || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        0.2 * (((seed >> 11) as f64 + 0.5) / (1u64 << 53) as f64 - 0.5)
    };
    for (source, start, seconds) in SCANS {
        for s in 0..seconds {
            for (a1, a2) in [(1, 1), (1, 2), (1, 3), (2, 3)] {
                let delay = |a: i32| LEFT[a as usize - 1] + if a == 3 && source > 1 { EXTRA } else { 0.0 };
                let tau = delay(a2) - delay(a1);
                vis.time.push(rdate().shift(f64::from(start + s) + 0.5));
                vis.baseline.push((a1, a2));
                vis.source.push(source);
                vis.inttim.push(1.0);
                for band in &idi.bands {
                    vis.weight.push(1.0);
                    for k in 0..64 {
                        let (sin, cos) = (-TAU * band.channel(k) * tau).sin_cos();
                        vis.data.push([(cos + noise()) as f32, (sin + noise()) as f32]);
                    }
                }
            }
        }
    }
    (idi, vis)
}

fn file(name: &str) -> PathBuf {
    let (idi, vis) = synthetic();
    let path = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(name);
    std::fs::write(&path, write(&idi, &vis)).unwrap();
    path
}

/// The defaults, with 6 of the 64 channels left out at each end where frifit left out 25, and
/// without outlier flags: three fringes are too few for a robust scatter.
fn options() -> FringeOptions {
    let mut opt = FringeOptions { flagging: Flagging::None, ..Default::default() };
    opt.fit.edge_channels = 6;
    opt
}

#[test]
fn every_baseline_source_and_band_of_a_file() {
    let path = file("idi-all.FITS");
    let select = Selection { near_field: vec![("sc*".into(), "probe".into())], ..Default::default() };
    let data = read_idi(&path, &select, None).unwrap();
    // the autocorrelations are not read; a scan ends with its source or with the data
    assert_eq!((data.idi.rows(), data.vis.rows()), (4 * 240, 3 * 240));
    assert_eq!(data.scans, ["No0001", "No0002", "No0003", "No0004"]);
    assert_eq!(data.span().unwrap().0, rdate().shift(3600.5));
    let groups = data.groups();
    assert_eq!(groups.len(), 6);
    let opt = options();
    for g in &groups {
        let (pair, st1, st2, source) = (&g.baseline, &g.st1, &g.st2, &g.source);
        let probe = source == "probe";
        assert!(probe || source == "CAL", "{source}");
        let expect =
            LEFT[pair.1 as usize - 1] - LEFT[pair.0 as usize - 1] + if probe && pair.1 == 3 { EXTRA } else { 0.0 };
        for band in 0..2 {
            let b = data.fringe(*pair, source, band, &opt).unwrap();
            assert_eq!((b.st1.as_str(), b.st2.as_str(), b.band), (st1.as_str(), st2.as_str(), Some(band)));
            // 60 spectra a scan, 20 a fringe; the two phase centers of the spacecraft are two scans
            assert_eq!((b.scans.len(), b.keep.len()), if probe { (3, 9) } else { (1, 3) });
            assert!(b.keep.iter().all(|k| *k) && b.model_shift.is_empty());
            for (scan, fit) in &b.scans {
                for (delay, rate) in fit.delay.iter().zip(std::iter::repeat(fit.rate)) {
                    assert!((delay - expect).abs() < 0.3e-9, "{st1}-{st2} {source} {band} {scan}: {delay:e}");
                    assert_eq!(rate, 0.0);
                }
            }
            let table = b.table().unwrap();
            let text = |name: &str| table.column_by_name(name).unwrap().as_any().downcast_ref::<StringArray>().unwrap();
            assert_eq!(text("baseline").value(0), format!("{st1}-{st2}"));
            assert_eq!((text("source").value(0), text("scan").value(0)), (source.as_str(), b.scans[0].0.as_str()));
            let bands: &Int32Array = table.column_by_name("band").unwrap().as_any().downcast_ref().unwrap();
            assert_eq!(bands.value(0), band as i32);
            assert!(table.column_by_name("model_shift").is_none());
            let delays: &Float64Array = table.column_by_name("delay").unwrap().as_any().downcast_ref().unwrap();
            assert_eq!(delays.len(), b.keep.len());
        }
    }
    assert!(matches!(data.fringe((1, 2), "CAL", 2, &opt), Err(Error::Missing(_))));
}

#[test]
fn simultaneous_phase_centers_keep_their_own_scans() {
    let (idi, mut vis) = synthetic();
    // Observe SC0200 simultaneously with SC0100, then again after a gap.
    for (source, time) in vis.source.iter().zip(&mut vis.time) {
        if *source == 3 && time.since(rdate()) < 3810.0 {
            *time = time.shift(-60.0);
        }
    }
    let path = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("idi-simultaneous.FITS");
    std::fs::write(&path, write(&idi, &vis)).unwrap();
    let all = read_idi(&path, &Selection::default(), None).unwrap();
    assert_eq!(all.scans, ["No0001", "No0002", "No0003", "No0004"]);
    for (source, count) in [("SC0100", 1), ("SC0200", 2)] {
        let selection = Selection { source: Some(source.into()), ..Default::default() };
        let single = read_idi(&path, &selection, None).unwrap();
        let together = all.fringe((1, 2), source, 0, &options()).unwrap();
        let alone = single.fringe((1, 2), source, 0, &options()).unwrap();
        assert_eq!(together.scans.len(), count);
        assert!(together.scans.iter().map(|(_, f)| f).eq(alone.scans.iter().map(|(_, f)| f)));
    }
    // A second center in No0002 must not take the name of the next scheduled scan.
    let schedule = doppio::doppio_io::Experiment::parse(
        "VEX_rev = 1.5; $EXPER; def SYNTH; enddef; $SCHED;
         scan No0002; start=2020y002d01h01m30s; mode=M; station=AA:0 sec:60 sec;
             source=SC0100; source=SC0200; endscan;
         scan No0003; start=2020y002d01h05m00s; mode=M; station=AA:0 sec:60 sec; source=SC0200; endscan;",
    )
    .unwrap();
    let named = read_idi(&path, &Selection::default(), Some(&schedule)).unwrap();
    assert_eq!(named.scans, ["No0001", "No0002", "No0004", "No0003"]);
}

#[test]
fn a_file_is_read_in_part() {
    let path = file("idi-part.FITS");
    // one baseline, named either way around; the delays stay those of the file's order
    let select = Selection { baseline: Some(("cc".into(), "AA".into())), ..Default::default() };
    let data = read_idi(&path, &select, None).unwrap();
    assert_eq!(data.vis.rows(), 240);
    let groups = data.groups();
    assert_eq!(groups.len(), 3);
    assert!(groups.iter().all(|g| (g.baseline, g.st1.as_str(), g.st2.as_str()) == ((1, 3), "AA", "CC")));
    let b = data.fringe((1, 3), "SC0200", 0, &options()).unwrap();
    assert_eq!(b.scans.len(), 2);
    assert!(b.scans.iter().flat_map(|(_, f)| &f.delay).all(|d| (d - (LEFT[2] + EXTRA)).abs() < 0.3e-9));
    // one source
    let select = Selection { source: Some("cal".into()), ..Default::default() };
    let data = read_idi(&path, &select, None).unwrap();
    assert_eq!((data.vis.rows(), data.scans.len(), data.groups().len()), (180, 1, 3));
    // what is not in the file is named with what is
    let fails = |select: Selection| match read_idi(&path, &select, None) {
        Err(Error::Missing(what)) => what,
        other => panic!("{:?}", other.map(|d| d.vis.rows())),
    };
    assert!(fails(Selection { source: Some("SC".into()), ..Default::default() }).contains("CAL, SC0100, SC0200"));
    assert!(
        fails(Selection { baseline: Some(("AA".into(), "DD".into())), ..Default::default() }).contains("AA, BB, CC")
    );
    assert!(
        fails(Selection { near_field: vec![("X*".into(), "x".into())], ..Default::default() }).contains("source X*: ")
    );
    assert!(fails(Selection { stokes: Some(-2), ..Default::default() }).contains("[-1]"));
    assert!(read_idi(&path, &Selection { stokes: Some(-1), ..Default::default() }, None).is_ok());
    // a source named like a spacecraft is that spacecraft
    let select = Selection { spacecraft: vec!["sc0100".into()], ..Default::default() };
    let data = read_idi(&path, &select, None).unwrap();
    assert_eq!(data.fitted_as[1], ("sc0100".to_string(), true));
    assert_eq!(data.fitted_as[2], ("SC0200".to_string(), false));
}
