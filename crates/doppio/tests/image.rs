//! Files to a visibility set, an image and a position: synthetic observations written as UVFITS
//! and as FITS-IDI, read back through `doppio::image` and imaged.

use std::path::{Path, PathBuf};

use doppio::doppio_core::{Epoch, Utc};
use doppio::doppio_image::synth::{Coverage, add_noise, observe};
use doppio::doppio_image::{ImageOptions, MAS, VisSet};
use doppio::doppio_io::FitsImage;
use doppio::doppio_io::idi::{self, Antenna, Band, Idi, Source};
use doppio::doppio_io::uvfits::{self, Uvfits};
use doppio::image::{self, FitOptions, ImageProvenance, Model, Plane, Polarization, Selection};

const FREQ: f64 = 15.3e9;

struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Scratch {
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("image-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        Scratch(dir)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// A 1.5 Jy source 0.2 mas east and 0.1 mas south of the phase center, seen by ten antennas.
fn observation() -> (VisSet, [f64; 2]) {
    let mut vis = observe(&Coverage::default(), 31);
    let truth = [0.2 * MAS, -0.1 * MAS];
    vis.add_point(1.5, truth[0], truth[1]);
    add_noise(&mut vis, 0.05, 32);
    (vis, truth)
}

/// The set as a UVFITS file of two hands (each with twice the variance, so that their mean is the
/// set) in one band: `(u, v, w)` in seconds, with the sign of the format.
fn as_uvfits(vis: &VisSet) -> Uvfits {
    let day = Epoch::<Utc>::from_ymd(2019, 6, 13, 0.0);
    let mut uv = Uvfits {
        object: "SYNTH".into(),
        telescope: "TEST".into(),
        equinox: Some(2000.0),
        ra: 5.0,
        dec: 0.6,
        stokes: vec![-1, -2],
        n_chan: 1,
        bands: vec![Band { freq: FREQ, ch_width: 32e6, bandwidth: 32e6, sideband: 1 }],
        antennas: (1..=vis.baseline.iter().map(|b| i32::from(b.1)).max().unwrap_or(0))
            .map(|no| (no, format!("A{no:02}")))
            .collect(),
        time: Vec::new(),
        baseline: Vec::new(),
        uvw: Vec::new(),
        inttim: Vec::new(),
        source: Vec::new(),
        sources: Vec::new(),
        calibrator: None,
        standing: None,
        data: Vec::new(),
    };
    for i in 0..vis.len() {
        uv.time.push(day.shift(vis.time[i]));
        uv.baseline.push((i32::from(vis.baseline[i].0), i32::from(vis.baseline[i].1)));
        // as AIPS writes it: the baseline as it is, the visibility conjugated
        uv.uvw.push([vis.u[i] / FREQ, vis.v[i] / FREQ, vis.w[i] / FREQ]);
        uv.inttim.push(30.0);
        uv.source.push(0);
        let cell = [vis.vis[i].re as f32, -vis.vis[i].im as f32, (vis.weight[i] / 2.0) as f32];
        uv.data.extend([cell, cell]);
    }
    uv
}

#[test]
fn uvfits_to_an_image_and_a_position() {
    let scratch = Scratch::new("uvfits");
    let (vis, truth) = observation();
    let mut uv = as_uvfits(&vis);
    // one hand of the first visibility is flagged, both of the second
    uv.data[1][2] = 0.0;
    uv.data[2][2] = -1.0;
    uv.data[3][2] = 0.0;
    let path = scratch.0.join("synth.uvf");
    std::fs::write(&path, uvfits::write(&uv)).unwrap();

    let select = Selection::default();
    let (read, info) = image::read_visibilities(&path, &select).unwrap();
    assert_eq!((info.format, info.source.as_str(), info.flagged, info.scans), ("UVFITS", "SYNTH", 1, 24));
    assert_eq!((info.antennas.len(), info.antennas[0].as_str(), info.frequency), (10, "A01", [FREQ, FREQ]));
    assert_eq!(info.input.sha256.len(), 64);
    assert_eq!(info.frame, "J2000");
    assert!(info.start < info.epoch && info.epoch < info.stop);
    assert_eq!(read.len(), vis.len() - 1);
    // the set that was written, as 32-bit floats hold it; the first visibility has the weight of
    // its one hand
    for (i, j) in [(0, 0), (1, 2), (read.len() - 1, vis.len() - 1)] {
        assert!((read.u[i] / vis.u[j] - 1.0).abs() < 1e-6 && (read.v[i] / vis.v[j] - 1.0).abs() < 1e-6);
        assert!((read.vis[i] - vis.vis[j]).norm() < 1e-6);
        assert!((read.time[i] - vis.time[j]).abs() < 0.02 && read.baseline[i] == vis.baseline[j]);
        let expected = if j == 0 { vis.weight[j] / 2.0 } else { vis.weight[j] };
        assert!((read.weight[i] / expected - 1.0).abs() < 1e-6);
    }
    assert_eq!(read.scan, vis.scan[1..]);

    let opt = ImageOptions { n: 256, ..Default::default() };
    let dirty = image::dirty_image(&read, &opt).unwrap();
    assert!((dirty.peak.l - truth[0]).hypot(dirty.peak.m - truth[1]) < 0.02 * MAS, "{:?}", dirty.peak);
    assert!((dirty.peak.value - 1.5).abs() < 0.01);
    let fit = image::fit_source(&read, [dirty.peak.l, dirty.peak.m], dirty.peak.value, &FitOptions::default()).unwrap();
    for (k, truth) in truth.iter().enumerate() {
        assert!((fit.offset[k] - *truth).abs() < 3.0 * fit.fisher.sigma[k], "{:?} {:?}", fit.offset, fit.fisher.sigma);
    }
    assert!((fit.chi2_reduced - 1.0).abs() < 0.1 && fit.bootstrap.is_some());

    // one hand alone: the same source, half the weight
    let (hand, info) =
        image::read_visibilities(&path, &Selection { polarization: Polarization::Product(-2), ..select.clone() })
            .unwrap();
    assert_eq!((hand.len(), info.flagged, info.polarization.name()), (vis.len() - 2, 2, "LL"));
    assert!((hand.weight[5] / vis.weight[7] - 0.5).abs() < 1e-6);

    // the image as a FITS file: the phase center at the pixel of the beam's peak, east to the left
    let provenance = ImageProvenance::new(Some(&info), format!("{opt:?}"));
    let (_, info) = image::read_visibilities(&path, &select).unwrap();
    let fits = image::fits(&dirty, &info, Plane::Image, &provenance);
    let back = FitsImage::read(&mut &fits.write("doppio test")[..]).unwrap();
    assert_eq!(
        (back.nx, back.ny, back.crpix, back.object.as_str(), back.unit.as_str()),
        (256, 256, [129.0, 129.0], "SYNTH", "JY/BEAM")
    );
    assert!((back.ra - 5.0).abs() < 1e-14 && (back.dec - 0.6).abs() < 1e-14);
    assert!(back.cdelt[0] < 0.0 && (back.cdelt[1] / dirty.cell - 1.0).abs() < 1e-12 && back.cdelt[0] == -back.cdelt[1]);
    assert_eq!(back.data[dirty.peak.iy * 256 + dirty.peak.ix], dirty.image[dirty.peak.iy * 256 + dirty.peak.ix] as f32);
    let beam = dirty.restoring.unwrap();
    assert!((back.beam.unwrap().0 / beam.major - 1.0).abs() < 1e-12);
    let beam_plane = image::fits(&dirty, &info, Plane::Beam, &provenance);
    assert_eq!(beam_plane.data[128 * 256 + 128], 1.0);
    assert!(fits.history.iter().any(|line| line.contains(&info.input.sha256)));

    // what the file has not
    let message = |select: Selection| image::read_visibilities(&path, &select).unwrap_err().to_string();
    assert!(message(Selection { polarization: Polarization::Product(-3), ..Default::default() }).contains("[-1, -2]"));
    assert!(message(Selection { bands: vec![1], ..Default::default() }).contains("bands 0 to 0"));
    assert!(image::read_visibilities(scratch.0.join("none.uvf"), &select).is_err());
}

/// What a file says about itself is honored or refused, not passed over: its frame, a band named
/// twice, a source it does not hold, time stamps that differ between baselines.
#[test]
fn what_a_file_states_is_honored() {
    let scratch = Scratch::new("stated");
    let (vis, _) = observation();
    let write = |name: &str, uv: &Uvfits| {
        let path = scratch.0.join(name);
        std::fs::write(&path, uvfits::write(uv)).unwrap();
        path
    };
    let opt = ImageOptions { n: 64, ..Default::default() };
    let header = |path: &Path| {
        let (read, info) = image::read_visibilities(path, &Selection::default()).unwrap();
        let dirty = image::dirty_image(&read, &opt).unwrap();
        let provenance = ImageProvenance::new(Some(&info), String::new());
        let bytes = image::fits(&dirty, &info, Plane::Image, &provenance).write("doppio test");
        (info, String::from_utf8_lossy(&bytes[..2880]).to_string())
    };

    // the frame of the image is the frame of the data: B1950 stays B1950, and nothing is claimed
    // for a file that states none
    let old = write("b1950.uvf", &Uvfits { equinox: Some(1950.0), ..as_uvfits(&vis) });
    let (info, text) = header(&old);
    assert_eq!((info.frame.as_str(), info.equinox), ("B1950", Some(1950.0)));
    assert!(text.contains("RADESYS = 'FK4     '") && text.contains("EQUINOX =  1.950000000000000E3"), "{text}");
    assert!(!text.contains("ICRS"));
    let (info, text) = header(&write("j2000.uvf", &as_uvfits(&vis)));
    assert_eq!((info.frame.as_str(), info.equinox), ("J2000", Some(2000.0)));
    assert!(text.contains("RADESYS = 'FK5     '") && text.contains("EQUINOX =  2.000000000000000E3"), "{text}");
    let (info, text) = header(&write("unstated.uvf", &Uvfits { equinox: None, ..as_uvfits(&vis) }));
    assert_eq!((info.frame.as_str(), info.equinox), ("not stated in the file", None));
    assert!(!text.contains("RADESYS") && !text.contains("EQUINOX"));

    // a band named twice would count every visibility twice
    let message = |path: &Path, select: Selection| image::read_visibilities(path, &select).unwrap_err().to_string();
    assert!(message(&old, Selection { bands: vec![0, 0], ..Default::default() }).contains("band 0 is named twice"));
    // a source the file does not hold; the one it holds, in any case
    let other = Selection { source: Some("NOSUCH".into()), ..Default::default() };
    assert!(matches!(image::read_visibilities(&old, &other), Err(doppio::doppio_core::Error::Missing(_))));
    assert!(
        message(&old, other).contains("UVFITS source NOSUCH")
            && image::read_visibilities(&old, &Selection { source: Some("synth".into()), ..Default::default() })
                .is_ok()
    );

    // the stamps of one baseline 50 ms late: the scans stay scans, and the file's INTTIM counts
    // where it is longer than the step of the data
    let mut late = as_uvfits(&vis);
    for i in 0..late.rows() {
        if late.baseline[i] == (1, 2) {
            late.time[i] = late.time[i].shift(0.05);
        }
    }
    let path = write("late.uvf", &late);
    assert_eq!(image::read_visibilities(&path, &Selection::default()).unwrap().1.scans, 24);
    let (_, info) = image::read_visibilities(&path, &Selection { scan_gap: Some(1.0), ..Default::default() }).unwrap();
    assert_eq!(info.scans, 96);
    late.inttim = vec![400.0; late.rows()];
    let merged = image::read_visibilities(write("long.uvf", &late), &Selection::default()).unwrap().1.scans;
    assert!(merged < 24, "{merged}");
}

/// A UVFITS file whose groups are numbered by source: the source table says where each is, and
/// the header, which reads zero there, is not taken for the phase center.
#[test]
fn uvfits_sources_come_from_the_source_table() {
    let scratch = Scratch::new("sources");
    let (vis, truth) = observation();
    let source =
        |id, name: &str, ra, dec, equinox: &str| Source { id, name: name.into(), ra, dec, equinox: equinox.into() };
    let mut uv = as_uvfits(&vis);
    (uv.ra, uv.dec) = (0.0, 0.0);
    // every third group is a calibrator with nothing of the target in it
    uv.source = (0..uv.rows()).map(|i| if i % 3 == 2 { 5 } else { 3 }).collect();
    for i in (2..uv.rows()).step_by(3) {
        uv.data[2 * i] = [9.0, 0.0, 1.0];
        uv.data[2 * i + 1] = [9.0, 0.0, 1.0];
    }
    uv.sources = vec![source(3, "TARGET", 1.0, 0.5, "J2000"), source(5, "CAL", 2.0, -0.25, "B1950")];
    let path = scratch.0.join("two.uvf");
    std::fs::write(&path, uvfits::write(&uv)).unwrap();

    let named = |name: &str| Selection { source: Some(name.into()), ..Default::default() };
    let message = |select: Selection| image::read_visibilities(&path, &select).unwrap_err().to_string();
    assert!(message(Selection::default()).contains("several sources (TARGET, CAL)"));
    assert!(message(named("SYNTH")).contains("has TARGET, CAL"));
    let (read, info) = image::read_visibilities(&path, &named("target")).unwrap();
    assert_eq!((info.source.as_str(), read.len(), info.frame.as_str()), ("TARGET", vis.len() - vis.len() / 3, "J2000"));
    assert!((info.ra - 1.0).abs() < 1e-15 && (info.dec - 0.5).abs() < 1e-15 && info.warnings.is_empty());
    let fit =
        image::fit_position(&read, &ImageOptions { n: 256, ..Default::default() }, &FitOptions::default()).unwrap();
    assert!((fit.offset[0] - truth[0]).hypot(fit.offset[1] - truth[1]) < 0.01 * MAS && (fit.flux - 1.5).abs() < 0.01);
    let (cal, info) = image::read_visibilities(&path, &named("CAL")).unwrap();
    assert_eq!((info.source.as_str(), cal.len(), info.frame.as_str()), ("CAL", vis.len() / 3, "B1950"));
    assert!((info.ra - 2.0).abs() < 1e-15 && (info.dec + 0.25).abs() < 1e-15 && cal.vis[0].re == 9.0);

    // one numbered source: its row of the table, without being named
    let one = Uvfits { source: vec![3; uv.rows()], ..uv.clone() };
    std::fs::write(&path, uvfits::write(&one)).unwrap();
    let (read, info) = image::read_visibilities(&path, &Selection::default()).unwrap();
    assert_eq!((info.source.as_str(), read.len(), info.ra, info.warnings.len()), ("TARGET", vis.len(), 1.0, 0));

    // no table and a header that reads zero: the offsets hold, and the report says what does not
    let bare = Uvfits { source: vec![0; uv.rows()], sources: Vec::new(), ..uv.clone() };
    std::fs::write(&path, uvfits::write(&bare)).unwrap();
    let (read, info) = image::read_visibilities(&path, &Selection::default()).unwrap();
    assert!(info.warnings.len() == 1 && info.warnings[0].contains("reads RA 0, Dec 0"), "{:?}", info.warnings);
    let opt = ImageOptions { n: 64, ..Default::default() };
    let (dirty, fit) = image::locate(&read, &opt, &FitOptions { bootstrap: 0, ..Default::default() }).unwrap();
    let provenance = ImageProvenance::new(Some(&info), String::new());
    let report = image::position_report(Some(&info), &read, &dirty, &fit, &provenance);
    assert!(report["warnings"][0].as_str().unwrap().contains("reads RA 0, Dec 0"), "{}", report["warnings"]);
    assert!(image::image_report(Some(&info), &read, &dirty, &provenance)["warnings"][0].is_string());
}

/// A bootstrap over two scans is low: the fit says so, in the report too.
#[test]
fn a_bootstrap_over_few_scans_is_reported_as_low() {
    let warned = |scans: usize| {
        let mut vis = observe(&Coverage { scans, per_scan: 48 / scans, ..Default::default() }, 51);
        vis.add_point(1.0, 0.0, 0.0);
        add_noise(&mut vis, 0.05, 52);
        let opt = ImageOptions { n: 64, ..Default::default() };
        let (dirty, fit) = image::locate(&vis, &opt, &FitOptions { bootstrap: 50, ..Default::default() }).unwrap();
        assert_eq!((fit.scans, fit.replicates, fit.dropped, fit.bootstrap.is_some()), (scans, 50, 0, true));
        let report = image::position_report(None, &vis, &dirty, &fit, &ImageProvenance::new(None, String::new()));
        assert_eq!(report["bootstrap_dropped"], 0);
        (image::position_warnings(None, &fit), report["warnings"].as_array().unwrap().len())
    };
    let (few, in_report) = warned(2);
    assert!(few.len() == 1 && in_report == 1 && few[0].contains("draws from 2 scans"), "{few:?}");
    assert!(few[0].contains(&format!("fewer than {}", image::FEW_SCANS)));
    assert_eq!(warned(4).0.len(), 1);
    assert_eq!(warned(6), (Vec::new(), 0));
}

/// The same observation as a correlator's FITS-IDI file would hold it once calibrated: two bands of
/// eight channels, two sources.
#[test]
fn fits_idi_to_an_image() {
    let scratch = Scratch::new("idi");
    let (vis, truth) = observation();
    let rdate = Epoch::<Utc>::from_ymd(2019, 6, 13, 0.0);
    let mut file = Idi::new("DIFX", "SYNTH", rdate);
    file.stokes = vec![-1];
    file.n_chan = 8;
    // the first band is centered on the frequency the set was made for
    file.bands = vec![
        Band { freq: FREQ - 3.5 * 4e6, ch_width: 4e6, bandwidth: 32e6, sideband: 1 },
        Band { freq: FREQ + 100e6 + 3.5 * 4e6, ch_width: 4e6, bandwidth: 32e6, sideband: -1 },
    ];
    file.antennas = (1..=10)
        .map(|no| Antenna {
            no,
            name: format!("A{no:02}"),
            xyz: [0.0; 3],
            velocity: [0.0; 3],
            mount: 0,
            axis_offset: 0.0,
        })
        .collect();
    file.sources = ["OTHER", "TARGET"]
        .iter()
        .zip(1..)
        .map(|(name, id)| Source { id, name: name.to_string(), ra: 5.0, dec: 0.6, equinox: "J2000".into() })
        .collect();
    let mut table = idi::Visibilities {
        stokes: -1,
        n_band: 2,
        n_chan: 8,
        time: Vec::new(),
        baseline: Vec::new(),
        source: Vec::new(),
        inttim: Vec::new(),
        uvw: Vec::new(),
        weight: Vec::new(),
        data: Vec::new(),
    };
    for i in 0..vis.len() {
        table.time.push(rdate.shift(vis.time[i]));
        table.baseline.push((i32::from(vis.baseline[i].0), i32::from(vis.baseline[i].1)));
        // every tenth row is another source, with nothing of the target in it
        let other = i % 10 == 9;
        table.source.push(if other { 1 } else { 2 });
        table.inttim.push(30.0);
        // station 1 minus station 2 in seconds, as a FITS-IDI file has it
        let uvw = [vis.u[i] / FREQ, vis.v[i] / FREQ, vis.w[i] / FREQ];
        table.uvw.push(uvw);
        table.weight.extend([1.0, 1.0]);
        for band in 0..2 {
            // the second band is 100 MHz up: the source's phase scales with the frequency
            let center = FREQ + 100e6 * f64::from(band);
            let phase = -std::f64::consts::TAU * center * (uvw[0] * truth[0] + uvw[1] * truth[1]);
            let (sin, cos) = phase.sin_cos();
            let cell = if other { [9.0, 9.0] } else { [(1.5 * cos) as f32, (1.5 * sin) as f32] };
            table.data.extend([cell; 8]);
        }
    }
    let path = scratch.0.join("synth.FITS");
    std::fs::write(&path, idi::write(&file, &table)).unwrap();

    let target = Selection { source: Some("target".into()), ..Default::default() };
    let (read, info) = image::read_visibilities(&path, &target).unwrap();
    let kept = vis.len() - vis.len() / 10;
    assert_eq!((info.format, info.source.as_str(), read.len(), info.flagged), ("FITS-IDI", "TARGET", 2 * kept, 0));
    assert_eq!(info.frame, "J2000");
    assert!((info.frequency[0] - FREQ).abs() < 1.0 && (info.frequency[1] - FREQ - 100e6).abs() < 1.0);
    assert!((read.u[0] / vis.u[0] - 1.0).abs() < 1e-12 && (read.u[1] / vis.u[0] - (FREQ + 100e6) / FREQ).abs() < 1e-12);
    assert_eq!((read.band[0], read.band[1], read.baseline[0]), (0, 1, vis.baseline[0]));
    let dirty = image::dirty_image(&read, &ImageOptions { n: 256, ..Default::default() }).unwrap();
    assert!((dirty.peak.l - truth[0]).hypot(dirty.peak.m - truth[1]) < 0.02 * MAS, "{:?}", dirty.peak);
    assert!((dirty.peak.value - 1.5).abs() < 0.01);
    let fit =
        image::fit_source(&read, [dirty.peak.l, dirty.peak.m], 1.5, &FitOptions { bootstrap: 0, ..Default::default() })
            .unwrap();
    assert!((fit.offset[0] - truth[0]).hypot(fit.offset[1] - truth[1]) < 1e-6 * MAS, "{:?}", fit.offset);

    // one band; a file of two sources wants one named; a polarization it has not
    let (one, _) = image::read_visibilities(&path, &Selection { bands: vec![1], ..target.clone() }).unwrap();
    assert!(one.len() == kept && one.band.iter().all(|b| *b == 1));
    let message = |select: Selection| image::read_visibilities(&path, &select).unwrap_err().to_string();
    assert!(message(Selection::default()).contains("OTHER, TARGET"));
    assert!(message(Selection { source: Some("NONE".into()), ..Default::default() }).contains("has OTHER, TARGET"));
    assert!(message(Selection { polarization: Polarization::Product(-2), ..target }).contains("[-1]"));
}

/// The file the Python tests read (`crates/doppio-py/tests/fixtures/synth.uvf`): six antennas, 360
/// visibilities of a 1.5 Jy source 0.2 mas east and 0.1 mas south of the phase center. Written
/// anew with `DOPPIO_WRITE_FIXTURES=1`.
#[test]
fn the_fixture_of_the_python_tests() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../doppio-py/tests/fixtures/synth.uvf");
    let truth = [0.2 * MAS, -0.1 * MAS];
    if std::env::var_os("DOPPIO_WRITE_FIXTURES").is_some() {
        let mut vis = observe(&Coverage { antennas: 6, scans: 12, per_scan: 2, ..Default::default() }, 41);
        vis.add_point(1.5, truth[0], truth[1]);
        add_noise(&mut vis, 0.05, 42);
        std::fs::write(&path, uvfits::write(&as_uvfits(&vis))).unwrap();
    }
    let (vis, info) = image::read_visibilities(&path, &Selection::default()).unwrap();
    assert_eq!((vis.len(), info.scans, info.antennas.len(), info.source.as_str()), (360, 12, 6, "SYNTH"));
    let fit = image::fit_position(&vis, &ImageOptions::default(), &FitOptions::default()).unwrap();
    for (k, truth) in truth.iter().enumerate() {
        assert!((fit.offset[k] - *truth).abs() < 3.0 * fit.fisher.sigma[k], "{:?} {:?}", fit.offset, fit.fisher.sigma);
    }
    // a Gaussian fitted to this point source keeps every replicate of its bootstrap
    let gaussian = FitOptions { model: Model::Gaussian, ..Default::default() };
    let wide = image::fit_position(&vis, &ImageOptions::default(), &gaussian).unwrap();
    assert_eq!((wide.replicates, wide.dropped, wide.bootstrap.is_some()), (200, 0, true));
    assert!((wide.offset[0] - truth[0]).hypot(wide.offset[1] - truth[1]) < 0.01 * MAS);
    assert!(!wide.lobes.unwrap().ambiguous);
}

/// What a reconstruction could not do is in the report and in the FITS header, not on a terminal
/// only: self-calibration of noise, a flux that is noise, an iteration cap.
#[test]
fn the_doubts_of_a_reconstruction_are_in_every_product() {
    let scratch = Scratch::new("doubts");
    let mut noise = observe(&Coverage { per_scan: 2, ..Default::default() }, 51);
    add_noise(&mut noise, 1.0, 52);
    let path = scratch.0.join("noise.uvf");
    std::fs::write(&path, uvfits::write(&as_uvfits(&noise))).unwrap();
    let (vis, info) = image::read_visibilities(&path, &Selection::default()).unwrap();
    let opt = ImageOptions { n: 64, ..Default::default() };
    let request = image::ReconstructionRequest { deconvolve: Some("clean"), ..Default::default() };
    let rml = image::ReconstructionRequest { deconvolve: Some("rml"), regularization: Some(1e-4), ..request };
    for (request, message) in [
        (image::ReconstructionRequest { self_cal: true, ..request }, "self-calibration was skipped"),
        (request, "No significant emission was found"),
        (image::ReconstructionRequest { threshold: Some(1e-4), iterations: Some(3), ..request }, "cap of 3 updates"),
        (image::ReconstructionRequest { iterations: Some(500), ..rml }, "the model has fitted noise"),
    ] {
        let (map, provenance) = image::make_image(&vis, Some(&info), &opt, request).unwrap();
        let report = image::image_report(Some(&info), &vis, &map, &provenance);
        assert!(report["warnings"].to_string().contains(message), "{message}: {}", report["warnings"]);
        let fits = image::fits(&map, &info, Plane::Image, &provenance);
        assert!(fits.history.concat().contains(message), "{message}: {:?}", fits.history);
    }
}
