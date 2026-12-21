//! Files to a visibility set, an image and a position: synthetic observations written as UVFITS
//! and as FITS-IDI, read back through `doppio::image` and imaged.

use std::path::{Path, PathBuf};

use doppio::doppio_core::{Epoch, Utc};
use doppio::doppio_image::synth::{Coverage, add_noise, observe};
use doppio::doppio_image::{ImageOptions, MAS, VisSet};
use doppio::doppio_io::FitsImage;
use doppio::doppio_io::idi::{self, Antenna, Band, Idi, Source};
use doppio::doppio_io::uvfits::{self, Uvfits};
use doppio::image::{self, FitOptions, ImageProvenance, Plane, Polarization, Selection};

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
        data: Vec::new(),
    };
    for i in 0..vis.len() {
        uv.time.push(day.shift(vis.time[i]));
        uv.baseline.push((i32::from(vis.baseline[i].0), i32::from(vis.baseline[i].1)));
        uv.uvw.push([-vis.u[i] / FREQ, -vis.v[i] / FREQ, -vis.w[i] / FREQ]);
        uv.inttim.push(30.0);
        uv.source.push(0);
        let cell = [vis.vis[i].re as f32, vis.vis[i].im as f32, (vis.weight[i] / 2.0) as f32];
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
        let uvw = [-vis.u[i] / FREQ, -vis.v[i] / FREQ, -vis.w[i] / FREQ];
        table.uvw.push(uvw);
        table.weight.extend([1.0, 1.0]);
        for band in 0..2 {
            // the second band is 100 MHz up: the source's phase scales with the frequency
            let center = FREQ + 100e6 * f64::from(band);
            let phase = std::f64::consts::TAU * center * (uvw[0] * truth[0] + uvw[1] * truth[1]);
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
}
