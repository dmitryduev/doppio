use std::process::Command;

fn snapshot(args: &[&str]) -> String {
    snapshot_at("160x48", args)
}

fn snapshot_at(size: &str, args: &[&str]) -> String {
    let fixture = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../doppio-py/tests/fixtures/synth.uvf");
    let out = Command::new(env!("CARGO_BIN_EXE_crema"))
        .env("CREMA_SETTINGS", "/dev/null")
        .env("DOPPIO_OFFLINE", "1")
        .arg("--image")
        .arg(fixture)
        .args(["--snapshot", "image", "--npix", "64", "--cell", "0.05", "--size", size])
        .args(args)
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    String::from_utf8(out.stdout).unwrap()
}

#[test]
fn maps_and_position_from_the_original_visibilities() {
    let text = snapshot(&["--deconvolve", "clean", "--threshold", "0.005"]);
    for phrase in ["SYNTH", "RESTORED", "360 vis", "Point fit", "+0.199", "-0.100", "Jy/beam", "Statistical"] {
        assert!(text.contains(phrase), "{phrase:?} missing from {text}");
    }
    assert!(!text.contains(env!("CARGO_MANIFEST_DIR")));
    let selected = snapshot(&["--deconvolve", "clean", "--keys", "2,left,up,z"]);
    for phrase in ["RESIDUAL", "E +0.050", "N +0.050", "2x"] {
        assert!(selected.contains(phrase), "{phrase:?} missing from {selected}");
    }
}

#[test]
fn dirty_only_still_has_the_beam() {
    let text = snapshot(&["--keys", "tab"]);
    assert!(text.contains("DIRTY BEAM"));
    assert!(!text.contains("RESTORED"));
}

#[test]
fn exported_view_matches_the_rendered_fit_and_does_not_leak_the_input_path() {
    let fixture = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../doppio-py/tests/fixtures/synth.uvf");
    let file = std::env::temp_dir().join(format!("doppio-view-test-{}.json", std::process::id()));
    let save = || {
        Command::new(env!("CARGO_BIN_EXE_crema"))
            .env("CREMA_SETTINGS", "/dev/null")
            .env("DOPPIO_OFFLINE", "1")
            .arg("--image")
            .arg(&fixture)
            .args(["--npix", "64", "--cell", "0.05", "--deconvolve", "clean", "--export-view"])
            .arg(&file)
            .output()
            .unwrap()
    };
    let result = save();
    assert!(result.status.success(), "{}", String::from_utf8_lossy(&result.stderr));
    assert!(!save().status.success(), "do not overwrite an existing file");
    let text = std::fs::read_to_string(&file).unwrap();
    std::fs::remove_file(&file).unwrap();
    assert!(!text.contains("synth.uvf"));
    let view: serde_json::Value = serde_json::from_str(&text).unwrap();
    assert_eq!(view["schema"], "doppio.image.v1");
    assert_eq!(view["planes"]["RESTORED"].as_array().unwrap().len(), 64 * 64);
    assert_eq!(view["planes"].as_object().unwrap().len(), 5);
    assert!((view["fit"]["east_mas"].as_f64().unwrap() - 0.2).abs() < 0.002);
    let model: Vec<_> = view["planes"]["MODEL"].as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect();
    assert_eq!(model[30 * 64 + 28], model.iter().copied().fold(0., f64::max));
    assert!((model.iter().sum::<f64>() - 1.5).abs() < 0.02);
}

#[test]
fn narrow_view_keeps_both_coordinates_and_cursor_visible() {
    let text = snapshot_at("68x38", &["--deconvolve", "clean"]);
    assert!(text.contains("│ Dec "));
    assert!(text.contains("E +0.000"));
    assert!(text.contains("q quit"));
}

#[cfg(unix)]
#[test]
fn image_snapshots_are_private_and_never_overwrite() {
    use std::os::unix::fs::PermissionsExt;
    let fixture = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../doppio-py/tests/fixtures/synth.uvf");
    for flag in ["--export-view", "--export-svg"] {
        let path = std::env::temp_dir().join(format!("doppio-private-{}{flag}", std::process::id()));
        let output = || {
            Command::new(env!("CARGO_BIN_EXE_crema"))
                .env("CREMA_SETTINGS", "/dev/null")
                .env("DOPPIO_OFFLINE", "1")
                .arg("--image")
                .arg(&fixture)
                .args(["--npix", "32", flag])
                .arg(&path)
                .output()
                .unwrap()
        };
        let first = output();
        assert!(first.status.success(), "{}", String::from_utf8_lossy(&first.stderr));
        let mode = std::fs::metadata(&path).unwrap().permissions().mode();
        let second = output();
        std::fs::remove_file(path).unwrap();
        assert_eq!(mode & 0o777, 0o600, "{flag}");
        assert!(!second.status.success());
    }
}

/// Two equal points 1 mas apart on the coverage of the synthetic field, so that no one position is
/// right, with the calibrator that a phase-referenced file names in its header (`None`: it names none).
fn ambiguous_field(name: &str, calibrator: Option<&str>) -> std::path::PathBuf {
    use doppio::doppio_io::idi::Source;
    use doppio::doppio_io::uvfits::{self, Uvfits};
    let fixture = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../doppio-py/tests/fixtures/synth.uvf");
    let mut uv = Uvfits::read(&mut std::fs::File::open(fixture).unwrap()).unwrap();
    let mas = std::f64::consts::PI / 180.0 / 3.6e6;
    let (chans, hands) = (uv.n_chan, uv.stokes.len());
    for (i, cell) in uv.data.iter_mut().enumerate() {
        let chan = i / hands;
        let band = chan / chans;
        let turns =
            uv.uvw[band / uv.bands.len()][0] * uv.bands[band % uv.bands.len()].channel(chan % chans) * 0.5 * mas;
        // one point 0.5 mas east and one 0.5 mas west: the imaginary parts cancel
        (cell[0], cell[1]) = (2.0 * (std::f64::consts::TAU * turns).cos() as f32, 0.0);
    }
    uv.calibrator =
        calibrator.map(|name| Source { id: 0, name: name.into(), ra: 1.0, dec: 0.5, equinox: "J2000".into() });
    let path = std::env::temp_dir().join(format!("doppio-{name}-{}.uvf", std::process::id()));
    std::fs::write(&path, uvfits::write(&uv)).unwrap();
    path
}

fn crema(path: &std::path::Path, args: &[&str]) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_crema"))
        .env("CREMA_SETTINGS", "/dev/null")
        .env("DOPPIO_OFFLINE", "1")
        .arg("--image")
        .arg(path)
        .args(["--npix", "64", "--cell", "0.05"])
        .args(args)
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    String::from_utf8(out.stdout).unwrap()
}

/// Ambiguous, self-calibrated and stopped after three CLEAN steps.
const DOUBTFUL: [&str; 6] = ["--deconvolve", "clean", "--iterations", "3", "--self-cal", "--snapshot"];

#[test]
fn no_caveat_of_a_position_is_dropped_in_silence() {
    let path = ambiguous_field("caveats", Some("J1000+30"));
    let shot =
        |size: &str, keys: &str| crema(&path, &[&DOUBTFUL[..], &["image", "--size", size, "--keys", keys]].concat());
    let sizes = ["64x18", "80x20", "80x24", "100x30", "120x40", "160x48"];
    let shots = sizes.map(|size| (size, shot(size, "p")));
    let small = shot("60x17", "p");
    // read every line of the warnings on the smallest screen, one step at a time
    let mut read = String::new();
    for steps in 0..40 {
        read.push_str(&shot("64x18", &format!("w{}", ",j".repeat(steps))));
    }
    std::fs::remove_file(&path).unwrap();
    for (size, text) in &shots {
        for phrase in [
            "Ambiguous position",
            "Registration lost",
            "3 steps   at cap",
            "4 warnings, w to read: ambiguous position, registration lost",
            "Relative to calibrator J1000+30",
        ] {
            assert!(text.contains(phrase), "{phrase:?} missing at {size} from\n{text}");
        }
    }
    assert!(small.contains("needs 64 x 18") && small.contains("4 warnings not shown"), "{small}");
    for phrase in [
        "! The weights predict",
        "! phase self-calibration",
        "! CLEAN stopped at its",
        "! the position is ambiguous",
        "scroll",
    ] {
        assert!(read.contains(phrase), "{phrase:?} missing from the warnings");
    }
    assert!(read.contains("propagation effects."), "the last line can be reached");
}

#[test]
fn a_position_names_its_calibrator_or_says_that_none_is_recorded() {
    for (name, calibrator, shown) in
        [("named", Some("J1000+30"), "calibrator J1000+30"), ("unnamed", None, "reference not recorded")]
    {
        let path = ambiguous_field(name, calibrator);
        let view = path.with_extension("json");
        let text = crema(&path, &["--snapshot", "image", "--size", "80x24", "--export-view", view.to_str().unwrap()]);
        let saved: serde_json::Value = serde_json::from_slice(&std::fs::read(&view).unwrap()).unwrap();
        std::fs::remove_file(&path).unwrap();
        std::fs::remove_file(&view).unwrap();
        assert!(text.contains(&format!("Relative to {shown}")), "{text}");
        assert!(saved.as_object().unwrap().contains_key("relative_to"));
        assert_eq!(saved["relative_to"]["name"].as_str(), calibrator);
    }
}

/// What `doppio phaseref` wrote into the header against a position, in cards made by hand.
#[test]
fn what_phaseref_said_against_a_position_is_a_caveat() {
    for (status, shown) in [
        ("WITHHELD", "2 warnings, w to read: NO POSITION from phaseref, ambiguous position"),
        ("DISTRUST", "2 warnings, w to read: DO NOT TRUST the position, ambiguous position"),
        ("UNCHECKED", "2 warnings, w to read: turns not checked, ambiguous position"),
    ] {
        let path = ambiguous_field(&format!("standing-{status}"), Some("J1000+30"));
        let mut bytes = std::fs::read(&path).unwrap();
        for (old, new) in [
            ("TELESCOP=", format!("PHSREFST= '{status}'")),
            ("BUNIT   =", "PHSREF01= 'the lobe''s place'".to_string()),
            ("EXTEND  =", "PHSREF02= 'is not known'".to_string()),
        ] {
            let at = bytes.chunks(80).position(|card| card.starts_with(old.as_bytes())).unwrap() * 80;
            bytes[at..at + 80].copy_from_slice(format!("{new:<80}").as_bytes());
        }
        std::fs::write(&path, bytes).unwrap();
        let view = path.with_extension("json");
        let text = crema(&path, &["--snapshot", "image", "--size", "120x40", "--export-view", view.to_str().unwrap()]);
        let saved: serde_json::Value = serde_json::from_slice(&std::fs::read(&view).unwrap()).unwrap();
        std::fs::remove_file(&path).unwrap();
        std::fs::remove_file(&view).unwrap();
        assert!(text.contains(shown), "{shown:?} missing from\n{text}");
        assert!(saved["warnings"][0].as_str().unwrap().ends_with(": the lobe's place is not known"), "{saved}");
    }
}
