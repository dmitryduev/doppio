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
