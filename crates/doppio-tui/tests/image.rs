use std::process::Command;

fn snapshot(args: &[&str]) -> String {
    let fixture = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../doppio-py/tests/fixtures/synth.uvf");
    let out = Command::new(env!("CARGO_BIN_EXE_crema"))
        .env("CREMA_SETTINGS", "/dev/null")
        .env("DOPPIO_OFFLINE", "1")
        .arg("--image")
        .arg(fixture)
        .args(["--snapshot", "image", "--npix", "64", "--cell", "0.05", "--size", "160x48"])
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
