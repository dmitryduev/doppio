//! Full, offline two-bit path through the public CLI. A changing sky signal
//! and the controls are generated independently of the correlator.
use doppio::doppio_io::{DelFormat, DelScan, DelTable};
use serde_json::Value;
use std::{f64::consts::TAU, fs, path::Path, process::Command};

const SITES: [(&str, f64, f64); 3] = [("Aa", 0., 0.2), ("Bb", 0.000_123_4, -0.35), ("Cc", -0.000_068_75, 0.7)];
const RATE: usize = 32000;
fn fixture(dir: &Path, drift: f64, sign: f64) {
    let mut vex = String::from(
        "VEX_rev = 1.5;
$EXPER;def TEST;exper_name=TEST;enddef;
$MODE;def M;ref $FREQ=F:Aa:Bb:Cc;ref $THREADS=T:Aa:Bb:Cc;enddef;
$THREADS;def T;thread=0:0:1:0.064:1:2:::1000;channel=&CH01:0:0;enddef;
$ANTENNA;def A;axis_type=az:el;axis_offset=0 m;enddef;
$SITE;def S;site_ID=Aa;site_name=Test;site_position=6378137 m:0 m:0 m;enddef;
$SCHED;scan N;start=2024y001d00h00m00s;mode=M;source=Q;
station=Aa:0 sec:5 sec;station=Bb:0 sec:5 sec;station=Cc:0 sec:5 sec;endscan;
$FREQ;def F;sample_rate=32000 s/sec;chan_def=:10 MHz:",
    );
    vex.push_str(if sign > 0. { "U" } else { "L" });
    vex.push_str(":16 kHz:&CH01:&BBC1;enddef;\n$STATION;\n");
    let mut seed = 2567u32;
    let mut noise = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        seed as f64 / u32::MAX as f64 - 0.5
    };
    for (code, delay, phase) in SITES {
        vex.push_str(&format!("def {code};ref $SITE=S;ref $ANTENNA=A;enddef;\n"));
        let block = DelScan {
            scan: "N".into(),
            source: "Q".into(),
            mjd: 60310,
            time: (1..=6).map(f64::from).collect(),
            u: vec![0.; 6],
            v: vec![0.; 6],
            w: vec![0.; 6],
            delay: vec![delay; 6],
            phase: vec![0.; 6],
            amplitude: vec![1.; 6],
        };
        let tab = DelTable { station: code.into(), format: DelFormat::V0, source_pad: b' ', scans: vec![block] };
        fs::write(dir.join(format!("TEST_{code}.del")), tab.to_bytes(false).unwrap()).unwrap();
        let mut data = Vec::new();
        for sec in 0..5u32 {
            for frame in 0..8u32 {
                for word in [sec, 48 << 24 | frame, 129, 1 << 26, 0, 0, 0, 0] {
                    data.extend(word.to_le_bytes())
                }
                for i in 0..1000 {
                    let mut byte = 0;
                    for b in 0..4 {
                        let t = sec as f64 - 1. + (frame * 4000 + 4 * i + b) as f64 / RATE as f64;
                        // Delay the RF signal, then downconvert by a fixed LO.
                        let u = t - delay;
                        let cycles = sign * 8000. * u + 0.5 * drift * u * u - 1e7 * delay;
                        let x = 0.35 * (TAU * cycles + phase).cos() + noise() + noise() + noise();
                        let q = if x < -0.5 {
                            0
                        } else if x < 0. {
                            1
                        } else if x < 0.5 {
                            2
                        } else {
                            3
                        };
                        byte |= q << (2 * b);
                    }
                    data.push(byte);
                }
            }
        }
        fs::write(dir.join(code), data).unwrap();
    }
    fs::write(dir.join("test.vix"), vex).unwrap();
}
fn command_at(dir: &Path, op: &str, start: &str, args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_doppio"))
        .current_dir(dir)
        .env_remove("DOPPIO_DATA")
        .env_remove("DOPPIO_CONFIG")
        .args([
            "correlate",
            op,
            "test.vix",
            "--scan",
            "N",
            "--start",
            start,
            "--del-dir",
            ".",
            "--input",
            "Aa=Aa",
            "--input",
            "Bb=Bb",
            "--input",
            "Cc=Cc",
        ])
        .args(args)
        .output()
        .unwrap()
}
fn command(dir: &Path, op: &str, args: &[&str]) -> Value {
    let out = command_at(dir, op, "2024-01-01T00:00:01", args);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    serde_json::from_slice(&out.stdout).unwrap()
}
fn val(v: &Value) -> f64 {
    v.as_f64().unwrap()
}
#[test]
fn two_bit_triangle() {
    let dir = std::env::temp_dir().join(format!("doppio-two-bit-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    for (sign, f) in [(1., "10008000"), (-1., "9992000")] {
        fixture(&dir, 0., sign);
        let tone = command(&dir, "tone", &["--tone-hz", f, "--seconds", "3"]);
        let fx = command(&dir, "fx", &["--channels", "128", "--seconds", "3"]);
        let row = &tone["integrations"][0];
        for line in row["lines"].as_array().unwrap() {
            assert!(val(&line["residual_hz"]).abs() < 0.02 && val(&line["corrected_snr"]) > 7., "{line}");
        }
        let mut closure = 0.;
        for (k, (a, b)) in [(0, 1), (0, 2), (1, 2)].into_iter().enumerate() {
            let bl = &row["baselines"][k];
            let phase = val(&bl["phase_rad"]);
            closure += if k == 1 { -phase } else { phase };
            let z = &fx["integrations"][0]["baselines"][k]["spectrum"][64];
            let fx_phase = sign * val(&z[1]).atan2(val(&z[0]));
            assert!((phase - (SITES[a].2 - SITES[b].2)).abs() < 0.07, "{bl}");
            assert!((phase - fx_phase).abs() < 0.03, "tone={phase} FX={fx_phase}");
            assert!(val(&bl["rate_hz"]).abs() < 0.01 && val(&bl["corrected_snr"]) > 7., "{bl}");
        }
        assert!(closure.abs() < 0.01);
    }
    fixture(&dir, 87., 1.);
    let tone = command(&dir, "tone", &["--tone-hz", "10008000", "--drift", "87"]);
    let b = &tone["integrations"][0]["baselines"][0];
    assert!(val(&b["corrected_snr"]) > 7. && (val(&b["rate_hz"]) - 87. * SITES[1].1).abs() < 0.01, "{b}");
    let bad = command(&dir, "tone", &["--tone-hz", "10008000", "--drift", "87", "--shift", "Bb=1"]);
    let shifted = &bad["integrations"][0];
    assert!((val(&shifted["lines"][1]["residual_hz"]) - 87.).abs() < 0.05, "{shifted}");
    assert!(val(&shifted["baselines"][1]["corrected_snr"]) > 7.);
    for k in [0, 2] {
        assert!(val(&shifted["baselines"][k]["corrected_snr"]) < 7., "{shifted}");
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn fx_sfxc_delay_correction_is_an_explicit_cpu_mode() {
    let dir = std::env::temp_dir().join(format!("doppio-fx-sfxc-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    fixture(&dir, 0., 1.);
    let opts = ["--channels", "256", "--sfxc-delay-correction"];
    let doc = command(&dir, "fx", &opts);
    assert_eq!(doc["sfxc_delay_correction"], true);
    let observed = command(&dir, "fx", &[&opts[..], &["--live", "--events", "fx.jsonl"]].concat());
    assert_eq!(doc, observed);
    let log = fs::read_to_string(dir.join("fx.jsonl")).unwrap();
    let last: Value = serde_json::from_str(log.lines().last().unwrap()).unwrap();
    assert_eq!(last["completed"], 1);
    assert_eq!(last["baseline"], doc["integrations"][0]["baselines"][2]);
    let z = &doc["integrations"][0]["baselines"][0]["spectrum"][128];
    let angle = val(&z[1]).atan2(val(&z[0]));
    assert!((angle - (SITES[0].2 - SITES[1].2)).abs() < 0.07, "{angle}");
    let fail = command_at(&dir, "fx", "2024-01-01T00:00:01", &["--sfxc-delay-correction", "--cuda", "0"]);
    assert!(!fail.status.success() && String::from_utf8_lossy(&fail.stderr).contains("--cuda"));
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn fx_reports_station_delay_rates_at_each_midpoint() {
    let dir = std::env::temp_dir().join(format!("doppio-fx-rates-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    fixture(&dir, 0., 1.);
    let half_sample = command_at(&dir, "fx", "2024-01-01T00:00:01.000015625", &[]);
    assert!(!half_sample.status.success());
    assert!(String::from_utf8_lossy(&half_sample.stderr).contains("between recorded samples"));
    let path = dir.join("TEST_Bb.del");
    let mut table = DelTable::parse(&fs::read(&path).unwrap()).unwrap();
    for (second, delay) in table.scans[0].delay.iter_mut().enumerate() {
        *delay += 2.5e-7 * (second as f64).powi(2);
    }
    fs::write(path, table.to_bytes(false).unwrap()).unwrap();
    let fx = command(&dir, "fx", &["--channels", "128", "--seconds", "1", "--integrations", "2"]);
    for (i, expected) in [2.5e-7, 7.5e-7].into_iter().enumerate() {
        let rates = &fx["integrations"][i]["delay_rates_s_s"];
        assert_eq!(val(&rates[0]), 0.);
        assert!((val(&rates[1]) - expected).abs() < 1e-15, "{rates}");
        assert_eq!(val(&rates[2]), 0.);
    }
    fs::remove_dir_all(dir).unwrap();
}

/// The reported sideband and edge must place the fixture's tone, 8 kHz into the
/// recorded band, on the sky in either half and for either recorded sideband.
#[test]
fn fx_band_halves_report_their_own_sideband_and_edge() {
    let dir = std::env::temp_dir().join(format!("doppio-fx-bands-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    for sign in [1., -1.] {
        fixture(&dir, 0., sign);
        for (band, flipped) in [("full", false), ("inner", false), ("outer", true)] {
            let fx = command(&dir, "fx", &["--channels", "64", "--seconds", "2", "--band", band]);
            assert_eq!(fx["sideband"], if (sign > 0.) != flipped { "U" } else { "L" }, "{band}");
            let step = if fx["sideband"] == "U" { 1. } else { -1. } * val(&fx["bandwidth_hz"]) / 64.;
            let spectrum = fx["integrations"][0]["baselines"][0]["spectrum"].as_array().unwrap();
            let power = |k: usize| val(&spectrum[k][0]).hypot(val(&spectrum[k][1]));
            let peak = (0..spectrum.len()).max_by(|&a, &b| power(a).total_cmp(&power(b))).unwrap();
            assert_eq!(val(&fx["edge_hz"]) + step * peak as f64, 1e7 + sign * 8000., "{band}");
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn fx_refuses_an_existing_report_by_name() {
    let dir = std::env::temp_dir().join(format!("doppio-fx-output-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    fixture(&dir, 0., 1.);
    fs::write(dir.join("taken.json"), "keep").unwrap();
    let args = ["--seconds", "1", "-o", "taken.json", "--events", "fx.jsonl"];
    let out = command_at(&dir, "fx", "2024-01-01T00:00:01", &args);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("taken.json already exists"));
    assert_eq!(fs::read_to_string(dir.join("taken.json")).unwrap(), "keep");
    // Nothing ran, so no event log claims a completed integration.
    assert!(!dir.join("fx.jsonl").exists());
    let out = command_at(&dir, "fx", "2024-01-01T00:00:01", &["--seconds", "1", "--events", "taken.json"]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("cannot create taken.json"));
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn refuses_two_names_for_one_recording() {
    let dir = std::env::temp_dir().join(format!("doppio-fx-duplicate-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    fixture(&dir, 0., 1.);
    fs::rename(dir.join("Bb"), dir.join("original")).unwrap();
    fs::hard_link(dir.join("Aa"), dir.join("Bb")).unwrap();
    let out = command_at(&dir, "fx", "2024-01-01T00:00:01", &["--seconds", "1"]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("duplicate station or recording"));
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn clock_from_two_bit_recordings() {
    let dir = std::env::temp_dir().join(format!("doppio-clock-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    fixture(&dir, 0., 1.);
    // Perfectly synchronous two-bit streams. The predicted arrival differences
    // (including an injected Bb clock) must be subtracted to re-align them.
    for code in ["Bb", "Cc"] {
        fs::copy(dir.join("Aa"), dir.join(code)).unwrap();
    }
    let vex = dir.join("test.vix");
    let mut text = fs::read_to_string(&vex)
        .unwrap()
        .replace("def M;", "def M;ref $BBC=BB;ref $IF=I;")
        .replace("def Bb;", "def Bb;ref $CLOCK=B;");
    text.push_str(
        "$BBC;def BB;BBC_assign=&BBC1:1:&IF_R;enddef;
        $IF;def I;if_def=&IF_R:R:R:10 MHz:U;enddef;
        $CLOCK;def B;clock_early=2024y001d00h00m00s:523.4375 usec;enddef;",
    );
    fs::write(vex, text).unwrap();
    let mut bands = vec![];
    for band in ["inner", "outer"] {
        let report =
            command(&dir, "fx", &["--band", band, "--channels", "128", "--seconds", "1", "--integrations", "2"]);
        fs::write(dir.join(band), report.to_string()).unwrap();
        bands.push(report);
    }
    let clock = |reference: &str, inputs: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_doppio"))
            .current_dir(&dir)
            .env_remove("DOPPIO_DATA")
            .env_remove("DOPPIO_CONFIG")
            .args(["correlate", "clock", "--reference", reference])
            .args(inputs)
            .output()
            .unwrap()
    };
    let search = |reference, inputs: &[&str]| -> Value {
        let out = clock(reference, inputs);
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        serde_json::from_slice(&out.stdout).unwrap()
    };
    let bb = 0.000_123_4 + 0.000_523_437_5;
    let cc = -0.000_068_75;
    for (reference, offsets) in [("Aa", [-bb, -cc]), ("Bb", [bb, bb - cc])] {
        let report = search(reference, &["inner", "outer"]);
        let lag = val(&report["lag_s"]);
        assert_eq!(lag, 1. / 16000.);
        for (i, expected) in offsets.into_iter().enumerate() {
            let station = &report["stations"][i];
            assert_eq!(station["joint"]["status"], "candidate", "{station}");
            assert!((val(&station["residual_s"]) - expected).abs() < 0.04 * lag, "{station}");
            assert_eq!(station["spectra"].as_array().unwrap().len(), 4);
        }
    }
    // A second hand can have a different arbitrary phase.
    let mut left = bands[0].clone();
    left["polarizations"] = serde_json::json!(["L", "L", "L"]);
    for row in left["integrations"].as_array_mut().unwrap() {
        for b in row["baselines"].as_array_mut().unwrap() {
            for z in b["spectrum"].as_array_mut().unwrap() {
                *z = serde_json::json!([-val(&z[0]), -val(&z[1])]);
            }
        }
    }
    fs::write(dir.join("ll"), left.to_string()).unwrap();
    let both = search("Aa", &["inner", "ll"]);
    assert!((val(&both["stations"][0]["residual_s"]) + bb).abs() < 0.04 / 16000.);
    assert!(!clock("Aa", &["inner", "inner"]).status.success());
    assert!(!clock("Qq", &["inner"]).status.success());
    left["integrations"][0]["start"] = "2024-01-01T00:00:02Z".into();
    fs::write(dir.join("bad"), left.to_string()).unwrap();
    assert!(!clock("Aa", &["inner", "bad"]).status.success());
    fs::remove_dir_all(dir).unwrap();
}
