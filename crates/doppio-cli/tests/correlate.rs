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
    let out = command_at(&dir, "fx", "2024-01-01T00:00:01", &["--seconds", "1", "-o", "taken.json"]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("taken.json already exists"));
    assert_eq!(fs::read_to_string(dir.join("taken.json")).unwrap(), "keep");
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
