//! The built `doppio` binary, driven as a user drives it. The first half needs nothing but the
//! repository; the second half runs on real data when `DOPPIO_DATA` points at a data store that
//! holds the GR035 inputs (`doppio data fetch GR035.vix --spacecraft mex`), and says SKIP otherwise.

use std::path::{Path, PathBuf};
use std::process::Command;

use arrow_array::{Array, Float64Array, RecordBatch, StringArray};
use doppio::doppio_core::{Epoch, Utc};
use doppio::doppio_io::{DelFormat, DelTable, Experiment, UplinkTable};
use doppio::{Config, Context, DopplerLink, Plan, SpacecraftConfig};
use serde_json::Value;

struct Run {
    code: i32,
    out: String,
    err: String,
}

/// Run the binary with a clean doppio environment.
fn doppio(args: &[&str]) -> Run {
    let output = Command::new(env!("CARGO_BIN_EXE_doppio"))
        .args(args)
        .env_remove("DOPPIO_DATA")
        .env_remove("DOPPIO_OFFLINE")
        .env_remove("DOPPIO_CONFIG")
        .output()
        .expect("the doppio binary runs");
    Run {
        code: output.status.code().expect("an exit code"),
        out: String::from_utf8(output.stdout).unwrap(),
        err: String::from_utf8(output.stderr).unwrap(),
    }
}

/// Run and expect an exit code; stderr is shown when it differs.
fn expect(code: i32, args: &[&str]) -> Run {
    let run = doppio(args);
    assert_eq!(run.code, code, "doppio {}\n{}\n{}", args.join(" "), run.out, run.err);
    run
}

fn json(text: &str) -> Value {
    serde_json::from_str(text).unwrap_or_else(|e| panic!("not JSON ({e}): {text}"))
}

/// A sample file committed with doppio-io.
fn sample(name: &str) -> String {
    format!("{}/../doppio-io/tests/data/{name}", env!("CARGO_MANIFEST_DIR"))
}

/// A fresh directory under the target directory, removed again when the test is over. Its name
/// carries the process id: another `cargo test` on the same target directory must not share it.
struct Scratch(PathBuf);

fn scratch(name: &str) -> Scratch {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("cli-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    Scratch(dir)
}

impl std::ops::Deref for Scratch {
    type Target = Path;
    fn deref(&self) -> &Path {
        &self.0
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn path(p: &Path) -> &str {
    p.to_str().unwrap()
}

/// Argument lists joined into one.
fn cat<'a>(parts: &[&[&'a str]]) -> Vec<&'a str> {
    parts.concat()
}

// ---------------------------------------------------------------------------------------------
// offline: the repository is all there is

#[test]
fn help_names_every_command_and_the_exit_codes() {
    let help = expect(0, &["--help"]).out;
    for word in [
        "data",
        "delay",
        "doppler",
        "pointing",
        "uvw",
        "sfxc",
        "image",
        "position",
        "phaseref",
        "plan",
        "info",
        "museum",
        "config",
        "Exit codes",
    ] {
        assert!(help.contains(word), "--help lacks {word:?}");
    }
    assert!(!help.lines().any(|l| l.trim_start().starts_with("tui")));
    // every leaf command shows examples
    for command in [
        &["data", "fetch"][..],
        &["data", "update"],
        &["data", "refresh"],
        &["data", "ls"],
        &["data", "verify"],
        &["data", "prune"],
        &["delay"],
        &["doppler"],
        &["pointing"],
        &["uvw"],
        &["sfxc"],
        &["image"],
        &["position"],
        &["phaseref"],
        &["plan"],
        &["info", "station"],
        &["info", "source"],
        &["info", "body"],
        &["info", "experiment"],
        &["info", "del"],
        &["museum"],
        &["config", "init"],
        &["config", "show"],
    ] {
        let help = expect(0, &cat(&[command, &["--help"]])).out;
        assert!(help.contains("Examples:") && help.contains("Global options:"), "{command:?}");
    }
    assert_eq!(expect(0, &["--version"]).out.trim(), format!("doppio {}", env!("CARGO_PKG_VERSION")));
}

/// `--reference` takes the geocenter under either spelling: neither is looked up as a station.
#[test]
fn reference_is_the_geocenter_in_either_spelling() {
    let (vex, store) = (sample("em081c.vex"), scratch("reference"));
    let delay = |name: &str, code| {
        expect(code, &["--offline", "--data-dir", path(&store), "delay", &vex, "--reference", name]).err
    };
    for name in ["geocenter", "geocentre", "Geocenter"] {
        // not a usage error (2): the run gets as far as the empty store (3)
        assert!(delay(name, 3).contains("leap seconds"));
    }
    assert!(delay("geocentr", 2).contains("is not in the VEX file"));
}

#[test]
fn mistakes_exit_with_2_and_say_what_to_do() {
    let vex = sample("em081c.vex");
    let cases: [(&[&str], &str); 17] = [
        (&["frobnicate"], "unrecognized subcommand"),
        (&["delay", "no-such-file.vex"], "cannot read the VEX file"),
        (&["delay", &vex, "--stations", "Zz"], "is not in the VEX file; it has"),
        (&["delay", &vex, "--scan", "No9999"], "is not in the VEX file; it has"),
        (&["delay", &vex, "--reference", "Zz"], "is not in the VEX file"),
        (&["doppler", &vex], "--downlink HZ"),
        (&["doppler", &vex, "--uplink", "7.1e9"], "--tx STATION"),
        // the Doppler phase of the SFXC tables and the link it is computed for come together
        (&["sfxc", &vex, "-d", "nowhere", "--doppler-phase", "8.4e9"], "--downlink HZ"),
        (&["sfxc", &vex, "-d", "nowhere", "--downlink", "8.4e9"], "--doppler-phase HZ"),
        (
            &["sfxc", &vex, "-d", "nowhere", "--doppler-phase", "8.4e9", "--uplink=nan", "--tx", "Hh"],
            "--uplink needs a positive",
        ),
        (&["data", "fetch", "no-such-pack"], "is not a pack (core, legacy-de"),
        (&["config", "show", "--spacecraft", "voyager"], "[[spacecraft]] table"),
        // 0, NaN and infinity used to give NaN rows with exit code 0, or an error about EOP
        (&["doppler", &vex, "--downlink", "8.4e9", "--count", "0"], "is not a positive number"),
        (&["doppler", &vex, "--downlink", "8.4e9", "--count=nan"], "is not a positive number"),
        (&["doppler", &vex, "--downlink", "0"], "is not a positive number"),
        (&["doppler", &vex, "--uplink", "7.1e9", "--tx", "ONSALA60", "--turnaround", "0"], "is not a positive ratio"),
        (&["delay", &vex, "--frequency=inf", "--step", "0"], "is not a positive number"),
    ];
    for (args, message) in cases {
        let run = expect(2, args);
        assert!(run.err.contains(message), "{args:?}: {}", run.err);
        assert!(run.out.is_empty(), "{args:?} printed {}", run.out);
    }
    // a VEX file that is not one
    let run = expect(2, &["info", "experiment", &sample("ramp.mex")]);
    assert!(run.err.starts_with("error: VEX file"), "{}", run.err);
}

#[test]
fn config_init_and_show() {
    let dir = scratch("config");
    let file = dir.join("doppio.toml");
    assert_eq!(expect(0, &["config", "init", "-"]).out, Config::REFERENCE_TOML);
    expect(0, &["config", "init", path(&file)]);
    let again = expect(2, &["config", "init", path(&file)]);
    assert!(again.err.contains("--force"), "{}", again.err);
    expect(0, &["config", "init", path(&file), "--force"]);
    // the reference is the default, and the default is what a run without a file uses
    let default = serde_json::to_value(Config::default()).unwrap();
    assert_eq!(json(&expect(0, &["config", "show", "--json"]).out), default);
    assert_eq!(json(&expect(0, &["config", "show", "--json", "--config", path(&file)]).out), default);
    // the TOML it prints is a configuration again
    let shown = expect(0, &["config", "show", "--legacy", "double-shapiro,eop-c04-14", "--spacecraft", "mex"]);
    let config = Config::from_toml(&shown.out).unwrap();
    assert!(config.model.legacy_double_shapiro && config.spacecraft[0].mission.as_deref() == Some("mex"));
    assert!(shown.err.contains(&config.sha256()), "{}", shown.err);
    let legacy = json(&expect(0, &["config", "show", "--legacy", "all", "--json", "--quiet"]).out);
    assert_eq!(legacy, serde_json::to_value(Config::legacy()).unwrap());
    // the hash is of the physics, not of where the data are
    let elsewhere = expect(0, &["config", "show", "--data-dir", path(&dir), "--offline"]);
    assert!(elsewhere.out.contains("offline = true"), "{}", elsewhere.out);
    assert!(elsewhere.err.contains(&Config::default().sha256()), "{}", elsewhere.err);
    // a dump of the legacy configuration loads again; edited against one of its ids it is refused
    // (it used to load with exit 0 and the edit silently undone), and says which key and which id
    let dump = expect(0, &["config", "show", "--legacy", "all", "--quiet"]).out;
    std::fs::write(&file, &dump).unwrap();
    assert_eq!(expect(0, &["config", "show", "--config", path(&file), "--quiet"]).out, dump);
    std::fs::write(&file, dump.replace("legacy_double_shapiro = true", "legacy_double_shapiro = false")).unwrap();
    let edited = expect(2, &["config", "show", "--config", path(&file)]);
    assert!(
        edited.err.contains("legacy_double_shapiro") && edited.err.contains("\"double-shapiro\""),
        "{}",
        edited.err
    );
    // on the command line the last id wins, and the list records that order
    let last = expect(0, &["config", "show", "--legacy", "all,ephemeris-de421", "--quiet"]).out;
    assert_eq!(Config::from_toml(&last).unwrap().ephemeris.planets, "de421");
    // a file with a typo: exit 2, the TOML error and a hint
    std::fs::write(&file, "[model]\ngama = 1.0\n").unwrap();
    let typo = expect(2, &["config", "show", "--config", path(&file)]);
    assert!(typo.err.contains("gama") && typo.err.contains("hint: `doppio config init -`"), "{}", typo.err);
    let unknown = expect(3, &["config", "show", "--legacy", "no-such-defect"]);
    assert!(unknown.err.contains("hint: `doppio museum`"), "{}", unknown.err);
}

#[test]
fn config_invalid_physics_is_a_usage_error_in_json_mode() {
    let dir = scratch("config-invalid");
    let file = dir.join("doppio.toml");
    for (text, field) in [
        ("[model]\ngamma = inf", "gamma"),
        ("[model]\nlight_time_tol = nan", "light_time_tol"),
        ("[media]\nplasma_density_1au = -2.5", "plasma_density_1au"),
        ("[model]\nbodies = [10, 10]", "bodies"),
    ] {
        std::fs::write(&file, text).unwrap();
        let run = expect(2, &["config", "show", "--config", path(&file), "--json"]);
        assert!(run.out.is_empty() && run.err.contains(field) && !run.err.contains("legacy id"), "{}", run.err);
    }
}

/// `doppio fringe` on the GR035 T6Zc calibrator: frifit's own text file with `--frifit all`, the
/// Parquet table, JSON Lines, and no flagged point with the default flagging.
#[test]
fn fringe_writes_frifit_files_and_parquet() {
    let dir = format!("{}/../doppio-fringe/tests/data/gr035/noion/T6Zc.CAL5.sub5", env!("CARGO_MANIFEST_DIR"));
    let out = scratch("fringe");
    let vex = sample("GR035.vix");
    let run = expect(0, &["fringe", &dir, "--vex", &vex, "--frifit", "all", "--txt", path(&out), "-o", path(&out)]);
    assert!(run.err.contains("10 fringes (1 flagged, 0 of them not detected)"), "{}", run.err);
    let txt = std::fs::read_to_string(out.join("T6Zc.CAL5.sub5.delay.txt")).unwrap();
    let rows: Vec<&str> = txt.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(rows.len(), 9);
    assert_eq!(rows[0].split_whitespace().collect::<Vec<_>>(), ["2013-12-28T22:42:13.000000", "-22.494"]);
    assert!(out.join("T6Zc.CAL5.sub5.parquet").is_file());
    let lines = expect(0, &["--json", "fringe", &dir, "--vex", &vex]).out;
    let rows: Vec<Value> = lines.lines().map(json).collect();
    assert_eq!(rows.len(), 10);
    assert!(rows.iter().all(|r| r["flagged"] == false && r["scan"].is_string()));
    // every fringe of the calibrator stands well above the lag background; a limit above them all
    // flags them as not detected, with a note that says what to try
    assert!(rows.iter().all(|r| r["detection"].as_f64().unwrap() > 7.0), "{lines}");
    let none = expect(0, &["fringe", &dir, "--vex", &vex, "--detection", "1000"]);
    assert!(none.err.contains("10 fringes (10 flagged, 10 of them not detected)"), "{}", none.err);
    assert!(none.err.contains("no fringe detected"), "{}", none.err);
    expect(2, &["fringe", &dir, "--vex", &vex, "--detection", "-1"]);
    // these fringes stand still: no rate is removed, searched for or not
    assert!(rows.iter().all(|r| r["rate"] == 0.0), "{lines}");
    let never = expect(0, &["--json", "fringe", &dir, "--vex", &vex, "--rate-search", "never"]).out;
    assert_eq!(never, lines);
    expect(2, &["fringe", &dir, "--vex", &vex, "--rate-search", "sometimes"]);
    expect(2, &["fringe", path(&out), "--vex", &vex]);
    // nothing to fit says where and why; arguments that cannot work are usage errors
    let none = expect(3, &["fringe", &dir, "--vex", &vex, "--n-av", "1000"]);
    assert!(none.err.contains("T6Zc.CAL5.sub5: missing") && none.err.contains("2 scans skipped, the first No0119"));
    expect(2, &["fringe", &dir, "--vex", &vex, "--n-av", "0"]);
    expect(2, &["fringe", &dir, "--vex", &vex, "--bandwidth", "0"]);
    // frifit kept its two correlator runs in directories of the same name
    let twice = expect(2, &["fringe", &dir, &dir, "--vex", &vex, "--txt", path(&out)]);
    assert!(twice.err.contains("same name"), "{}", twice.err);
}

/// `doppio fringe` on a FITS-IDI file made here: two antennas, one source, the second antenna
/// 12 ns later than the correlator's model has it.
#[test]
fn fringe_reads_fits_idi() {
    use doppio::doppio_io::idi::{Antenna, Band, Idi, Source, Visibilities, write};
    let rdate = Epoch::<Utc>::from_ymd(2020, 1, 2, 0.0);
    let mut idi = Idi::new("DIFX", "SYNTH", rdate);
    idi.stokes = vec![-1];
    idi.n_chan = 64;
    idi.bands = vec![Band { freq: 8.4e9, ch_width: 250e3, bandwidth: 16e6, sideband: 1 }];
    let antenna = |no: i32, name: &str| Antenna {
        no,
        name: name.into(),
        xyz: [0.0; 3],
        velocity: [0.0; 3],
        mount: 0,
        axis_offset: 0.0,
    };
    idi.antennas = vec![antenna(1, "AA"), antenna(2, "BB")];
    idi.sources = vec![Source { id: 1, name: "CAL".into(), ra: 1.0, dec: 0.5, equinox: "J2000".into() }];
    let mut seed = 5u64;
    let mut noise = move || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        0.2 * (((seed >> 11) as f64 + 0.5) / (1u64 << 53) as f64 - 0.5)
    };
    let spectrum = |noise: &mut dyn FnMut() -> f64| -> Vec<[f32; 2]> {
        (0..64)
            .map(|k| {
                let (sin, cos) = (-std::f64::consts::TAU * (8.4e9 + 250e3 * f64::from(k)) * 12e-9).sin_cos();
                [(cos + noise()) as f32, (sin + noise()) as f32]
            })
            .collect()
    };
    let vis = Visibilities {
        stokes: -1,
        n_band: 1,
        n_chan: 64,
        time: (0..60).map(|s| rdate.shift(3600.5 + f64::from(s))).collect(),
        baseline: vec![(1, 2); 60],
        source: vec![1; 60],
        inttim: vec![1.0; 60],
        uvw: Vec::new(),
        weight: vec![1.0; 60],
        data: (0..60).flat_map(|_| spectrum(&mut noise)).collect(),
    };
    let out = scratch("fringe-idi");
    let file = out.join("synth.FITS");
    std::fs::write(&file, write(&idi, &vis)).unwrap();
    let file = path(&file);

    // no schedule, no bandwidth: they are the file's
    let run = expect(0, &["fringe", file, "--flagging", "none"]);
    assert!(run.err.contains("synth.FITS: 60 of 60 visibilities, 1 scans, 1 bands of 64 channels"), "{}", run.err);
    assert!(run.err.contains("synth.AABB.CAL.sub0: AA-BB CAL, 1 scans, 3 fringes (0 flagged"), "{}", run.err);
    assert!(run.out.contains("AA-BB") && run.out.contains("No0001"), "{}", run.out);
    let lines = expect(0, &["--json", "fringe", file, "--flagging", "none", "-q"]).out;
    let rows: Vec<Value> = lines.lines().map(json).collect();
    assert_eq!(rows.len(), 3);
    for row in &rows {
        assert_eq!(
            (&row["baseline"], &row["source"], &row["band"]),
            (&json("\"AA-BB\""), &json("\"CAL\""), &json("0"))
        );
        assert!((row["delay"].as_f64().unwrap() - 12e-9).abs() < 0.3e-9, "{row}");
        assert!(row.get("model_shift").is_none());
    }
    expect(0, &["fringe", file, "-o", path(&out), "--txt", path(&out)]);
    assert!(out.join("synth.AABB.CAL.sub0.parquet").is_file());
    assert!(out.join("synth.AABB.CAL.sub0.delay.txt").is_file());
    // sources that are one target are fitted under its name
    let one = expect(0, &["fringe", file, "--near-field", "C*=probe", "--baseline", "bb-aa", "--band", "0"]);
    assert!(one.err.contains("synth.AABB.probe.sub0: AA-BB probe"), "{}", one.err);
    // what the file has not
    assert!(expect(2, &["fringe", file, "--band", "1"]).err.contains("bands 0 to 0"));
    assert!(expect(3, &["fringe", file, "--baseline", "AA-ZZ"]).err.contains("has AA, BB"));
    assert!(expect(3, &["fringe", file, "--source", "MEX"]).err.contains("has CAL"));
    // (the option as 0.4.0 spelled it is the same option)
    for option in ["--polarization", "--polarisation"] {
        assert!(expect(3, &["fringe", file, option, "LL"]).err.contains("[-1]"));
        assert!(expect(0, &["fringe", file, option, "RR", "--band", "0"]).err.contains("synth.AABB.CAL.sub0"));
        expect(2, &["fringe", file, option, "QQ"]);
    }
    // doppio's model needs the correlator's to leave: this file has none, which is said before
    // any data is asked for
    let bare = expect(3, &["fringe", file, "--model", "doppio"]);
    assert!(bare.err.contains("INTERFEROMETER_MODEL"), "{}", bare.err);
    // spectra directories have no model either, and need their schedule
    let dir = format!("{}/../doppio-fringe/tests/data/gr035/noion/T6Zc.CAL5.sub5", env!("CARGO_MANIFEST_DIR"));
    let no_model = expect(2, &["fringe", &dir, "--vex", &sample("GR035.vix"), "--model", "doppio"]);
    assert!(no_model.err.contains("FITS-IDI"), "{}", no_model.err);
    assert!(expect(2, &["fringe", &dir]).err.contains("needs --vex"));
    // a file that is something else
    let other = out.join("not.FITS");
    std::fs::write(&other, "SIMPLE").unwrap();
    assert!(expect(2, &["fringe", path(&other)]).err.contains("not.FITS"));
}

/// A visibility set of one band at `freq` as a UVFITS file of one hand (LL).
fn uvfits_of(vis: &doppio::doppio_image::VisSet, freq: f64) -> Vec<u8> {
    use doppio::doppio_io::idi::Band;
    use doppio::doppio_io::uvfits::{Uvfits, write};
    let day = Epoch::<Utc>::from_ymd(2019, 6, 13, 0.0);
    let stations = vis.baseline.iter().map(|b| i32::from(b.1)).max().unwrap_or(0);
    write(&Uvfits {
        object: "SYNTH".into(),
        telescope: "TEST".into(),
        equinox: Some(2000.0),
        ra: 5.0,
        dec: 0.6,
        stokes: vec![-2],
        n_chan: 1,
        bands: vec![Band { freq, ch_width: 32e6, bandwidth: 32e6, sideband: 1 }],
        antennas: (1..=stations).map(|no| (no, format!("A{no:02}"))).collect(),
        time: vis.time.iter().map(|t| day.shift(*t)).collect(),
        baseline: vis.baseline.iter().map(|b| (i32::from(b.0), i32::from(b.1))).collect(),
        // seconds, with the sign of the format
        uvw: (0..vis.len()).map(|i| [-vis.u[i] / freq, -vis.v[i] / freq, -vis.w[i] / freq]).collect(),
        inttim: vec![30.0; vis.len()],
        source: vec![0; vis.len()],
        sources: Vec::new(),
        calibrator: None,
        standing: None,
        data: (0..vis.len()).map(|i| [vis.vis[i].re as f32, vis.vis[i].im as f32, vis.weight[i] as f32]).collect(),
    })
}

/// Self-calibration of noise is not done, and the printed result says so also with `-q`.
#[test]
fn the_printed_image_carries_its_warnings() {
    use doppio::doppio_image::synth::{Coverage, add_noise, observe};
    let mut vis = observe(&Coverage { per_scan: 2, ..Default::default() }, 61);
    add_noise(&mut vis, 1.0, 62);
    let dir = scratch("image-noise");
    let file = dir.join("noise.uvf");
    std::fs::write(&file, uvfits_of(&vis, 15e9)).unwrap();
    let run = expect(0, &["image", path(&file), "--npix", "64", "--deconvolve", "clean", "--self-cal", "-q"]);
    for line in
        ["(NO SIGNIFICANT EMISSION), 0.00000 Jy", "warning: Phase self-calibration was skipped", "warning: No sig"]
    {
        assert!(run.out.contains(line), "{}", run.out);
    }
}

/// `doppio image` and `doppio position` on a UVFITS file made here: a 1.5 Jy source 0.2 mas east
/// and 0.1 mas south of the phase center, ten antennas, noise.
#[test]
fn image_and_position_of_a_uvfits_file() {
    use doppio::doppio_image::synth::{Coverage, add_noise, observe};
    use doppio::doppio_io::FitsImage;
    let mas = std::f64::consts::PI / 180.0 / 3600e3;
    let (freq, truth) = (15.3e9, [0.2, -0.1]);
    let mut vis = observe(&Coverage::default(), 31);
    vis.add_point(1.5, truth[0] * mas, truth[1] * mas);
    add_noise(&mut vis, 0.05, 32);
    let out = scratch("image");
    let file = out.join("synth.uvf");
    std::fs::write(&file, uvfits_of(&vis, freq)).unwrap();
    let file = path(&file);

    let run = expect(0, &["image", file]);
    for line in [
        "source        SYNTH  19h05m54.9354157s 34d22'38.883748\"",
        "data          UVFITS, I, 10 antennas, 15.3000 to 15.3000 GHz, 2019-06-13T00:00:00.000",
        "visibilities  4320 (0 flagged in the file), 24 scans, longest baseline 399.9 Mlambda",
        "image         512 x 512 pixels of 0.0860 mas, natural weighting, nufft",
        "beam          ",
        "peak          1.4989 Jy/beam at east +0.1995, north -0.1003 mas",
        "rms           ",
    ] {
        assert!(run.out.contains(line), "no {line:?} in\n{}", run.out);
    }
    assert!(run.err.contains("imaged in"), "{}", run.err);
    assert_eq!(expect(0, &["image", file, "-q"]).err, "");

    let (image, beam) = (out.join("dirty.fits"), out.join("beam.fits"));
    let args = ["--json", "image", file, "--npix", "256", "--cell", "0.05", "--weighting", "robust", "--robust", "-1"];
    let report =
        json(&expect(0, &cat(&[&args, &["-o", path(&image), "--beam-output", path(&beam), "--method", "direct"]])).out);
    assert_eq!((&report["input"]["format"], &report["input"]["visibilities"]), (&json("\"UVFITS\""), &json("4320")));
    assert_eq!(
        (&report["image"]["method"], &report["image"]["weighting"]),
        (&json("\"direct\""), &json("\"robust -1\""))
    );
    let peak = &report["peak"];
    let near = |value: &Value, expected: f64, tolerance: f64| (value.as_f64().unwrap() - expected).abs() < tolerance;
    assert!(near(&peak["east_mas"], truth[0], 0.01) && near(&peak["north_mas"], truth[1], 0.01), "{peak}");
    assert!(near(&peak["jy_per_beam"], 1.5, 0.02), "{peak}");
    assert!(near(&report["image"]["cell_mas"], 0.05, 1e-12));
    assert_eq!(report["provenance"]["doppio_version"], json(&format!("{:?}", env!("CARGO_PKG_VERSION"))));
    assert_eq!(report["provenance"]["inputs"][0]["sha256"].as_str().unwrap().len(), 64);
    assert_eq!(report["output"].as_str().unwrap(), path(&image));
    // the files: the image with its coordinates and the beam fitted to the other file's plane
    let dirty = FitsImage::read(&mut &std::fs::read(&image).unwrap()[..]).unwrap();
    assert_eq!((dirty.nx, dirty.ny, dirty.crpix, dirty.object.as_str()), (256, 256, [129.0, 129.0], "SYNTH"));
    assert!(
        (dirty.cdelt[1] / (0.05 * mas) - 1.0).abs() < 1e-12 && dirty.cdelt[0] < 0.0 && (dirty.ra - 5.0).abs() < 1e-14
    );
    let major = dirty.beam.unwrap().0 / mas;
    assert!(near(&report["beam"]["major_mas"], major, 1e-9) && (0.2..1.0).contains(&major), "{major}");
    let lobe = FitsImage::read(&mut &std::fs::read(&beam).unwrap()[..]).unwrap();
    assert_eq!(lobe.data[128 * 256 + 128], 1.0);
    // the source is east of the center: left of it in the image, and below
    let brightest = (0..256 * 256).max_by(|a, b| dirty.data[*a].total_cmp(&dirty.data[*b])).unwrap();
    assert_eq!((brightest % 256, brightest / 256), (124, 126));

    // the position: within its errors, which the bootstrap confirms
    let run = expect(0, &["position", file]);
    for line in [
        "model         point source",
        "offset east   +0.",
        "offset north  -0.",
        "(bootstrap)",
        "error ellipse ",
        "bootstrap     200 replicates over 24 scans\n",
        "position      19h05m54.9354",
        "reference     the phase center of the data, 19h05m54.9354157s 34d22'38.883748\" (J2000)",
        "epoch         2019-06-13T04:0",
        "lobes         ",
        "fitted; the best stands alone",
        "              the next, east ",
        "flux          1.",
        "chi2          reduced ",
    ] {
        assert!(run.out.contains(line), "no {line:?} in\n{}", run.out);
    }
    assert!(run.err.contains("statistical errors") && run.err.contains("fitted in"), "{}", run.err);
    let fit = json(&expect(0, &["--json", "position", file, "--bootstrap", "300", "--seed", "7", "-q"]).out);
    for (axis, expected) in [("east_mas", truth[0]), ("north_mas", truth[1])] {
        let (sigma, boot) = (fit["fisher"][axis].as_f64().unwrap(), fit["bootstrap"][axis].as_f64().unwrap());
        assert!(near(&fit["offset"][axis], expected, 3.0 * sigma), "{axis}: {} +- {sigma}", fit["offset"][axis]);
        assert!(sigma < 0.002 && (0.6..1.6).contains(&(boot / sigma)), "{sigma} {boot}");
    }
    assert!(near(&fit["chi2_reduced"], 1.0, 0.1) && near(&fit["flux_jy"], 1.5, 0.01));
    assert_eq!(
        (&fit["model"], &fit["bootstrap_replicates"], &fit["fwhm_mas"]),
        (&json("\"point\""), &json("300"), &Value::Null)
    );
    assert!(fit["systematics"].as_str().unwrap().contains("not included"));
    assert_eq!((&fit["bootstrap_dropped"], &fit["warnings"]), (&json("0"), &json("[]")));
    // a Gaussian fitted to this point source converges, with every replicate of its bootstrap,
    // and finds the same place
    let wide = json(&expect(0, &["--json", "position", file, "--model", "gaussian", "--bootstrap", "100", "-q"]).out);
    assert_eq!(
        (&wide["bootstrap_replicates"], &wide["bootstrap_dropped"], &wide["ambiguous"]),
        (&json("100"), &json("0"), &json("false"))
    );
    assert!(near(&wide["offset"]["east_mas"], fit["offset"]["east_mas"].as_f64().unwrap(), 2e-3));
    // few scans: the bootstrap is low, and stdout, stderr and the report say so
    let mut short = observe(&Coverage { scans: 4, per_scan: 24, ..Default::default() }, 33);
    short.add_point(1.5, truth[0] * mas, truth[1] * mas);
    add_noise(&mut short, 0.05, 34);
    let four = out.join("four.uvf");
    std::fs::write(&four, uvfits_of(&short, freq)).unwrap();
    let few = expect(0, &["position", path(&four), "--bootstrap", "50"]);
    let line = "bootstrap     50 replicates over 4 scans: FEW SCANS, the bootstrap errors are low";
    assert!(few.out.contains(line), "{}", few.out);
    assert!(few.err.contains("warning: the bootstrap draws from 4 scans"), "{}", few.err);
    let few = json(&expect(0, &["--json", "position", path(&four), "--bootstrap", "50", "-q"]).out);
    assert!(few["warnings"][0].as_str().unwrap().contains("draws from 4 scans"), "{}", few["warnings"]);
    // what the offset is from, when, and that no other lobe is in the running
    assert_eq!(fit["reference"]["is"], json("\"the phase center of the data\""));
    assert_eq!((&fit["reference"]["frame"], &fit["position"]["frame"]), (&json("\"J2000\""), &json("\"J2000\"")));
    assert!(fit["reference"]["ra"].as_str().unwrap().starts_with("19h05m54.9354"));
    assert!(fit["reference"]["meaning"].as_str().unwrap().contains("spacecraft"));
    assert!(fit["epoch"]["mean"].as_str().unwrap().starts_with("2019-06-13T04:0"), "{}", fit["epoch"]);
    assert!(fit["offset"]["is"].as_str().unwrap().contains("d RA cos Dec"));
    let search = &fit["lobes"];
    assert_eq!(
        (&fit["ambiguous"], &search["ambiguous"], &search["competing"]),
        (&json("false"), &json("false"), &json("0"))
    );
    assert!(search["maxima"].as_u64().unwrap() > 10 && search["fitted"].as_u64().unwrap() >= 2, "{search}");
    assert!(near(&search["field_mas"], 512.0 * 0.0860, 0.05));
    let lobes = &search["lobes"];
    assert_eq!((&lobes[0]["east_mas"], &lobes[0]["bootstrap_share"]), (&fit["offset"]["east_mas"], &json("1.0")));
    assert!(lobes[1]["delta_chi2"].as_f64().unwrap() > 1e4 && lobes[1]["likelihood_ratio"].as_f64().unwrap() < 1e-9);
    let alone = json(&expect(0, &["--json", "position", file, "--lobes", "1", "--bootstrap", "0", "-q"]).out);
    assert_eq!((&alone["lobes"], &alone["ambiguous"]), (&Value::Null, &Value::Null));
    assert!(near(&alone["offset"]["east_mas"], fit["offset"]["east_mas"].as_f64().unwrap(), 1e-9));
    assert!(fit["position"]["ra"].as_str().unwrap().starts_with("19h05m54.9354"));
    let gaussian = json(&expect(0, &["--json", "position", file, "--model", "gaussian", "--bootstrap", "0", "-q"]).out);
    assert_eq!((&gaussian["model"], &gaussian["bootstrap"]), (&json("\"gaussian\""), &Value::Null));
    assert!(gaussian["fwhm_mas"].as_f64().is_none_or(|w| w < 0.05), "{gaussian}");

    // mistakes
    assert!(expect(2, &["image", file, "--cell", "5"]).err.contains("aliased"));
    assert!(expect(2, &["image", file, "--npix", "2"]).err.contains("8 to 16384"));
    assert!(expect(2, &["image", file, "--band", "3"]).err.contains("bands 0 to 0"));
    // input that would be passed over in silence: a band twice, a source the file has not, a
    // robustness that is no number
    assert!(expect(2, &["position", file, "--band", "0,0"]).err.contains("band 0 is named twice"));
    assert!(expect(3, &["image", file, "--source", "NOSUCH"]).err.contains("UVFITS source NOSUCH"));
    expect(0, &["image", file, "--source", "synth", "-q"]);
    for value in ["nan", "inf"] {
        let refused = expect(2, &["image", file, "--weighting", "robust", "--robust", value]);
        assert!(refused.err.contains("--robust") && refused.out.is_empty(), "{}", refused.err);
    }
    assert!(expect(3, &["image", file, "--polarization", "RR"]).err.contains("[-2]"));
    expect(2, &["image", file, "--polarization", "Q"]);
    assert!(expect(3, &["image", file, "--polarisation", "RR"]).err.contains("[-2]"));
    assert!(expect(3, &["position", path(&out.join("none.uvf"))]).err.contains("none.uvf"));
    let other = out.join("not.uvf");
    std::fs::write(&other, "SIMPLE").unwrap();
    assert!(expect(2, &["image", path(&other)]).err.contains("not.uvf"));
}

/// Three stations for five minutes: the sky is full of lobes that fit nearly as well, and
/// `doppio position` says so.
#[test]
fn position_of_a_three_station_snapshot_is_flagged() {
    use doppio::doppio_image::synth::{Array, Track, add_noise};
    let mas = std::f64::consts::PI / 180.0 / 3600e3;
    let track = Track { hour_angle: 106.2f64.to_radians(), scans: 1, per_scan: 10, ..Default::default() };
    let mut seen = Array::at(&[(19.8, -155.5), (35.8, -106.2), (17.8, -64.6)]).track(&track);
    seen.vis.add_point(1.0, 0.6 * mas, -0.4 * mas);
    add_noise(&mut seen.vis, 0.2, 5);
    let out = scratch("lobes");
    let file = out.join("snapshot.uvf");
    std::fs::write(&file, uvfits_of(&seen.vis, 8.4e9)).unwrap();
    let file = path(&file);

    let run = expect(0, &["position", file, "--npix", "64"]);
    assert!(run.out.contains("fitted; AMBIGUOUS: ") && run.out.contains(" as likely as the best"), "{}", run.out);
    assert!(run.err.contains("warning: the position is ambiguous") && run.err.contains("no bootstrap"), "{}", run.err);
    let fit = json(&expect(0, &["--json", "position", file, "--npix", "64", "-q"]).out);
    let search = &fit["lobes"];
    assert_eq!((&fit["ambiguous"], &fit["bootstrap"]), (&json("true"), &Value::Null));
    assert!(fit["warnings"][0].as_str().unwrap().starts_with("the position is ambiguous"), "{}", fit["warnings"]);
    let lobes = search["lobes"].as_array().unwrap();
    let competing = search["competing"].as_u64().unwrap() as usize;
    assert!(competing >= 1 && lobes.len() > competing, "{search}");
    // the source is among the lobes that compete, wherever the best fit landed
    let at_the_source =
        |l: &&Value| (l["east_mas"].as_f64().unwrap() - 0.6).hypot(l["north_mas"].as_f64().unwrap() + 0.4) < 0.1;
    let right = lobes[..=competing].iter().find(at_the_source).expect("the true lobe competes");
    assert!(right["likelihood_ratio"].as_f64().unwrap() > 0.01 && right["bootstrap_share"].is_null(), "{right}");
}

/// No command writes over a file it reads, by the same path, a symlink or a hard link, and it
/// refuses before it writes anything.
#[cfg(unix)]
#[test]
fn an_output_that_is_an_input_is_refused() {
    use std::os::unix::fs::symlink;
    let out = scratch("guard");
    let original = std::fs::read(format!("{}/../doppio-py/tests/fixtures/nodding.fits", env!("CARGO_MANIFEST_DIR")));
    let original = original.unwrap();
    let input = out.join("nodding.fits");
    std::fs::write(&input, &original).unwrap();
    let file = path(&input);
    let refused = |args: &[&str]| {
        let run = expect(2, args);
        assert!(run.err.contains("give the input and each output a different path"), "{}", run.err);
        assert!(std::fs::read(&input).unwrap() == original, "the input changed: {args:?}");
    };
    let phaseref = ["phaseref", file, "--calibrator", "CAL", "--target", "target", "--check", "CHECK"];

    // --solutions: the path itself, a symlink, a hard link, a detour through `..`
    let (link, hard) = (out.join("link.json"), out.join("hard.json"));
    symlink(&input, &link).unwrap();
    std::fs::hard_link(&input, &hard).unwrap();
    let around = out.join("new/../nodding.fits");
    for solutions in [&input, &link, &hard, &around] {
        refused(&cat(&[&phaseref, &["--solutions", path(solutions)]]));
    }
    assert!(!out.join("new").exists());
    // -o: a file in the directory that leads to the input; no other file is written
    for name in ["TARGET.uvf", "CHECK.uvf", "solutions.json"] {
        let dir = out.join(format!("to-{name}"));
        std::fs::create_dir(&dir).unwrap();
        symlink(&input, dir.join(name)).unwrap();
        refused(&cat(&[&phaseref, &["-o", path(&dir)]]));
        assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 1, "{name}");
    }
    // -o names the input, and the input has the name of a file of -o
    refused(&cat(&[&phaseref, &["-o", file]]));
    let inside = out.join("inside");
    std::fs::create_dir(&inside).unwrap();
    let named = inside.join("TARGET.uvf");
    std::fs::write(&named, &original).unwrap();
    let mut args = phaseref;
    args[1] = path(&named);
    expect(2, &cat(&[&args, &["-o", path(&inside)]]));
    assert!(std::fs::read(&named).unwrap() == original);
    assert_eq!(std::fs::read_dir(&inside).unwrap().count(), 1);
    // the configuration file counts as an input
    refused(&cat(&[&phaseref, &["--config", file, "--solutions", file]]));

    // the other commands that write where they are told
    for command in ["delay", "doppler", "pointing", "uvw"] {
        refused(&[command, file, "-o", file]);
    }
    let plan = ["plan", "juice", "--network", "EVN", "--from", "2027-03-01", "--to", "2027-03-02"];
    refused(&cat(&[&plan, &["--config", file, "-o", file]]));
    refused(&["fringe", file, "-o", file]);
    refused(&["fringe", file, "--txt", file]);
    // and a file that `fringe` writes under a name it makes itself, over a spectrum it reads
    let spectra = out.join("T6Zc.CAL5.sub5");
    std::fs::create_dir(&spectra).unwrap();
    let data = format!("{}/../doppio-fringe/tests/data/gr035/noion/T6Zc.CAL5.sub5", env!("CARGO_MANIFEST_DIR"));
    for name in ["time.npy", "weight.npy", "data.npy"] {
        std::fs::copy(format!("{data}/{name}"), spectra.join(name)).unwrap();
    }
    let read = std::fs::read(spectra.join("data.npy")).unwrap();
    let dir = out.join("fringes");
    std::fs::create_dir(&dir).unwrap();
    symlink(spectra.join("data.npy"), dir.join("T6Zc.CAL5.sub5.phase.txt")).unwrap();
    let vex = sample("GR035.vix");
    let run = expect(2, &["fringe", path(&spectra), "--vex", &vex, "--txt", path(&dir)]);
    assert!(run.err.contains("give the input and each output a different path"), "{}", run.err);
    assert!(std::fs::read(spectra.join("data.npy")).unwrap() == read);
    assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 1);
}

/// `doppio phaseref` on a FITS-IDI file made here: five stations nod between a calibrator, a
/// target 0.8 mas east and 0.5 mas south of its phase center, and a check source, with clocks that
/// are tens of ns off.
#[test]
fn phaseref_calibrates_a_target_on_its_calibrator() {
    use doppio::doppio_image::synth::{Array, Nodding, StationErrors};
    use doppio::doppio_io::{idi, uvfits};
    let mas = std::f64::consts::PI / 180.0 / 3600e3;
    let stations = ["MK", "LA", "SC", "BR", "FD"];
    let array = Array::at(&[(19.8, -155.5), (35.8, -106.2), (17.8, -64.6), (48.1, -119.7), (30.6, -103.9)]);
    let mut plan = Nodding { cycles: 8, ..Default::default() };
    plan.sources[0].flux = 2.0;
    plan.sources[1].offset = [0.8 * mas, -0.5 * mas];
    let mut observed = array.nod(&plan);
    observed.corrupt(&StationErrors {
        clock: vec![0.0, 31e-9, -18e-9, 7e-9, -42e-9],
        clock_rate: vec![0.0, 9e-13, -4e-13, 2.5e-13, -7e-13],
        ..Default::default()
    });
    observed.add_noise(0.5, 1);
    let (tables, vis) =
        doppio::phaseref::synthetic_idi(&observed, &stations, Epoch::<Utc>::from_ymd(2026, 3, 1, 3600.0));
    let out = scratch("phaseref");
    let file = out.join("nodding.fits");
    std::fs::write(&file, idi::write(&tables, &vis)).unwrap();
    let (file, dir) = (path(&file), out.join("calibrated"));
    let sources = ["--calibrator", "CAL", "--target", "TARGET", "--check", "CHECK"];

    let run = expect(0, &cat(&[&["phaseref", file], &sources, &["-o", path(&dir)]]));
    for line in [
        "data          FITS-IDI, RR, 5 stations, 2 bands of 16 channels, 8.4000 to 8.4660 GHz",
        "calibrator    CAL  10h00m00.0000000s 30d00'00.000000\" (J2000), taken for a point at these coordinates",
        "solutions     reference MK; 17 intervals (one per scan) x 2 bands: 136 station solutions, 0 not detected",
        "connection    128 of 128 gaps between solutions bridged with the rates\n",
        "target        TARGET  10h00m00.0000000s 32d00'00.000000\" (J2000)",
        "visibilities  1920 calibrated in 8 scans, 0 left out\n",
        "offset east   +0.8",
        "offset north  -0.",
        "check         CHECK  10h04m00.0000000s 28d30'00.000000\" (J2000)",
        "verdict       from its phase center: ",
        "relative to   the calibrator CAL as assumed above",
    ] {
        assert!(run.out.contains(line), "no {line:?} in\n{}", run.out);
    }
    assert!(run.out.contains("; the errors cover it"), "{}", run.out);
    assert!(run.err.contains("calibrated in") && run.err.contains("TARGET.uvf"), "{}", run.err);
    assert_eq!(expect(0, &cat(&[&["phaseref", file, "-q", "--no-position"], &sources])).err, "");

    // the files: one per source for `doppio position` and `doppio image`, and the table
    let target = dir.join("TARGET.uvf");
    let written = uvfits::Uvfits::read(&mut std::io::Cursor::new(std::fs::read(&target).unwrap())).unwrap();
    assert_eq!(
        (written.object.as_str(), written.calibrator.unwrap().name.as_str(), written.time.len()),
        ("TARGET", "CAL", 960)
    );
    let again = expect(0, &["position", path(&target)]);
    assert!(
        again.out.contains("relative to   the calibrator CAL at 10h00m00.0000000s 30d00'00.000000\" (J2000)"),
        "{}",
        again.out
    );
    let position = json(&expect(0, &["--json", "-q", "position", path(&target)]).out);
    assert_eq!(position["relative_to"]["name"], "CAL");
    expect(0, &["image", path(&dir.join("CHECK.uvf")), "--npix", "64"]);
    let table = json(&std::fs::read_to_string(dir.join("solutions.json")).unwrap());
    assert_eq!((table["solutions"].as_array().unwrap().len(), table["gaps"].as_array().unwrap().len()), (170, 128));
    let late = table["solutions"].as_array().unwrap().iter().find(|s| s["station"] == "LA").unwrap();
    // Los Alamos is 31 ns late an hour before the first scan, and falls behind
    assert!((late["delay_ns"].as_f64().unwrap() - 31.0).abs() < 3.0 && late["status"] == "solved", "{late}");

    // the report for machines
    let one = out.join("solutions.json");
    let report =
        json(&expect(0, &cat(&[&["--json", "-q", "phaseref", file, "--solutions", path(&one)], &sources])).out);
    assert_eq!((&report["reference_station"], &report["calibrator"]["name"]), (&json("\"MK\""), &json("\"CAL\"")));
    assert_eq!((&report["solutions"]["solved"], &report["connection"]["connected"]), (&json("136"), &json("128")));
    assert_eq!(report["solutions"]["output"].as_str().unwrap(), path(&one));
    let near = |value: &Value, expected: f64, tolerance: f64| (value.as_f64().unwrap() - expected).abs() < tolerance;
    let (found, check) = (&report["sources"][1], &report["sources"][2]);
    assert_eq!(
        (&found["role"], &found["visibilities"], &found["output"]),
        (&json("\"target\""), &json("1920"), &Value::Null)
    );
    let offset = &found["position"]["offset"];
    assert!(near(&offset["east_mas"], 0.8, 0.03) && near(&offset["north_mas"], -0.5, 0.06), "{offset}");
    assert_eq!(found["position"]["relative_to"]["name"], "CAL");
    assert!(near(&found["position"]["relative_to"]["dec_deg"], 30.0, 1e-9));
    assert!(check["position"]["offset_in_sigma"]["east"].as_f64().unwrap().abs() < 4.0, "{check}");
    assert!(
        report["sources"][0]["position"].is_null() && report["input"]["file"]["sha256"].as_str().unwrap().len() == 64
    );

    // told that no gap may be bridged, there is no target left: said, and a failure
    let none = expect(1, &cat(&[&["phaseref", file, "--connect-sigma", "60"], &sources]));
    assert!(none.out.contains("NOT BRIDGED: 128 where the number of turns is not certain"), "{}", none.out);
    assert!(none.out.contains("position      NONE") && none.err.contains("no visibility of TARGET"), "{}", none.err);
    // mistakes
    let wrong = expect(3, &["phaseref", file, "--calibrator", "CAL", "--target", "NOPE"]);
    assert!(wrong.err.contains("NOPE") && wrong.err.contains("CAL, TARGET, CHECK"), "{}", wrong.err);
    let station = expect(3, &["phaseref", file, "--calibrator", "CAL", "--target", "TARGET", "--reference", "XX"]);
    assert!(station.err.contains("MK, LA, SC, BR, FD") && !station.err.contains("hint"), "{}", station.err);
    expect(2, &["phaseref", file, "--calibrator", "CAL", "--target", "CAL"]);
    expect(2, &["phaseref", file, "--calibrator", "CAL", "--target", "TARGET", "--target-channels", "14:20"]);
    expect(2, &["phaseref", file, "--calibrator", "CAL", "--target", "TARGET", "--target-channels", "5"]);
    expect(2, &["phaseref", file, "--calibrator", "CAL", "--target", "TARGET", "--max-jump", "180"]);
    expect(2, &["phaseref", file, "--target", "TARGET"]);
    let single = expect(2, &["phaseref", path(&target), "--calibrator", "CAL", "--target", "TARGET"]);
    assert!(single.err.contains("one source"), "{}", single.err);
    expect(3, &["phaseref", path(&out.join("none.fits")), "--calibrator", "CAL", "--target", "TARGET"]);
}

/// Three scans of the calibrator cannot check a number of turns: a position that rests on them says
/// so in the text and in the JSON, a gap of 40 minutes gives none, and a target beside a check
/// source that is far from its place is said not to be trusted, without its errors as if they held.
#[test]
fn phaseref_says_what_a_short_run_cannot_check() {
    use doppio::doppio_image::synth::{Array, Nodding};
    use doppio::doppio_io::idi;
    let mas = std::f64::consts::PI / 180.0 / 3600e3;
    let array = Array::at(&[(19.8, -155.5), (35.8, -106.2), (17.8, -64.6), (48.1, -119.7), (30.6, -103.9)]);
    let out = scratch("phaseref-short");
    let sources = ["--calibrator", "CAL", "--target", "TARGET", "--check", "CHECK"];
    let file = |name: &str, scans: usize, dwell: f64, off: f64| {
        let mut plan =
            Nodding { schedule: (0..2 * scans - 1).map(|k| [0, 1, 0, 2][k % 4]).collect(), ..Default::default() };
        plan.sources[0].flux = 2.0;
        plan.sources[1].dwell = dwell;
        plan.sources[2].offset = [off * mas, 0.0];
        let mut run = array.nod(&plan);
        run.add_noise(0.1, 1);
        let start = Epoch::<Utc>::from_ymd(2026, 3, 1, 3600.0);
        let (tables, vis) = doppio::phaseref::synthetic_idi(&run, &["MK", "LA", "SC", "BR", "FD"], start);
        let path = out.join(name);
        std::fs::write(&path, idi::write(&tables, &vis)).unwrap();
        path
    };

    let short = file("short.fits", 3, 60.0, 0.0);
    let text = expect(0, &cat(&[&["phaseref", "-q", path(&short)], &sources]));
    assert!(
        text.out.contains("NOT CHECKED   the number of turns of the calibrator's phase rests on 3 calibrator scans")
    );
    assert!(text.out.contains("mas  +- ") && !text.out.contains("DO NOT TRUST"), "{}", text.out);
    let report = json(&expect(0, &cat(&[&["--json", "-q", "phaseref", path(&short)], &sources])).out);
    let position = &report["sources"][1]["position"];
    assert!(position["turns_not_checked"].as_str().unwrap().contains("rests on 3 calibrator scans"), "{position}");
    assert_eq!(position["do_not_trust"], false);

    let long = file("long.fits", 3, 2400.0, 0.0);
    let none = expect(1, &cat(&[&["phaseref", path(&long)], &sources]));
    assert!(none.out.contains("too few to check a number of turns"), "{}", none.out);
    assert!(none.out.contains("position      NONE") && none.err.contains("no visibility of TARGET"), "{}", none.out);

    // (six scans of the calibrator: the turns are checked)
    let off = file("off.fits", 6, 60.0, 0.5);
    let text = expect(0, &cat(&[&["phaseref", path(&off)], &sources]));
    assert!(!text.out.contains("NOT CHECKED"), "{}", text.out);
    let target = text.out.split("\ntarget").nth(1).unwrap().split("\ncheck").next().unwrap();
    assert!(target.contains("DO NOT TRUST  this position: the check source CHECK is"), "{target}");
    assert!(target.contains("formal errors, too small:") && !target.contains("mas  +- "), "{target}");
    assert!(text.out.contains("DO NOT TRUST  the position of TARGET above"), "{}", text.out);
    assert!(text.err.contains("do not trust the position of TARGET"), "{}", text.err);
    let report = json(&expect(0, &cat(&[&["--json", "-q", "phaseref", path(&off)], &sources])).out);
    let position = &report["sources"][1]["position"];
    assert_eq!((&position["do_not_trust"], &position["turns_not_checked"]), (&json("true"), &Value::Null));
    assert!(report["warnings"].to_string().contains("do not trust the position of TARGET"), "{}", report["warnings"]);

    // CHECK, correlated at 10h04m, 28.5 deg, is 0.5 mas east of there: 0.00003793 s
    assert!(target.contains("--check-position"), "{target}");
    let known = cat(&[&sources, &["--check-position", "10:04:00.00003793", "+28:30:00"]]);
    let text = expect(0, &cat(&[&["phaseref", path(&off)], &known]));
    assert!(!format!("{}{}", text.out, text.err).to_lowercase().contains("do not trust"), "{}", text.out);
    assert!(text.out.contains("(given by the user: +0.500 mas east, "), "{}", text.out);
    assert!(text.out.contains("verdict       from the position given for it: "), "{}", text.out);
    let report = json(&expect(0, &cat(&[&["--json", "-q", "phaseref", path(&off)], &known])).out);
    assert_eq!(report["sources"][1]["position"]["do_not_trust"], false);
    let check = &report["sources"][2];
    assert!((check["known_position"]["east_mas"].as_f64().unwrap() - 0.5).abs() < 1e-3, "{check}");
    assert!(check["position"]["offset_in_sigma"]["east"].as_f64().unwrap().abs() < 3.0, "{check}");
    assert!(check["position"]["offset_from_known_position"]["east_mas"].as_f64().unwrap().abs() < 0.1, "{check}");
    // a wrong form is a mistake in the command
    for bad in [["10h", "north"], ["25:00:00", "+28:30:00"]] {
        let wrong = expect(2, &cat(&[&["phaseref", path(&off)], &sources, &["--check-position"], &bad]));
        assert!(wrong.err.contains("--check-position"), "{}", wrong.err);
    }
}

/// What `doppio phaseref` says against a position goes with the files it writes: `doppio position`
/// on them says it in the text and the JSON, for a position that was withheld, not to be trusted or
/// not checked, and nothing where there was nothing to say.
#[test]
fn a_file_of_phaseref_carries_what_speaks_against_its_position() {
    let short = concat!(env!("CARGO_MANIFEST_DIR"), "/../doppio-py/tests/fixtures/short.fits");
    let nodding = concat!(env!("CARGO_MANIFEST_DIR"), "/../doppio-py/tests/fixtures/nodding.fits");
    let out = scratch("phaseref-standing");
    // (in the last but one the target, 0.9 mas from its phase center, stands in for a check source)
    type Case<'a> = (&'a str, &'a str, &'a [&'a str], i32, &'a str, &'a str, &'a str);
    let cases: [Case; 5] = [
        ("one", short, &["--target-channels", "0:1"], 1, "TARGET", "withheld", "gave NO POSITION"),
        ("two", short, &[], 0, "TARGET", "unchecked", "NOT CHECKED: the number of turns"),
        ("three", short, &["--no-position"], 0, "TARGET", "unchecked", "NOT CHECKED: the number of turns"),
        (
            "four",
            nodding,
            &["--check", "TARGET"],
            0,
            "CHECK",
            "distrust",
            "DO NOT TRUST a position fitted to this file",
        ),
        ("five", nodding, &["--check", "CHECK"], 0, "TARGET", "", ""),
    ];
    for (name, file, more, code, target, status, said) in cases {
        let dir = out.join(name);
        let args = ["-q", "phaseref", file, "--calibrator", "CAL", "--target", target, "-o", path(&dir)];
        expect(code, &cat(&[&args, more]));
        let table = json(&std::fs::read_to_string(dir.join("solutions.json")).unwrap());
        let row = &table["positions"][0];
        assert_eq!((row["source"].as_str(), row["role"].as_str()), (Some(target), Some("target")), "{row}");

        let file = dir.join(format!("{target}.uvf"));
        let text = expect(0, &["-q", "position", path(&file)]);
        let report = json(&expect(0, &["--json", "-q", "position", path(&file)]).out);
        let header = String::from_utf8_lossy(&std::fs::read(&file).unwrap()[..5760]).into_owned();
        if status.is_empty() {
            assert!(!text.out.contains("WARNING") && !header.contains("PHSREFST"), "{}", text.out);
            assert!(report["phase_referencing"].is_null() && row["status"].is_null(), "{row}");
            continue;
        }
        assert!(header.contains(&format!("PHSREFST= '{}'", status.to_uppercase())), "{header}");
        assert_eq!((row["status"].as_str(), &row["reason"]), (Some(status), &report["phase_referencing"]["reason"]));
        assert_eq!(report["phase_referencing"]["status"], status);
        let line = text.out.lines().find(|line| line.starts_with("WARNING")).unwrap();
        assert!(line.contains(said) && line.contains(row["reason"].as_str().unwrap()), "{line}");
        assert!(report["warnings"][0].as_str().unwrap().contains(said), "{}", report["warnings"]);
    }
}

/// `doppio phaseref --combine` on a calibrator too weak for one band in one hand
/// (`doppio::phaseref::weak_run`): per band nothing is calibrated and the output names the
/// option; with all bands and both hands together the stations are solved and the report says
/// what was aligned on what and how well it adds up.
#[test]
fn phaseref_fits_bands_and_hands_together() {
    use doppio::doppio_io::idi;
    let (tables, hands) = doppio::phaseref::weak_run(1, 8, 20.0).file();
    let out = scratch("combine");
    let file = out.join("weak.fits");
    std::fs::write(&file, idi::write_products(&tables, &hands)).unwrap();
    let file = path(&file);
    let sources = ["--calibrator", "CAL", "--target", "TARGET", "--check", "CHECK"];

    // (each gap by its two scans alone; the whole run is below)
    let apart = expect(1, &cat(&[&["phaseref", file, "--no-connect-run"], &sources]));
    assert!(apart.out.contains("--combine bands, hands or all fits the bands and hands"), "{}", apart.out);
    assert!(
        apart.out.contains("connection    0 of ") && apart.err.contains("no visibility of TARGET"),
        "{}",
        apart.out
    );
    // how far the phases miss the predictions is said where nothing is bridged too
    assert!(apart.out.contains("the phases miss the predictions by ") && apart.out.contains("gaps, bridged or not)"));
    assert!(!apart.out.contains("whole run"), "{}", apart.out);
    // the whole run decides the gaps of the station that is detected, and the target has its baseline.
    // (One band of the four has 8 scans whose rates happen to miss by more than their errors: the
    // run takes the errors 1.5 times larger there, and its 7 gaps stay open.)
    let whole = expect(0, &cat(&[&["phaseref", file], &sources]));
    for line in [
        "connection    28 of 35 gaps between solutions bridged (0 by the rates of two scans, 28 by the whole run); \
         NOT BRIDGED: 7 where the number of turns is not certain, 0 phase jumps",
        "the rates miss by 1 to 1.5 times their errors, which are taken that much larger)",
        "              the rest is not open for the errors of the scans alone: ",
        "80%",
        "              the whole run takes the turns that are unique by a chi-square of 36 against the next best, \
         for every stiffness of the phase that the run allows (found: over a cycle of 300 s the rates wander by ",
    ] {
        assert!(whole.out.contains(line), "{line}\n{}", whole.out);
    }
    let report = json(&expect(0, &cat(&[&["--json", "phaseref", file, "-q"], &sources])).out);
    let run = &report["connection"]["whole_run"];
    assert_eq!(run["to_bridge_the_rest"]["pair_target"]["fraction"], 0.8);
    assert_eq!((&run["tried"], &run["bridged"], &run["min_chi2"]), (&35.into(), &28.into(), &36.0.into()));
    assert_eq!((&run["rate_error_factor"]["median"], &run["rate_error_factor"]["most"]), (&1.0.into(), &1.5.into()));
    assert!(
        !run["to_bridge_the_rest"].is_null() && report["notes"].to_string().contains("the whole run bridges 28 of")
    );
    assert!(!report["warnings"].to_string().contains("the rates of the calibrator's scans miss"), "{report}");

    let run = expect(0, &cat(&[&["phaseref", file, "--combine", "all", "--npix", "8"], &sources]));
    for line in [
        "data          FITS-IDI, RR and LL, 3 stations, 4 bands of 8 channels, 8.4000 to 8.5280 GHz",
        "alignment     on BRIGHT (chosen), 2 scans: 3 of 3 stations aligned; median error ",
        "x 1 fit of all 4 bands, RR and LL together: 22 station solutions, 0 not detected, 0 without data",
        "coherence     together over one by one: BB 1.00, CC 1.00",
        "(calibration)",
        "; the errors cover it",
    ] {
        assert!(run.out.contains(line), "no {line:?} in\n{}", run.out);
    }
    assert!(!run.out.contains("--combine bands, hands or all"), "{}", run.out);
    assert!(run.err.contains("note: the rotation of the feeds is taken out, by mount: altaz AA BB, equatorial CC"));
    assert!(run.err.contains("note: bands and hands are aligned on BRIGHT (chosen"), "{}", run.err);

    let report =
        json(&expect(0, &cat(&[&["--json", "-q", "phaseref", file, "--combine", "all", "--npix", "8"], &sources])).out);
    assert_eq!((&report["combined"]["what"], &report["alignment"]["source"]), (&json("\"all\""), &json("\"BRIGHT\"")));
    assert_eq!(report["solutions"]["solved"], 22);
    assert!(report["coherence"].as_array().unwrap().iter().all(|c| c["below_limit"] == false), "{report}");
    let position = &report["sources"][1]["position"];
    let (fisher, all) = (&position["offset"], &position["errors_with_calibration_mas"]);
    assert!((fisher["east_mas"].as_f64().unwrap() - 0.8).abs() < 3.0 * all["east"].as_f64().unwrap(), "{position}");
    assert!((fisher["north_mas"].as_f64().unwrap() + 0.5).abs() < 3.0 * all["north"].as_f64().unwrap(), "{position}");
    assert!(report["sources"][1]["calibration_position_sigma_mas"]["east"].as_f64().unwrap() > 0.0);

    // a wrong mount shows in the coherence, and the run says where
    let wrong =
        expect(0, &cat(&[&["phaseref", file, "--combine", "all", "--mount", "CC=altaz", "--no-position"], &sources]));
    assert!(
        wrong.out.contains("BELOW 0.90: CC") && wrong.err.contains("warning: the bands and hands of CC add up to"),
        "{}",
        wrong.out
    );
    let named =
        expect(0, &cat(&[&["phaseref", file, "--combine", "bands", "--align", "bright", "--no-position"], &sources]));
    assert!(
        named.out.contains("alignment     on BRIGHT, 2 scans") && named.out.contains("x 1 fit of all 4 bands:"),
        "{}",
        named.out
    );
    // mistakes
    let alone = expect(2, &cat(&[&["phaseref", file, "--align", "BRIGHT"], &sources]));
    assert!(alone.err.contains("--combine"), "{}", alone.err);
    expect(2, &cat(&[&["phaseref", file, "--combine", "all", "--mount", "CC=dobsonian"], &sources]));
    expect(2, &cat(&[&["phaseref", file, "--combine", "everything"], &sources]));
    let absent = expect(3, &cat(&[&["phaseref", file, "--combine", "all", "--align", "3C84"], &sources]));
    assert!(absent.err.contains("3C84"), "{}", absent.err);
    let target = expect(2, &cat(&[&["phaseref", file, "--combine", "all", "--align", "TARGET"], &sources]));
    assert!(target.err.contains("TARGET is the target"), "{}", target.err);
    // on the calibrator itself the coherence checks nothing, and the line says so
    let own = expect(0, &cat(&[&["phaseref", file, "--combine", "all", "--align", "CAL", "--no-position"], &sources]));
    assert!(own.out.contains("(1 by construction: aligned on the calibrator itself)"), "{}", own.out);

    // a target that is not there: no position, in words and in the report
    let mut weak = doppio::phaseref::weak_run(1, 8, 20.0);
    let per_row = weak.run.freq.len() * weak.run.channels;
    for row in (0..weak.run.rows()).filter(|r| weak.run.source[*r] == 1) {
        weak.run.vis[row * per_row..(row + 1) * per_row].iter_mut().for_each(|v| *v *= 0.0);
    }
    let (tables, hands) = weak.file();
    let file = out.join("absent.fits");
    std::fs::write(&file, idi::write_products(&tables, &hands)).unwrap();
    let file = path(&file);
    let run = expect(1, &cat(&[&["phaseref", file, "--combine", "all", "--npix", "8"], &sources]));
    assert!(run.out.contains("position      NOT DETECTED: the fit gives a flux of "), "{}", run.out);
    assert!(run.err.contains("TARGET: NOT DETECTED") && !run.err.contains("warning: TARGET:"), "{}", run.err);
    // (the check source is there, and has its two lines; the target has none)
    assert_eq!(run.out.matches("offset east").count(), 1, "{}", run.out);
    let report =
        json(&expect(1, &cat(&[&["--json", "-q", "phaseref", file, "--combine", "all", "--npix", "8"], &sources])).out);
    let position = &report["sources"][1]["position"];
    assert!(position["not_detected"] == true && position["limit"] == 5.0 && position.get("offset").is_none());
    assert!(position["flux_over_sigma"].as_f64().unwrap() < 5.0, "{position}");
    assert!(report["sources"][2]["position"]["offset"]["east_mas"].is_number());

    // linear feeds under the labels of circular ones, in a file with all four products
    weak.hands.linear = true;
    let (tables, hands) = weak.file();
    let four: Vec<idi::Visibilities> = hands.into_iter().chain(weak.cross()).collect();
    let file = out.join("linear.fits");
    std::fs::write(&file, idi::write_products(&tables, &four)).unwrap();
    let file = path(&file);
    let made = expect(0, &cat(&[&["phaseref", file, "--combine", "all", "--no-position"], &sources]));
    let line = made.out.lines().find(|l| l.starts_with("feeds ")).unwrap_or_default();
    assert!(line.contains("linear at AA, BB, CC: X-Y phase followed on CAL "), "{}", made.out);
    assert!(line.contains("BRIGHT 24 (measurements); delay first from BRIGHT (chosen); cross hands "), "{}", made.out);
    assert!(
        line.contains(" of the parallel hands as labeled, ") && line.contains("fringes with two products"),
        "{line}"
    );
    assert!(made.err.contains("note: linear feeds at AA, BB, CC (by their cross hands"), "{}", made.err);
    let named = [&["phaseref", file, "--combine", "all", "--no-position", "--json", "-q"][..], &sources];
    let named = cat(&[named[0], named[1], &["--feeds", "aa=linear", "--feeds", "BB=linear", "--feeds", "CC=linear"]]);
    let report = json(&expect(0, &named).out);
    let stations = report["feeds"]["stations"].as_array().unwrap();
    assert!(stations.iter().all(|s| s["feeds"] == "linear" && s["known_from"] == "named"), "{report}");
    assert!(report["feeds"]["xy"].as_array().unwrap().len() >= 12 && report["feeds"]["source"] == "BRIGHT");
    let track = report["feeds"]["track"].as_array().unwrap();
    assert!(track.len() >= 24 && track.iter().all(|p| p["phase_sigma_deg"].as_f64().unwrap() <= 40.2), "{report}");
    assert!(track.iter().any(|p| p["source"] == "CAL") && track.iter().any(|p| p["source"] == "BRIGHT"));
    assert!(report["feeds"]["steps"].as_array().unwrap().is_empty() && report["feeds"]["tone"].is_null());
    assert!(report["feeds"]["left_out"].as_array().unwrap().iter().all(|w| w["in_a_step"] == 0));
    // a target that is said to be a tone and has no line: said, and nothing is followed on it
    let tone = [&["phaseref", file, "--combine", "all", "--no-position", "--target-circular"][..], &sources];
    let tone = expect(0, &cat(&[tone[0], tone[1]]));
    assert!(
        tone.err.contains("is said to be a circularly polarized tone, and no band of it has a line"),
        "{}",
        tone.err
    );
    expect(2, &cat(&[&["phaseref", file, "--combine", "all", "--target-circular", "Q"], &sources]));
    expect(2, &cat(&[&["phaseref", file, "--combine", "all", "--tone-file", file], &sources]));
    // the calibrator's scans left out of it
    let bright = cat(&[
        &["phaseref", file, "--combine", "all", "--no-position", "--no-xy-calibrator", "--align", "BRIGHT"],
        &sources,
    ]);
    let bright = expect(0, &bright).out;
    assert!(bright.contains("X-Y phase followed on BRIGHT 24 (measurements); delay first from BRIGHT;"), "{bright}");
    // a tone is for hands that are put together, and its file has to be there
    let alone = expect(2, &cat(&[&["phaseref", file, "--combine", "bands", "--target-circular"], &sources]));
    assert!(alone.err.contains("--target-circular: a tone of the target"), "{}", alone.err);
    let absent =
        [&["phaseref", file, "--combine", "all", "--target-circular", "--tone-file", "none.fits"][..], &sources];
    assert!(expect(2, &cat(&absent)).err.contains("is no file"));
    // channels of the target that are not there are a mistake, not a crash
    let beyond =
        [&["phaseref", file, "--combine", "all", "--target-circular", "--target-channels", "0:64"][..], &sources];
    assert!(expect(2, &cat(&beyond)).err.contains("channels 0 to 64 of the target"));
    expect(0, &cat(&[&["phaseref", file, "--combine", "bands", "--no-position"], &sources]));
    // mistakes: a kind that is none, a station that is not there, hands that are not fitted together
    expect(2, &cat(&[&["phaseref", file, "--combine", "all", "--feeds", "AA=elliptical"], &sources]));
    let absent = expect(3, &cat(&[&["phaseref", file, "--combine", "all", "--feeds", "ZZ=linear"], &sources]));
    assert!(absent.err.contains("station ZZ, whose feeds are named"), "{}", absent.err);
    let alone = expect(2, &cat(&[&["phaseref", file, "--feeds", "AA=linear"], &sources]));
    assert!(alone.err.contains("--combine hands or --combine all"), "{}", alone.err);
    // named circular, they are what they are: the cross hands refuse
    let circular = ["--feeds", "AA=circular", "--feeds", "BB=circular", "--feeds", "CC=circular"];
    let refused = expect(2, &cat(&[&["phaseref", file, "--combine", "all"], &sources, &circular]));
    assert!(refused.err.contains("the feeds do not look circular: on BRIGHT"), "{}", refused.err);
    // (and a refusal says why the products were not taken for linear feeds)
    let why = "They were not taken for linear feeds: every station is named as one with circular feeds";
    assert!(refused.err.contains(why), "{}", refused.err);
}

#[test]
fn museum_is_the_registry() {
    let listed = json(&expect(0, &["museum", "--json"]).out);
    let ids: Vec<&str> = listed.as_array().unwrap().iter().map(|d| d["id"].as_str().unwrap()).collect();
    assert_eq!(ids, doppio::legacy::DEFECTS.iter().map(|d| d.id).collect::<Vec<_>>());
    let table = expect(0, &["museum"]).out;
    assert_eq!(table.lines().filter(|l| ids.iter().any(|id| l.starts_with(id))).count(), 33);
    let one = expect(0, &["museum", "double-shapiro"]).out;
    assert!(one.contains("vintlib.py:16923") && one.contains("--legacy double-shapiro"), "{one}");
    expect(3, &["museum", "no-such-defect"]);
    assert!(expect(2, &["museum", "--downlink", "8.4e9"]).err.contains("--experiment"));
}

#[test]
fn info_experiment_is_the_vex_file() {
    let vex = sample("em081c.vex");
    let exp = Experiment::parse(&std::fs::read_to_string(&vex).unwrap()).unwrap();
    let info = json(&expect(0, &["info", "experiment", &vex, "--json"]).out);
    assert_eq!(info["name"], exp.name.as_str());
    let count = |key: &str| info[key].as_array().unwrap().len();
    assert_eq!(
        (count("stations"), count("sources"), count("scans")),
        (exp.stations.len(), exp.sources.len(), exp.scans.len())
    );
    assert_eq!(info["scans"][0]["name"], exp.scans[0].name.as_str());
    let (t0, _) = doppio::experiment_span(&exp).unwrap();
    assert_eq!(info["start"].as_str().unwrap(), t0.to_string().trim_end_matches(" UTC"));
    // every station of the file is in the text view, with its number of scans
    let text = expect(0, &["info", "experiment", &vex, "--scans"]).out;
    for st in &exp.stations {
        let scans = exp.scans.iter().filter(|s| s.stations.iter().any(|x| x.code == st.code)).count();
        let line =
            text.lines().find(|l| l.starts_with(&format!("{}  ", st.code))).unwrap_or_else(|| panic!("{}", st.code));
        assert!(line.contains(&st.site_name) && line.split_whitespace().any(|w| w == scans.to_string()), "{line}");
    }
    assert_eq!(text.lines().filter(|l| l.starts_with("No0")).count(), exp.scans.len());
}

/// `info del`: a real table as the reader has it, and a second one that differs from it in known
/// ways, in pypride's layout (no scan names: the blocks pair up by source and time).
#[test]
fn info_del_is_the_table_and_its_differences() {
    let file = sample("EC094A_Ef.del");
    let table = DelTable::parse(&std::fs::read(&file).unwrap()).unwrap();
    let info = json(&expect(0, &["info", "del", &file, "--json"]).out);
    let count = |key: &str| info[key].as_array().unwrap().len();
    assert_eq!(
        (info["station"].as_str(), info["format"].as_str(), info["rows"].as_u64()),
        (Some("Ef"), Some("v0"), Some(541))
    );
    assert_eq!((info["scans"].as_u64(), count("sources"), count("blocks")), (Some(34), 18, table.scans.len()));
    assert_eq!(
        (info["start"].as_str(), info["blocks"][33]["rows"].as_u64()),
        (Some("2023-10-19T14:00:00.000"), Some(19))
    );
    // 10 s rows; one scan of this file has a tag 83 ms off the grid
    let step = |k: usize| info["step_s"][k].as_f64().unwrap();
    assert!((step(1) - 10.0).abs() < 1e-6 && step(0) < 9.92 && step(2) < 10.000_001, "{}", info["step_s"]);
    let delays = || table.scans.iter().flat_map(|s| s.delay.iter().copied());
    let range = [delays().min_by(f64::total_cmp).unwrap(), delays().max_by(f64::total_cmp).unwrap()];
    assert_eq!(info["columns"]["delay"], serde_json::json!(range));
    assert_eq!(info["columns"]["u"], serde_json::json!([0.0, 0.0])); // its writer left u, v, w empty
    let text = expect(0, &["info", "del", &file, "--scans"]).out;
    assert!(text.contains("station Ef, version 0") && text.contains("(34 scans, 18 sources), 541 rows"), "{text}");
    assert_eq!(text.lines().filter(|l| l.starts_with("No0")).count(), 34);

    let mut other = table.clone();
    other.format = DelFormat::Legacy;
    other.scans.iter_mut().for_each(|s| s.scan.clear());
    other.scans[0].delay.iter_mut().for_each(|d| *d -= 1e-9);
    (other.scans[1].u[3], other.scans[1].phase[0]) = (-2.0, 0.5);
    let s = &mut other.scans[2];
    for column in [&mut s.time, &mut s.u, &mut s.v, &mut s.w, &mut s.delay, &mut s.phase, &mut s.amplitude] {
        column.pop();
    }
    other.scans[3].mjd += 1; // the same source a day later: another block
    other.scans.truncate(33);
    let dir = scratch("info-del");
    let second = dir.join("other.del");
    std::fs::write(&second, other.to_bytes(false).unwrap()).unwrap();
    let run = expect(0, &["info", "del", &file, path(&second), "--json"]);
    let scans = json(&run.out)["scans"].as_array().unwrap().clone();
    assert_eq!(scans.len(), 35);
    let rows = |k: usize| ["rows", "tags_only_first", "tags_only_second"].map(|key| scans[k][key].as_u64().unwrap());
    let value = |k: usize, column: &str, what: &str| scans[k][column][what].as_f64().unwrap();
    // +1 ns on every row of the first block; the scan name comes from the table that has one
    assert_eq!((scans[0]["scan"].as_str(), rows(0)), (Some("No0001"), [13, 0, 0]));
    assert!((value(0, "delay", "rms") - 1e-9).abs() < 1e-17 && (value(0, "delay", "max") - 1e-9).abs() < 1e-17);
    assert_eq!((value(0, "u", "max"), value(0, "phase", "rms")), (0.0, 0.0));
    // one row of 19 is off by 2 m in u, one by -0.5 rad in phase
    assert_eq!(
        (rows(1), value(1, "u", "max"), value(1, "phase", "max"), value(1, "delay", "max")),
        ([19, 0, 0], 2.0, 0.5, 0.0)
    );
    assert!((value(1, "u", "rms") - 2.0 / 19f64.sqrt()).abs() < 1e-12);
    // a row less, a block a day off (unpaired on both sides, no statistics), a block that is not there
    assert_eq!((rows(2), rows(3), rows(33)), ([18, 1, 0], [0, 13, 0], [0, 19, 0]));
    assert_eq!(
        (rows(34), scans[34]["source"].as_str(), &scans[3]["delay"]["rms"]),
        ([0, 0, 13], Some("141300"), &Value::Null)
    );
    assert!(run.err.contains("33 tags only in the first, 13 only in the second"), "{}", run.err);
    // for people: picoseconds, and `-` where no row is shared
    let text = expect(0, &["info", "del", path(&second), &file]).out;
    let line = |start: &str| text.lines().find(|l| l.starts_with(start)).unwrap_or_else(|| panic!("{start}: {text}"));
    assert!(line("No0001  J1800+3848").contains("  1000.000  1000.000  "), "{text}");
    let unpaired = ["No0004", "141300", "0"].into_iter().chain(["-"; 10]).chain(["0", "13"]);
    assert!(line("No0004  141300").split_whitespace().eq(unpaired), "{text}");
    // No scan names means no scan count, even when the file has many blocks.
    assert!(json(&expect(0, &["info", "del", path(&second), "--json"]).out)["scans"].is_null());
    // Adjacent scans on one source share a boundary. Only the second is in the other table.
    let mut pair = table.clone();
    pair.scans.truncate(1);
    let mut next = pair.scans[0].clone();
    next.scan = "Next".into();
    next.time.iter_mut().for_each(|t| *t += 120.0);
    pair.scans.push(next.clone());
    let first = dir.join("pair.del");
    std::fs::write(&first, pair.to_bytes(false).unwrap()).unwrap();
    next.scan.clear();
    other.scans = vec![next];
    let compare = |other: &DelTable| {
        std::fs::write(&second, other.to_bytes(false).unwrap()).unwrap();
        expect(0, &["info", "del", path(&first), path(&second), "--json"])
    };
    let scans = &json(&compare(&other).out)["scans"];
    assert_eq!((scans[0]["rows"].as_u64(), scans[1]["rows"].as_u64()), (Some(0), Some(13)));
    // Named scans remain distinct even on the same source and identical grid.
    let mut named = other.clone();
    named.format = DelFormat::V0;
    named.scans[0].scan = "Different".into();
    assert!(compare(&named).err.contains("no shared time tags"));
    // If a legacy block fits two scans equally, neither file order is safe.
    let mut duplicate = other.clone();
    duplicate.scans.push(duplicate.scans[0].clone());
    std::fs::write(&second, duplicate.to_bytes(false).unwrap()).unwrap();
    for (a, b) in [(&first, &second), (&second, &first)] {
        assert!(expect(2, &["info", "del", path(a), path(b)]).err.contains("ambiguous delay blocks"));
    }
    // Apply the tag tolerance even when the last and first rows almost touch.
    other.scans[0].time.iter_mut().for_each(|t| *t += 120.000_000_5);
    assert_eq!(json(&compare(&other).out)["scans"][1]["rows"], 1);
    other.scans[0].mjd += 1;
    assert!(compare(&other).err.contains("no shared time tags"));
    // Non-finite input used to panic on the span, or give zero as the largest difference.
    for (offset, value, reason) in
        [(0, f64::NAN, "non-finite"), (32, f64::INFINITY, "non-finite"), (56, 1.0, "increase")]
    {
        let mut bytes = pair.to_bytes(false).unwrap();
        let at = 15 + 2 * 81 + 4 + offset;
        bytes[at..at + 8].copy_from_slice(&value.to_le_bytes());
        std::fs::write(&first, bytes).unwrap();
        assert!(expect(2, &["info", "del", path(&first)]).err.contains(reason));
    }
    // what is not a table, and options of the computed comparison without its VEX file
    assert!(expect(2, &["info", "del", &sample("ramp.mex")]).err.starts_with("error: delay table"));
    assert!(expect(2, &["info", "del", "no-such.del"]).err.contains("cannot read the delay table"));
    assert!(expect(2, &["info", "del", &file, "--near-field", "M36*"]).err.contains("--vex"));
}

#[test]
fn info_station_and_source() {
    // Hartebeesthoek 26 m: 27.6854 E, 25.8897 S, 1416 m (any gazetteer)
    let st = json(&expect(0, &["info", "station", "Hh", "--epoch", "2013-12-29", "--json"]).out);
    assert_eq!((st["name"].as_str(), st["ocean_loading"].as_bool()), (Some("HARTRAO"), Some(true)));
    let deg = |key: &str| st[key].as_f64().unwrap().to_degrees();
    assert!((deg("lon_rad") - 27.6854).abs() < 1e-3 && (deg("lat_rad") + 25.8897).abs() < 1e-3, "{st}");
    assert!((st["height_m"].as_f64().unwrap() - 1416.0).abs() < 2.0);
    let text = expect(0, &["info", "station", "hartrao", "--epoch", "2013-12-29"]).out;
    assert!(text.contains("code Hh") && text.contains("ocean loading yes"), "{text}");
    assert!(expect(0, &["info", "station"]).out.lines().any(|l| l.starts_with("ONSALA60")));
    let unknown = expect(3, &["info", "station", "ONSAL"]);
    assert!(
        unknown.err.contains("similar names: ONSALA60, ONSALA85") && unknown.err.contains("hint:"),
        "{}",
        unknown.err
    );
    // 3C 273B in ICRF3: 12h29m06.6997s, +02d03'08.598"
    let source = json(&expect(0, &["info", "source", "3C273B", "--json"]).out);
    let (ra, dec) = (source["ra_rad"].as_f64().unwrap(), source["dec_rad"].as_f64().unwrap());
    let mas = (1.0f64 / 3600e3).to_radians();
    assert!((ra - (12.0 + 29.0 / 60.0 + 6.6997 / 3600.0f64).to_radians() * 15.0).abs() < 2.0 * mas, "{ra}");
    assert!((dec - (2.0 + 3.0 / 60.0 + 8.598 / 3600.0f64).to_radians()).abs() < mas, "{dec}");
    assert!(expect(0, &["info", "source", "1226+023"]).out.contains("12h29m06.6997"));
    expect(3, &["info", "source", "no-such-source"]);
}

#[test]
fn an_empty_store_says_what_to_fetch() {
    let dir = scratch("empty-store");
    let store = path(&dir);
    assert!(expect(0, &["data", "ls", "--data-dir", store]).out.contains("`doppio data fetch core`"));
    assert_eq!(json(&expect(0, &["data", "ls", "--data-dir", store, "--json"]).out)["total_bytes"], 0);
    expect(0, &["data", "verify", "--data-dir", store]);
    assert!(expect(0, &["data", "prune", "core", "-n", "--data-dir", store]).out.contains("would delete 0 files"));
    expect(2, &["data", "prune", "everything", "--data-dir", store]);
    // offline, nothing can be fetched: every file of the pack is named, exit code 3; the one
    // file that ships inside doppio is unpacked all the same
    let fetch = expect(3, &["data", "fetch", "core", "--data-dir", store, "--offline"]);
    assert_eq!(fetch.out.lines().filter(|l| l.contains("FAILED")).count(), 4, "{}", fetch.out);
    let unpacked = |l: &str| l.contains("vmf3/gpt3_5.grd") && l.contains("bundled: unpacked");
    assert!(fetch.out.lines().any(unpacked), "{}", fetch.out);
    assert!(fetch.err.contains("offline"), "{}", fetch.err);
    let kernel = expect(3, &["data", "fetch", "de432s", "--data-dir", store, "--offline"]);
    assert!(kernel.out.contains("kernels/de432s.bsp"), "{}", kernel.out);
    // and a run names the first file it misses, with its URL and what to do
    let run = expect(3, &["delay", &sample("em081c.vex"), "--data-dir", store, "--offline"]);
    assert!(run.err.contains("leap-seconds.list") && run.err.contains("https://"), "{}", run.err);
    assert!(
        run.err.contains("hint: `doppio data fetch <VEX>` with the same --config, --spacecraft and --legacy"),
        "{}",
        run.err
    );
    // a negative NAIF id is a spacecraft, not an option: what is missing is its orbit (3), and
    // `data refresh` gets as far as the store
    let plan = ["plan", "-41", "--stations", "Hh", "--from", "2013-12-28T22:00", "--to", "2013-12-29T06:00"];
    let orbit = expect(3, &cat(&[&plan, &["--data-dir", store, "--offline"]]));
    assert!(orbit.err.contains("orbit of Mars Express"), "{}", orbit.err);
    let refresh = expect(2, &["data", "refresh", "-28", "--data-dir", store, "--offline"]);
    assert!(refresh.err.contains("the store is offline"), "{}", refresh.err);
    // stderr is not a terminal here: no progress line
    assert!(!run.err.contains('\r') && !fetch.err.contains('\r'));
    // the same through the environment
    let output = Command::new(env!("CARGO_BIN_EXE_doppio"))
        .args(["delay", &sample("em081c.vex")])
        .env("DOPPIO_DATA", store)
        .env("DOPPIO_OFFLINE", "1")
        .env_remove("DOPPIO_CONFIG")
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(3));
}

/// `data fetch` reads its arguments before it fetches: a file that is no VEX file ends it with
/// the store untouched. The reader of stderr may have gone (`doppio data fetch ... 2>&1 | head
/// -1`): the progress lines and the closing error line are lost, the command and its table are
/// not. And a file named twice is brought in once: its second row finds it in the store.
#[test]
fn fetch_reads_its_arguments_first_and_outlives_its_stderr() {
    let dir = scratch("fetch-store");
    let store = dir.join("store");
    let not_vex = dir.join("notvex.txt");
    std::fs::write(&not_vex, "this is not vex\n").unwrap();
    let bad = expect(2, &["data", "fetch", path(&not_vex), "gpt3", "--offline", "--data-dir", path(&store)]);
    assert!(bad.err.contains("VEX") && !store.exists(), "{}", bad.err);

    let run = |args: &[&str]| {
        let (reader, writer) = std::io::pipe().unwrap();
        drop(reader);
        let mut command = Command::new(env!("CARGO_BIN_EXE_doppio"));
        command.args(args).args(["--offline", "--data-dir", path(&store)]).stderr(writer);
        for name in ["DOPPIO_DATA", "DOPPIO_OFFLINE", "DOPPIO_CONFIG"] {
            command.env_remove(name);
        }
        let output = command.output().unwrap();
        (output.status.code(), String::from_utf8(output.stdout).unwrap())
    };
    let (code, out) = run(&["data", "fetch", "gpt3", "gpt3"]);
    let rows: Vec<&str> = out.lines().collect();
    assert_eq!((code, rows.len()), (Some(0), 3), "{out}");
    assert!(rows[1].ends_with("bundled: unpacked, 1.1 MB") && rows[2].ends_with("in the store, 1.1 MB"), "{out}");
    // what cannot be fetched offline is still a table and exit code 3, not a panic
    let (code, out) = run(&["data", "fetch", "core"]);
    assert_eq!((code, out.lines().filter(|l| l.contains("FAILED")).count()), (Some(3), 4), "{out}");
    // a file named twice, with a reader this time: one progress line for it, though both rows fail
    let twice = expect(3, &["data", "fetch", "naif0012", "naif0012", "--offline", "--data-dir", path(&store)]);
    assert_eq!(twice.err.lines().filter(|l| l.starts_with("kernels/")).count(), 1, "{}", twice.err);
    assert_eq!(twice.out.lines().filter(|l| l.contains("FAILED")).count(), 2, "{}", twice.out);
}

/// `data update` looks after what the store holds and fetches nothing else. No request leaves
/// this machine: the one stale file is asked for through a proxy that is not there, so its
/// download fails. A stale file that is fetched again from a server is the store test
/// `parallel_fetches_are_bounded_recorded_and_watched` of doppio-data (the sources of the files
/// this command knows are fixed URLs, which a test cannot point at a local server).
#[test]
fn update_looks_after_what_the_store_holds() {
    let dir = scratch("update-store");
    let store = path(&dir);
    // an empty store: nothing to do, and nothing appears in it
    let empty = expect(0, &["data", "update", "--data-dir", store]);
    assert!(empty.out.starts_with("nothing to update") && empty.err.is_empty(), "{}{}", empty.out, empty.err);
    let report = json(&expect(0, &["data", "update", "--data-dir", store, "--json"]).out);
    assert_eq!((&report["files"], &report["orbits"]), (&serde_json::json!([]), &serde_json::json!([])));
    assert_eq!(std::fs::read_dir(&*dir).unwrap().count(), 0);
    // offline it is refused, like `data refresh`
    for refused in ["update", "refresh"] {
        let run = expect(2, &["data", refused, "--data-dir", store, "--offline"]);
        assert!(
            run.err.contains(&format!("data {refused} asks upstream, and the store is offline: --offline")),
            "{}",
            run.err
        );
    }
    // a shell that still has DOPPIO_OFFLINE from an earlier `export` is told so, and how to go on;
    // `0` and `false` there mean online (the empty store then has nothing to update)
    let with = |value: &str| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_doppio"));
        let output =
            command.args(["data", "update", "--data-dir", store]).env("DOPPIO_OFFLINE", value).output().unwrap();
        (output.status.code(), String::from_utf8(output.stderr).unwrap())
    };
    let (code, err) = with("1");
    assert!(code == Some(2) && err.contains("DOPPIO_OFFLINE=1 is set in this shell"), "{err}");
    assert!(err.contains("`unset DOPPIO_OFFLINE`") && err.contains("`DOPPIO_OFFLINE=0 doppio data update`"), "{err}");
    assert_eq!((with("0").0, with("false").0), (Some(0), Some(0)));
    // leap seconds that doppio fetched a moment ago (30 days to go) and an EOP file placed by
    // hand (never refreshed): both are listed, neither is fetched, and no other file is
    std::fs::create_dir_all(dir.join("time")).unwrap();
    std::fs::create_dir_all(dir.join("eop")).unwrap();
    std::fs::write(dir.join("time/leap-seconds.list"), "# fetched by doppio\n").unwrap();
    std::fs::write(dir.join("eop/finals2000A.all"), "placed by hand\n").unwrap();
    let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap().as_secs();
    let entry = serde_json::json!({
        "path": "time/leap-seconds.list", "url": "https://example.org/leap-seconds.list", "size": 20,
        "sha256": "-", "kind": "text", "fetched_unix": now, "fetched_utc": "2026-11-30T00:00:00Z",
    });
    let manifest = serde_json::json!({ "version": 1, "entries": [entry] }).to_string();
    std::fs::write(dir.join("manifest.json"), manifest).unwrap();
    let kept = expect(0, &["data", "update", "--data-dir", store]);
    let rows: Vec<Vec<&str>> =
        kept.out.lines().map(|l| l.split("  ").map(str::trim).filter(|c| !c.is_empty()).collect()).collect();
    assert_eq!(
        rows,
        [
            vec!["max age", "file", "outcome"],
            vec!["30 days", "time/leap-seconds.list", "in the store, 20 B"],
            vec!["1 day", "eop/finals2000A.all", "in the store (placed by hand), 15 B"],
        ],
        "{}",
        kept.out
    );
    // nothing was fetched, so nothing was reported on stderr, and the store is as it was
    assert!(kept.err.is_empty(), "{}", kept.err);
    assert_eq!(std::fs::read_to_string(dir.join("eop/finals2000A.all")).unwrap(), "placed by hand\n");
    let mut files: Vec<_> = std::fs::read_dir(&*dir).unwrap().map(|f| f.unwrap().file_name()).collect();
    files.sort();
    assert_eq!(files, ["eop", "manifest.json", "time"]);
    let report = json(&expect(0, &["data", "update", "--data-dir", store, "--json"]).out);
    assert_eq!(
        report["files"][0],
        serde_json::json!({
            "max_age": "30 days", "path": "time/leap-seconds.list", "outcome": "in the store, 20 B"
        })
    );

    // a 20 C04 series that doppio fetched two days ago is stale: it is asked for again, here
    // through a proxy nothing listens on (should the HTTP client ever stop reading these
    // variables, the download succeeds and this test fails). The row says so, the exit code is
    // 1, the old file stays, and stderr, not a terminal, has one plain line for the file.
    std::fs::write(dir.join("eop/eopc04.1962-now"), "the old series\n").unwrap();
    let mut stale = entry.clone();
    (stale["path"], stale["fetched_unix"]) = ("eop/eopc04.1962-now".into(), (now - 2 * 86_400).into());
    let manifest = serde_json::json!({ "version": 1, "entries": [stale, entry] }).to_string();
    std::fs::write(dir.join("manifest.json"), manifest).unwrap();
    let mut command = Command::new(env!("CARGO_BIN_EXE_doppio"));
    command.args(["data", "update", "--data-dir", store]);
    for name in ["DOPPIO_DATA", "DOPPIO_OFFLINE", "DOPPIO_CONFIG", "NO_PROXY", "no_proxy"] {
        command.env_remove(name);
    }
    for name in ["HTTPS_PROXY", "https_proxy", "ALL_PROXY", "all_proxy"] {
        command.env(name, "http://127.0.0.1:1");
    }
    let output = command.output().unwrap();
    let (out, err) = (String::from_utf8(output.stdout).unwrap(), String::from_utf8(output.stderr).unwrap());
    assert_eq!(output.status.code(), Some(1), "{out}{err}");
    let failed: Vec<&str> = out.lines().filter(|l| l.contains("FAILED")).collect();
    assert!(failed.len() == 1 && failed[0].trim_start().starts_with("1 day  eop/eopc04.1962-now"), "{out}");
    assert_eq!(out.lines().count(), 4, "{out}");
    let lines: Vec<&str> = err.lines().collect();
    assert!(lines.len() == 2 && lines[0].starts_with("eop/eopc04.1962-now: FAILED: "), "{err}");
    assert!(lines[1].starts_with("error: not everything in ") && !err.contains(['\r', '\x1b']), "{err}");
    assert_eq!(std::fs::read_to_string(dir.join("eop/eopc04.1962-now")).unwrap(), "the old series\n");
    let mut eop: Vec<_> = std::fs::read_dir(dir.join("eop")).unwrap().map(|f| f.unwrap().file_name()).collect();
    eop.sort();
    assert_eq!(eop, ["eopc04.1962-now", "finals2000A.all"]);
}

#[test]
fn verify_finds_changed_and_missing_files() {
    let dir = scratch("verify-store");
    std::fs::create_dir_all(dir.join("a")).unwrap();
    std::fs::write(dir.join("a/b.txt"), "hello\n").unwrap();
    let entry = |path: &str, sha256: &str| {
        serde_json::json!({
            "path": path, "url": "https://example.org/x", "size": 6, "sha256": sha256, "kind": "text",
            "fetched_unix": 0, "fetched_utc": "1970-01-01T00:00:00Z",
        })
    };
    // sha256 of "hello\n" (shasum -a 256)
    let good = "5891b5b522d5df086d0ff0b110fbd9d21bb4fc7163af34d08286a2e846f6be03";
    let manifest = |entries: Value| {
        let text = serde_json::json!({ "version": 1, "entries": entries }).to_string();
        std::fs::write(dir.join("manifest.json"), text).unwrap();
    };
    manifest(serde_json::json!([entry("a/b.txt", good)]));
    let ok = expect(0, &["data", "verify", "--data-dir", path(&dir)]);
    assert!(ok.out.contains("1 files match the manifest, 0 missing, 0 changed"), "{}", ok.out);
    assert!(expect(0, &["data", "ls", "--data-dir", path(&dir)]).out.contains("a/b.txt"));
    manifest(serde_json::json!([entry("a/b.txt", &good.replace('5', "6")), entry("gone.txt", good)]));
    let bad = expect(4, &["data", "verify", "--data-dir", path(&dir), "--json"]);
    let report = json(&bad.out);
    assert_eq!(
        (&report["changed"][0], &report["missing"][0], &report["ok"]),
        (&"a/b.txt".into(), &"gone.txt".into(), &0.into())
    );
    assert!(bad.err.contains("hint:"), "{}", bad.err);
}

// ---------------------------------------------------------------------------------------------
// real data: GR035 (Mars Express, 2013-12-28) from the data store

const MEX: [&str; 4] = ["--spacecraft", "mex", "--near-field", "M36*,MEXFLYBY"];
/// A calibrator scan and a spacecraft scan in which Hartebeesthoek and Urumqi take part.
const SCANS: [&str; 2] = ["No0122", "No0123"];

/// The data store, if the environment names one.
fn store() -> Option<String> {
    let store = std::env::var("DOPPIO_DATA").ok().filter(|s| !s.is_empty());
    if store.is_none() {
        eprintln!("SKIP: DOPPIO_DATA is not set, the real-data half of the CLI tests did not run");
    }
    store
}

/// `doppio <args> --data-dir <store> --offline` plus the Mars Express mapping.
fn on_gr035(store: &str, command: &str, args: &[&str]) -> Run {
    let vex = sample("GR035.vix");
    expect(0, &cat(&[&[command, &vex], args, &MEX, &["--data-dir", store, "--offline"]]))
}

/// What the library gives for the same job.
fn library(store: &str) -> (Context, Experiment, Plan) {
    let mut exp = Experiment::parse(&std::fs::read_to_string(sample("GR035.vix")).unwrap()).unwrap();
    exp.scans.retain(|s| SCANS.contains(&s.name.as_str()));
    let mut config = Config::default();
    (config.data.dir, config.data.offline) = (store.to_string(), true);
    config.spacecraft.push(SpacecraftConfig { name: "mex".into(), mission: Some("mex".into()), ..Default::default() });
    let (t0, t1) = doppio::experiment_span(&exp).unwrap();
    let ctx = Context::new(config, t0, t1).unwrap();
    let plan = Plan {
        step: 30.0,
        stations: vec!["Hh".into(), "Ur".into()],
        near_field: vec![("M36*".into(), "mex".into()), ("MEXFLYBY".into(), "mex".into())],
        ..Plan::default()
    };
    (ctx, exp, plan)
}

const SELECT: [&str; 6] = ["--scan", "No0122,No0123", "--stations", "Hh,Ur", "--step", "30"];

fn f64s<'a>(t: &'a RecordBatch, name: &str) -> &'a Float64Array {
    t.column_by_name(name).unwrap_or_else(|| panic!("no column {name}")).as_any().downcast_ref().unwrap()
}

/// The JSON Lines of a product table.
fn rows(out: &str) -> Vec<Value> {
    out.lines().map(json).collect()
}

/// A JSON row against the table row: bit for bit, null for null.
fn same(row: &Value, table: &RecordBatch, i: usize, columns: &[&str]) {
    for name in columns {
        let column = f64s(table, name);
        let expected = if column.is_null(i) { None } else { Some(column.value(i)) };
        assert_eq!(row[*name].as_f64(), expected, "row {i}, column {name}");
    }
}

#[test]
fn delay_table_is_the_library_table() {
    let Some(store) = store() else { return };
    let (ctx, exp, plan) = library(&store);
    let expected = doppio::delays(&ctx, &exp, &plan).unwrap();
    assert_eq!(expected.num_rows(), 20);
    // Parquet: the same table, and the provenance of this configuration
    let dir = scratch("delay");
    let file = dir.join("delays.parquet");
    let run = on_gr035(&store, "delay", &cat(&[&SELECT, &["-o", path(&file)]]));
    assert!(run.out.contains("20 rows, 23 columns"), "{}", run.out);
    assert!(run.err.contains("20 delays (10 near field) against the geocenter"), "{}", run.err);
    let (table, provenance) = doppio::read_parquet(&file).unwrap();
    assert_eq!(table, expected);
    assert_eq!(provenance.config_sha256, ctx.config().sha256());
    assert!(provenance.files.iter().any(|f| f.path == "kernels/de440s.bsp"));
    // JSON Lines: every row, every column, bit for bit
    let lines = rows(&on_gr035(&store, "delay", &cat(&[&SELECT, &["--json"]])).out);
    assert_eq!(lines.len(), 20);
    for (i, row) in lines.iter().enumerate() {
        same(row, &expected, i, &doppio::DELAY_COLUMNS);
        assert_eq!(row["near_field"], row["source"].as_str().unwrap().starts_with('M'));
    }
    // for people: a header, 20 rows by default, all of them with -n 0, seconds with 15 decimals
    let text = on_gr035(&store, "delay", &cat(&[&SELECT, &["-n", "3"]]));
    assert_eq!(text.out.lines().count(), 4);
    assert!(text.err.contains("3 of 20 rows"), "{}", text.err);
    let first = format!("{:.15}", f64s(&expected, "delay").value(0));
    assert!(text.out.lines().nth(1).unwrap().contains(&first), "{}", text.out);
    let quiet = on_gr035(&store, "delay", &cat(&[&SELECT, &["-n", "0", "--quiet"]]));
    assert_eq!((quiet.out.lines().count(), quiet.err.as_str()), (21, ""));
    // VEX marks the experiment target, which might be a quasar. Opt in to the mapping.
    let vex = sample("GR035.vix");
    let one = ["--spacecraft", "mex", "--data-dir", &store, "--offline"];
    let plain = expect(0, &cat(&[&["delay", &vex], &SELECT, &["--json"], &one]));
    assert!(rows(&plain.out).iter().all(|row| row["near_field"] == false));
    assert!(plain.err.contains("@target=NAME"));
    let marked = expect(0, &cat(&[&["delay", &vex], &SELECT, &["--json", "--near-field", "@target"], &one]));
    assert_eq!(rows(&marked.out), lines);
    assert!(
        marked.err.contains("source_type target computed in the near field of mex") && marked.err.contains("M362-2250"),
        "{}",
        marked.err
    );
    // a calibrator scan has nothing to take, marked or mapped: the run says so
    let unmapped = expect(0, &cat(&[&["delay", &vex, "--scan", "No0122", "--stations", "Hh"], &one]));
    assert!(
        unmapped.err.contains("no scan source was taken as mex") && unmapped.err.contains("J1232-0224"),
        "{}",
        unmapped.err
    );
}

#[test]
fn reference_station_and_uvw() {
    let Some(store) = store() else { return };
    let (ctx, exp, plan) = library(&store);
    let expected = doppio::delays_against(&ctx, &exp, &plan, "Hh").unwrap();
    // by site name, whatever the case
    let lines = rows(&on_gr035(&store, "delay", &cat(&[&SELECT, &["--reference", "hart", "--json"]])).out);
    assert_eq!((lines.len(), expected.num_rows()), (10, 10));
    for (i, row) in lines.iter().enumerate() {
        assert_eq!(row["station"], "Ur");
        same(row, &expected, i, &["delay", "troposphere", "u", "v", "w"]);
    }
    // uvw: the baseline of the delay table (the delay's u, v, w come from the same geometry)
    let uvw = rows(&on_gr035(&store, "uvw", &cat(&[&SELECT, &["--reference", "Hh", "--json"]])).out);
    assert_eq!(uvw.len(), 10);
    for (row, delay) in uvw.iter().zip(&lines) {
        for axis in ["u", "v", "w"] {
            let (a, b) = (row[axis].as_f64().unwrap(), delay[axis].as_f64().unwrap());
            assert!((a - b).abs() < 1e-6 && a.abs() > 1e5, "{axis}: {a} {b}");
        }
    }
    // uvw has no media, whatever the legacy ids say (`--legacy all` used to switch VMF1 and the IGS
    // maps back on and read their files); the configuration it records loads again
    let dir = scratch("uvw");
    let file = dir.join("uvw.parquet");
    on_gr035(&store, "uvw", &cat(&[&SELECT, &["--legacy", "all", "-o", path(&file)]]));
    let (_, provenance) = doppio::read_parquet(&file).unwrap();
    let media: Vec<_> = provenance.files.iter().filter(|f| f.role.contains("sphere")).collect();
    assert!(media.is_empty(), "{media:?}");
    let recorded = Config::from_toml(&provenance.config_toml).unwrap();
    assert_eq!(recorded.legacy.enable.len(), doppio::legacy::DEFECTS.len() - 2);
    assert_eq!(recorded.sha256(), provenance.config_sha256);
    // pointing: the elevation of the delay table (same epoch label, 20 ms of Earth rotation apart at most)
    let geocentric = doppio::delays(&ctx, &exp, &plan).unwrap();
    let pointing = on_gr035(&store, "pointing", &cat(&[&SELECT, &["--json"]]));
    for (i, row) in rows(&pointing.out).iter().enumerate() {
        assert!((row["el"].as_f64().unwrap() - f64s(&geocentric, "el").value(i)).abs() < 1e-5);
        assert!(row["refraction"].as_f64().unwrap() > 0.0 && row["ra"].as_f64().unwrap() > 3.2);
    }
    let dry = on_gr035(&store, "pointing", &cat(&[&SELECT, &["--json", "--no-refraction"]]));
    assert!(rows(&dry.out).iter().all(|r| r["refraction"].is_null()));
}

#[test]
fn sfxc_delay_tables() {
    let Some(store) = store() else { return };
    let dir = scratch("sfxc");
    let select = ["--scan", "No0122,No0123", "--stations", "Hh,Ur", "-d", path(&dir)];
    let run = on_gr035(&store, "sfxc", &select);
    assert!(run.err.contains("2 SFXC delay tables"), "{}", run.err);
    // against the 1-s delay table of the same scans (no padding rows there)
    let args = ["--scan", "No0122,No0123", "--stations", "Hh", "--json"];
    let delays = rows(&on_gr035(&store, "delay", &args).out);
    let hh = || DelTable::parse(&std::fs::read(dir.join("GR035_Hh.del")).unwrap()).unwrap();
    let table = hh();
    assert_eq!((table.format, table.scans.len()), (DelFormat::V1 { n_padding: 1 }, 2));
    assert_eq!((table.scans[0].scan.as_str(), table.scans[1].source.as_str()), ("No0122", "M362-2250"));
    // 120-s scans: 121 rows each, plus one second of padding before and after
    assert_eq!((table.scans[0].len(), delays.len()), (123, 242));
    let column = |name: &str| -> Vec<f64> { delays[..121].iter().map(|row| row[name].as_f64().unwrap()).collect() };
    let (delay, ionosphere) = (column("delay"), column("ionosphere"));
    assert!(ionosphere.iter().all(|&i| i > 1e-11), "the choice below must matter: {ionosphere:?}");
    // the default: no dispersive terms (and no ionosphere map read, so equal to rounding only)
    for k in 0..121 {
        assert!((table.scans[0].delay[k + 1] - (delay[k] - ionosphere[k])).abs() < 1e-17, "row {k}");
        // u, v, w from the station to the geocenter, as SFXC's generator has them
        assert_eq!(table.scans[0].u[k + 1], -column("u")[k]);
        assert_eq!(table.scans[0].time[k + 1], column("sec")[k]);
    }
    // the record beside the tables says what they are and has no ionosphere map
    // `info del --vex` computes the same table again, on the grid of the file: nothing differs,
    // until the comparison is asked for the ionosphere that the file does not have
    let vex = sample("GR035.vix");
    let against = |more: &[&str]| {
        let file = dir.join("GR035_Hh.del");
        let args = cat(&[&["info", "del", path(&file), "--vex", &vex, "--json"], &MEX, more]);
        json(&expect(0, &cat(&[&args, &["--data-dir", &store, "--offline"]])).out)["scans"].as_array().unwrap().clone()
    };
    for (choice, expected) in [(&[][..], [0.0, 0.0]), (&["--ionosphere", "group"], [1e-11, 1e-8])] {
        let scans = against(choice);
        assert_eq!(scans.len(), 2, "{choice:?}");
        for (scan, name) in scans.iter().zip(SCANS) {
            assert_eq!(
                (scan["scan"].as_str(), scan["rows"].as_u64(), scan["tags_only_second"].as_u64()),
                (Some(name), Some(123), Some(0))
            );
            assert_eq!(scan["u"]["max"].as_f64(), Some(0.0));
        }
        let largest = scans[0]["delay"]["max"].as_f64().unwrap();
        assert!(expected[0] <= largest && largest <= expected[1], "{choice:?}: {largest} outside {expected:?}");
    }
    let record = json(&std::fs::read_to_string(dir.join("GR035.provenance.json")).unwrap());
    let note = record["notes"].as_array().unwrap().last().unwrap().as_str().unwrap().to_string();
    assert!(note.contains("dispersive terms Off") && note.contains("(\"M36*\", \"mex\")"), "{note}");
    assert!(!record["files"].as_array().unwrap().iter().any(|f| f["role"].as_str().unwrap().contains("IONEX")));
    // group sign (the `delay` column): on request, and with the legacy id as pypride did by default
    for choice in [&["--ionosphere", "group"], &["--legacy", "iono-group-sign-for-phase"]] {
        on_gr035(&store, "sfxc", &cat(&[&select, choice]));
        assert_eq!(hh().scans[0].delay[1..122], delay[..], "{choice:?}");
    }
    let record = json(&std::fs::read_to_string(dir.join("GR035.provenance.json")).unwrap());
    assert!(record["notes"].as_array().unwrap().last().unwrap().as_str().unwrap().contains("dispersive terms Group"));
    // pypride's configuration as a whole (`--legacy all`) writes its own group-sign delays
    on_gr035(&store, "sfxc", &cat(&[&select, &["--legacy", "all"]]));
    let legacy = rows(&on_gr035(&store, "delay", &cat(&[&args, &["--legacy", "all"]])).out);
    let legacy: Vec<f64> = legacy[..121].iter().map(|row| row["delay"].as_f64().unwrap()).collect();
    assert_eq!(hh().scans[0].delay[1..122], legacy[..]);
    assert!(legacy.iter().zip(&delay).all(|(old, new)| (old - new).abs() > 1e-11), "legacy delays differ");
    // phase sign (the `phase_delay` column); an explicit choice wins over the legacy id
    on_gr035(&store, "sfxc", &cat(&[&select, &["--ionosphere", "phase", "--legacy", "iono-group-sign-for-phase"]]));
    assert_eq!(hh().scans[0].delay[1..122], column("phase_delay")[..]);
    // the other flavors
    let v0 = on_gr035(
        &store,
        "sfxc",
        &["--scan", "No0123", "--stations", "Ur", "-d", path(&dir), "--format", "v0", "--json"],
    );
    assert_eq!(json(&v0.out)["tables"][0]["rows"], 121);
    let table = DelTable::parse(&std::fs::read(dir.join("GR035_Ur.del")).unwrap()).unwrap();
    assert_eq!((table.format, table.scans.len()), (DelFormat::V0, 1));
    // Hartebeesthoek's table of the runs above is still there: said on stderr and in the record
    let record = std::fs::read_to_string(dir.join("GR035.provenance.json")).unwrap();
    assert!(v0.err.contains("not from this run: GR035_Hh.del") && record.contains("not from this run: GR035_Hh.del"));
    assert!(!run.err.contains("not from this run"), "{}", run.err);
    let vex = sample("GR035.vix");
    let coarse = expect(2, &["sfxc", &vex, "-d", path(&dir), "--step", "2", "--data-dir", &store, "--offline"]);
    assert!(coarse.err.contains("1 s grid"), "{}", coarse.err);
}

/// `sfxc --doppler-phase`: the phase column of the spacecraft scan is 2 pi times the integral
/// from the scan start of the reference minus the three-way frequency at the geocenter, the same
/// in the tables of both stations; the calibrator scan keeps 0.
#[test]
fn sfxc_doppler_phase() {
    let Some(store) = store() else { return };
    let (ctx, exp, _) = library(&store);
    let (dir, ramps) = (scratch("sfxc-phase"), sample("ramp.mex"));
    let reference = 8_420_769_000.0;
    let args = ["--scan", "No0122,No0123", "--stations", "Hh,Ur", "-d", path(&dir)];
    let run =
        on_gr035(&store, "sfxc", &cat(&[&args, &["--doppler-phase", "8420769000", "--uplink", &ramps, "--json"]]));
    assert_eq!(json(&run.out)["scans_without_doppler_phase"], serde_json::json!([]));
    let read =
        |station: &str| DelTable::parse(&std::fs::read(dir.join(format!("GR035_{station}.del"))).unwrap()).unwrap();
    let (hh, ur) = (read("Hh"), read("Ur"));
    assert!(hh.scans[0].phase.iter().all(|p| *p == 0.0), "the calibrator scan");
    let block = &hh.scans[1];
    assert_eq!((block.source.as_str(), &block.phase, block.phase[1]), ("M362-2250", &ur.scans[1].phase, 0.0));
    assert_eq!(block.epoch(1), exp.scans[1].start);
    // New Norcia was transmitting (the Doppler test above): its ramp, received at the geocenter
    let table = UplinkTable::parse(&std::fs::read_to_string(&ramps).unwrap()).unwrap();
    let (tx, uplink) = (ctx.observer("NWNORCIA").unwrap(), table.ramp("NWNORCIA").unwrap());
    let link = doppio::Link::ThreeWay { tx: &tx, uplink: &uplink, turnaround: 880.0 / 749.0 };
    let (gc, mex) = (ctx.geocenter(), ctx.target("mex").unwrap());
    let f: Vec<f64> =
        (0..block.len()).map(|k| ctx.doppler(&gc, &mex, &link, block.epoch(k), None).unwrap().vacuum).collect();
    let mut worst = 0.0f64;
    for k in 1..block.len() - 1 {
        let rate = (block.phase[k + 1] - block.phase[k - 1]) / 2.0 / std::f64::consts::TAU;
        worst = worst.max((rate - (reference - (f[k - 1] + 4.0 * f[k] + f[k + 1]) / 6.0)).abs());
    }
    // the geocenter receives 11 kHz below Hartebeesthoek, which sees the spacecraft set: 10.9 kHz
    // under the reference at the start, and 0.7 kHz of drift in the 120 s
    println!("phase rate against the geocentric frequency: {worst:.1e} Hz; reference - f = {} Hz", reference - f[1]);
    assert!(worst < 1e-4 && (10_800.0..10_900.0).contains(&(reference - f[1])) && f[121] - f[1] > 600.0);
    // what the column is goes on record, and a one-way carrier fills it too
    let record = std::fs::read_to_string(dir.join("GR035.provenance.json")).unwrap();
    assert!(record.contains("phase column: Doppler phase against 8420769000 Hz at the geocenter"), "{record}");
    on_gr035(&store, "sfxc", &cat(&[&args, &["--doppler-phase", "8.42e9", "--downlink", "8.42e9"]]));
    assert!(read("Hh").scans[1].phase[122].abs() > 1e6 && read("Hh").scans[0].phase[122] == 0.0);
}

#[test]
fn doppler_links() {
    let Some(store) = store() else { return };
    let (ctx, exp, plan) = library(&store);
    let ramps = sample("ramp.mex");
    let table = UplinkTable::parse(&std::fs::read_to_string(&ramps).unwrap()).unwrap();
    let link = DopplerLink::from_table(&table, 880.0 / 749.0).unwrap();
    let expected = doppio::doppler(&ctx, &exp, &plan, &link, Some(10.0)).unwrap();
    // three-way from the real uplink history: only the spacecraft scan has rows
    let three = on_gr035(&store, "doppler", &cat(&[&SELECT, &["--uplink", &ramps, "--count", "10", "--json"]]));
    let lines = rows(&three.out);
    assert_eq!((lines.len(), expected.num_rows()), (10, 10));
    let tx: &StringArray = expected.column_by_name("tx_station").unwrap().as_any().downcast_ref().unwrap();
    for (i, row) in lines.iter().enumerate() {
        same(row, &expected, i, &["frequency", "vacuum", "troposphere_down", "light_time_up", "uplink_frequency"]);
        assert_eq!((row["tx_station"].as_str(), row["scan"].as_str()), (Some(tx.value(i)), Some("No0123")));
    }
    assert!(three.err.contains("10 Doppler predictions (10 s counts)"), "{}", three.err);
    // the same uplink as a constant from New Norcia (its frequency on that evening, from the table)
    let nno = table.rows.iter().find(|r| r.station == "NWNORCIA" && r.segment.end > exp.scans[1].start).unwrap();
    let f0 = format!("{}", nno.segment.f0);
    let args = ["--uplink", &f0, "--tx", "NWNORCIA", "--count", "10", "--json"];
    let constant = rows(&on_gr035(&store, "doppler", &cat(&[&SELECT, &args])).out);
    for (a, b) in constant.iter().zip(&lines) {
        assert!((a["frequency"].as_f64().unwrap() - b["frequency"].as_f64().unwrap()).abs() < 1e-3);
    }
    // one-way: no transmitter, and the X-band downlink within its Doppler shift of the carrier
    let one = rows(&on_gr035(&store, "doppler", &cat(&[&SELECT, &["--downlink", "8.42e9", "--json"]])).out);
    assert_eq!(one.len(), 10);
    assert!(one.iter().all(|r| r["tx_station"].is_null() && (r["frequency"].as_f64().unwrap() - 8.42e9).abs() < 1e6));
    // a turnaround ratio of 1 scales the received frequency by 749/880
    let args = ["--uplink", &ramps, "--turnaround", "1", "--json"];
    let unity = rows(&on_gr035(&store, "doppler", &cat(&[&SELECT, &args])).out);
    let plain = rows(&on_gr035(&store, "doppler", &cat(&[&SELECT, &["--uplink", &ramps, "--json"]])).out);
    let ratio = plain[0]["vacuum"].as_f64().unwrap() / unity[0]["vacuum"].as_f64().unwrap();
    assert!((ratio / (880.0 / 749.0) - 1.0).abs() < 1e-14, "{ratio}");
}

#[test]
fn museum_measures_defects_on_an_experiment() {
    let Some(store) = store() else { return };
    let vex = sample("GR035.vix");
    let select = ["--experiment", &vex, "--scan", "No0122,No0123", "--stations", "Hh,Ur"];
    let common = cat(&[&select, &MEX, &["--data-dir", &store, "--offline", "--json"]]);
    let measure = |id: &str| json(&expect(0, &cat(&[&["museum", id], &common])).out)[0].clone();
    // counted twice in the near field only: hundreds of ps there, nothing on the calibrator
    let twice = measure("double-shapiro");
    let near = twice["delay_near_field_ps"]["max"].as_f64().unwrap();
    assert!((100.0..1000.0).contains(&near), "{twice}");
    assert_eq!(twice["delay_far_field_ps"]["max"], 0.0);
    assert_eq!(twice["doppler_mhz"]["unavailable"], "no link given");
    // the Earth's own term: both kinds of rows
    let earth = measure("earth-shapiro");
    assert!(earth["delay_far_field_ps"]["mean"].as_f64().unwrap().abs() > 1.0, "{earth}");
    // a Doppler defect, with the real uplink
    let ramps = sample("ramp.mex");
    let args = cat(&[&["museum", "shapiro-rate-bracket"], &common, &["--uplink", &ramps, "--count", "10"]]);
    let bracket = json(&expect(0, &args).out)[0].clone();
    let shift = bracket["doppler_mhz"]["mean"].as_f64().unwrap();
    assert!((1.0..3.0).contains(&shift) && bracket["delay_near_field_ps"]["max"] == 0.0, "{bracket}");
    // 05 C04 ends in 2012: not measured, and the reason is given
    let old = measure("eop-c04-05");
    assert!(old["delay_near_field_ps"]["unavailable"].as_str().unwrap().contains("EOP"), "{old}");
}

#[test]
fn info_body_and_the_real_store() {
    let Some(store) = store() else { return };
    let common = ["--epoch", "2013-12-29T07:16:00", "--data-dir", &store, "--offline", "--json"];
    let mex = json(&expect(0, &cat(&[&["info", "body", "mex", "--spacecraft", "mex"], &common])).out);
    // the schedule points at 12h40m59.6s, -02d04'55" for the flyby scan that starts then
    let (ra, dec) = (mex["ra_rad"].as_f64().unwrap(), mex["dec_rad"].as_f64().unwrap());
    let arcsec = (1.0f64 / 3600.0).to_radians();
    assert!((ra - (12.0 + 40.0 / 60.0 + 59.6 / 3600.0f64).to_radians() * 15.0).abs() < 20.0 * arcsec, "{ra}");
    assert!((dec + (2.0 + 4.0 / 60.0 + 55.0 / 3600.0f64).to_radians()).abs() < 20.0 * arcsec, "{dec}");
    let light = mex["light_time_s"].as_f64().unwrap();
    assert!((mex["distance_m"].as_f64().unwrap() / 299_792_458.0 / light - 1.0).abs() < 1e-4, "{mex}");
    // Mars is 12 000 km from its orbiter at most
    let mars = json(&expect(0, &cat(&[&["info", "body", "mars"], &common])).out);
    let apart: f64 = (0..3)
        .map(|k| (mars["bcrs_position_m"][k].as_f64().unwrap() - mex["bcrs_position_m"][k].as_f64().unwrap()).powi(2))
        .sum();
    assert!(apart.sqrt() < 2e7, "{}", apart.sqrt());
    expect(2, &cat(&[&["info", "body", "3C273B"], &common]));
    // the store: listed, and complete for this experiment
    assert!(expect(0, &["data", "ls", "--data-dir", &store]).out.contains("eop/eopc04.1962-now"));
    let ready =
        expect(0, &["data", "fetch", &sample("GR035.vix"), "--spacecraft", "mex", "--data-dir", &store, "--offline"]);
    assert!(
        ready.out.contains("kernels/de440s.bsp") && ready.out.contains("ready (spacecraft orbit)"),
        "{}",
        ready.out
    );
    let t: Epoch<Utc> = Epoch::parse("2013-12-29T07:16:00").unwrap();
    assert_eq!(mex["epoch"].as_str().unwrap(), t.to_string().trim_end_matches(" UTC"));
}

/// `doppio plan`: the plan as JSON is the library's, and the VEX file it writes goes through
/// `doppio delay` with the near-field mapping the plan names.
#[test]
fn plan_writes_a_schedule_the_pipeline_runs() {
    let Some(store) = store() else { return };
    let dir = scratch("plan");
    let vex = dir.join("mex.vex");
    let range = ["--from", "2013-12-28T22:00", "--to", "2013-12-29T06:00", "--duration", "3"];
    let common = ["--data-dir", &store, "--offline"];
    let plan = ["plan", "mex", "--stations", "Hh,On,Ur,Hb,Ys"];
    let run = expect(0, &cat(&[&plan, &range, &["--json", "-o", path(&vex)], &common]));
    let out = json(&run.out);
    assert!(run.err.contains("TEMPLATE frequency setup") && run.err.contains("--near-field 'MEX*=mex'"), "{}", run.err);
    assert_eq!((out["slug"].as_str(), out["setup"]["carrier"].as_f64()), (Some("mex"), Some(8_420_432_000.0)));
    let (from, to) = (out["window"]["start"].as_str().unwrap(), out["window"]["stop"].as_str().unwrap());
    let seconds = |t: &str| Epoch::<Utc>::parse(t.trim_end_matches('Z')).unwrap();
    assert_eq!(seconds(to).since(seconds(from)), 3.0 * 3600.0);
    assert!(out["calibrators"].as_array().unwrap().iter().take(3).any(|c| c["name"] == "J1232-0224"), "{}", run.out);
    let scans = out["scans"].as_array().unwrap();
    let text = std::fs::read_to_string(&vex).unwrap();
    assert!(text.contains("NOT VALIDATED") && text.matches("\nscan No").count() == scans.len());
    let delays = expect(
        0,
        &cat(&[&["delay", path(&vex), "--spacecraft", "mex", "--near-field", "MEX*", "--step", "60"], &common]),
    );
    assert!(delays.err.contains("near field") && !delays.err.contains("(0 near field)"), "{}", delays.err);
    // the table for people names the scheduled calibrator and the rule of thumb
    let table = expect(0, &cat(&[&plan, &range, &common])).out;
    assert!(table.contains("windows, by baseline-hours") && table.contains("RULE OF THUMB"), "{table}");
    // mistakes
    expect(3, &cat(&[&["plan", "no-such-craft", "--stations", "Hh"], &range, &common]));
    expect(2, &cat(&[&["plan", "mex"], &range, &common]));
}

/// Compare the tone track with direct physical predictions on the MEX scan.
/// No station recordings are involved in this test.
#[test]
fn correlator_station_doppler_counts() {
    use doppio::{DopplerLink, Link, correlate, observer_of};
    let Some(store) = store() else { return };
    let (ctx, exp, _) = library(&store);
    let target = ctx.target("mex").unwrap();
    let start = exp.scans.iter().find(|s| s.name == "No0123").unwrap().start.shift(2.);
    let frequency = 8420e6;
    let link = DopplerLink::OneWay { frequency };
    let mut tracks = Vec::new();
    for code in ["Hh", "Ur"] {
        let st = exp.station(code).unwrap();
        let model = correlate::Model::compute(&ctx, st, &target, start, 2.).unwrap();
        let t = start.shift(model.at(1.).unwrap());
        let clock = st.clock(t);
        let track = correlate::carrier(&ctx, &target, st, &link, clock, t, 2.).unwrap();
        let mut obs = observer_of(&ctx, st).unwrap();
        if let Some(c) = clock {
            obs = obs.with_clock(c.offset, c.rate, c.epoch.unwrap_or(t))
        }
        assert_eq!(track.len(), 8);
        for (i, &f) in track.iter().enumerate() {
            let middle = t.shift((i as f64 + 0.5) / 4.);
            let d = ctx.doppler(&obs, &target, &Link::OneWay { frequency }, middle, Some(0.25)).unwrap();
            assert!((f - d.frequency).abs() < 1e-5);
        }
        tracks.push(track);
    }
    assert!((tracks[0][0] - tracks[1][0]).abs() > 1000.);
}
