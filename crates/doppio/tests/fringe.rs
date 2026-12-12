//! `doppio::fringe` end to end on GR035 T6Zc spectra (the inputs of crates/doppio-fringe/tests):
//! with frifit's defects switched on, the delays it writes are the lines frifit itself wrote on
//! 2015-06-08, and the connected phases are those of frifit 622de0c.

use doppio::doppio_fringe::legacy::FringeOptions;
use doppio::doppio_io::Experiment;
use doppio::fringe;
use serde_json::Value;
use std::path::PathBuf;

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..")
}

#[test]
fn fringe_baseline_reproduces_frifit_and_its_2015_files() {
    let fx: Value = serde_json::from_str(
        &std::fs::read_to_string(root().join("doppio-fringe/tests/fixtures/frifit_fringe.json")).unwrap(),
    )
    .unwrap();
    let exp =
        Experiment::parse(&std::fs::read_to_string(root().join("doppio-io/tests/data/GR035.vix")).unwrap()).unwrap();
    // with `shasum -a 256` of each time.npy
    for (name, time_sha256) in [
        ("T6Zc.J1222+0413.sub5", "63418a8454d157b8a8f5e94856dfe64d06e6d0bc775ca88a1fefc6a5c92c5285"),
        ("T6Zc.CAL5.sub5", "05b7741ab8b4cb5e87b22f8dbafebfa7750479d4e08cca18882696d0aa30ebe2"),
    ] {
        let run = fx["runs"].as_array().unwrap().iter().find(|r| r["file"] == name && r["folder"] == "noion").unwrap();
        let (spec, files) =
            fringe::read_spectra(root().join("doppio-fringe/tests/data/gr035/noion").join(name)).unwrap();
        assert_eq!(files.len(), 3);
        let source = name.split('.').nth(1).unwrap();
        let b = fringe::fringe_baseline(&spec, &exp, "T6", "Zc", source, &FringeOptions::legacy()).unwrap();
        assert_eq!(b.outside, 0);
        assert!(b.skipped.is_empty(), "{:?}", b.skipped);
        let keep: Vec<bool> = run["keep"].as_array().unwrap().iter().map(|k| k.as_bool().unwrap()).collect();
        assert_eq!(b.keep, keep, "{name}: flags");
        let want: Vec<f64> = run["phase_out"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
        let got: Vec<f64> = b.connected.iter().copied().filter(|c| c.is_finite()).collect();
        assert_eq!(got.len(), want.len());
        for (g, w) in got.iter().zip(&want) {
            assert!((g - w).abs() < 1e-7, "{name}: phase {g} vs {w}");
        }
        // the text frifit wrote: timestamps and delays line for line
        let (delay_txt, _) = b.frifit_text("2026-12-11 00:00:00");
        let ours: Vec<(&str, &str)> = delay_txt
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                let mut it = l.split_whitespace();
                (it.next().unwrap(), it.next().unwrap())
            })
            .collect();
        let old = &run["frifit_2015_06_08"];
        let epochs: Vec<&str> = old["epochs"].as_array().unwrap().iter().map(|v| v.as_str().unwrap()).collect();
        let delays: Vec<f64> = old["delay_ns"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
        assert_eq!(ours.len(), epochs.len(), "{name}: rows");
        for ((t, d), (te, de)) in ours.iter().zip(epochs.iter().zip(&delays)) {
            assert_eq!(t, te, "{name}: epoch");
            assert_eq!(d.parse::<f64>().unwrap(), *de, "{name}: delay at {t}");
        }
        let table = b.table().unwrap();
        assert_eq!(table.num_rows(), keep.len());
        let dir = std::env::temp_dir().join(format!("doppio-fringe-{}", std::process::id()));
        let path = dir.join(format!("{name}.parquet"));
        let prov = fringe::FringeProvenance {
            doppio_version: env!("CARGO_PKG_VERSION").into(),
            legacy: vec!["all".into()],
            options: format!("{:?}", FringeOptions::legacy()),
            inputs: files,
        };
        fringe::write_fringe_parquet(&path, &table, &prov).unwrap();
        // the file: every row, and in its metadata the three inputs with their checksums
        let file = std::fs::File::open(&path).unwrap();
        let reader = parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder::try_new(file).unwrap();
        let meta = reader.metadata().file_metadata();
        assert_eq!(meta.num_rows() as usize, table.num_rows());
        let pairs = meta.key_value_metadata().unwrap();
        let json = pairs.iter().find(|k| k.key == "doppio.fringe.provenance").unwrap().value.clone().unwrap();
        let back: Value = serde_json::from_str(&json).unwrap();
        assert_eq!(back["inputs"].as_array().unwrap().len(), 3);
        assert_eq!(back["inputs"][0]["sha256"], time_sha256);
        std::fs::remove_dir_all(dir).ok();
    }
}
