//! Shared helpers of the integration tests.
#![allow(dead_code)]

use std::path::{Path, PathBuf};

/// `tests/data/<name>` (small real-data inputs committed with the crate).
pub fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name)
}

/// The committed vgosDB session: INT1 2013-12-29, KOKEE-WETTZELL, 31 observations.
pub fn intensive() -> PathBuf {
    data("20131229-i13363")
}

/// `tests/fixtures/<name>` parsed as JSON (written by tools/oracle/validate_*.py).
pub fn fixture(name: &str) -> serde_json::Value {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures").join(name);
    serde_json::from_str(&std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))).unwrap()
}

/// Directory of the large validation downloads: env `DOPPIO_VALIDATION_DATA`,
/// default `<workspace>/.notes/downloads`.
pub fn validation_dir() -> PathBuf {
    std::env::var_os("DOPPIO_VALIDATION_DATA")
        .map(PathBuf::from)
        .unwrap_or_else(|| Path::new(env!("CARGO_MANIFEST_DIR")).join("../../.notes/downloads"))
}

/// A download is absent: a skip (note on stderr) while `DOPPIO_VALIDATION_DATA` is not set, a
/// failure when it is. The variable names the downloads, so a test that then found nothing would
/// report "ok" without having run.
pub fn absent(what: &str) {
    assert!(std::env::var_os("DOPPIO_VALIDATION_DATA").is_none(), "DOPPIO_VALIDATION_DATA is set, but {what}");
    eprintln!("SKIP: {what}");
}

/// Unpacked vgosDB sessions `<validation_dir>/vgosdb/<name>_x/<name>`, sorted by name.
/// Empty (see [`absent`]) when the downloads are not there, so callers skip.
pub fn downloaded_sessions() -> Vec<PathBuf> {
    let root = validation_dir().join("vgosdb");
    let mut out = Vec::new();
    for outer in std::fs::read_dir(&root).into_iter().flatten().flatten() {
        if outer.file_name().to_string_lossy().ends_with("_x") {
            out.extend(
                std::fs::read_dir(outer.path())
                    .into_iter()
                    .flatten()
                    .flatten()
                    .map(|e| e.path())
                    .filter(|p| p.is_dir()),
            );
        }
    }
    out.sort();
    if out.is_empty() {
        absent(&format!("no unpacked vgosDB sessions under {} (set DOPPIO_VALIDATION_DATA)", root.display()));
    }
    out
}

pub fn f64s(v: &serde_json::Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect()
}

pub fn strs(v: &serde_json::Value) -> Vec<String> {
    v.as_array().unwrap().iter().map(|x| x.as_str().unwrap().to_string()).collect()
}
