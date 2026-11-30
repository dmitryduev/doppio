//! Shared helpers of the integration tests: real-data samples (tests/data, built by
//! tools/oracle/io_samples.py) and oracle fixtures (tests/fixtures, built by tools/oracle/io_*.py).
#![allow(dead_code)]

use doppio_core::Epoch;
use doppio_core::time::Scale;
use serde_json::Value;

pub fn data(name: &str) -> Vec<u8> {
    let path = format!("{}/tests/data/{name}", env!("CARGO_MANIFEST_DIR"));
    std::fs::read(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

pub fn text(name: &str) -> String {
    String::from_utf8(data(name)).unwrap()
}

pub fn fixture(name: &str) -> Value {
    let path = format!("{}/tests/fixtures/{name}", env!("CARGO_MANIFEST_DIR"));
    serde_json::from_slice(&std::fs::read(&path).unwrap_or_else(|e| panic!("{path}: {e}"))).unwrap()
}

pub fn f(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("not a number: {v}"))
}

pub fn s(v: &Value) -> &str {
    v.as_str().unwrap_or_else(|| panic!("not a string: {v}"))
}

pub fn arr(v: &Value) -> &Vec<Value> {
    v.as_array().unwrap_or_else(|| panic!("not an array: {v}"))
}

/// `|a - b| <= tol`, with a readable failure.
#[track_caller]
pub fn close(a: f64, b: f64, tol: f64, what: &str) {
    assert!((a - b).abs() <= tol, "{what}: {a:e} vs {b:e}, diff {:e} > {tol:e}", (a - b).abs());
}

/// `|a - b| <= rel * |b|` (exact match required for b = 0).
#[track_caller]
pub fn close_rel(a: f64, b: f64, rel: f64, what: &str) {
    close(a, b, rel * b.abs(), what);
}

/// Compare an epoch with an oracle `[MJD day, seconds of day]`; `tol` in seconds.
#[track_caller]
pub fn same_epoch<S: Scale>(e: Epoch<S>, oracle: &Value, tol: f64, what: &str) {
    let day = oracle[0].as_i64().unwrap() as i32;
    close((e.day() - day) as f64 * 86_400.0 + e.sec(), f(&oracle[1]), tol, what);
}
