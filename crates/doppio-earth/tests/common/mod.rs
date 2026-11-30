//! Helpers shared by the integration tests.
#![allow(dead_code)]

use doppio_core::time::Scale;
use doppio_core::{Epoch, Mat3};
use serde_json::Value;

pub fn json(text: &str) -> Value {
    serde_json::from_str(text).expect("fixture is valid JSON")
}

/// `[day, seconds]` -> epoch.
pub fn epoch<S: Scale>(v: &Value) -> Epoch<S> {
    Epoch::new(v[0].as_i64().unwrap() as i32, v[1].as_f64().unwrap())
}

pub fn f(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("not a number: {v}"))
}

pub fn vec(v: &Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(f).collect()
}

/// Row-major 9 numbers -> matrix.
pub fn mat(v: &Value) -> Mat3 {
    let a = vec(v);
    Mat3(std::array::from_fn(|i| std::array::from_fn(|j| a[3 * i + j])))
}

/// Largest absolute element of a matrix.
pub fn max_abs(m: Mat3) -> f64 {
    m.0.iter().flatten().fold(0.0, |a, e| a.max(e.abs()))
}

/// Deterministic pseudo-random numbers in [0, 1) (splitmix64), so tests need no `rand` crate.
pub struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Richardson-extrapolated central difference of `f` with steps `h` and `2h` (error O(h^4)).
pub fn richardson<T, F>(f: F, h: f64) -> T
where
    F: Fn(f64) -> T,
    T: std::ops::Sub<Output = T> + std::ops::Mul<f64, Output = T>,
{
    let d = |h: f64| (f(h) - f(-h)) * (0.5 / h);
    d(h) * (4.0 / 3.0) - d(2.0 * h) * (1.0 / 3.0)
}

/// A real-data test input of this crate.
pub fn data(name: &str) -> String {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name);
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}
