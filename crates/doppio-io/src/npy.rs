//! NumPy `.npy` arrays (format 1.0-3.0): little-endian `f8`, `f4`, `c8`, `c16`, `i4`, `i8`, C order.
//!
//! What the fringe fitter reads: spectra extracted from SFXC correlator output as frifit stored
//! them, after `tools/oracle/fringe_frifit.py` (or any `numpy.save`) has written them as plain
//! arrays. Pickled object arrays, Fortran order and big-endian data are refused.

use doppio_core::{Error, Result};

/// One array: its shape and its values as `f64` (complex values as interleaved re, im).
#[derive(Clone, Debug, PartialEq)]
pub struct Npy {
    pub shape: Vec<usize>,
    pub complex: bool,
    pub values: Vec<f64>,
}

impl Npy {
    pub fn parse(bytes: &[u8]) -> Result<Npy> {
        let bad = |d: &str| Error::parse("npy", d.to_string());
        if bytes.len() < 10 || &bytes[..6] != b"\x93NUMPY" {
            return Err(bad("no NUMPY magic"));
        }
        let (hlen, start) = match bytes[6] {
            1 => (u16::from_le_bytes([bytes[8], bytes[9]]) as usize, 10),
            2 | 3 => {
                if bytes.len() < 12 {
                    return Err(bad("truncated header"));
                }
                (u32::from_le_bytes([bytes[8], bytes[9], bytes[10], bytes[11]]) as usize, 12)
            }
            v => return Err(bad(&format!("format version {v}"))),
        };
        let header = std::str::from_utf8(bytes.get(start..start + hlen).ok_or_else(|| bad("truncated header"))?)
            .map_err(|_| bad("header is not text"))?;
        let field = |key: &str| -> Result<&str> {
            let at = header.find(&format!("'{key}'")).ok_or_else(|| bad(&format!("no '{key}' in header")))?;
            let rest = header[at + key.len() + 2..].trim_start().strip_prefix(':').ok_or_else(|| bad(key))?;
            Ok(rest.trim_start())
        };
        let descr = field("descr")?;
        let descr = descr.split('\'').nth(1).ok_or_else(|| bad("descr"))?;
        if field("fortran_order")?.starts_with("True") {
            return Err(bad("Fortran order"));
        }
        let shape_txt = field("shape")?;
        let close = shape_txt.find(')').ok_or_else(|| bad("shape"))?;
        let shape = shape_txt
            .get(1..close)
            .ok_or_else(|| bad("shape"))?
            .split(',')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(|s| s.parse::<usize>().map_err(|_| bad("shape")))
            .collect::<Result<Vec<_>>>()?;
        let count = shape.iter().try_fold(1usize, |n, &d| n.checked_mul(d)).ok_or_else(|| bad("shape"))?;
        let data = &bytes[start + hlen..];
        let (size, complex): (usize, bool) = match descr {
            "<f8" | "<i8" => (8, false),
            "<f4" | "<i4" => (4, false),
            "<c8" => (8, true),
            "<c16" => (16, true),
            d => return Err(bad(&format!("dtype {d}"))),
        };
        if count.checked_mul(size).is_none_or(|bytes| data.len() < bytes) {
            return Err(bad(&format!("{} bytes of data for {count} values of {descr}", data.len())));
        }
        let mut values = Vec::with_capacity(count * if complex { 2 } else { 1 });
        for chunk in data[..count * size].chunks_exact(size) {
            match descr {
                "<f8" => values.push(f64::from_le_bytes(chunk.try_into().unwrap())),
                "<i8" => values.push(i64::from_le_bytes(chunk.try_into().unwrap()) as f64),
                "<f4" => values.push(f64::from(f32::from_le_bytes(chunk.try_into().unwrap()))),
                "<i4" => values.push(f64::from(i32::from_le_bytes(chunk.try_into().unwrap()))),
                "<c8" => {
                    values.push(f64::from(f32::from_le_bytes(chunk[..4].try_into().unwrap())));
                    values.push(f64::from(f32::from_le_bytes(chunk[4..].try_into().unwrap())));
                }
                _ => {
                    values.push(f64::from_le_bytes(chunk[..8].try_into().unwrap()));
                    values.push(f64::from_le_bytes(chunk[8..].try_into().unwrap()));
                }
            }
        }
        Ok(Npy { shape, complex, values })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn npy(descr: &str, shape: &str, data: &[u8]) -> Vec<u8> {
        let mut h = format!("{{'descr': '{descr}', 'fortran_order': False, 'shape': {shape}, }}");
        while (10 + h.len() + 1) % 64 != 0 {
            h.push(' ');
        }
        h.push('\n');
        let mut out = b"\x93NUMPY\x01\x00".to_vec();
        out.extend((h.len() as u16).to_le_bytes());
        out.extend(h.as_bytes());
        out.extend(data);
        out
    }

    #[test]
    fn reads_floats_and_complex() {
        let d: Vec<u8> = [1.5f64, -2.0].iter().flat_map(|v| v.to_le_bytes()).collect();
        let a = Npy::parse(&npy("<f8", "(2,)", &d)).unwrap();
        assert_eq!((a.shape, a.values), (vec![2], vec![1.5, -2.0]));
        let c: Vec<u8> = [0.25f32, -1.0, 3.0, 4.0].iter().flat_map(|v| v.to_le_bytes()).collect();
        let b = Npy::parse(&npy("<c8", "(1, 2)", &c)).unwrap();
        assert!(b.complex);
        assert_eq!((b.shape, b.values), (vec![1, 2], vec![0.25, -1.0, 3.0, 4.0]));
    }

    #[test]
    fn refuses_pickles_and_short_data() {
        assert!(Npy::parse(&npy("|O", "(1,)", &[0; 8])).is_err());
        assert!(Npy::parse(&npy("<f8", "(3,)", &[0; 16])).is_err());
        // shapes that overflow, and one that is no tuple: errors, not panics
        assert!(Npy::parse(&npy("<f8", "(4611686018427387904,)", &[0; 16])).is_err());
        assert!(Npy::parse(&npy("<f8", "(4611686018427387904, 4)", &[0; 16])).is_err());
        assert!(Npy::parse(&npy("<f8", ")", &[0; 16])).is_err());
    }
}
