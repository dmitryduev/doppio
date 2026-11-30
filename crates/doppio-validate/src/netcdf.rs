//! Minimal reader for the netCDF-3 "classic" file format: CDF-1 and CDF-2 (64-bit offset),
//! fixed and record variables, types byte/char/short/int/float/double, big-endian.
//!
//! Written from the format grammar in the netCDF User's Guide ("File Format Specification");
//! no netCDF library code was consulted. Everything is decoded eagerly: vgosDB files are kB-sized.
// ponytail: whole file decoded into memory at parse; add lazy per-variable decoding if GB files appear.

use std::path::Path;

use doppio_core::{Error, Result};

/// Typed values of a variable or attribute, in file (row-major, last index fastest) order.
#[derive(Clone, Debug, PartialEq)]
pub enum Values {
    Byte(Vec<i8>),
    Char(Vec<u8>),
    Short(Vec<i16>),
    Int(Vec<i32>),
    Float(Vec<f32>),
    Double(Vec<f64>),
}

impl Values {
    pub fn len(&self) -> usize {
        match self {
            Values::Byte(v) => v.len(),
            Values::Char(v) => v.len(),
            Values::Short(v) => v.len(),
            Values::Int(v) => v.len(),
            Values::Float(v) => v.len(),
            Values::Double(v) => v.len(),
        }
    }
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
    /// Numeric values widened to f64 (exact for every netCDF-3 type); `None` for char data.
    pub fn to_f64(&self) -> Option<Vec<f64>> {
        Some(match self {
            Values::Byte(v) => v.iter().map(|&x| x as f64).collect(),
            Values::Short(v) => v.iter().map(|&x| x as f64).collect(),
            Values::Int(v) => v.iter().map(|&x| x as f64).collect(),
            Values::Float(v) => v.iter().map(|&x| x as f64).collect(),
            Values::Double(v) => v.clone(),
            Values::Char(_) => return None,
        })
    }
    /// Integer values widened to i64; `None` for char and floating-point data.
    pub fn to_i64(&self) -> Option<Vec<i64>> {
        Some(match self {
            Values::Byte(v) => v.iter().map(|&x| x as i64).collect(),
            Values::Short(v) => v.iter().map(|&x| x as i64).collect(),
            Values::Int(v) => v.iter().map(|&x| x as i64).collect(),
            _ => return None,
        })
    }
    /// Char data as text (bytes taken as Latin-1), trailing blanks and NULs removed; `None` otherwise.
    pub fn to_text(&self) -> Option<String> {
        match self {
            Values::Char(v) => Some(text(v)),
            _ => None,
        }
    }
}

fn text(bytes: &[u8]) -> String {
    let end = bytes.iter().rposition(|&b| b != b' ' && b != 0).map_or(0, |i| i + 1);
    bytes[..end].iter().map(|&b| b as char).collect()
}

#[derive(Clone, Debug, PartialEq)]
pub struct Attr {
    pub name: String,
    pub values: Values,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Var {
    pub name: String,
    /// Dimension names, outermost first.
    pub dims: Vec<String>,
    /// Dimension lengths, outermost first (a record variable has the record count first).
    pub shape: Vec<usize>,
    pub attrs: Vec<Attr>,
    pub data: Values,
}

impl Var {
    /// Numeric data as f64, row-major. Fails for char variables.
    pub fn f64s(&self) -> Result<Vec<f64>> {
        self.data.to_f64().ok_or_else(|| self.wrong("numeric"))
    }
    /// Integer data as i64, row-major. Fails for char and floating-point variables.
    pub fn i64s(&self) -> Result<Vec<i64>> {
        self.data.to_i64().ok_or_else(|| self.wrong("integer"))
    }
    /// A char array as strings: the last dimension is the string length, every leading index gives
    /// one string (a 0-D or 1-D char variable gives exactly one). Trailing blanks/NULs are trimmed.
    pub fn strings(&self) -> Result<Vec<String>> {
        let Values::Char(bytes) = &self.data else { return Err(self.wrong("char")) };
        let width = self.shape.last().copied().unwrap_or(1);
        if width == 0 {
            return Ok(Vec::new());
        }
        Ok(bytes.chunks(width).map(text).collect())
    }
    pub fn attr(&self, name: &str) -> Option<&Values> {
        self.attrs.iter().find(|a| a.name == name).map(|a| &a.values)
    }
    /// A char attribute as trimmed text.
    pub fn attr_text(&self, name: &str) -> Option<String> {
        self.attr(name)?.to_text()
    }
    /// The first value of a numeric attribute.
    pub fn attr_f64(&self, name: &str) -> Option<f64> {
        self.attr(name)?.to_f64()?.first().copied()
    }
    fn wrong(&self, want: &str) -> Error {
        Error::parse("netCDF", format!("variable {} is not {want}", self.name))
    }
}

/// A decoded netCDF-3 classic file.
#[derive(Clone, Debug, PartialEq)]
pub struct File {
    /// 1 = classic (32-bit offsets), 2 = 64-bit offsets.
    pub version: u8,
    /// (name, length); the record dimension, if any, carries the current number of records.
    pub dims: Vec<(String, usize)>,
    /// Global attributes.
    pub attrs: Vec<Attr>,
    pub vars: Vec<Var>,
}

impl File {
    pub fn open(path: impl AsRef<Path>) -> Result<File> {
        let path = path.as_ref();
        let bytes = std::fs::read(path).map_err(|e| Error::Other(format!("{}: {e}", path.display())))?;
        File::parse(&bytes).map_err(|e| Error::Other(format!("{}: {e}", path.display())))
    }

    pub fn parse(bytes: &[u8]) -> Result<File> {
        let mut c = Cursor { buf: bytes, pos: 0 };
        let magic = c.take(4)?;
        if &magic[..3] != b"CDF" || !(magic[3] == 1 || magic[3] == 2) {
            return Err(bad("not a netCDF-3 classic file (magic is not CDF\\x01 or CDF\\x02)"));
        }
        let version = magic[3];
        let numrecs = c.u32()?;

        // dimensions
        let mut dims = Vec::new();
        let mut record_dim = None;
        for i in 0..c.list_len(TAG_DIMENSION)? {
            let name = c.name()?;
            let len = c.u32()? as usize;
            if len == 0 {
                record_dim = Some(i);
            }
            dims.push((name, len));
        }
        let attrs = c.attrs()?;

        // variable headers
        struct Head {
            name: String,
            dimids: Vec<usize>,
            attrs: Vec<Attr>,
            ty: u32,
            begin: usize,
        }
        let mut heads = Vec::new();
        for _ in 0..c.list_len(TAG_VARIABLE)? {
            let name = c.name()?;
            let ndims = c.u32()? as usize;
            let mut dimids = Vec::with_capacity(ndims);
            for _ in 0..ndims {
                let id = c.u32()? as usize;
                if id >= dims.len() {
                    return Err(bad(format!("variable {name}: dimension id {id} out of range")));
                }
                dimids.push(id);
            }
            let attrs = c.attrs()?;
            let ty = c.u32()?;
            type_size(ty)?;
            let _vsize = c.u32()?; // redundant with the shape (and wrong for > 4 GiB variables)
            let begin = if version == 1 { c.u32()? as usize } else { c.u64()? as usize };
            heads.push(Head { name, dimids, attrs, ty, begin });
        }

        // record layout: each record holds one slab of every record variable, padded to 4 bytes
        // (except when there is exactly one record variable, which is then not padded)
        let is_rec = |h: &Head| h.dimids.first().is_some_and(|&d| Some(d) == record_dim);
        let mut slabs = Vec::with_capacity(heads.len());
        for h in &heads {
            let n =
                h.dimids[usize::from(is_rec(h))..].iter().try_fold(type_size(h.ty)?, |n, &d| n.checked_mul(dims[d].1));
            slabs.push(n.ok_or_else(|| bad(format!("variable {}: size overflow", h.name)))?);
        }
        let rec_slabs: Vec<usize> = heads.iter().zip(&slabs).filter(|(h, _)| is_rec(h)).map(|(_, &n)| n).collect();
        let recsize = match rec_slabs.as_slice() {
            [one] => *one,
            many => many.iter().map(|&n| pad4(n)).sum(),
        };
        let nrecs = if numrecs != u32::MAX {
            numrecs as usize
        } else {
            // "streaming" marker: derive the record count from the file length
            let first = heads.iter().filter(|h| is_rec(h)).map(|h| h.begin).min().unwrap_or(bytes.len());
            if recsize == 0 { 0 } else { bytes.len().saturating_sub(first) / recsize }
        };
        if let Some(d) = record_dim {
            dims[d].1 = nrecs;
        }

        let mut vars = Vec::with_capacity(heads.len());
        for (h, n) in heads.into_iter().zip(slabs) {
            let rec = h.dimids.first().is_some_and(|&d| Some(d) == record_dim);
            let chunk = |at: usize| -> Result<&[u8]> {
                at.checked_add(n)
                    .and_then(|end| bytes.get(at..end))
                    .ok_or_else(|| bad(format!("variable {}: data beyond end of file", h.name)))
            };
            let data = if rec {
                let mut raw = Vec::with_capacity(n * nrecs);
                for r in 0..nrecs {
                    raw.extend_from_slice(chunk(h.begin + r * recsize)?);
                }
                decode(h.ty, &raw)?
            } else {
                decode(h.ty, chunk(h.begin)?)?
            };
            vars.push(Var {
                dims: h.dimids.iter().map(|&d| dims[d].0.clone()).collect(),
                shape: h.dimids.iter().map(|&d| dims[d].1).collect(),
                name: h.name,
                attrs: h.attrs,
                data,
            });
        }
        Ok(File { version, dims, attrs, vars })
    }

    pub fn get(&self, name: &str) -> Option<&Var> {
        self.vars.iter().find(|v| v.name == name)
    }
    /// The variable called `name`, or a `Missing` error.
    pub fn var(&self, name: &str) -> Result<&Var> {
        self.get(name).ok_or_else(|| Error::Missing(format!("netCDF variable {name}")))
    }
}

const TAG_DIMENSION: u32 = 10;
const TAG_VARIABLE: u32 = 11;
const TAG_ATTRIBUTE: u32 = 12;

fn bad(detail: impl Into<String>) -> Error {
    Error::parse("netCDF", detail)
}

fn pad4(n: usize) -> usize {
    n.div_ceil(4) * 4
}

fn type_size(ty: u32) -> Result<usize> {
    match ty {
        1 | 2 => Ok(1),
        3 => Ok(2),
        4 | 5 => Ok(4),
        6 => Ok(8),
        _ => Err(bad(format!("unknown nc_type {ty}"))),
    }
}

fn decode(ty: u32, raw: &[u8]) -> Result<Values> {
    fn be<const N: usize, T>(raw: &[u8], f: fn([u8; N]) -> T) -> Vec<T> {
        raw.chunks_exact(N).map(|c| f(c.try_into().unwrap())).collect()
    }
    Ok(match ty {
        1 => Values::Byte(raw.iter().map(|&b| b as i8).collect()),
        2 => Values::Char(raw.to_vec()),
        3 => Values::Short(be(raw, i16::from_be_bytes)),
        4 => Values::Int(be(raw, i32::from_be_bytes)),
        5 => Values::Float(be(raw, f32::from_be_bytes)),
        6 => Values::Double(be(raw, f64::from_be_bytes)),
        _ => return Err(bad(format!("unknown nc_type {ty}"))),
    })
}

struct Cursor<'a> {
    buf: &'a [u8],
    pos: usize,
}

impl<'a> Cursor<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let end = self.pos.checked_add(n).filter(|&e| e <= self.buf.len());
        let end = end.ok_or_else(|| bad(format!("truncated header at byte {}", self.pos)))?;
        let s = &self.buf[self.pos..end];
        self.pos = end;
        Ok(s)
    }
    fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_be_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn u64(&mut self) -> Result<u64> {
        Ok(u64::from_be_bytes(self.take(8)?.try_into().unwrap()))
    }
    /// `nelems` bytes followed by padding to a 4-byte boundary.
    fn padded(&mut self, n: usize) -> Result<&'a [u8]> {
        let s = self.take(n)?;
        self.take(pad4(n) - n)?;
        Ok(s)
    }
    fn name(&mut self) -> Result<String> {
        let n = self.u32()? as usize;
        Ok(String::from_utf8_lossy(self.padded(n)?).into_owned())
    }
    /// Header of a dim/att/var list: either ABSENT (two zero words) or `tag nelems`.
    fn list_len(&mut self, tag: u32) -> Result<usize> {
        let (t, n) = (self.u32()?, self.u32()? as usize);
        match t {
            0 if n == 0 => Ok(0),
            t if t == tag => Ok(n),
            t => Err(bad(format!("expected list tag {tag}, found {t} at byte {}", self.pos - 8))),
        }
    }
    fn attrs(&mut self) -> Result<Vec<Attr>> {
        let mut out = Vec::new();
        for _ in 0..self.list_len(TAG_ATTRIBUTE)? {
            let name = self.name()?;
            let ty = self.u32()?;
            let n = self.u32()? as usize;
            let nbytes = n.checked_mul(type_size(ty)?).ok_or_else(|| bad("attribute size overflow"))?;
            out.push(Attr { name, values: decode(ty, self.padded(nbytes)?)? });
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Hand-assembled CDF-1 file: one fixed short variable `a(x=3)` with a char attribute.
    #[test]
    fn hand_built_file() {
        let mut b: Vec<u8> = b"CDF\x01".to_vec();
        let w = |b: &mut Vec<u8>, v: u32| b.extend_from_slice(&v.to_be_bytes());
        w(&mut b, 0); // numrecs
        w(&mut b, TAG_DIMENSION);
        w(&mut b, 1);
        w(&mut b, 1);
        b.extend_from_slice(b"x\0\0\0");
        w(&mut b, 3);
        w(&mut b, 0); // no global attributes
        w(&mut b, 0);
        w(&mut b, TAG_VARIABLE);
        w(&mut b, 1);
        w(&mut b, 1);
        b.extend_from_slice(b"a\0\0\0");
        w(&mut b, 1); // ndims
        w(&mut b, 0); // dimid
        w(&mut b, TAG_ATTRIBUTE);
        w(&mut b, 1);
        w(&mut b, 5);
        b.extend_from_slice(b"Units\0\0\0");
        w(&mut b, 2); // char
        w(&mut b, 2);
        b.extend_from_slice(b"m \0\0");
        w(&mut b, 3); // short
        w(&mut b, 8); // vsize (padded)
        let begin = b.len() as u32 + 4;
        w(&mut b, begin);
        b.extend_from_slice(&[0, 1, 0xff, 0xfe, 0x12, 0x34, 0, 0]);

        let f = File::parse(&b).unwrap();
        let a = f.var("a").unwrap();
        assert_eq!(a.shape, [3]);
        assert_eq!(a.dims, ["x"]);
        assert_eq!(a.data, Values::Short(vec![1, -2, 0x1234]));
        assert_eq!(a.f64s().unwrap(), [1.0, -2.0, 4660.0]);
        assert_eq!(a.attr_text("Units").unwrap(), "m");
        assert!(a.strings().is_err() && f.var("b").is_err());
        // truncation anywhere (but in the two trailing pad bytes) must be an error, never a panic
        for n in 0..b.len() - 2 {
            assert!(File::parse(&b[..n]).is_err(), "truncated at {n}");
        }
        assert!(File::parse(b"CDF\x05\0\0\0\0").is_err());
    }
}
