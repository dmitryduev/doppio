//! DAF container (NAIF "Double precision Array File"), restricted to SPK files (`ND = 2`, `NI = 6`).
//!
//! Layout facts (NAIF DAF Required Reading): 1024-byte records; an address is a 1-based index of an
//! 8-byte double; record 1 is the file record; summary records form a linked list starting at
//! `FWARD`, each followed by a name record.

use doppio_core::{Error, Result};

const RECORD: usize = 1024;
/// Doubles per SPK summary: 2 doubles + 6 i32 packed in 3 doubles.
const SUMMARY_DOUBLES: usize = 5;

/// One array summary of an SPK file, in file order.
pub(crate) struct Summary {
    /// Coverage [TDB seconds past J2000].
    pub start: f64,
    pub stop: f64,
    /// target, center, frame, data type, first address, last address (1-based, inclusive).
    pub ints: [i32; 6],
    pub name: String,
}

pub(crate) struct Daf {
    /// The whole file decoded as doubles in the file's byte order: `data[a - 1]` is DAF address `a`.
    /// (Character and integer records decode to garbage and are never addressed.)
    pub data: Vec<f64>,
    pub summaries: Vec<Summary>,
}

#[derive(Clone, Copy)]
enum Order {
    Little,
    Big,
}

impl Order {
    fn i32(self, b: &[u8], at: usize) -> i32 {
        let a: [u8; 4] = b[at..at + 4].try_into().unwrap();
        match self {
            Order::Little => i32::from_le_bytes(a),
            Order::Big => i32::from_be_bytes(a),
        }
    }
    fn f64(self, b: &[u8], at: usize) -> f64 {
        let a: [u8; 8] = b[at..at + 8].try_into().unwrap();
        match self {
            Order::Little => f64::from_le_bytes(a),
            Order::Big => f64::from_be_bytes(a),
        }
    }
}

impl Daf {
    /// Parse an SPK file image. `what` names the file in error messages.
    pub fn parse(what: &str, bytes: &[u8]) -> Result<Daf> {
        let bad = |detail: &str| Error::parse(what, detail);
        if bytes.len() < 2 * RECORD || !bytes.len().is_multiple_of(8) {
            return Err(bad("not a DAF: shorter than two records or not a multiple of 8 bytes"));
        }
        let id = &bytes[..8];
        if id != b"DAF/SPK " && id != b"NAIF/DAF" {
            return Err(bad("not an SPK: identification word is neither 'DAF/SPK' nor 'NAIF/DAF'"));
        }
        // Byte order: the binary-format word of N0052+ files; older files ('NAIF/DAF', some of them
        // big-endian, e.g. NAIF's de405.bsp) carry none, so pick the order in which ND, NI make sense.
        let is_spk = |o: Order| o.i32(bytes, 8) == 2 && o.i32(bytes, 12) == 6;
        let order = match &bytes[88..96] {
            b"LTL-IEEE" => Order::Little,
            b"BIG-IEEE" => Order::Big,
            _ if is_spk(Order::Little) => Order::Little,
            _ if is_spk(Order::Big) => Order::Big,
            _ => return Err(bad("unknown binary format (neither LTL-IEEE nor BIG-IEEE)")),
        };
        if !is_spk(order) {
            return Err(bad("not an SPK: ND/NI are not 2/6"));
        }
        let n_addr = bytes.len() / 8;
        let n_rec = bytes.len() / RECORD;

        let mut summaries = Vec::new();
        let mut rec = order.i32(bytes, 76) as i64; // FWARD
        let mut hops = 0;
        while rec != 0 {
            // a summary record and its name record must both lie inside the file
            hops += 1;
            if rec < 2 || rec as usize >= n_rec || hops > n_rec {
                return Err(bad("corrupt summary-record chain"));
            }
            let at = (rec as usize - 1) * RECORD;
            let next = order.f64(bytes, at);
            let nsum = order.f64(bytes, at + 16);
            let max_summaries = ((RECORD / 8 - 3) / SUMMARY_DOUBLES) as f64;
            if !(0.0..=max_summaries).contains(&nsum) || !(0.0..=n_rec as f64).contains(&next) || next.fract() != 0.0 {
                return Err(bad("corrupt summary record"));
            }
            for i in 0..nsum as usize {
                let o = at + 24 + i * SUMMARY_DOUBLES * 8;
                let ints: [i32; 6] = std::array::from_fn(|k| order.i32(bytes, o + 16 + 4 * k));
                let (first, last) = (ints[4] as usize, ints[5] as usize);
                if ints[4] < 1 || first > last || last > n_addr {
                    return Err(bad("segment addresses outside the file"));
                }
                let name = &bytes[at + RECORD + i * SUMMARY_DOUBLES * 8..][..SUMMARY_DOUBLES * 8];
                summaries.push(Summary {
                    start: order.f64(bytes, o),
                    stop: order.f64(bytes, o + 8),
                    ints,
                    name: String::from_utf8_lossy(name).trim_matches([' ', '\0']).to_string(),
                });
            }
            rec = next as i64;
        }
        let data = bytes.chunks_exact(8).map(|c| order.f64(c, 0)).collect();
        Ok(Daf { data, summaries })
    }
}
