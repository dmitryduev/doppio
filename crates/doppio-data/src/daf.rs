//! Minimal SPK summary reader: which segments a kernel holds and the time span of each, read
//! from the DAF file record and summary/name records only (no segment data is touched).
//! Layout per the NAIF "DAF Required Reading" and "SPK Required Reading"; handles both byte
//! orders and the pre-N0052 `NAIF/DAF` files that carry no byte-order string.

use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;

use doppio_core::{Body, Epoch, Error, Result, Tdb};

const RECORD: usize = 1024;

/// One SPK segment summary.
#[derive(Clone, Debug, PartialEq)]
pub struct SpkSegment {
    pub target: Body,
    pub center: Body,
    /// NAIF frame id (1 = J2000, i.e. ICRF axes for all practical purposes).
    pub frame: i32,
    /// SPK data type (2 Chebyshev, 13 Hermite, 18/19 ESOC, ...).
    pub data_type: i32,
    /// Coverage [s past J2000.0 TDB], exactly as stored.
    pub start_et: f64,
    pub stop_et: f64,
    /// Segment name (up to 40 characters).
    pub name: String,
}

fn tdb_epoch(et: f64) -> Epoch<Tdb> {
    Epoch::new(51_544, 43_200.0 + et)
}

impl SpkSegment {
    pub fn start(&self) -> Epoch<Tdb> {
        tdb_epoch(self.start_et)
    }
    pub fn stop(&self) -> Epoch<Tdb> {
        tdb_epoch(self.stop_et)
    }
    /// Does the segment hold data anywhere in `[t0, t1]`?
    pub fn intersects(&self, t0: Epoch<Tdb>, t1: Epoch<Tdb>) -> bool {
        self.start() <= t1 && t0 <= self.stop()
    }
    /// Does the segment hold data for all of `[t0, t1]`?
    pub fn covers(&self, t0: Epoch<Tdb>, t1: Epoch<Tdb>) -> bool {
        self.start() <= t0 && t1 <= self.stop()
    }
}

/// Segment summaries of the SPK file at `path`, in file order (in SPICE the last segment of a
/// file that covers an epoch wins).
pub fn spk_segments(path: &Path) -> Result<Vec<SpkSegment>> {
    read_summaries(&mut File::open(path)?).map_err(|detail| Error::parse(path.display().to_string(), detail))
}

fn read_summaries(file: &mut (impl Read + Seek)) -> std::result::Result<Vec<SpkSegment>, String> {
    let mut rec = [0u8; RECORD];
    read_record(file, 1, &mut rec)?;
    if !(rec.starts_with(b"DAF/SPK") || rec.starts_with(b"NAIF/DAF")) {
        return Err(format!("not an SPK: id word {:?}", String::from_utf8_lossy(&rec[..8])));
    }
    let word = |rec: &[u8], at: usize| <[u8; 4]>::try_from(&rec[at..at + 4]).unwrap();
    let little = match &rec[88..96] {
        b"LTL-IEEE" => true,
        b"BIG-IEEE" => false,
        // pre-N0052 files do not say: ND is 2 in the right byte order
        _ if i32::from_le_bytes(word(&rec, 8)) == 2 => true,
        _ if i32::from_be_bytes(word(&rec, 8)) == 2 => false,
        other => return Err(format!("unknown binary format {:?}", String::from_utf8_lossy(other))),
    };
    let int = |rec: &[u8], at: usize| {
        if little { i32::from_le_bytes(word(rec, at)) } else { i32::from_be_bytes(word(rec, at)) }
    };
    let real = |rec: &[u8], at: usize| {
        let b = <[u8; 8]>::try_from(&rec[at..at + 8]).unwrap();
        if little { f64::from_le_bytes(b) } else { f64::from_be_bytes(b) }
    };
    let (nd, ni, mut next) = (int(&rec, 8), int(&rec, 12), int(&rec, 76) as i64);
    if (nd, ni) != (2, 6) {
        return Err(format!("not an SPK: ND = {nd}, NI = {ni}"));
    }
    const SUMMARY: usize = 40; // 2 doubles + 6 integers; also the length of a segment name
    let mut segments = Vec::new();
    let mut names = [0u8; RECORD];
    let records = file.seek(SeekFrom::End(0)).map_err(|e| e.to_string())? / RECORD as u64;
    let mut hops = 0;
    while next > 0 {
        hops += 1;
        if hops > records {
            return Err("summary records form a loop".into());
        }
        if next as u64 > records {
            // also keeps the byte offset of a hostile pointer (1e300) from overflowing
            return Err(format!("summary record {next} is beyond the end of the file"));
        }
        read_record(file, next as u64, &mut rec)?;
        read_record(file, next as u64 + 1, &mut names)?;
        let count = real(&rec, 16);
        if !(0.0..=25.0).contains(&count) || count.fract() != 0.0 {
            return Err(format!("summary record {next}: {count} summaries"));
        }
        for i in 0..count as usize {
            let at = 24 + i * SUMMARY;
            segments.push(SpkSegment {
                start_et: real(&rec, at),
                stop_et: real(&rec, at + 8),
                target: Body(int(&rec, at + 16)),
                center: Body(int(&rec, at + 20)),
                frame: int(&rec, at + 24),
                data_type: int(&rec, at + 28),
                name: String::from_utf8_lossy(&names[i * SUMMARY..(i + 1) * SUMMARY]).trim().to_string(),
            });
        }
        next = real(&rec, 0) as i64;
    }
    Ok(segments)
}

/// Read the 1024-byte record number `n` (1-based).
fn read_record(file: &mut (impl Read + Seek), n: u64, rec: &mut [u8; RECORD]) -> std::result::Result<(), String> {
    file.seek(SeekFrom::Start((n - 1) * RECORD as u64))
        .and_then(|_| file.read_exact(rec))
        .map_err(|e| format!("record {n}: {e}"))
}
