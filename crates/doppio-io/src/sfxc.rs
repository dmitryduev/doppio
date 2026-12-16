//! Stream ordinary little-endian SFXC v1 correlation files (`.cor`).
//!
//! An integration can occupy several [blocks](Block), often one per frequency.
//! Match the slice index, source and product explicitly. Keep the order of the
//! baseband bins even for lower sidebands. See `docs/SFXC-OUTPUT.md` for limits,
//! conventions and references to the upstream format.

use std::io::{ErrorKind, Read};

use doppio_core::{Epoch, Error, Result, Utc};

pub use crate::experiment::Sideband;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pol {
    R,
    L,
}

#[derive(Clone, Debug)]
pub struct Header {
    pub experiment: String,
    /// UTC at the start of slice zero (whole seconds in the file).
    pub start: Epoch<Utc>,
    /// Number of intervals. Each spectrum has `channels + 1` complex bins.
    pub channels: usize,
    /// Seconds per integration.
    pub integration: f64,
    /// Indexed by station number. Empty on the older 64/84-byte headers.
    pub stations: Vec<String>,
    /// Indexed by UVW source number. Empty on the older 64/84-byte headers.
    pub sources: Vec<String>,
}

impl Header {
    /// Resolve a case-sensitive station code without assuming VEX or scan order.
    pub fn station(&self, code: &str) -> Result<u8> {
        self.stations
            .iter()
            .position(|s| s == code)
            .and_then(|i| u8::try_from(i).ok())
            .ok_or_else(|| Error::Missing(format!("station {code:?} in SFXC header")))
    }

    fn check_station(&self, station: u8) -> Result<u8> {
        if !self.stations.is_empty() && station as usize >= self.stations.len() {
            return Err(bad("station number exceeds station table"));
        }
        Ok(station)
    }
}

#[derive(Clone, Debug)]
pub struct Block {
    /// Zero-based integration number, possibly repeated or non-contiguous.
    pub slice: u32,
    pub start: Epoch<Utc>,
    pub uvw: Vec<Uvw>,
    pub statistics: Vec<Stats>,
    pub visibilities: Vec<Visibility>,
}

#[derive(Clone, Debug)]
pub struct Uvw {
    pub station: u8,
    /// Unavailable for files without a source table.
    pub source: Option<usize>,
    /// Metres, per station.
    pub metres: [f64; 3],
}

#[derive(Clone, Debug)]
pub struct Stats {
    pub station: u8,
    pub frequency: u8,
    pub sideband: Sideband,
    pub pol: Pol,
    /// Quantizer counts in file order.
    pub levels: [u32; 4],
    pub invalid: u32,
}

#[derive(Clone, Debug)]
pub struct Visibility {
    pub stations: [u8; 2],
    /// SFXC frequency index (0..=31), not an RF frequency.
    pub frequency: u8,
    pub sideband: Sideband,
    pub pol: [Pol; 2],
    /// The SFXC good-sample weight. Long integrations may scale it by a power of two.
    pub weight: u32,
    /// First station times the conjugate of the second, [real, imaginary] per bin.
    pub data: Vec<[f32; 2]>,
}

impl Block {
    /// Find one product. A reversed cross-baseline has its hands swapped and its
    /// spectrum conjugated. Duplicate products in a block are ambiguous.
    pub fn ordered(
        &self,
        stations: [u8; 2],
        frequency: u8,
        sideband: Sideband,
        pol: [Pol; 2],
    ) -> Result<Option<Visibility>> {
        let mut result = None;
        for v in &self.visibilities {
            if v.frequency != frequency || v.sideband != sideband {
                continue;
            }
            let reversed =
                stations[0] != stations[1] && v.stations == [stations[1], stations[0]] && v.pol == [pol[1], pol[0]];
            if !reversed && (v.stations != stations || v.pol != pol) {
                continue;
            }
            if result.is_some() {
                return Err(bad("duplicate baseline product in one block"));
            }
            let mut matched = v.clone();
            if reversed {
                matched.stations = stations;
                matched.pol = pol;
                for z in &mut matched.data {
                    z[1] = -z[1];
                }
            }
            result = Some(matched);
        }
        Ok(result)
    }
}

/// Unweighted, raw spectral agreement. No delay, phase or gain is fitted away.
#[derive(Clone, Copy, Debug)]
pub struct Comparison {
    /// Argument of the complex inner product, trial minus SFXC [rad].
    pub phase: f64,
    /// Magnitude of that inner product divided by both L2 norms, in [0, 1].
    pub coherence: f64,
    /// RMS amplitude of trial divided by RMS amplitude of SFXC.
    pub amplitude_ratio: f64,
    /// RMS complex difference, in the same units as the spectra.
    pub rms: f64,
}

impl Visibility {
    /// Compare all N+1 bins on an already matched time and frequency grid.
    /// Reject zero weight, unequal lengths, non-finite data or undefined phase.
    pub fn compare(&self, trial: &[[f32; 2]]) -> Result<Comparison> {
        if self.weight == 0 || self.data.len() != trial.len() || trial.is_empty() {
            return Err(bad("expected positive weight and nonempty, equal-length spectra"));
        }
        let (mut re, mut im, mut reference_power, mut trial_power, mut residual) = (0., 0., 0., 0., 0.);
        for (a, b) in self.data.iter().zip(trial) {
            let [x, y] = a.map(f64::from);
            let [u, v] = b.map(f64::from);
            re += x * u + y * v;
            im += x * v - y * u;
            reference_power += x * x + y * y;
            trial_power += u * u + v * v;
            residual += (u - x).powi(2) + (v - y).powi(2);
        }
        let dot = re.hypot(im);
        if !residual.is_finite() || dot == 0. {
            return Err(bad("non-finite spectrum or undefined comparison phase"));
        }
        Ok(Comparison {
            phase: im.atan2(re),
            coherence: (dot / (trial_power * reference_power).sqrt()).min(1.),
            amplitude_ratio: (trial_power / reference_power).sqrt(),
            rms: (residual / trial.len() as f64).sqrt(),
        })
    }
}

fn bad(message: &str) -> Error {
    Error::parse("SFXC .cor", message)
}

fn pol(byte: u8) -> Result<Pol> {
    match byte {
        0 => Ok(Pol::R),
        1 => Ok(Pol::L),
        _ => Err(bad("invalid polarization")),
    }
}

fn sideband(byte: u8) -> Result<Sideband> {
    match byte {
        0 => Ok(Sideband::Lower),
        1 => Ok(Sideband::Upper),
        _ => Err(bad("invalid sideband")),
    }
}

// All lengths and sample counts are signed on disk.
fn count(bytes: [u8; 4]) -> Result<u32> {
    u32::try_from(i32::from_le_bytes(bytes)).map_err(|_| bad("negative count or index"))
}

fn read<const N: usize>(input: &mut impl Read) -> Result<[u8; N]> {
    let mut buf = [0; N];
    input.read_exact(&mut buf)?;
    Ok(buf)
}

fn label(bytes: &[u8]) -> Result<String> {
    let name = std::str::from_utf8(bytes).map_err(|_| bad("invalid UTF-8 name"))?.trim_end();
    if name.is_empty() || name.chars().any(char::is_control) {
        return Err(bad("invalid name in header"));
    }
    Ok(name.to_owned())
}

fn names(mut data: &[u8], n: usize) -> Result<Vec<String>> {
    let mut result = Vec::new();
    let mut unique = std::collections::HashSet::new();
    for _ in 0..n {
        let end = data.iter().position(|&b| b == 0).ok_or_else(|| bad("truncated name table"))?;
        let name = label(&data[..end])?;
        if !unique.insert(name.clone()) {
            return Err(bad("duplicate name in header"));
        }
        result.push(name);
        data = &data[end + 1..];
    }
    Ok(result)
}

fn header(input: &mut impl Read) -> Result<Header> {
    let size = count(read(input)?)? as usize;
    if !matches!(size, 64 | 84 | 92..=1_048_576) {
        return Err(bad("unsupported global header size or byte order"));
    }
    let mut bytes = vec![0; size];
    input.read_exact(&mut bytes[4..])?;
    // Every supported layout has at least 64 bytes, the two tables require at least 92.
    let short = |i: usize| i16::from_le_bytes([bytes[i], bytes[i + 1]]);
    let int = |i: usize| i32::from_le_bytes(bytes[i..i + 4].try_into().unwrap());
    if int(52) != 1 {
        return Err(bad("unsupported output format version (expected 1)"));
    }
    let experiment = label(bytes[4..36].split(|&b| b == 0).next().unwrap())?;
    let (year, day, seconds) = (i32::from(short(36)), short(38), int(40));
    if !(1..=9999).contains(&year) || !(1..=366).contains(&day) || !(0..86_400).contains(&seconds) {
        return Err(bad("invalid start date or time"));
    }
    let start = Epoch::from_yday(year, day as u32, seconds.into());
    if start.ymd().0 != year || int(44) <= 0 || int(48) <= 0 {
        return Err(bad("invalid day of year, channel count or integration time"));
    }
    let mut h = Header {
        experiment,
        start,
        channels: int(44) as usize,
        integration: f64::from(int(48)) / 1e6,
        stations: vec![],
        sources: vec![],
    };
    if size >= 92 {
        let field = |i| usize::try_from(short(i)).map_err(|_| bad("negative table count or offset"));
        let (ns, s, nt, t) = (field(84)?, field(86)?, field(88)?, field(90)?);
        if ns > 256 || s < 92 || s > t || t > size {
            return Err(bad("invalid station count or name table offset"));
        }
        h.stations = names(&bytes[s..t], ns)?;
        h.sources = names(&bytes[t..], nt)?;
    }
    Ok(h)
}

/// Reads a single block at a time. Wrap file sources in a [`std::io::BufReader`].
pub struct Reader<R> {
    input: R,
    header: Header,
}

impl<R: Read> Reader<R> {
    pub fn new(mut input: R) -> Result<Self> {
        let header = header(&mut input)?;
        Ok(Self { input, header })
    }

    pub fn header(&self) -> &Header {
        &self.header
    }

    /// `None` only for EOF exactly between blocks. Discard the reader on error.
    pub fn next_block(&mut self) -> Result<Option<Block>> {
        let input = &mut self.input;
        let mut index = [0; 4];
        match input.read_exact(&mut index[..1]) {
            Err(e) if e.kind() == ErrorKind::UnexpectedEof => return Ok(None),
            result => result?,
        }
        input.read_exact(&mut index[1..])?;
        let slice = count(index)?;
        let nvis = count(read(input)?)?;
        let nuvw = count(read(input)?)?;
        let nstats = count(read(input)?)?;
        let h = &self.header;
        // SFXC stores one product per baseline, with one or two hands per station.
        // Bound the decoded payload before allocating and grow only as data arrives.
        if nuvw > 256
            || nstats > 512
            || nvis > 512 * 512
            || u64::from(nvis) * (h.channels as u64 + 1) * 8 > 512 * 1024 * 1024
        {
            return Err(bad("oversized timeslice"));
        }

        let start = h.start.shift(f64::from(slice) * h.integration);
        let mut block = Block { slice, start, uvw: vec![], statistics: vec![], visibilities: vec![] };
        for _ in 0..nuvw {
            let raw = count(read(input)?)?;
            let station = h.check_station(u8::try_from(raw).map_err(|_| bad("invalid station number"))?)?;
            let src = i16::from_le_bytes(read(input)?);
            let _reserved = read::<2>(input)?;
            let source = if h.sources.is_empty() {
                None
            } else if (src as usize) < h.sources.len() {
                Some(src as usize)
            } else {
                return Err(bad("source number exceeds source table"));
            };
            let mut metres = [0.; 3];
            for x in &mut metres {
                *x = f64::from_le_bytes(read(input)?);
                if !x.is_finite() {
                    return Err(bad("non-finite station coordinate"));
                }
            }
            block.uvw.push(Uvw { station, source, metres });
        }
        for _ in 0..nstats {
            let [station, frequency, sb, hand] = read(input)?;
            let station = h.check_station(station)?;
            let mut levels = [0; 4];
            for x in &mut levels {
                *x = count(read(input)?)?;
            }
            block.statistics.push(Stats {
                station,
                frequency,
                sideband: sideband(sb)?,
                pol: pol(hand)?,
                levels,
                invalid: count(read(input)?)?,
            });
        }
        for _ in 0..nvis {
            let weight = count(read(input)?)?;
            let [a, b, flags, _] = read(input)?;
            let stations = [h.check_station(a)?, h.check_station(b)?];
            let mut data = Vec::new();
            for _ in 0..=h.channels {
                let z = [f32::from_le_bytes(read(input)?), f32::from_le_bytes(read(input)?)];
                if !z.iter().all(|x| x.is_finite()) {
                    return Err(bad("non-finite visibility"));
                }
                data.push(z);
            }
            block.visibilities.push(Visibility {
                stations,
                frequency: flags >> 3,
                sideband: sideband((flags >> 2) & 1)?,
                pol: [pol(flags & 1)?, pol((flags >> 1) & 1)?],
                weight,
                data,
            });
        }
        Ok(Some(block))
    }
}
