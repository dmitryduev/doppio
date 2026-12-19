//! VDIF 1.1.1 (IVS, 2014) §§6–10 and MIT Haystack Mark 5 memo 019 §1.
//! Format-specific fields that do not affect decoding are left uninterpreted.

use doppio_core::{Epoch, Error, Result, Utc};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    /// Standard real VDIF (32-byte or legacy 16-byte headers). The epoch field
    /// refers to the first cycle, January 2000 to July 2031.
    Vdif,
    /// The channel count comes from the setup. Supply an MJD within 499 days
    /// of the entire observation to resolve the last three day digits.
    Mark5b { channels: u16, reference_mjd: i32 },
}

/// A real two-bit frame. `time` is the UTC second containing the first sample.
/// `frame` is the zero-based number within that second, separately per thread.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Header {
    pub time: Epoch<Utc>,
    pub frame: u32,
    pub channels: u16,
    pub frame_bytes: u32,
    pub header_bytes: u32,
    pub bits: u8,
    /// Zero for Mark 5B.
    pub thread: u16,
    /// Raw VDIF station code, possibly numeric. Use `to_be_bytes()` for
    /// alphabetical codes. Zero for Mark 5B.
    pub station: u16,
    /// VDIF invalid-data flag or Mark 5B test-vector-generator data.
    pub invalid: bool,
}

fn bad(detail: impl Into<String>) -> Error {
    Error::parse("baseband header", detail)
}

/// Integer encoded as decimal nibbles, most significant digit first.
fn bcd(word: u32) -> Result<u32> {
    let mut value = 0;
    for i in (0..8).rev() {
        let digit = (word >> (i * 4)) & 15;
        if digit > 9 {
            return Err(bad(format!("invalid Mark 5B BCD digit in 0x{word:08x}")));
        }
        value = value * 10 + digit;
    }
    Ok(value)
}

/// Mark 5B time code with CRC attached is divisible by x^16 + x^15 + x^2 + 1.
fn check_crc(a: u32, b: u32) -> bool {
    let mut codeword = (u64::from(a) << 32) | u64::from(b);
    for bit in (16..=63).rev() {
        if codeword & (1 << bit) != 0 {
            codeword ^= 0x18005_u64 << (bit - 16);
        }
    }
    codeword == 0
}

impl Header {
    /// Decode one complete header at byte zero. No payload or following header required.
    pub fn parse(data: &[u8], format: Format) -> Result<Self> {
        if data.len() < 16 {
            return Err(bad("truncated header (need at least 16 bytes)"));
        }
        let word = |i: usize| u32::from_le_bytes(data[i..i + 4].try_into().unwrap());
        let (a, b, c, d) = (word(0), word(4), word(8), word(12));
        match format {
            Format::Vdif => {
                let legacy = a & (1 << 30) != 0;
                let header_bytes = if legacy { 16 } else { 32 };
                if !legacy {
                    if data.len() < 32 {
                        return Err(bad("truncated VDIF header (need 32 bytes)"));
                    }
                    if data[19] == 0xab {
                        return Err(bad("VDIF EDV 0xab uses Mark 5B payload ordering and is unsupported"));
                    }
                }
                let version = c >> 29;
                if version > 1 {
                    return Err(bad(format!("unsupported VDIF version {version}")));
                }
                let frame_bytes = (c & 0xff_ffff) * 8;
                if frame_bytes <= header_bytes {
                    return Err(bad("VDIF frame has no payload"));
                }
                let bits = ((d >> 26) & 31) as u8 + 1;
                if bits != 2 || d >> 31 != 0 {
                    return Err(bad(format!(
                        "expected real 2-bit VDIF, found {} {bits}-bit",
                        if d >> 31 != 0 { "complex" } else { "real" }
                    )));
                }
                let channels = 1u16.checked_shl((c >> 24) & 31).ok_or_else(|| bad("too many VDIF channels"))?;
                if !(4 * (frame_bytes - header_bytes)).is_multiple_of(u32::from(channels)) {
                    return Err(bad("incomplete VDIF sample across channels"));
                }
                let epoch = (b >> 24) & 63;
                let base = Epoch::<Utc>::from_ymd(2000 + (epoch / 2) as i32, 1 + 6 * (epoch % 2), 1, 0.0);
                Ok(Self {
                    // Seconds from the reference count leap seconds even when
                    // the clock has kept the same epoch for several years.
                    time: base.shift(f64::from(a & 0x3fff_ffff)),
                    frame: b & 0xff_ffff,
                    channels,
                    frame_bytes,
                    header_bytes,
                    bits,
                    thread: ((d >> 16) & 1023) as u16,
                    station: d as u16,
                    invalid: a >> 31 != 0,
                })
            }
            Format::Mark5b { channels, reference_mjd } => {
                if !channels.is_power_of_two() || channels > 16 {
                    return Err(bad("Mark 5B requires 1, 2, 4, 8 or 16 two-bit channels"));
                }
                if a != 0xabad_deed {
                    return Err(bad(format!("bad Mark 5B sync word 0x{a:08x}")));
                }
                let clock = bcd(c)?;
                // The fraction is truncated to 0.1 ms. Only the frame number
                // gives the exact instant, especially above 10000 frames/s.
                bcd(d >> 16)?;
                if !check_crc(c, d) {
                    return Err(bad("Mark 5B time code CRC mismatch"));
                }
                let offset = ((clock / 100000) as i32 - reference_mjd.rem_euclid(1000) + 500).rem_euclid(1000) - 500;
                if offset == -500 {
                    return Err(bad("ambiguous Mark 5B day, supply a closer reference MJD"));
                }
                let mjd = reference_mjd.checked_add(offset).ok_or_else(|| bad("Mark 5B day overflow"))?;
                if mjd == i32::MAX || mjd == i32::MIN {
                    return Err(bad("Mark 5B day outside UTC conversion range"));
                }
                let time = Epoch::<Utc>::new(mjd, f64::from(clock % 100000));
                if time.day() != mjd || time.sec() >= 86401.0 {
                    return Err(bad("Mark 5B second outside UTC day"));
                }
                Ok(Self {
                    time,
                    frame: b & 0x7fff,
                    channels,
                    frame_bytes: 10016,
                    header_bytes: 16,
                    bits: 2,
                    thread: 0,
                    station: 0,
                    invalid: b & 0x8000 != 0,
                })
            }
        }
    }

    /// Number of samples of a single channel carried in this frame.
    pub fn samples_per_frame(&self) -> u32 {
        (self.frame_bytes - self.header_bytes) * 4 / u32::from(self.channels)
    }
}
