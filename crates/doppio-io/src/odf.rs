//! DSN Orbit Data File (ODF, TRK-2-18 / 820-013 Change 3): Doppler observables and ramp groups.
//!
//! The file is a sequence of 36-byte big-endian records (nine 32-bit words), padded with zero
//! records to a multiple of 8064 bytes. A group is one header record
//! `[int32 primary key, uint32 secondary key, uint32 record length, uint32 start packet]` (words 5-9
//! zero) followed by its data records: 101 file label, 107 identifier, 109 orbit data,
//! 2030 ramps (secondary key = station), 2040 clock offsets, 105 data summary, -1 end of file.
//!
//! Time tags are integer seconds past 1950-01-01T00:00:00 UTC counted in 86400-s days (leap seconds
//! are not counted), plus a fraction: they map exactly onto a UTC calendar label. A Doppler time tag
//! is the **mid-point** of the count interval, in station (receive) UTC.
//!
//! Orbit-data record (TRK-2-18 Table 3-3b): `u32 t`, `[10 bit ms | 22 bit downlink delay ns]`,
//! `i32 obs`, `i32 obs 1e-9`, then a 96-bit string `[3 format | 7 rx station | 7 tx station |
//! 2 network | 6 data type | 2 dl band | 2 ul band | 2 exciter band | 1 validity | 7 channel |
//! 10 spacecraft | 1 flag | 46 reference frequency mHz]` and a 64-bit string
//! `[20 | 22 compression time 0.01 s | 22 uplink delay ns]`.
//! Ramp record (Table 3-4b): `u32 start s, u32 start ns, i32 rate, i32 rate 1e-9,
//! [22 bit GHz | 10 bit station], u32 Hz, u32 1e-9 Hz, u32 end s, u32 end ns`.

use doppio_core::constants::DAY;
use doppio_core::{Epoch, Error, Ramp, RampSegment, Result, Utc};

const RECORD: usize = 36;
/// MJD of the ODF time origin 1950-01-01.
const MJD_1950: i32 = 33_282;

const KEY_LABEL: i32 = 101;
const KEY_ORBIT_DATA: i32 = 109;
const KEY_RAMP: i32 = 2030;
const KEY_EOF: i32 = -1;

/// One-way Doppler [Hz] (TRK-2-18 data type id).
pub const ONE_WAY: u8 = 11;
/// Two-way Doppler [Hz].
pub const TWO_WAY: u8 = 12;
/// Three-way Doppler [Hz].
pub const THREE_WAY: u8 = 13;
/// Band ids of TRK-2-18 (0 = Ku / not applicable).
pub const BAND_S: u8 = 1;
pub const BAND_X: u8 = 2;
pub const BAND_KA: u8 = 3;

/// File label group.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct OdfLabel {
    /// e.g. `"TDDS"`.
    pub system_id: String,
    /// e.g. `"AMMOS"`.
    pub program_id: String,
    /// DSN spacecraft number (41 = Mars Express, 74 = MRO).
    pub spacecraft_id: u32,
    /// File creation date `YYMMDD` (years since 1900 when > 991231) and time `hhmmss`, as stored.
    pub creation_date: u32,
    pub creation_time: u32,
}

/// Doppler records (data types 11, 12, 13) of the orbit-data group, struct-of-arrays in file order.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct OdfDoppler {
    /// Time tag: mid-point of the count interval, receiving-station UTC.
    pub time: Vec<Epoch<Utc>>,
    /// Doppler observable [Hz]: `ratio * reference_frequency - received sky frequency` averaged over
    /// the count interval (see [`OdfDoppler::sky_frequency`]).
    pub observable: Vec<f64>,
    /// Count (compression) time [s].
    pub count_time: Vec<f64>,
    /// Reference frequency [Hz] (1-way: transponder frequency at S-band level; ramped 2/3-way:
    /// a constant reference at uplink sky level).
    pub ref_freq: Vec<f64>,
    /// [`ONE_WAY`], [`TWO_WAY`] or [`THREE_WAY`].
    pub data_type: Vec<u8>,
    /// Receiving and transmitting DSN station numbers (transmitter 0 for 1-way).
    pub rx_station: Vec<u8>,
    pub tx_station: Vec<u8>,
    /// Network of the transmitting station (0 = DSN, 1 = other, 2 = OTS, 3 = NSP).
    pub network: Vec<u8>,
    /// Downlink, uplink and exciter band ids ([`BAND_S`], [`BAND_X`], [`BAND_KA`]).
    pub downlink_band: Vec<u8>,
    pub uplink_band: Vec<u8>,
    pub exciter_band: Vec<u8>,
    /// Data validity (the file stores 0 = good).
    pub valid: Vec<bool>,
    /// Receiving-station downlink delay and transmitting-station uplink delay [s].
    pub downlink_delay: Vec<f64>,
    pub uplink_delay: Vec<f64>,
}

impl OdfDoppler {
    pub fn len(&self) -> usize {
        self.time.len()
    }
    pub fn is_empty(&self) -> bool {
        self.time.is_empty()
    }

    /// Received sky frequency [Hz] averaged over the count interval of record `i`:
    /// `f_sky = ratio * ref_freq - observable`, with `ratio` the transponder turnaround ratio for
    /// 2/3-way (S/S 240/221, S/X 880/221, X/S 240/749, X/X 880/749) or the band multiplier K of
    /// TRK-2-18 Appendix A for 1-way (S 1, X 11/3).
    ///
    /// Verified for X/X two-way against the MaRS level-2 product of the same pass (3e-6 Hz); the
    /// other combinations follow the same document but have not been checked against independent
    /// data. Ka-band and other band pairs are refused.
    pub fn sky_frequency(&self, i: usize) -> Result<f64> {
        let (up, down) = (self.uplink_band[i], self.downlink_band[i]);
        let ratio = match (self.data_type[i], up, down) {
            (ONE_WAY, _, BAND_S) => 1.0,
            (ONE_WAY, _, BAND_X) => 11.0 / 3.0,
            (TWO_WAY | THREE_WAY, BAND_S, BAND_S) => 240.0 / 221.0,
            (TWO_WAY | THREE_WAY, BAND_S, BAND_X) => 880.0 / 221.0,
            (TWO_WAY | THREE_WAY, BAND_X, BAND_S) => 240.0 / 749.0,
            (TWO_WAY | THREE_WAY, BAND_X, BAND_X) => 880.0 / 749.0,
            (kind, up, down) => {
                return Err(Error::Other(format!(
                    "ODF sky frequency: unsupported data type {kind} with bands up {up} / down {down}"
                )));
            }
        };
        Ok(ratio * self.ref_freq[i] - self.observable[i])
    }
}

/// A ramp group: the exciter frequency history of one station. The group does not say whether the
/// transmitter was radiating: in the GR035 file DSS-63 is "parked" at the start frequency of its
/// acquisition sweep for 2.6 h while New Norcia holds the uplink.
#[derive(Clone, Debug, PartialEq)]
pub struct OdfRampGroup {
    /// DSN station number (secondary key of the group).
    pub station: u32,
    /// Segments in file order, station UTC, frequency at sky level [Hz] and rate [Hz/s].
    pub segments: Vec<RampSegment>,
}

impl OdfRampGroup {
    /// The group as a [`Ramp`] (errors if the segments are unordered or overlap). Zero-length
    /// records are left out: the DSN closes a pass with a ramp whose end time equals its start
    /// time, which says what the frequency was but not for how long.
    pub fn ramp(&self) -> Result<Ramp> {
        Ramp::new(self.segments.iter().copied().filter(|s| s.start < s.end).collect())
    }
}

/// A decoded ODF.
// ponytail: Doppler and ramps only. Range (37), angles, VLBI types, the clock-offset (2040) and
// summary (105) groups are counted in `other_data` / `other_groups`; decode them when ranging or
// DSN angles become observables of the pipeline (TRK-2-18 Tables 3-3b, 3-5b, 3-7b).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Odf {
    pub label: OdfLabel,
    pub doppler: OdfDoppler,
    pub ramps: Vec<OdfRampGroup>,
    /// Orbit-data records that are not Doppler (range, angles, VLBI): `(data type id, count)`,
    /// ascending. They are counted, not decoded.
    pub other_data: Vec<(u8, usize)>,
    /// Data records of groups that are not decoded (identifier, clock offsets, summary):
    /// `(primary key, count)` in file order.
    pub other_groups: Vec<(i32, usize)>,
}

fn word(r: &[u8], i: usize) -> u32 {
    u32::from_be_bytes(r[4 * i..4 * i + 4].try_into().unwrap())
}

/// Seconds past 1950 (integer part) plus a fraction of a second -> UTC label.
fn epoch(seconds: u32, fraction: f64) -> Epoch<Utc> {
    let day = (seconds / DAY as u32) as i32;
    Epoch::new(MJD_1950 + day, (seconds % DAY as u32) as f64 + fraction)
}

impl Odf {
    /// Decode an ODF. The file must start with a file-label group and end with an end-of-file group;
    /// anything else (wrong length, unknown record where a header is due, truncation) is an error.
    pub fn parse(bytes: &[u8]) -> Result<Odf> {
        let bad = |detail: String| Error::parse("ODF", detail);
        if bytes.is_empty() || !bytes.len().is_multiple_of(RECORD) {
            return Err(bad(format!("length {} is not a positive multiple of {RECORD} bytes", bytes.len())));
        }
        let mut odf = Odf::default();
        let mut other_data = std::collections::BTreeMap::<u8, usize>::new();
        // primary key and secondary key of the group being read
        let mut group: Option<(i32, u32)> = None;
        let mut ended = false;
        for (n, r) in bytes.chunks_exact(RECORD).enumerate() {
            // TRK-2-18 3.1 (8): words 5 and 6 are zero in a group header and never in a data record
            if word(r, 4) == 0 && word(r, 5) == 0 {
                let key = word(r, 0) as i32;
                if n == 0 && key != KEY_LABEL {
                    return Err(bad(format!("first record has key {key}, not a file label ({KEY_LABEL})")));
                }
                if key == KEY_EOF {
                    ended = true;
                    break;
                }
                match key {
                    0 => return Err(bad(format!("record {n}: empty record before the end-of-file group"))),
                    KEY_ORBIT_DATA => {}
                    KEY_RAMP => odf.ramps.push(OdfRampGroup { station: word(r, 1), segments: Vec::new() }),
                    _ => odf.other_groups.push((key, 0)),
                }
                group = Some((key, word(r, 1)));
                continue;
            }
            match group {
                None => return Err(bad("data record before the first group header".into())),
                Some((KEY_LABEL, _)) => {
                    let text = |a: usize| String::from_utf8_lossy(&r[a..a + 8]).trim().to_string();
                    odf.label = OdfLabel {
                        system_id: text(0),
                        program_id: text(8),
                        spacecraft_id: word(r, 4),
                        creation_date: word(r, 5),
                        creation_time: word(r, 6),
                    };
                    odf.other_groups.last_mut().unwrap().1 += 1;
                }
                Some((KEY_ORBIT_DATA, _)) => {
                    let (w2, w5, w6, w7) = (word(r, 1), word(r, 4), word(r, 5), word(r, 6));
                    let (w8, w9) = (word(r, 7), word(r, 8));
                    let data_type = ((w5 >> 7) & 0x3f) as u8;
                    if !matches!(data_type, ONE_WAY | TWO_WAY | THREE_WAY) {
                        *other_data.entry(data_type).or_default() += 1;
                        continue;
                    }
                    let d = &mut odf.doppler;
                    d.time.push(epoch(word(r, 0), (w2 >> 22) as f64 / 1000.0));
                    d.downlink_delay.push((w2 & 0x3f_ffff) as f64 * 1e-9);
                    d.observable.push(word(r, 2) as i32 as f64 + word(r, 3) as i32 as f64 * 1e-9);
                    d.rx_station.push(((w5 >> 22) & 0x7f) as u8);
                    d.tx_station.push(((w5 >> 15) & 0x7f) as u8);
                    d.network.push(((w5 >> 13) & 0x3) as u8);
                    d.data_type.push(data_type);
                    d.downlink_band.push(((w5 >> 5) & 0x3) as u8);
                    d.uplink_band.push(((w5 >> 3) & 0x3) as u8);
                    d.exciter_band.push(((w5 >> 1) & 0x3) as u8);
                    d.valid.push(w5 & 1 == 0);
                    // words 6-7: 7 + 10 + 1 bits of other items, then the 46-bit reference frequency
                    // [mHz] = low 14 bits of word 6 and all of word 7
                    let millihertz = (((w6 & 0x3fff) as u64) << 32) | w7 as u64;
                    d.ref_freq.push(millihertz as f64 / 1000.0);
                    // word 8: 20 bits item 20, then the top 12 of the 22-bit compression time;
                    // word 9: its low 10 bits, then 22 bits uplink delay
                    let compression = ((w8 & 0xfff) << 10) | (w9 >> 22);
                    d.count_time.push(compression as f64 / 100.0);
                    d.uplink_delay.push((w9 & 0x3f_ffff) as f64 * 1e-9);
                }
                Some((KEY_RAMP, _)) => {
                    let (start_ns, end_ns) = (word(r, 1), word(r, 8));
                    if start_ns >= 1_000_000_000 || end_ns >= 1_000_000_000 {
                        return Err(bad(format!("record {n}: ramp time fraction out of range")));
                    }
                    let segment = RampSegment {
                        start: epoch(word(r, 0), start_ns as f64 * 1e-9),
                        end: epoch(word(r, 7), end_ns as f64 * 1e-9),
                        // whole hertz are exact in f64; add the sub-hertz part last
                        f0: ((word(r, 4) >> 10) as f64 * 1e9 + word(r, 5) as f64) + word(r, 6) as f64 * 1e-9,
                        rate: word(r, 2) as i32 as f64 + word(r, 3) as i32 as f64 * 1e-9,
                    };
                    odf.ramps.last_mut().unwrap().segments.push(segment);
                }
                Some(_) => odf.other_groups.last_mut().unwrap().1 += 1,
            }
        }
        if !ended {
            return Err(bad("no end-of-file group: file truncated".into()));
        }
        if group.is_none() {
            return Err(bad("empty file".into()));
        }
        odf.other_data = other_data.into_iter().collect();
        Ok(odf)
    }

    /// The ramp group of DSN station `station` as a [`Ramp`].
    pub fn ramp(&self, station: u32) -> Result<Ramp> {
        let group = self.ramps.iter().find(|g| g.station == station);
        group.ok_or_else(|| Error::Missing(format!("ODF ramp group of station {station}")))?.ramp()
    }
}
