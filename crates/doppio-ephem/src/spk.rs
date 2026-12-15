//! SPK files: segment summaries and state evaluation.

use std::ops::Range;
use std::path::Path;

use doppio_core::constants::ARCSEC;
use doppio_core::{Body, Epoch, Error, Mat3, Result, State, Tdb};

use crate::daf::Daf;
use crate::eval::{self, Et};

/// NAIF frame ids accepted by the reader.
const FRAME_J2000: i32 = 1;
const FRAME_ECLIPJ2000: i32 = 17;
/// Obliquity of the SPICE `ECLIPJ2000` frame (IAU 1976 mean obliquity at J2000) (rad).
const ECLIPJ2000_OBLIQUITY: f64 = 84_381.448 * ARCSEC;
/// `ITRF93`, the terrestrial frame of the DSN station kernels (NAIF Frames Required Reading,
/// "Frame Identifiers Reserved for Earth Fixed Frames").
pub const FRAME_ITRF93: i32 = 13_000;
/// `EARTH_FIXED`, the alias under which station kernels are also written (NAIF's `earthstns_fx`,
/// ESA's ESTRACK kernels): a frame kernel of the kernel set ties it to `ITRF93` or `IAU_EARTH`.
pub const FRAME_EARTH_FIXED: i32 = 10_081;

/// Summary of one SPK segment (one trajectory arc of `target` relative to `center`).
#[derive(Clone, Debug, PartialEq)]
pub struct Segment {
    pub target: Body,
    pub center: Body,
    /// NAIF frame id of the stored states (1 = J2000, treated as ICRF; 17 = ECLIPJ2000; an
    /// Earth-fixed frame for ground stations, see [`Spk::station_state`]).
    pub frame: i32,
    /// SPK data type (1, 2, 3, 8, 9, 12, 13, 18, 19, 21 can be evaluated).
    pub data_type: i32,
    /// Coverage [TDB seconds past J2000.0].
    pub start: f64,
    pub stop: f64,
    /// Segment name from the DAF name record.
    pub name: String,
    /// The segment's doubles inside `Spk::data`.
    range: Range<usize>,
}

impl Segment {
    /// Coverage as TDB epochs.
    pub fn coverage(&self) -> (Epoch<Tdb>, Epoch<Tdb>) {
        (epoch_from_et(self.start), epoch_from_et(self.stop))
    }
}

/// TDB epoch of an SPK time tag (TDB seconds past J2000.0; exact for tags on a 2^-20 s grid).
pub fn epoch_from_et(et: f64) -> Epoch<Tdb> {
    Epoch::new(51_544, 43_200.0 + et)
}

/// An SPK file held in memory.
// ponytail: the whole file is decoded into RAM (fine up to a few 100 MB: DE440, ESA orbit files,
// trimmed satellite kernels); switch `data` to a memory map if GB-size kernels (mar099, jup365) are needed.
pub struct Spk {
    name: String,
    data: Vec<f64>,
    segments: Vec<Segment>,
}

impl Spk {
    /// Read an SPK file (either byte order, including pre-N0052 `NAIF/DAF` files).
    pub fn open(path: impl AsRef<Path>) -> Result<Spk> {
        let path = path.as_ref();
        let bytes = std::fs::read(path).map_err(|e| Error::Other(format!("cannot read {}: {e}", path.display())))?;
        Spk::from_bytes(&path.display().to_string(), &bytes)
    }

    /// Parse an SPK file image; `name` identifies it in error messages.
    pub fn from_bytes(name: &str, bytes: &[u8]) -> Result<Spk> {
        let daf = Daf::parse(name, bytes)?;
        let segments = daf
            .summaries
            .into_iter()
            .map(|s| Segment {
                target: Body(s.ints[0]),
                center: Body(s.ints[1]),
                frame: s.ints[2],
                data_type: s.ints[3],
                start: s.start,
                stop: s.stop,
                name: s.name,
                range: s.ints[4] as usize - 1..s.ints[5] as usize,
            })
            .collect();
        Ok(Spk { name: name.to_string(), data: daf.data, segments })
    }

    /// The path or label this file was loaded under.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// All segments in file order.
    pub fn segments(&self) -> &[Segment] {
        &self.segments
    }

    /// Keep only the segments accepted by `keep` (e.g. the planet-centre segments of a satellite
    /// kernel that also carries a copy of some planetary ephemeris).
    pub fn retain(&mut self, keep: impl FnMut(&Segment) -> bool) {
        self.segments.retain(keep);
    }

    /// The segment in force for `target` at `tdb`: the last one in file order whose coverage
    /// contains the epoch (SPICE precedence).
    // ponytail: linear scan (<= 2 us for the 1814-segment ESOC type-18 files, nothing for the
    // usual 1-20 segments); build a per-target interval index if it ever shows up in a profile.
    pub fn find(&self, target: Body, tdb: Epoch<Tdb>) -> Option<&Segment> {
        let (whole, frac) = tdb.j2000_split();
        let et = whole + frac;
        self.segments.iter().rev().find(|s| s.target == target && s.start <= et && et <= s.stop)
    }

    /// Geometric state [m, m/s] of `target` relative to the centre of its governing segment, in
    /// ICRF/J2000 axes, at `tdb`; `None` if no segment of this file covers the epoch.
    /// Interpolation arguments are formed from the two-part epoch (no 6e-8 s quantisation).
    pub fn state(&self, target: Body, tdb: Epoch<Tdb>) -> Result<Option<(Body, State)>> {
        let Some(seg) = self.find(target, tdb) else { return Ok(None) };
        let State { pos, vel } = self.state_in_frame(seg, tdb)?;
        let state = match seg.frame {
            FRAME_J2000 => State { pos, vel },
            FRAME_ECLIPJ2000 => {
                let m = Mat3::rot_x(-ECLIPJ2000_OBLIQUITY);
                State { pos: m * pos, vel: m * vel }
            }
            other => {
                return Err(Error::Other(format!(
                    "{}: segment '{}' ({} wrt {}) is in NAIF frame {other}; only J2000 (1) and ECLIPJ2000 (17) are supported",
                    self.name, seg.name, seg.target, seg.center
                )));
            }
        };
        Ok(Some((seg.center, state)))
    }

    /// State [m, m/s] of a segment of this file at `tdb`, in the segment's OWN frame and relative
    /// to its centre: what a caller that knows the frame needs where [`Spk::state`] refuses it
    /// (a ground station in an Earth-fixed frame, [`FRAME_ITRF93`] or [`FRAME_EARTH_FIXED`]).
    fn state_in_frame(&self, seg: &Segment, tdb: Epoch<Tdb>) -> Result<State> {
        let s = self.raw(seg, tdb)?;
        let km = |a: usize| doppio_core::Vec3::new(s[a], s[a + 1], s[a + 2]) * 1e3;
        Ok(State { pos: km(0), vel: km(3) })
    }

    /// Evaluate a PINPOINT station segment in its own terrestrial frame [m, m/s]. The DSN and
    /// ESTRACK files use degree-one type 8 with two states. Checking the endpoints alone would
    /// silently accept a curved path through additional intermediate states.
    pub fn station_state(&self, seg: &Segment, tdb: Epoch<Tdb>) -> Result<State> {
        let bad = |why: &str| Error::parse(&self.name, format!("station segment '{}': {why}", seg.name));
        if !self.segments.iter().any(|s| std::ptr::eq(s, seg)) {
            return Err(bad("expected a segment from this file"));
        }
        let record = &self.data[seg.range.clone()];
        if seg.data_type != 8 || record.len() != 16 || record[14..] != [1.0, 2.0] {
            return Err(bad("expected two linear PINPOINT states (SPK type 8, degree 1)"));
        }
        if !seg.start.is_finite()
            || !seg.stop.is_finite()
            || seg.start >= seg.stop
            || !record.iter().all(|x| x.is_finite())
            || record[13] <= 0.0
            || seg.start < record[12]
            || seg.stop > record[12] + record[13]
        {
            return Err(bad("invalid coverage or non-finite station data"));
        }
        let (start, stop) = seg.coverage();
        if tdb < start || tdb > stop {
            return Err(bad("epoch outside station coverage"));
        }
        self.state_in_frame(seg, tdb)
    }

    /// Raw record `[x, y, z, vx, vy, vz]` of a segment of this file, in file units (km, km/s for
    /// trajectories) and in the segment's frame.
    pub(crate) fn raw(&self, seg: &Segment, tdb: Epoch<Tdb>) -> Result<[f64; 6]> {
        let (whole, frac) = tdb.j2000_split();
        let et = Et { whole, frac };
        let d = &self.data[seg.range.clone()];
        let out = match seg.data_type {
            1 => eval::difference_lines(d, et, false),
            2 => eval::chebyshev(d, et, false),
            3 => eval::chebyshev(d, et, true),
            8 => eval::equal_step(d, et, false),
            9 => eval::unequal_step(d, et, false),
            12 => eval::equal_step(d, et, true),
            13 => eval::unequal_step(d, et, true),
            18 => eval::esoc18(d, et),
            19 => eval::esoc19(d, et),
            21 => eval::difference_lines(d, et, true),
            t => Err(Error::Other(format!("SPK data type {t} is not supported"))),
        };
        out.map_err(|e| {
            Error::Other(format!("{}: segment '{}' ({} wrt {}): {e}", self.name, seg.name, seg.target, seg.center))
        })
    }
}
