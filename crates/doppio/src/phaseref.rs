//! Phase referencing (`doppio phaseref`): a file with a calibrator, a target and a check source,
//! as a correlator wrote it, to visibilities of the target and the check source that are calibrated
//! with the calibrator, ready for [`crate::image`].
//!
//! 1. The calibrator is fringe-fitted scan by scan and band by band
//!    ([`doppio_fringe::antenna`]): phase, delay and rate of every station against a reference
//!    station. The calibrator is taken to be a point at its phase center, the coordinates the
//!    correlator used for it. A station that no detected baseline ties to the reference has no
//!    solution in that scan.
//! 2. The solutions of a station are connected in phase from scan to scan with their rates
//!    ([`doppio_fringe::transfer`]). A gap whose number of turns is not unique, or whose phase is
//!    not where the rates put it, is refused and counted.
//! 3. Every visibility of the other sources is turned back by the phases of its two stations,
//!    interpolated to its time and evaluated at the frequency of each of its channels, then the
//!    channels of a band are averaged. Visibilities outside the calibrator scans, in a refused gap
//!    or of a station without solutions are left out and counted. The target is never
//!    calibrated on itself, and amplitudes are left as they are.
//!
//! What comes out is relative to the calibrator: the offset of the target from its own phase
//! center, given that the calibrator is where it was assumed to be ([`VisInfo::calibrator`]).
//! Station errors that are the same toward both sources (clocks) are gone; those that are not (the
//! atmosphere, through the difference in elevation) are still in the phases, and in no error bar.
//! The check source is there to show them: it is calibrated like the target, and how far it lands
//! from its phase center, in units of its own error, is what the target's error is worth.
//!
//! Each band is solved on its own, in one hand, unless [`Options::combine`] asks for more: phase
//! and delay offsets between bands and hands then need no calibration first, at the price of a
//! fringe fit that has only the sensitivity of one band in one hand. A calibrator too weak for
//! that is fitted in all bands, or both hands, or both, at once: one phase at one frequency, one
//! delay across everything and one rate for a station. Before that
//!
//! * the feeds are turned back ([`crate::feed`]): RR and LL turn in opposite directions with the
//!   feed angle of each station, by mount, and differently on every source;
//! * the bands and hands are aligned on a bright source ([`crate::align`]): a scan on it in
//!   which a station is solved in every band and hand, each on its own, gives what the
//!   electronics of the station add to each. That is taken to be the same on every source, to
//!   go linearly from one such scan to the next, and to stay as it was before the first and after
//!   the last.
//!
//! What all bands and hands then share is what one fit finds. Not shared, and left in: the
//! curvature of the ionosphere's phase across the bands ([`crate::align::dispersive_residual`]:
//! 0.002 deg per TEC unit over 128 MHz at 8.4 GHz, 0.011 at 5 GHz) and its Faraday rotation
//! (the two hands apart by 0.02 and 0.05 deg per TEC unit in a field of 0.4 gauss).

use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};
use std::fs::File;
use std::path::Path;

use doppio_core::{Epoch, Error, Result, Utc};
use doppio_fringe::antenna::{self, Outcome, SolveOptions, Why};
use doppio_fringe::fit::DETECTION_LIMIT;
use doppio_fringe::transfer::{self, Link, Point, Refused, Series, Unseen};
use doppio_fringe::whole::{FEWEST, PairTarget, Whole};
use doppio_image::synth::{Array, Nodded, Nodding, Pointing, StationErrors};
use doppio_image::{Complex, ImageOptions, VisSet};
use doppio_io::idi::{Antenna, Band, Idi, Source, Visibilities};

use crate::align::{self, Alignment, Coherence, Group, Residual};
use crate::feed::{self, Feed, Hand, Kind, Mount, Sky};
use crate::linear::{self, Feeds};
use doppio_io::uvfits::{Standing, Uvfits, equinox_of, is_uvfits};
use rayon::prelude::*;
use serde_json::{Value, json};

use crate::fringe::InputFile;
use crate::idi::input_file;
use crate::image::{
    NO_FRAME, Polarization, VisInfo, bands_of, calibrator_json, combine, conjugate, direction, median_positive,
    products, sidereal_time,
};

pub use crate::align::Combine;
pub use doppio_fringe::transfer::ConnectOptions;
pub use doppio_fringe::whole::{Needed, Stiffness};

/// What to calibrate, and how.
#[derive(Clone, Debug)]
pub struct Options {
    pub calibrator: String,
    pub target: String,
    pub check: Option<String>,
    /// Where the check source is known to be, right ascension and declination [rad] in the frame of
    /// the file, which has to be J2000 where it says; `None`: at the coordinates of the file. What
    /// the check source says of the errors is counted from here.
    pub check_position: Option<(f64, f64)>,
    /// Name of the reference station; `None`: the one in the most calibrator visibilities.
    pub reference: Option<String>,
    /// Solution interval [s]: a calibrator scan longer than this is fitted in equal parts no
    /// longer than it. `None`: one solution per scan.
    pub solint: Option<f64>,
    /// What to read; `None`: Stokes I where the file has it, else its first parallel hand alone
    /// (see [`Data::notes`]). `I` of a file with two hands is their mean before the fit.
    pub polarization: Option<Polarization>,
    /// Bands (IFs) to read, counted from 0; empty: all.
    pub bands: Vec<usize>,
    /// Seconds without data that end a scan; `None`: three integrations, 5 s or more. A change of
    /// source always ends one.
    pub scan_gap: Option<f64>,
    /// The channels of each band that are averaged for the target, first and one past the last,
    /// counted from 0 as the file stores them; `None`: all. For a narrow line (a spacecraft
    /// carrier): the channels it is in.
    pub target_channels: Option<(usize, usize)>,
    /// Detection limit of the fringe search ([`SolveOptions::limit`]).
    pub limit: f64,
    pub connect: ConnectOptions,
    /// What is fitted together: nothing (every band on its own, in one hand), the two hands of
    /// each band, all bands of one hand, or everything.
    pub combine: Combine,
    /// The source the bands and hands are aligned on, where any are fitted together; `None`: the
    /// source of the file, other than the target and the check source, that aligns the most
    /// stations (with the smallest errors among those that align as many).
    pub align: Option<String>,
    /// Whether the rotation of the feeds is taken out ([`crate::feed`]); `None`: where anything
    /// is fitted together (hands cannot be without). Left in, one hand carries it from the
    /// calibrator to the target, wrong by how much the feed angles differ between the two: little
    /// for sources that are close, unless they pass near the zenith of a station (a warning
    /// says when).
    pub feed_rotation: Option<bool>,
    /// Mounts of stations by name, in place of what the file says.
    pub mounts: Vec<(String, Mount)>,
    /// The kind of the feeds of stations by name, in place of what the file and its cross hands
    /// say ([`crate::linear`]). Linear feeds take the hands fitted together (`combine`).
    pub feeds: Vec<(String, Kind)>,
    /// The target is a circularly polarized tone of this hand (a spacecraft carrier): linear
    /// feeds have it in all four products, and the phase between X and Y of every linear
    /// station is followed on it ([`crate::xy`]), and on every other source with its line. What
    /// the tone has beyond the scans of sources that are not polarized is taken out per station
    /// ([`crate::linear::ToneLevel`]). `None`: the target says nothing of the feeds.
    pub target_circular: Option<Hand>,
    /// Another file of the same run that has the tone of the target, where it is not in the
    /// bands that are calibrated (a zoom band about a carrier): its four products are read for
    /// the phases between X and Y and for nothing else, on every source that has the tone.
    pub tone_file: Option<std::path::PathBuf>,
    /// Whether the scans of the calibrator that are not detected product by product are
    /// searched with all products together for the phase between X and Y of linear feeds (on
    /// by default). A calibrator that is detected product by product is a bright source.
    pub xy_calibrator: bool,
}

impl Options {
    pub fn new(calibrator: &str, target: &str) -> Options {
        Options {
            calibrator: calibrator.into(),
            target: target.into(),
            check: None,
            check_position: None,
            reference: None,
            solint: None,
            polarization: None,
            bands: Vec::new(),
            scan_gap: None,
            target_channels: None,
            limit: DETECTION_LIMIT,
            connect: ConnectOptions::default(),
            combine: Combine::None,
            align: None,
            feed_rotation: None,
            mounts: Vec::new(),
            feeds: Vec::new(),
            target_circular: None,
            tone_file: None,
            xy_calibrator: true,
        }
    }
}

/// The visibilities of a file with their channels: every source that was asked for.
#[derive(Clone, Debug)]
pub struct Data {
    /// `"UVFITS"` or `"FITS-IDI"`.
    pub format: &'static str,
    pub input: InputFile,
    /// Antenna numbers and names.
    pub antennas: Vec<(i32, String)>,
    pub sources: Vec<Source>,
    /// The bands that were read, and their numbers in the file.
    pub bands: Vec<Band>,
    pub band_numbers: Vec<usize>,
    pub n_chan: usize,
    pub polarization: Polarization,
    /// The Stokes codes of the hands that `vis` holds apart: one (1 for Stokes I or a mean of
    /// two), or RR and LL (-1, -2) where they are to be fitted together.
    pub hands: Vec<i32>,
    /// Whether the file has both RR and LL.
    pub parallel_hands: bool,
    /// The antenna table of a FITS-IDI file: coordinates and mounts. Empty for UVFITS.
    pub geometry: Vec<Antenna>,
    /// The kind of the feeds of the antennas (by number) of which the file says it: by its
    /// `POLTYA` column, or linear for all where its products are XX to YX.
    pub feeds: Vec<(i32, Kind)>,
    /// MJD of the day the times count from.
    pub day0: i32,
    /// Per row (a baseline at a time): seconds since 0 h of `day0`, antenna numbers, source id,
    /// baseline projection [s] of station 1 minus station 2 (as a FITS-IDI file has it; the
    /// negative of what a UVFITS file has), integration time [s].
    pub time: Vec<f64>,
    pub baseline: Vec<(i32, i32)>,
    pub source: Vec<i32>,
    pub uvw: Vec<[f64; 3]>,
    pub inttim: Vec<f32>,
    /// Row-major `rows x hands x bands x channels`, channels as stored; a weight of 0 is a flagged
    /// channel. Where two hands are held apart they are the parallel products of the file: RR and
    /// LL, or XX and YY, which [`calibrate`] makes into RR and LL ([`crate::linear`]).
    pub vis: Vec<Complex<f32>>,
    pub weight: Vec<f32>,
    /// The cross hands RL and LR (or XY and YX) of a file that has them, where the parallel hands
    /// are held apart: row-major `rows x 2 x bands x channels`; empty otherwise. They say
    /// whether the feeds are circular ([`CROSS_LIMIT`]), and linear feeds are made into circular
    /// hands with them.
    pub cross: Vec<Complex<f32>>,
    pub cross_weight: Vec<f32>,
    /// What the reader chose where nothing was asked for, and what it cannot vouch for.
    pub notes: Vec<String>,
    pub warnings: Vec<String>,
}

fn find<'a>(sources: &'a [Source], name: &str, format: &str, path: &Path) -> Result<&'a Source> {
    let mut named = sources.iter().filter(|s| s.name.eq_ignore_ascii_case(name));
    let found = named.next().ok_or_else(|| {
        let known: Vec<&str> = sources.iter().map(|s| s.name.as_str()).collect();
        Error::Missing(format!("{format} source {name}: {} has {}", path.display(), known.join(", ")))
    })?;
    if let Some(other) = named.find(|s| s.id != found.id) {
        let detail =
            format!("two sources are named {name} (numbers {} and {}): which one is not said", found.id, other.id);
        return Err(Error::parse(path.display().to_string(), detail));
    }
    Ok(found)
}

/// The polarization to read of a file with the Stokes codes `stokes`, with a note and a warning
/// where they are due. Nothing asked for: Stokes I where the file has it, else its first
/// parallel hand alone. The two hands of a correlator's file differ in phase and delay at every
/// station until they are aligned, and their mean is then not the visibility of a point: on a
/// baseline whose stations differ by more than half a turn it has the opposite sign.
fn choose(stokes: &[i32], asked: Option<Polarization>) -> (Polarization, Vec<String>, Vec<String>) {
    let has = |code: i32| stokes.contains(&code);
    let name = |code: i32| Polarization::Product(code).name();
    let pair = [[-1, -2], [-5, -6]].into_iter().find(|p| has(p[0]) && has(p[1]));
    match (asked, pair) {
        (Some(Polarization::I), Some([a, b])) if !has(1) => {
            let warning = format!(
                "{} and {} are averaged before the stations are fitted: right where the two hands have the same \
                 phase and delay at every station, which those of a correlator's file do not have until they are \
                 aligned; polarization {} or {} takes one hand",
                name(a),
                name(b),
                name(a),
                name(b)
            );
            (Polarization::I, Vec::new(), vec![warning])
        }
        (Some(asked), _) => (asked, Vec::new(), Vec::new()),
        (None, _) if has(1) => (Polarization::I, Vec::new(), Vec::new()),
        (None, Some([a, b])) => {
            let note = format!(
                "polarization {} alone: the file has {} too, and the two are averaged only where I is asked for \
                 (right for hands that are aligned at every station)",
                name(a),
                name(b)
            );
            (Polarization::Product(a), vec![note], Vec::new())
        }
        (None, None) => {
            let first = [-1, -2, -5, -6].into_iter().find(|code| has(*code));
            (first.map_or(Polarization::I, Polarization::Product), Vec::new(), Vec::new())
        }
    }
}

/// Feeds that are left to turn are reported when a baseline's turn by this much [rad] rms between
/// the calibrator and a source.
pub const FEEDS_APART: f64 = 0.035;

/// What to read of a file.
#[derive(Clone, Copy, Debug, Default)]
pub struct Reading<'a> {
    pub polarization: Option<Polarization>,
    /// Bands, counted from 0; empty: all.
    pub bands: &'a [usize],
    /// Sources by name, whatever the case; `None`: all.
    pub sources: Option<&'a [&'a str]>,
    /// RR and LL apart, to be fitted together, in place of `polarization`.
    pub apart: bool,
}

impl Data {
    /// Read the sources `wanted` (by name, whatever the case) of a FITS-IDI or a multi-source
    /// UVFITS file.
    pub fn read(
        path: impl AsRef<Path>,
        polarization: Option<Polarization>,
        bands: &[usize],
        wanted: &[&str],
    ) -> Result<Data> {
        Data::read_with(path, &Reading { polarization, bands, sources: Some(wanted), apart: false })
    }

    /// Read what `reading` asks for of a FITS-IDI or a multi-source UVFITS file.
    pub fn read_with(path: impl AsRef<Path>, reading: &Reading) -> Result<Data> {
        let (polarization, bands) = (reading.polarization, reading.bands);
        let path = path.as_ref();
        let named = |e: Error| match e {
            Error::Parse { detail, .. } => Error::parse(path.display().to_string(), detail),
            other => other,
        };
        let mut file = File::open(path).map_err(|e| Error::Missing(format!("{}: {e}", path.display())))?;
        let input = input_file(path)?;
        if is_uvfits(&mut file).map_err(named)? {
            let uv = Uvfits::read(&mut file).map_err(named)?;
            if uv.sources.is_empty() {
                return Err(Error::parse(
                    path.display().to_string(),
                    "a UVFITS file of one source (no AIPS SU table): phase referencing reads a file with the \
                     calibrator and the target in it",
                ));
            }
            if reading.apart {
                return Err(Error::parse(
                    path.display().to_string(),
                    "a UVFITS file: its hands are not fitted together, which takes the mounts and the coordinates \
                     of the stations as a FITS-IDI file states them",
                ));
            }
            let ids = match reading.sources {
                Some(wanted) => {
                    let ids = wanted.iter().map(|name| find(&uv.sources, name, "UVFITS", path).map(|s| s.id));
                    ids.collect::<Result<Vec<i32>>>()?
                }
                None => uv.sources.iter().map(|s| s.id).collect(),
            };
            let (polarization, notes, warnings) = choose(&uv.stokes, polarization);
            let picked = products(&uv.stokes, polarization, path)?;
            let numbers = bands_of(bands, uv.bands.len(), path)?;
            let mut data = Data::empty("UVFITS", input, polarization, uv.n_chan);
            data.parallel_hands = uv.stokes.contains(&-1) && uv.stokes.contains(&-2);
            (data.notes, data.warnings) = (notes, warnings);
            (data.antennas, data.sources) = (uv.antennas.clone(), uv.sources.clone());
            data.bands = numbers.iter().map(|b| uv.bands[*b]).collect();
            data.band_numbers = numbers.clone();
            data.day0 = uv.time.first().map_or(0, |t| t.day());
            for row in (0..uv.rows()).filter(|r| uv.baseline[*r].0 != uv.baseline[*r].1 && ids.contains(&uv.source[*r]))
            {
                data.time.push(uv.time[row].since(Epoch::new(data.day0, 0.0)));
                data.baseline.push(uv.baseline[row]);
                data.source.push(uv.source[row]);
                data.uvw.push(uv.uvw[row]);
                data.inttim.push(uv.inttim[row]);
                for &band in &numbers {
                    for chan in 0..uv.n_chan {
                        // the conjugate of what a FITS-IDI file has (`doppio::image`): a late
                        // station then has a positive delay from either
                        let cell = |p: &usize| conjugate(uv.cell(row, band, chan, *p).map(f64::from));
                        data.push(combine(picked.iter().map(cell)));
                    }
                }
            }
            Ok(data)
        } else {
            let idi = Idi::read(&mut file).map_err(named)?;
            let ids = match reading.sources {
                Some(wanted) => {
                    let ids = wanted.iter().map(|name| find(&idi.sources, name, "FITS-IDI", path).map(|s| s.id));
                    ids.collect::<Result<Vec<i32>>>()?
                }
                None => idi.sources.iter().map(|s| s.id).collect(),
            };
            let numbers = bands_of(bands, idi.bands.len(), path)?;
            let keep = |a: i32, b: i32, source: i32| a != b && ids.contains(&source);
            let mut read = |picked: &[usize]| {
                let hands = picked.iter().map(|p| idi.visibilities(&mut file, *p, keep).map_err(named));
                hands.collect::<Result<Vec<_>>>()
            };
            if reading.apart {
                let at = |code: i32| idi.stokes.iter().position(|s| *s == code);
                // RR and LL of circular feeds, or XX and YY of linear ones
                let first = if at(-1).is_some() && at(-2).is_some() { -1 } else { -5 };
                let (Some(rr), Some(ll)) = (at(first), at(first - 1)) else {
                    return Err(Error::Missing(format!(
                        "RR and LL, or XX and YY, in {}: its Stokes codes are {:?}, and the hands that are fitted \
                         together are the two of a station's feeds",
                        path.display(),
                        idi.stokes
                    )));
                };
                let data = Data::from_idi_apart(&idi, &read(&[rr, ll])?, &numbers, input)?;
                // the cross hands too, where the file has them: they tell circular feeds from
                // linear ones, and linear ones are made into circular hands with them
                return match (at(first - 2), at(first - 3)) {
                    (Some(rl), Some(lr)) => data.with_cross(&read(&[rl, lr])?),
                    _ => Ok(data),
                };
            }
            let (polarization, notes, mut warnings) = choose(&idi.stokes, polarization);
            let picked = products(&idi.stokes, polarization, path)?;
            let hands = read(&picked)?;
            if hands.iter().any(|h| (-8..=-5).contains(&h.stokes)) {
                warnings.push(
                    "the products of linear feeds are read as they are: XX and YY hold a source by the cosine of \
                     the angle between the feeds of the two stations, with its sign, and the rest is in XY and YX; \
                     the four are made into the total intensity where the hands are fitted together (combine hands \
                     or all)"
                        .into(),
                );
            }
            let mut data = Data::from_idi(&idi, &hands, polarization, &numbers, input)?;
            (data.notes, data.warnings) = (notes, warnings);
            Ok(data)
        }
    }

    fn empty(format: &'static str, input: InputFile, polarization: Polarization, n_chan: usize) -> Data {
        Data {
            format,
            input,
            antennas: Vec::new(),
            sources: Vec::new(),
            bands: Vec::new(),
            band_numbers: Vec::new(),
            n_chan,
            polarization,
            hands: vec![match polarization {
                Polarization::Product(code) => code,
                Polarization::I => 1,
            }],
            parallel_hands: false,
            geometry: Vec::new(),
            feeds: Vec::new(),
            day0: 0,
            time: Vec::new(),
            baseline: Vec::new(),
            source: Vec::new(),
            uvw: Vec::new(),
            inttim: Vec::new(),
            vis: Vec::new(),
            weight: Vec::new(),
            cross: Vec::new(),
            cross_weight: Vec::new(),
            notes: Vec::new(),
            warnings: Vec::new(),
        }
    }

    fn push(&mut self, cell: Option<(Complex<f64>, f64)>) {
        let (vis, weight) = cell.unwrap_or((Complex::new(0.0, 0.0), 0.0));
        self.vis.push(Complex::new(vis.re as f32, vis.im as f32));
        self.weight.push(weight as f32);
    }

    /// The tables of a FITS-IDI file and the visibilities of the polarization products that make
    /// `polarization` (one, or the two parallel hands), all with the same rows; `bands`: the
    /// numbers of the bands to keep.
    pub fn from_idi(
        idi: &Idi,
        hands: &[Visibilities],
        polarization: Polarization,
        bands: &[usize],
        input: InputFile,
    ) -> Result<Data> {
        Data::build(idi, hands, polarization, bands, input, false)
    }

    /// The same with RR and LL, or XX and YY (`hands`, in that order), kept apart, to be fitted
    /// together ([`Options::combine`]).
    pub fn from_idi_apart(idi: &Idi, hands: &[Visibilities], bands: &[usize], input: InputFile) -> Result<Data> {
        if hands.iter().map(|h| h.stokes).ne([-1, -2]) && hands.iter().map(|h| h.stokes).ne([-5, -6]) {
            return Err(Error::Missing(
                "RR and LL, or XX and YY, in that order: the hands that are fitted together".into(),
            ));
        }
        let mut data = Data::build(idi, hands, Polarization::I, bands, input, true)?;
        data.hands = vec![-1, -2];
        Ok(data)
    }

    /// The same data with the cross hands of the file, RL and LR or XY and YX (`cross`, in that
    /// order, with the rows of the parallel hands and the bands of the file): for the check that
    /// the feeds are circular, and for linear feeds.
    pub fn with_cross(mut self, cross: &[Visibilities]) -> Result<Data> {
        let codes = |codes: [i32; 2]| cross.iter().map(|h| h.stokes).eq(codes);
        if !(codes([-3, -4]) || codes([-7, -8])) || self.hands != [-1, -2] {
            return Err(Error::Missing(
                "RL and LR, or XY and YX, in that order, beside the parallel hands held apart".into(),
            ));
        }
        if cross.iter().any(|h| h.rows() != self.rows() || h.n_chan != self.n_chan) {
            return Err(Error::Missing("cross hands with the rows and channels of the parallel hands".into()));
        }
        let per_row = 2 * self.band_numbers.len() * self.n_chan;
        (self.cross, self.cross_weight) =
            (Vec::with_capacity(self.rows() * per_row), Vec::with_capacity(self.rows() * per_row));
        for row in 0..self.rows() {
            for hand in cross {
                for &band in &self.band_numbers {
                    for c in hand.spectrum(row, band) {
                        // a channel of zeros is one the correlator did not fill
                        let filled = c[0] != 0.0 || c[1] != 0.0;
                        self.cross.push(Complex::new(c[0], c[1]));
                        self.cross_weight.push(if filled { hand.weight[row * hand.n_band + band] } else { 0.0 });
                    }
                }
            }
        }
        Ok(self)
    }

    fn build(
        idi: &Idi,
        hands: &[Visibilities],
        polarization: Polarization,
        bands: &[usize],
        input: InputFile,
        apart: bool,
    ) -> Result<Data> {
        let first = hands.first().ok_or_else(|| Error::Missing("a polarization product".into()))?;
        if hands.iter().any(|h| h.rows() != first.rows()) {
            return Err(Error::Missing("polarization products with the same rows".into()));
        }
        if first.rows() > 0 && first.uvw.len() != first.rows() {
            return Err(Error::Missing(format!(
                "UU, VV and WW columns in the UV_DATA table of {}: the baseline projections",
                input.path
            )));
        }
        let mut data = Data::empty("FITS-IDI", input, polarization, idi.n_chan);
        data.antennas = idi.antennas.iter().map(|a| (a.no, a.name.clone())).collect();
        data.geometry = idi.antennas.clone();
        let linear_products = (-8..=-5).contains(&first.stokes);
        let said = |no: i32| idi.feeds.iter().find(|f| f.0 == no).and_then(|f| Kind::of_letter(f.1[0]));
        // products of linear feeds with no feed that is said to be linear: the products are believed
        let unsaid = linear_products && !idi.antennas.iter().any(|a| said(a.no) == Some(Kind::Linear));
        if unsaid && idi.antennas.iter().any(|a| said(a.no).is_some()) {
            data.warnings.push(
                "the products are those of linear feeds (XX to YX) and the antenna table says no feed is linear \
                 (POLTYA): the products are believed, and every station is taken as linear (--feeds names others)"
                    .to_string(),
            );
        }
        data.feeds = idi
            .antennas
            .iter()
            .filter_map(|a| {
                let kind =
                    if unsaid { Some(Kind::Linear) } else { said(a.no).or(linear_products.then_some(Kind::Linear)) };
                kind.map(|kind| (a.no, kind))
            })
            .collect();
        data.parallel_hands = idi.stokes.contains(&-1) && idi.stokes.contains(&-2);
        data.sources = idi.sources.clone();
        let (sign, warning) = direction(idi, first);
        data.warnings.extend(warning);
        data.bands = bands.iter().map(|b| idi.bands[*b]).collect();
        data.band_numbers = bands.to_vec();
        data.day0 = first.time.first().map_or(0, |t| t.day());
        for row in 0..first.rows() {
            data.time.push(first.time[row].since(Epoch::new(data.day0, 0.0)));
            data.baseline.push(first.baseline[row]);
            data.source.push(first.source[row]);
            data.uvw.push(first.uvw[row].map(|x| x * sign));
            data.inttim.push(first.inttim[row]);
            // the hands one after the other, or their mean
            let slots: Vec<&[Visibilities]> = if apart { hands.chunks(1).collect() } else { vec![hands] };
            for slot in slots {
                for &band in bands {
                    for chan in 0..idi.n_chan {
                        // a channel of zeros is one the correlator did not fill
                        let part = |hand: &Visibilities| {
                            let c = hand.spectrum(row, band)[chan];
                            let weight =
                                if c[0] != 0.0 || c[1] != 0.0 { hand.weight[row * hand.n_band + band] } else { 0.0 };
                            [f64::from(c[0]), f64::from(c[1]), f64::from(weight)]
                        };
                        data.push(combine(slot.iter().map(part)));
                    }
                }
            }
        }
        Ok(data)
    }

    pub fn rows(&self) -> usize {
        self.time.len()
    }

    /// The scan of every row: the rows of one source without a break of more than `gap` seconds
    /// (`None`: three integrations, 5 s or more), numbered in the order they start. Each source is
    /// cut on its own: two that are observed at once, in one beam or by two parts of the array,
    /// have scans that overlap, and a visit to another source is a break in the data of this one.
    pub fn scans(&self, gap: Option<f64>) -> Vec<u32> {
        let mut order: Vec<usize> = (0..self.rows()).collect();
        order.sort_by(|a, b| self.time[*a].total_cmp(&self.time[*b]));
        let gap = gap.unwrap_or_else(|| (3.0 * self.integration()).max(5.0));
        let mut scan = vec![0u32; self.rows()];
        // the last time and the scan of each source
        let mut open: BTreeMap<i32, (f64, u32)> = BTreeMap::new();
        let mut number = 0u32;
        for i in order {
            let current = match open.get(&self.source[i]) {
                Some((last, current)) if self.time[i] - last <= gap => *current,
                _ => {
                    number += 1;
                    number - 1
                }
            };
            open.insert(self.source[i], (self.time[i], current));
            scan[i] = current;
        }
        scan
    }

    /// The integration time [s]: what the file states, or the step along its first baseline.
    pub fn integration(&self) -> f64 {
        let stated = median_positive(self.inttim.iter().map(|t| f64::from(*t)));
        if stated > 0.0 {
            return stated;
        }
        let Some(first) = self.baseline.first() else { return 0.0 };
        let mut times: Vec<f64> =
            (0..self.rows()).filter(|r| self.baseline[*r] == *first).map(|r| self.time[r]).collect();
        times.sort_by(f64::total_cmp);
        median_positive(times.windows(2).map(|w| w[1] - w[0]).filter(|d| *d > 5e-4))
    }
}

/// What a source of the run is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Role {
    Calibrator,
    Target,
    Check,
}

impl Role {
    pub fn name(self) -> &'static str {
        match self {
            Role::Calibrator => "calibrator",
            Role::Target => "target",
            Role::Check => "check",
        }
    }
}

/// Visibilities that were left out of a calibrated source, by why.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct LeftOut {
    /// Before the first or after the last calibrator scan.
    pub outside: usize,
    /// In a gap between calibrator scans that is not connected.
    pub unconnected: usize,
    /// A station of the baseline has no solution at all in the band.
    pub unsolved: usize,
    /// Flagged in the file.
    pub flagged: usize,
}

impl LeftOut {
    /// Left out by the calibration (not by the file).
    pub fn uncalibrated(&self) -> usize {
        self.outside + self.unconnected + self.unsolved
    }
}

/// A source after calibration: one visibility per baseline, time and band.
#[derive(Clone, Debug)]
pub struct Calibrated {
    pub role: Role,
    pub vis: VisSet,
    pub info: VisInfo,
    /// The bands of `vis`: one channel each, the mean of the channels that were averaged.
    pub bands: Vec<Band>,
    pub left_out: LeftOut,
    /// Integration time [s].
    pub integration: f64,
    /// Median one-sigma error [rad] of the calibration phase of a visibility, at the middle of the
    /// channels that were averaged: what the noise of the calibrator's solutions adds to every
    /// visibility of a baseline between two calibrator scans alike. The two stations count as
    /// independent, which they are not quite (both hold the noise of the reference station): an
    /// upper estimate. The errors of a fitted position do not know of it.
    pub calibration_sigma: f64,
    /// What the noise of the calibration does to a position fitted to `vis`: the covariance
    /// `[east east, east north, north north]` [rad^2] of the offset of a point source, from the
    /// covariances of the calibrator's fits (the stations of a fit share the noise of the
    /// reference station), the errors of the alignment, and phase excursions in gaps bridged by
    /// the run or in a run too short to be asked. The former are treated as coherent within a
    /// station, fit group and gap, the latter as walks that are the same in all bands:
    /// linear in the phase errors, which holds while they are small. It adds to the errors of a
    /// fit to `vis`, which hold the noise of `vis` alone. `None` for the calibrator, whose
    /// position is its phase center by construction, and without visibilities.
    pub position_noise: Option<[f64; 3]>,
    /// Where the check source is known to be, east and north of its phase center [rad], if that was
    /// given ([`Options::check_position`]).
    pub known: Option<[f64; 2]>,
}

impl Calibrated {
    /// One-sigma errors [rad] of a fitted offset, east and north, from the noise of the
    /// calibration ([`Calibrated::position_noise`]).
    pub fn calibration_error(&self) -> Option<[f64; 2]> {
        self.position_noise.map(|c| [c[0].max(0.0).sqrt(), c[2].max(0.0).sqrt()])
    }
}

/// One calibrator interval that was fitted.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Interval {
    /// First and last time [s since 0 h of the first day].
    pub start: f64,
    pub stop: f64,
}

/// The solution of one station in one band over one interval.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StationSolution {
    pub interval: usize,
    /// The band, or the bands that were fitted together: an index into [`PhaseRef::groups`].
    pub band: usize,
    pub station: usize,
    /// The epoch of the solution [s].
    pub time: f64,
    pub outcome: Outcome,
}

/// A calibrator interval that could not be fitted in a band.
#[derive(Clone, Debug, PartialEq)]
pub struct Failed {
    pub interval: usize,
    pub band: usize,
    pub reason: String,
}

/// How the gaps between calibrator solutions came out, over all stations and bands.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Connection {
    pub gaps: usize,
    pub connected: usize,
    pub not_unique: usize,
    pub jumps: usize,
    /// Of `connected` and of `jumps`: those that two scans left open and the whole run decided.
    pub by_run: usize,
    pub jumps_by_run: usize,
}

/// What the whole run made of the gaps that two scans left open ([`doppio_fringe::whole`]), over
/// all stations and bands.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WholeRun {
    /// Gaps that two scans left open, and of those: bridged, found to be jumps.
    pub tried: usize,
    pub bridged: usize,
    pub jumps: usize,
    /// Stations and bands (or fits of bands) with such gaps, and of those the ones with too few
    /// scans for the run to be asked ([`doppio_fringe::whole::FEWEST`]).
    pub series: usize,
    pub too_few: usize,
    /// The stiffness that was found, the median over the others: what the wandering of the rate
    /// adds to a phase predicted over one cycle, and the scatter of the phases from scan to
    /// scan beyond their errors [rad]; and the cycle [s].
    pub walk: f64,
    pub scatter: f64,
    pub cycle: f64,
    /// What the errors of the rates were multiplied by: the least, the median and the most over
    /// the stations and bands of the factor that each run makes most likely, 1 where they are as
    /// the fits state.
    pub rates: [f64; 3],
    /// Of `tried`: pairs reconsidered after checking the scatter of the rates or fitting their
    /// errors to the run.
    pub reopened: usize,
    /// The chi-square by which the next best turns have to be worse.
    pub margin: f64,
    /// What two scans of a run with too few scans allow for beyond the errors of their fits.
    pub allowed: &'static str,
    /// What would decide the gaps that stay open, where there are any: the most that any station
    /// and band asks.
    pub needed: Option<Needed>,
}

/// An angle [rad] in degrees, with a decimal below 10 and none of what is zero.
fn degrees(x: f64) -> String {
    let d = x.to_degrees();
    if d == 0.0 {
        "0".to_string()
    } else if d < 10.0 {
        format!("{d:.1}")
    } else {
        format!("{d:.0}")
    }
}

impl WholeRun {
    /// What the run did, in a sentence.
    pub fn summary(&self) -> String {
        if self.too_few == self.series {
            return format!(
                "the whole run is not asked about the {} gaps that two scans leave open: fewer than {FEWEST} scans, \
                 too few to check a number of turns. Two scans then bridge a gap only if that is certain with a \
                 phase that also wanders between them, by {}",
                self.tried, self.allowed
            );
        }
        let jumps = match self.jumps {
            0 => String::new(),
            n => format!(" and finds {n} phase jumps"),
        };
        let reopened = match self.reopened {
            0 => String::new(),
            n => format!(" (including {n} reopened after checking the rate errors)"),
        };
        format!(
            "the whole run bridges {} of the {} gaps that two scans leave open{reopened}{jumps}: {}",
            self.bridged,
            self.tried,
            self.rule()
        )
    }

    /// Whether the rates miss by more than their errors allow: in half of the stations and bands
    /// that had scans enough, the run finds them [`BEYOND`] times the stated or more.
    pub fn rates_are_beyond_their_errors(&self) -> bool {
        self.too_few < self.series && self.rates[1] >= BEYOND
    }

    /// What the run takes the errors of the rates for.
    pub fn rate_errors(&self) -> String {
        let times = |x: f64| if x.fract() == 0.0 { format!("{x:.0}") } else { format!("{x:.1}") };
        match self.rates {
            [_, _, most] if most <= 1.0 => "the errors of the rates are borne out".to_string(),
            [least, _, most] if least == most => {
                format!("the rates miss by {} times their errors, which are taken that much larger", times(most))
            }
            [least, _, most] => format!(
                "the rates miss by {} to {} times their errors, which are taken that much larger",
                times(least),
                times(most)
            ),
        }
    }

    /// What the run takes, and the stiffness it found.
    pub fn rule(&self) -> String {
        format!(
            "the turns that are unique by a chi-square of {:.0} against the next best, for every stiffness of the \
             phase that the run allows (found: over a cycle of {:.0} s the rates wander by {} deg of phase, \
             the phases scatter by {} deg beyond their errors, and {})",
            self.margin,
            self.cycle,
            degrees(self.walk),
            degrees(self.scatter),
            self.rate_errors()
        )
    }

    /// The floor for deciding a gap and a planning estimate for a typical pair.
    pub fn rest(&self) -> Option<String> {
        let needed = self.needed.filter(|_| self.bridged + self.jumps < self.tried)?;
        // Round towards a more conservative setting so a rerun at the printed number
        // meets the criterion too.
        let target = needed.pair_target;
        let estimates: Vec<String> = [
            target.cycle.map(|c| format!("a cycle of at most {:.0} s", c.floor())),
            target.scan.map(|s| format!("scans of at least {:.0} s", s.ceil())),
            target.bandwidth.map(|b| format!("at least {:.1} times the bandwidth", (b * 10.0).ceil() / 10.0)),
        ]
        .into_iter()
        .flatten()
        .collect();
        let plan = if target.bandwidth == Some(1.0) {
            "Typical pairs already meet the 80% target under the Gaussian model. Inspect the individual gaps"
                .to_string()
        } else if estimates.is_empty() {
            "No single change within a cycle or up to 64 times the bandwidth reaches the 80% pair target".to_string()
        } else {
            format!(
                "For 80% of typical pairs under the Gaussian model, try {}. Allow time for the target and slews",
                estimates.join(", or ")
            )
        };
        let ways: Vec<String> = [
            needed.cycle.map(|c| format!("a cycle of {c:.0} s or less (now {:.0} s)", needed.cycle_now)),
            needed.scan.map(|s| format!("scans of {s:.0} s or more (now {:.0} s)", needed.scan_now)),
            needed.bandwidth.map(|b| format!("{b:.1} times the bandwidth")),
        ]
        .into_iter()
        .flatten()
        .collect();
        let of = if needed.two_scans { "two scans" } else { "the run" };
        // (two scans predict the phase of the second, and what decides is for a miss of one
        // error; the run tells a turn from both sides, and what is named is the least)
        let decides = if needed.two_scans {
            format!(
                "a phase predicted by {of} to {:.0} deg decides a gap, and it is predicted to {:.0} deg",
                needed.sigma.to_degrees(),
                needed.sigma_now.to_degrees()
            )
        } else {
            format!(
                "a turn told by {of} to {:.0} deg can decide a gap, and it is told to {:.0} deg. That is the least: \
                 a phase that misses what is predicted, a short run and the looser phases that the run allows ask \
                 for more",
                needed.sigma.to_degrees(),
                needed.sigma_now.to_degrees()
            )
        };
        let floor = if !needed.two_scans && needed.sigma_now <= needed.sigma {
            format!(
                "the rest is not open for the errors of the scans alone: a long run of such scans tells a turn \
                 across a gap to {:.0} deg with the stiffest phase that this run allows, and {:.0} deg can decide \
                 one. What leaves a gap open then is a run too short to fix the rate, looser phases that the run \
                 allows as well, or a phase that may have jumped",
                needed.sigma_now.to_degrees(),
                needed.sigma.to_degrees()
            )
        } else if ways.is_empty() {
            format!(
                "to bridge the rest: {decides}; neither a shorter cycle, nor longer scans, nor up to 64 times the \
                 bandwidth brings that with phases that scatter by {:.0} deg from scan to scan whatever the rates \
                 say. If that scatter is the atmosphere it falls with the cycle, which this run cannot show",
                self.scatter.to_degrees()
            )
        } else {
            let any = if needed.two_scans { "any one of" } else { "at least one of" };
            format!("to bridge the rest, {any}: {}; {decides}", ways.join(", or "))
        };
        Some(format!("{floor}. {plan}"))
    }

    /// For the report.
    fn json(&self) -> serde_json::Value {
        let rest = self.needed.map(|n| {
            json!({
                "is": "each by itself, with the rest as it is: none where it does not do it. Of a long run: the \
                       least that could bridge a gap (less bridges none or next to none, and this not all)",
                "cycle_s": n.cycle,
                "cycle_now_s": n.cycle_now,
                "scan_s": n.scan,
                "scan_now_s": n.scan_now,
                "bandwidth_factor": n.bandwidth,
                "prediction_sigma_deg": n.sigma.to_degrees(),
                "prediction_sigma_now_deg": n.sigma_now.to_degrees(),
                "of": if n.two_scans { "two scans by themselves" } else { "a long run of such scans" },
                "pair_target": {
                    "is": "one change at a time for typical pairs under Gaussian noise, with the fitted rate errors, \
                           phase scatter and wander where measured. Allow time for the target and slews",
                    "fraction": 0.8,
                    "cycle_s": n.pair_target.cycle,
                    "scan_s": n.pair_target.scan,
                    "bandwidth_factor": n.pair_target.bandwidth,
                },
            })
        });
        json!({
            "is": "what the whole run made of the gaps that two scans left open: the turns of all of them decided \
                   together where they are unique by min_chi2 against the next best ones, for every stiffness of \
                   the phase that the run allows",
            "tried": self.tried,
            "bridged": self.bridged,
            "jumps": self.jumps,
            "stations_and_bands": self.series,
            "with_too_few_scans": self.too_few,
            "fewest_scans": FEWEST,
            "min_chi2": self.margin,
            "cycle_s": self.cycle,
            "walk_deg_per_cycle": self.walk.to_degrees(),
            "scatter_deg": self.scatter.to_degrees(),
            "rate_error_factor": {
                "is": "what the errors of the rates are multiplied by: the factor that the run of each station \
                       and band makes most likely, 1 where they are as the fits state them",
                "least": self.rates[0],
                "median": self.rates[1],
                "most": self.rates[2],
            },
            "decided_by_two_scans_and_opened_again": self.reopened,
            "to_bridge_the_rest": rest,
        })
    }
}

/// What phase referencing made of a file.
#[derive(Clone, Debug)]
pub struct PhaseRef {
    pub format: &'static str,
    pub input: InputFile,
    pub options: Options,
    /// The polarization that was read, and the Stokes codes of the hands that were fitted
    /// together (one, or RR and LL).
    pub polarization: Polarization,
    pub hands: Vec<i32>,
    /// Whether the file has both RR and LL.
    pub parallel_hands: bool,
    /// Names of the stations with data; solutions index them.
    pub stations: Vec<String>,
    /// Their numbers in the file.
    pub station_numbers: Vec<i32>,
    pub reference: usize,
    /// The bands that were read and their numbers in the file.
    pub bands: Vec<Band>,
    pub band_numbers: Vec<usize>,
    /// What was fitted together: each entry the bands of one fit, as indexes into `bands` (one
    /// band each, or all in one), and the frequency the phases of that fit are at [Hz].
    pub groups: Vec<Vec<usize>>,
    pub reference_frequency: Vec<f64>,
    pub n_chan: usize,
    /// The calibrator and the coordinates it is assumed at.
    pub calibrator: Source,
    pub day0: i32,
    pub intervals: Vec<Interval>,
    pub solutions: Vec<StationSolution>,
    pub failed: Vec<Failed>,
    /// Detected baselines that the fits left out, over all intervals and bands: they did not
    /// close with the others ([`antenna::Solution::dropped`]).
    pub dropped: usize,
    /// The connected solutions of every station in every group of bands:
    /// `series[station * groups + group]`.
    pub series: Vec<Series>,
    /// The mounts the rotation of the feeds was taken out with, per station; empty where it was
    /// left in.
    pub mounts: Vec<(String, Mount)>,
    /// The alignment of bands and hands, where any were fitted together.
    pub alignment: Option<Alignment>,
    /// What was made of linear feeds, where the file has any: its products were made into
    /// circular hands first ([`crate::linear`]).
    pub feeds: Option<Feeds>,
    /// The cross hands against the parallel hands, where RR and LL were fitted together and the
    /// file has all four: after linear feeds were made into circular hands, where there are any.
    pub cross_hands: Option<CrossHands>,
    /// What the bands and hands of each station (but the reference) add up to after it.
    pub coherence: Vec<Coherence>,
    /// The calibrated sources: the calibrator itself, the target, the check source.
    pub sources: Vec<Calibrated>,
    /// What was chosen where nothing was asked for.
    pub notes: Vec<String>,
    /// What the run cannot vouch for, apart from the warnings of each source.
    pub warnings: Vec<String>,
}

/// How many sines a walk of the phase inside a gap is made of, for the errors of a position: the
/// variance of the rest is a tenth, and it averages out over a scan.
const WAVES: usize = 6;

/// A reduced chi-square of the target above this says that a point with the stated noise does not
/// describe the visibilities: phases are left in that no error holds.
pub const CHI2_LIMIT: f64 = 3.0;

/// From this many of its errors from its phase center on the check source speaks against the
/// position of the target.
pub const CHECK_LIMIT: f64 = 3.0;

/// How many draws of the noise and of the walks inside the gaps are tried on a position ([`PhaseRef::other_lobe`]),
/// and the share of them that may move it to another lobe: beyond it there is no position.
pub const LOBE_TRIALS: usize = 300;
pub const LOBE_SHARE: f64 = 0.005;

/// The position of one calibrated source with the image it was found in, or why there is none.
pub type Located = std::result::Result<(doppio_image::DirtyImage, crate::image::PositionFit), String>;

/// What a run says against the position of one of its sources ([`PhaseRef::trust`]).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Trust {
    /// Why no position is given.
    pub withheld: Option<String>,
    /// Why the position of the target is not to be trusted ([`doubts`]).
    pub doubts: Vec<String>,
    /// That the turns of the phases could not be checked ([`PhaseRef::unchecked_warning`]).
    pub unchecked: Option<String>,
}

impl Trust {
    /// The warning of a position of `name` that is not to be trusted.
    pub fn distrust(&self, name: &str) -> Option<String> {
        (!self.doubts.is_empty()).then(|| format!("do not trust the position of {name}: {}", self.doubts.join("; ")))
    }

    /// The gravest of it with all reasons, as a file of the source carries it; `None` where nothing
    /// speaks against the position.
    pub fn standing(&self) -> Option<Standing> {
        let status = match self {
            Trust { withheld: Some(_), .. } => Standing::WITHHELD,
            Trust { doubts, .. } if !doubts.is_empty() => Standing::DISTRUST,
            Trust { unchecked: Some(_), .. } => Standing::UNCHECKED,
            _ => return None,
        };
        let reasons = self.withheld.iter().chain(&self.doubts).chain(&self.unchecked).map(String::as_str);
        Some(Standing { status: status.to_string(), reason: reasons.collect::<Vec<_>>().join("; ") })
    }

    /// The fields of it in the report of a position.
    pub fn add_to(&self, position: &mut Value, role: Role) {
        if role == Role::Target {
            position["do_not_trust"] = json!(!self.doubts.is_empty());
            position["do_not_trust_because"] = json!(self.doubts);
        }
        position["turns_not_checked"] = json!(self.unchecked);
    }
}

/// Whether the fluxes are in Jy and the weights variances: a correlator's file has correlation
/// coefficients, and weights that are no variances.
pub fn in_jy(fit: &crate::image::PositionFit) -> bool {
    fit.flux.abs() >= 1e-3
}

/// How far a check source is from where it is known to be.
#[derive(Clone, Copy, Debug)]
pub struct Miss<'a> {
    pub name: &'a str,
    /// East and north [rad].
    pub offset: [f64; 2],
    /// The same in units of its errors.
    pub sigmas: [f64; 2],
    /// Counted from a position that was given ([`Options::check_position`]), not from the file's.
    pub given: bool,
}

/// Why the position of a target is not to be trusted, each reason in a phrase; empty where nothing
/// speaks against it. `check`: what the check source says. The chi-square counts where the weights
/// are variances (`calibrated`: the file is in Jy, not in correlation coefficients).
pub fn doubts(fit: &crate::image::PositionFit, calibrated: bool, check: Option<Miss>) -> Vec<String> {
    let mut why = Vec::new();
    if calibrated && fit.chi2_reduced > CHI2_LIMIT {
        why.push(format!(
            "the reduced chi-square of the fit is {:.1}, not about 1: the calibrated phases are not those of a point",
            fit.chi2_reduced
        ));
    }
    if let Some(Miss { name, offset, sigmas, given }) = check {
        let most = sigmas[0].abs().max(sigmas[1].abs());
        let apart = offset[0].hypot(offset[1]) / doppio_image::MAS;
        if most > CHECK_LIMIT && given {
            why.push(format!(
                "the check source {name} is {most:.1} sigma from the position given for it ({apart:.3} mas): the target \
                 can be as far off"
            ));
        } else if most > CHECK_LIMIT {
            why.push(format!(
                "the check source {name} is {most:.1} sigma from where it should be ({apart:.3} mas): unless its coordinates \
                 are off by that much, the target can be as far off. If they are known to be, give its position with \
                 --check-position (in Python check_position)"
            ));
        }
    }
    why
}

/// The rms of phases spread evenly over a turn, each within half a turn of zero [rad]: 104 deg.
pub const RANDOM_MISS: f64 = PI / 1.732_050_807_568_877_2;

/// From this many gaps on the run says when the misses are those of random phases.
pub const RANDOM_GAPS: usize = 8;

/// The errors of the fits do not hold what happens between scans where the phases miss their
/// predictions by this many times what the errors make of it, or where the whole run finds the
/// errors of the rates that many times the stated.
pub const BEYOND: f64 = 1.5;

/// Whether an rms of `ratio` times the errors over `n` values is [`BEYOND`] them and not by
/// chance: 3 standard deviations of the mean of `n` squares whose sum has the variance
/// `variance n`.
fn beyond(ratio: f64, n: usize, variance: f64) -> bool {
    ratio >= BEYOND && ratio * ratio >= 1.0 + 3.0 * (variance / n as f64).sqrt()
}

/// The mean square [rad^2] of a miss that is normal with the error `sigma` [rad] and is read
/// within half a turn of zero: `sigma^2` for a small error, and no more than the `pi^2 / 3` of a
/// phase anywhere on the circle for a large one.
pub fn wrapped(sigma: f64) -> f64 {
    if sigma.is_nan() || sigma <= 0.0 {
        return 0.0;
    }
    if sigma < 0.5 {
        return sigma * sigma;
    }
    if sigma > 6.0 {
        return PI * PI / 3.0;
    }
    // the density of the angle: the normal one with every whole turn added
    let turns = (4.0 * sigma / TAU).ceil() as i32 + 1;
    let density = |x: f64| {
        (-turns..=turns).map(|k| (-(x + TAU * f64::from(k)).powi(2) / (2.0 * sigma * sigma)).exp()).sum::<f64>()
    };
    let steps = 720;
    let (mut sum, mut norm) = (0.0, 0.0);
    for i in 0..steps {
        let x = -PI + TAU * (f64::from(i) + 0.5) / f64::from(steps);
        sum += x * x * density(x);
        norm += density(x);
    }
    sum / norm
}

/// A calibrated source has a position where the flux of its fit is this many times its error.
/// Below, the fit follows the noise: it gives a flux and a place for any data, and the place
/// changes with every setting.
pub const POSITION_SIGMAS: f64 = 5.0;

/// The flux of a fit over its error, the larger of Fisher and bootstrap; `None` where the fit
/// has no error to compare with.
pub fn flux_in_errors(fit: &crate::image::PositionFit) -> Option<f64> {
    let sigma = fit.bootstrap.as_ref().map_or(fit.fisher.flux, |b| b.flux.max(fit.fisher.flux));
    (sigma.is_finite() && sigma > 0.0).then(|| fit.flux / sigma)
}

/// Whether a fit is of a source that is not detected ([`POSITION_SIGMAS`]): what to say then.
pub fn not_detected(fit: &crate::image::PositionFit) -> Option<String> {
    let ratio = flux_in_errors(fit).filter(|ratio| *ratio < POSITION_SIGMAS)?;
    let sigma = fit.flux / ratio;
    let amount = if fit.flux.abs() >= 1e-3 || sigma >= 1e-3 {
        format!("{:.4} +- {:.4} Jy", fit.flux, sigma)
    } else {
        format!("{:.3e} +- {:.1e} in the units of the file", fit.flux, sigma)
    };
    Some(format!(
        "NOT DETECTED: the fit gives a flux of {amount}, {ratio:.1} times its error and below {POSITION_SIGMAS}: \
         no position"
    ))
}

/// RR and LL are fitted together where the cross hands (RL, LR) of a station are no more than this
/// fraction of its parallel hands on the source of the alignment. Circular feeds leave a few
/// percent there (their leakage, and the polarization of the source); linear feeds under circular
/// labels leave the tangent of the angle between the feeds of the two stations.
pub const CROSS_LIMIT: f64 = 0.25;

/// How the refusal of hands that are not those of circular feeds begins.
const NOT_CIRCULAR: &str = "the feeds do not look circular";

/// How the refusal, or the warning, begins where the cross hands would be as empty with linear
/// feeds as with circular ones.
const NOT_TOLD: &str = "the cross hands do not tell circular feeds from linear ones";

/// Linear feeds under the labels of circular ones change nothing where the feeds of two stations
/// stay this close to parallel on every source of the run (the cosine of the angle between
/// them, 14 deg): the parallel products hold that much of the source. Below, the run is refused
/// where the cross hands do not tell which the feeds are.
pub const LINEAR_SAME: f64 = 0.97;

/// A baseline says how strong its cross hands are in a band of a scan where RR and LL are both
/// detected at this: a cross hand at [`CROSS_LIMIT`] of them is then a detection.
pub const CROSS_DETECTION: f64 = 25.0;

/// How strong the cross hands are against the parallel hands on the source of the alignment.
#[derive(Clone, Debug, PartialEq)]
pub struct CrossHands {
    pub source: String,
    /// For every station with a measurement: the median over its baselines, bands and scans of
    /// the amplitude of RL and LR over that of RR and LL; how many measurements that is of; and
    /// whether half of them or more are above [`CROSS_LIMIT`] in one of its scans.
    pub stations: Vec<Option<(f64, usize, bool)>>,
}

/// Calibrate the sources of `opt` in `data`, which holds them. Stations with linear feeds have
/// their products made into circular hands first ([`crate::linear`]): where they are named or the
/// file says so, and where the cross hands of a file that labels its products as circular say so.
pub fn calibrate(data: &Data, opt: &Options) -> Result<PhaseRef> {
    if data.hands.len() != 2 && opt.feeds.iter().any(|f| f.1 == Kind::Linear) {
        return Err(Error::out_of_range(
            "linear feeds",
            "the products of linear feeds are made into the total intensity where the hands are fitted together: \
             combine hands (every band by itself) or all",
        ));
    }
    if data.hands.len() != 2 && opt.target_circular.is_some() {
        return Err(Error::out_of_range(
            "linear feeds",
            "a target that is a circularly polarized tone shows the phase between X and Y of linear feeds where \
             their products are put together: combine hands (every band by itself) or all",
        ));
    }
    if let Some(file) = opt.tone_file.as_ref().filter(|file| !file.is_file()) {
        let detail = format!("{}, to show the tone of the target, is no file", file.display());
        return Err(Error::out_of_range("linear feeds", detail));
    }
    // (before anything is read of them)
    if let Some((from, to)) = opt.target_channels
        && !(from < to && to <= data.n_chan)
    {
        let detail = format!("channels {from} to {to} of the target: the bands have channels 0 to {}", data.n_chan);
        return Err(Error::out_of_range("phase referencing", detail));
    }
    calibrate_any(data, opt).map(|mut found| {
        if opt.target_circular.is_some() && found.feeds.is_none() {
            found.warnings.push(format!(
                "{} is said to be a circularly polarized tone: that is for the phase between X and Y of linear \
                 feeds, and no station of these data is taken to have them. Nothing was done with it",
                opt.target
            ));
        }
        found
    })
}

fn calibrate_any(data: &Data, opt: &Options) -> Result<PhaseRef> {
    // a refusal of the hands as labeled says why they were not taken for linear feeds either
    let with = |first: Error, why: String| match first {
        Error::OutOfRange { what, detail } if detail.contains(NOT_CIRCULAR) => {
            Error::OutOfRange { what, detail: format!("{detail}. {why}") }
        }
        other => other,
    };
    if data.hands.len() == 2 && linear::stated(data, opt) {
        return match linear::prepare(data, opt)? {
            Ok(made) => calibrate_as(&made.0, opt, Some(made.1)),
            Err(why) => calibrate_as(data, opt, None)
                .map_err(|first| with(first, format!("They were not taken for linear feeds: {why}"))),
        };
    }
    match calibrate_as(data, opt, None) {
        // what fails with the products as they are labeled may be linear feeds under those labels
        Err(first) if !data.cross.is_empty() && first.to_string().contains(NOT_CIRCULAR) => {
            // (where that cannot be done either, both reasons are given)
            match linear::prepare(data, opt) {
                Ok(Ok(made)) => calibrate_as(&made.0, opt, Some(made.1)),
                Ok(Err(why)) => Err(with(first, format!("They were not taken for linear feeds: {why}"))),
                Err(second) => Err(with(first, format!("Taken for linear feeds, they fail too: {second}"))),
            }
        }
        other => other,
    }
}

/// Farther than this from its phase center [arcsec] no position of a check source is taken: that
/// is another source, or hours for degrees.
const FARTHEST_KNOWN: f64 = 60.0;

/// The offset [rad], east and north, of a known position from the phase center of `source`, in the
/// tangent plane there: [`crate::image::sky_position`] the other way.
fn known_offset((ra, dec): (f64, f64), source: &Source) -> std::result::Result<[f64; 2], String> {
    if let Some(year) = equinox_of(&source.equinox).filter(|year| *year != 2000.0) {
        return Err(format!("the position of {} is taken as J2000, and the file has equinox {year}", source.name));
    }
    let (turn, tilt) = (ra - source.ra, dec - source.dec);
    let half = 2.0 * (turn / 2.0).sin().powi(2);
    let offset = [dec.cos() * turn.sin(), tilt.sin() + dec.cos() * source.dec.sin() * half];
    // (the square of half the chord: right on the far side of the sky too)
    let chord = (tilt / 2.0).sin().powi(2) + dec.cos() * source.dec.cos() * half / 2.0;
    let apart = 2.0 * chord.sqrt().min(1.0).asin().to_degrees() * 3600.0;
    if apart.is_nan() || apart > FARTHEST_KNOWN {
        return Err(format!(
            "the position given for {} is {apart:.0} arcsec from its coordinates in the file, more than \
             {FARTHEST_KNOWN:.0}: right ascension is in hours, declination in degrees",
            source.name
        ));
    }
    Ok(offset)
}

/// [`calibrate`] of data whose hands are those of circular feeds: as read, or as made of linear
/// ones (`made`).
fn calibrate_as(data: &Data, opt: &Options, made: Option<Feeds>) -> Result<PhaseRef> {
    let path = Path::new(&data.input.path);
    let mistake = |detail: String| Error::out_of_range("phase referencing", detail);
    let source = |name: &str| find(&data.sources, name, data.format, path);
    let calibrator = source(&opt.calibrator)?.clone();
    let mut wanted = vec![(Role::Calibrator, calibrator.clone()), (Role::Target, source(&opt.target)?.clone())];
    if let Some(check) = &opt.check {
        wanted.push((Role::Check, source(check)?.clone()));
    }
    let known = match (opt.check_position, wanted.iter().find(|(role, _)| *role == Role::Check)) {
        (None, _) => None,
        (Some(_), None) => return Err(mistake("a position of the check source, and no check source named".into())),
        (Some(at), Some((_, check))) => Some(known_offset(at, check).map_err(mistake)?),
    };
    for (k, (role, s)) in wanted.iter().enumerate() {
        if wanted[..k].iter().any(|(_, other)| other.id == s.id) {
            return Err(mistake(format!("{} is named twice: the {} is another source", s.name, role.name())));
        }
    }
    if let Some((from, to)) = opt.target_channels
        && !(from < to && to <= data.n_chan)
    {
        let detail = format!("channels {from} to {to} of the target: the bands have channels 0 to {}", data.n_chan);
        return Err(mistake(detail));
    }
    if opt.solint.is_some_and(|s| s.is_nan() || s <= 0.0) {
        return Err(mistake("a solution interval that is not positive".into()));
    }
    let (n_hand, n_band, n_chan) = (data.hands.len(), data.bands.len(), data.n_chan);
    if opt.combine.hands() != (n_hand == 2) {
        return Err(mistake(if n_hand == 2 {
            "RR and LL were read apart: they are there to be fitted together (combine hands or all)".into()
        } else {
            "hands are fitted together from data that hold RR and LL apart (Data::read_with)".into()
        }));
    }
    let n_window = n_hand * n_band;
    let cell =
        |row: usize, hand: usize, band: usize, chan: usize| ((row * n_hand + hand) * n_band + band) * n_chan + chan;
    // what is fitted together, and each band by itself
    let groups = align::groups(&data.bands, n_chan, opt.combine)?;
    let single = align::groups(&data.bands, n_chan, Combine::None)?;
    let n_group = groups.len();
    let group_of: Vec<usize> =
        (0..n_band).map(|b| groups.iter().position(|g| g.bands.contains(&b)).unwrap_or(0)).collect();
    let middle: Vec<f64> = single.iter().map(Group::reference_frequency).collect();
    let reference_frequency: Vec<f64> = groups.iter().map(Group::reference_frequency).collect();
    let aligning = opt.combine != Combine::None;

    // stations: the antennas with data, in the order of their numbers
    let mut numbers: Vec<i32> = data.baseline.iter().flat_map(|b| [b.0, b.1]).collect();
    numbers.sort_unstable();
    numbers.dedup();
    let station = |no: i32| numbers.binary_search(&no).unwrap_or(0);
    let name = |no: &i32| data.antennas.iter().find(|a| a.0 == *no).map_or_else(|| no.to_string(), |a| a.1.clone());
    let stations: Vec<String> = numbers.iter().map(name).collect();
    let ns = stations.len();
    let pair = |row: usize| (station(data.baseline[row].0), station(data.baseline[row].1));
    let cal_rows: Vec<usize> = (0..data.rows()).filter(|r| data.source[*r] == calibrator.id).collect();
    if cal_rows.is_empty() {
        return Err(Error::Missing(format!(
            "visibilities of the calibrator {} in {}",
            calibrator.name,
            path.display()
        )));
    }
    let mut count = vec![0usize; ns];
    for &row in &cal_rows {
        count[pair(row).0] += 1;
        count[pair(row).1] += 1;
    }
    let most = |of: &dyn Fn(usize) -> usize| (0..ns).max_by_key(|s| (of(*s), std::cmp::Reverse(*s)));
    let mut reference = match &opt.reference {
        Some(wanted) => stations.iter().position(|s| s.eq_ignore_ascii_case(wanted)).ok_or_else(|| {
            Error::Missing(format!("reference station {wanted}: {} has {}", path.display(), stations.join(", ")))
        })?,
        None => most(&|s| count[s]).unwrap_or(0),
    };
    if let Some((unknown, _)) = opt.mounts.iter().find(|m| !stations.iter().any(|s| s.eq_ignore_ascii_case(&m.0))) {
        return Err(Error::Missing(format!(
            "station {unknown}, whose mount is named: the data have {}",
            stations.join(", ")
        )));
    }
    if let Some((unknown, _)) = opt.feeds.iter().find(|f| !stations.iter().any(|s| s.eq_ignore_ascii_case(&f.0))) {
        return Err(Error::Missing(format!(
            "station {unknown}, whose feeds are named: the data have {}",
            stations.join(", ")
        )));
    }

    // the rotation of the feeds: of every row, the feed angle of its second station minus that
    // of its first, on the source of the row
    // (one product of linear feeds is not a hand: nothing turns it, and it is left as it is)
    let linear_product = data.hands.iter().any(|code| (-8..=-5).contains(code));
    // (nor is a product that the file labels as one of circular hands at stations whose feeds its
    // antenna table says are linear, where the four are not made into circular hands)
    let said_linear: Vec<&str> = if made.is_none() && !linear_product && data.hands.len() != 2 {
        let kind = |no: &i32, name: &str| {
            let named = opt.feeds.iter().find(|f| f.0.eq_ignore_ascii_case(name)).map(|f| f.1);
            named.or_else(|| data.feeds.iter().find(|f| f.0 == *no).map(|f| f.1))
        };
        let linear = |(no, name): &(&i32, &String)| kind(no, name) == Some(Kind::Linear);
        numbers.iter().zip(&stations).filter(linear).map(|(_, name)| name.as_str()).collect()
    } else {
        Vec::new()
    };
    let as_it_is = (!said_linear.is_empty()).then(|| {
        format!(
            "the antenna table says the feeds of {} are linear (POLTYA) and the product is labeled {}: it is read \
             as it is, a product of linear feeds, which holds a source by the cosine of the angle between the \
             feeds of the two stations, with its sign, and the rest is in the other products. The rotation of \
             circular feeds is not taken out of it. The four products are made into the total intensity where \
             the hands are fitted together (combine hands or all); --feeds names the stations whose feeds are \
             circular",
            said_linear.join(", "),
            data.hands.iter().map(|code| Polarization::Product(*code).name()).collect::<Vec<_>>().join(", ")
        )
    });
    let rotate = opt.feed_rotation.unwrap_or(opt.combine != Combine::None && !linear_product && said_linear.is_empty());
    // why not, where the feed angles cannot be computed
    let without = if opt.combine.hands() {
        "RR and LL are not fitted together without it"
    } else {
        "the rotation of the feeds is not taken out without it (it can be left in: feed_rotation false, \
         --no-feed-rotation)"
    };
    type Feeds = (Vec<f64>, Vec<Feed>, Vec<(String, Mount)>);
    let feeds_of = || -> std::result::Result<Feeds, String> {
        let (mut signs, mut feeds, mut mounts) = (Vec::new(), Vec::new(), Vec::new());
        for code in &data.hands {
            signs.push(feed::hand(*code).ok_or_else(|| {
                format!(
                    "the rotation of the feeds is taken out of RR and of LL, each by itself; {} is neither",
                    Polarization::Product(*code).name()
                )
            })?);
        }
        for (no, name) in numbers.iter().zip(&stations) {
            let antenna = data.geometry.iter().find(|a| a.no == *no);
            let named = opt.mounts.iter().find(|m| m.0.eq_ignore_ascii_case(name)).map(|m| m.1);
            let Some(mount) = named.or_else(|| antenna.and_then(|a| Mount::of_code(a.mount))) else {
                let said =
                    antenna.map_or("no antenna table".to_string(), |a| format!("mount {}", feed::code_name(a.mount)));
                return Err(format!(
                    "station {name} has {said} in the file: its feed angle is not computed, and {without}. A mount can \
                     be named ({})",
                    Mount::ALL.map(Mount::name).join(", ")
                ));
            };
            let Some(feed) = antenna.and_then(|a| Feed::new(mount, a.xyz)) else {
                return Err(format!(
                    "station {name} has no coordinates in the file: its feed angle is not computed, and {without}"
                ));
            };
            feeds.push(feed);
            mounts.push((name.clone(), mount));
        }
        Ok((signs, feeds, mounts))
    };
    let (first, last) = data.time.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), t| (a.min(*t), b.max(*t)));
    let sky = Sky::new(data.day0, (first + last) / 2.0);
    let place: BTreeMap<i32, (f64, f64)> = data.sources.iter().map(|s| (s.id, (s.ra, s.dec))).collect();
    // the feed angle of the second station of a row minus that of its first, toward a source
    let turned = |feeds: &[Feed], row: usize, source: i32| {
        let (ra, dec) = place.get(&source).copied().unwrap_or((0.0, 0.0));
        let toward = sky.toward(ra, dec, data.time[row]);
        feeds[pair(row).1].angle(toward) - feeds[pair(row).0].angle(toward)
    };
    let (mut signs, mut mounts, mut turn) = (Vec::new(), Vec::new(), Vec::new());
    let mut left_in = Vec::new();
    if rotate {
        let feeds: Vec<Feed>;
        (signs, feeds, mounts) = feeds_of().map_err(mistake)?;
        turn = (0..data.rows()).into_par_iter().map(|row| turned(&feeds, row, data.source[row])).collect();
    } else if let Some((_, feeds, _)) = feeds_of().ok().filter(|_| said_linear.is_empty()) {
        // left in: how far the feeds turn between the calibrator and each of the other sources
        for (_, s) in &wanted[1..] {
            let rows: Vec<usize> = (0..data.rows()).filter(|r| data.source[*r] == s.id).collect();
            let square: f64 =
                rows.par_iter().map(|r| (turned(&feeds, *r, s.id) - turned(&feeds, *r, calibrator.id)).powi(2)).sum();
            let rms = (square / rows.len().max(1) as f64).sqrt();
            if rms >= FEEDS_APART {
                left_in.push(format!(
                    "the feeds of a baseline turn by {:.1} deg rms between {} and {}: one hand carries that into \
                     the phases of {}; the rotation of the feeds can be taken out (feed_rotation, --feed-rotation)",
                    rms.to_degrees(),
                    calibrator.name,
                    s.name,
                    s.name
                ));
            }
        }
    }

    // What is taken out of a row in one band and hand before any fit: the phase [rad] at the
    // middle of the band and the delay [s] of the alignment, second station minus first, and the
    // rotation of the feeds. `None` where a station has no alignment there.
    let correction = |row: usize, hand: usize, band: usize, alignment: Option<&Alignment>| -> Option<(f64, f64)> {
        let (mut phase, mut delay) = (0.0, 0.0);
        if let Some(a) = alignment {
            let (first, second) = (pair(row).0, pair(row).1);
            let (first, second) = (a.at(first, hand, band, data.time[row])?, a.at(second, hand, band, data.time[row])?);
            (phase, delay) = (second[0] - first[0], second[1] - first[1]);
        }
        if rotate {
            phase += signs[hand] * turn[row];
        }
        Some((phase, delay))
    };
    // The visibilities of `rows` in `hands` of the bands of a group, on its grid, with that
    // taken out. Two that fall in one cell (two hands, bands that overlap) are averaged. Where
    // more than one band and hand go in, each is kept by itself too, for the fit to ask.
    let gather = |rows: &[usize], group: &Group, hands: &[usize], alignment: Option<&Alignment>| -> antenna::Scan {
        let nf = group.freq.len();
        let pieces = if hands.len() * group.bands.len() > 1 { hands.len() * group.bands.len() } else { 0 };
        let first: Vec<usize> = group.cell.iter().map(|cells| cells.iter().copied().min().unwrap_or(0)).collect();
        let empty = |piece: usize| antenna::Part {
            first: first[piece % group.bands.len()],
            channels: n_chan,
            ..Default::default()
        };
        let mut baselines: BTreeMap<(usize, usize), antenna::Baseline> = BTreeMap::new();
        for &row in rows {
            let b = baselines.entry(pair(row)).or_insert_with(|| antenna::Baseline {
                stations: pair(row),
                parts: (0..pieces).map(empty).collect(),
                ..Default::default()
            });
            b.time.push(data.time[row]);
            let base = b.vis.len();
            b.vis.resize(base + nf, Complex::new(0.0, 0.0));
            b.weight.resize(base + nf, 0.0);
            for part in &mut b.parts {
                part.vis.resize(part.vis.len() + n_chan, Complex::new(0.0, 0.0));
                part.weight.resize(part.weight.len() + n_chan, 0.0);
            }
            for (h, &hand) in hands.iter().enumerate() {
                for (k, &band) in group.bands.iter().enumerate() {
                    let Some((phase, delay)) = correction(row, hand, band, alignment) else { continue };
                    for chan in 0..n_chan {
                        let at = cell(row, hand, band, chan);
                        let w = f64::from(data.weight[at]);
                        if w <= 0.0 {
                            continue;
                        }
                        let mut vis = Complex::new(f64::from(data.vis[at].re), f64::from(data.vis[at].im));
                        if phase != 0.0 || delay != 0.0 {
                            let model = phase - TAU * (data.bands[band].channel(chan) - middle[band]) * delay;
                            vis *= Complex::from_polar(1.0, -model);
                        }
                        let to = base + group.cell[k][chan];
                        let before = b.weight[to];
                        b.vis[to] = if before > 0.0 { (b.vis[to] * before + vis * w) / (before + w) } else { vis };
                        b.weight[to] = before + w;
                        if let Some(part) = b.parts.get_mut(h * group.bands.len() + k) {
                            let to = part.vis.len() - n_chan + group.cell[k][chan] - first[k];
                            (part.vis[to], part.weight[to]) = (vis, w);
                        }
                    }
                }
            }
        }
        antenna::Scan { stations: ns, freq: group.freq.clone(), baselines: baselines.into_values().collect() }
    };
    let fittable = |scan: &antenna::Scan| scan.baselines.iter().any(|b| b.time.len() >= 2);

    // the scans of every source, and the calibrator's cut into solution intervals
    let scan = data.scans(opt.scan_gap);
    let scans_of = |id: i32| -> Vec<Vec<usize>> {
        let mut by_scan: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        (0..data.rows()).filter(|r| data.source[*r] == id).for_each(|r| by_scan.entry(scan[r]).or_default().push(r));
        let mut scans: Vec<Vec<usize>> = by_scan.into_values().collect();
        scans.iter_mut().for_each(|rows| rows.sort_by(|a, b| data.time[*a].total_cmp(&data.time[*b])));
        scans.sort_by(|a, b| data.time[a[0]].total_cmp(&data.time[b[0]]));
        scans
    };
    let mut extent: BTreeMap<u32, (f64, f64)> = BTreeMap::new();
    for &row in &cal_rows {
        let e = extent.entry(scan[row]).or_insert((data.time[row], data.time[row]));
        *e = (e.0.min(data.time[row]), e.1.max(data.time[row]));
    }
    let integration = data.integration();
    let mut intervals = Vec::new();
    for (start, stop) in extent.values() {
        // times of a file are good to milliseconds: a scan is not a part longer for them
        let parts = opt.solint.map_or(1.0, |solint| ((stop - start + 0.99 * integration) / solint).ceil().max(1.0));
        let length = (stop - start + integration) / parts;
        for k in 0..parts as usize {
            let from = start - integration / 2.0 + length * k as f64;
            intervals.push((from, from + length));
        }
    }
    let mut rows_of: Vec<Vec<usize>> = vec![Vec::new(); intervals.len()];
    for &row in &cal_rows {
        let k = intervals.partition_point(|i| i.1 <= data.time[row]).min(intervals.len() - 1);
        rows_of[k].push(row);
    }
    rows_of.iter_mut().for_each(|rows| rows.sort_by(|a, b| data.time[*a].total_cmp(&data.time[*b])));

    // 0. the alignment of bands and hands: every scan of a bright source, every band and hand
    // by itself
    let shared: Vec<(Vec<usize>, f64)> = groups.iter().map(|g| (g.bands.clone(), g.reference_frequency())).collect();
    let align_on = |on: &Source, chosen: bool, reference: usize| -> Alignment {
        let scans = scans_of(on.id);
        let jobs: Vec<(usize, usize, usize)> = (0..scans.len())
            .flat_map(|k| (0..n_hand).flat_map(move |hand| (0..n_band).map(move |band| (k, hand, band))))
            .collect();
        let solve_options = SolveOptions { reference, limit: opt.limit, ..Default::default() };
        let fits: Vec<Option<antenna::Solution>> = jobs
            .par_iter()
            .map(|&(k, hand, band)| {
                let scan = gather(&scans[k], &single[band], &[hand], None);
                if fittable(&scan) { antenna::solve(&scan, &solve_options).ok() } else { None }
            })
            .collect();
        let mut alignment = Alignment {
            source: on.name.clone(),
            chosen,
            reference,
            scans: Vec::new(),
            hands: n_hand,
            bands: n_band,
            offsets: vec![Vec::new(); ns * n_window],
            left_out: Vec::new(),
        };
        // Every scan gives each station an alignment in the bands and hands it is solved in, and
        // every one is used, with what it has. Two scans of a station are tied together by the
        // bands and hands that both have: a scan that has none of those before it is left out.
        let found: Vec<Vec<(usize, usize, usize, align::Offset)>> = (0..scans.len())
            .map(|k| {
                align::offsets_of(&fits[k * n_window..(k + 1) * n_window], n_hand, n_band, &shared, ns, reference, k)
            })
            .collect();
        let mut kept = vec![false; scans.len()];
        let mut chosen = Vec::new();
        for station in 0..ns {
            for (group, _) in &shared {
                let of = |k: usize| found[k].iter().filter(move |o| o.0 == station && group.contains(&o.2));
                // from the scan with the most bands and hands (the first of those), to both sides
                let size = |k: usize| of(k).count();
                let Some(from) = (0..scans.len()).rev().max_by_key(|k| size(*k)).filter(|k| size(*k) > 0) else {
                    continue;
                };
                let mut seen: Vec<(usize, usize)> = Vec::new();
                for k in (from..scans.len()).chain((0..from).rev()).filter(|k| size(*k) > 0) {
                    if !seen.is_empty() && !of(k).any(|o| seen.contains(&(o.1, o.2))) {
                        let rows = &scans[k];
                        alignment.left_out.push((station, (data.time[rows[0]], data.time[rows[rows.len() - 1]])));
                        continue;
                    }
                    kept[k] = true;
                    of(k).for_each(|o| {
                        if !seen.contains(&(o.1, o.2)) {
                            seen.push((o.1, o.2));
                        }
                    });
                    chosen.extend(of(k).copied());
                }
            }
        }
        // the scans that are used, numbered in time
        let number: Vec<usize> = kept.iter().scan(0, |n, k| Some(std::mem::replace(n, *n + usize::from(*k)))).collect();
        for rows in scans.iter().zip(&kept).filter(|(_, kept)| **kept).map(|(rows, _)| rows) {
            alignment.scans.push((data.time[rows[0]], data.time[rows[rows.len() - 1]]));
        }
        chosen.sort_by(|a, b| a.3.time.total_cmp(&b.3.time));
        for (station, hand, band, mut offset) in chosen {
            offset.scan = number[offset.scan];
            let at = alignment.index(station, hand, band);
            alignment.offsets[at].push(offset);
        }
        alignment.settle(&groups.iter().map(|g| g.bands.clone()).collect::<Vec<_>>(), &middle);
        alignment
    };
    // the sources to align on: the one that is named, or the best of all but the target and the
    // check source
    let mut candidates: Vec<&Source> = match &opt.align {
        Some(name) if aligning && source(name)?.id == wanted[1].1.id => {
            return Err(Error::out_of_range(
                "the source to align on",
                format!(
                    "{} is the target: the alignment is fitted to a source that is a point at its phase center and \
                     bright in every band and hand, and what is fitted to the target is taken out of the target",
                    wanted[1].1.name
                ),
            ));
        }
        Some(name) => vec![source(name)?],
        // linear feeds were made into circular hands with one source: the hands are aligned on it
        None if made.is_some() => vec![source(&made.as_ref().map_or_else(String::new, |f| f.source.clone()))?],
        None => {
            let seen: std::collections::BTreeSet<i32> = data.source.iter().copied().collect();
            let other = |s: &&Source| seen.contains(&s.id) && !wanted[1..].iter().any(|(_, w)| w.id == s.id);
            data.sources.iter().filter(other).collect()
        }
    };
    let align = |candidates: &[&Source], reference: usize| -> Option<Alignment> {
        let all: Vec<Alignment> = candidates.iter().map(|on| align_on(on, opt.align.is_none(), reference)).collect();
        // the one that is worth the most over all stations, bands and hands, by the errors it
        // has there; the calibrator itself only where it is clearly ahead
        let worth = |a: &Alignment| {
            let own = if a.source == wanted[0].1.name { align::CALIBRATOR_HANDICAP } else { 1.0 };
            own * groups.iter().map(|g| a.worth(ns, &g.bands)).sum::<f64>()
        };
        all.into_iter().filter(|a| worth(a) > 0.0).max_by(|a, b| worth(a).total_cmp(&worth(b)))
    };
    let mut notes = data.notes.clone();
    notes.extend(made.iter().flat_map(|f| f.notes.iter().cloned()));
    let mut alignment: Option<Alignment> = None;
    let considered = candidates.clone();
    if aligning {
        // the reference station is one that the bright source has
        let mut order: Vec<usize> = (0..ns).collect();
        order.sort_by_key(|s| (std::cmp::Reverse(count[*s]), *s));
        let tried = if opt.reference.is_some() { vec![reference] } else { order };
        let found = tried.iter().find_map(|r| align(&candidates, *r).map(|a| (*r, a)));
        let Some((with, found)) = found else {
            let names: Vec<&str> = candidates.iter().map(|s| s.name.as_str()).collect();
            return Err(Error::Missing(format!(
                "a scan in which a station is solved in each band and hand by itself, with {}, on {}: the bands and \
                 hands are aligned on a bright source; --align names one",
                if opt.reference.is_some() { stations[reference].as_str() } else { "any reference station" },
                if names.len() > 6 { format!("any of {} sources", names.len()) } else { names.join(", ") }
            )));
        };
        if with != reference {
            notes.push(format!(
                "reference station {}: {} has the most visibilities of the calibrator and no alignment on {}",
                stations[with], stations[reference], found.source
            ));
            reference = with;
        }
        // the choice stays if the reference changes
        candidates.retain(|s| s.name == found.source);
        alignment = Some(found);
    }

    // RR and LL are one signal in two copies for circular feeds alone: the cross hands say
    // whether the feeds are, on the source the hands are aligned on
    let mut cross_hands: Option<CrossHands> = None;
    let mut not_told: Option<String> = None;
    if let (true, Some(a)) = (opt.combine.hands(), &alignment) {
        if data.cross.is_empty() {
            notes.push(
                "the file has no cross hands (RL, LR) to tell circular feeds from linear ones: that RR and LL are \
                 the hands of circular feeds is taken from its labels"
                    .into(),
            );
        } else {
            let aligned_on = candidates.iter().find(|s| s.name == a.source).copied().unwrap_or(&calibrator);
            // one product (RR, LL, RL, LR) of one band in a scan, as it is in the file
            let product = |rows: &[usize], band: usize, which: usize| -> antenna::Scan {
                let group = &single[band];
                let nf = group.freq.len();
                let mut baselines: BTreeMap<(usize, usize), antenna::Baseline> = BTreeMap::new();
                for &row in rows {
                    let b = baselines
                        .entry(pair(row))
                        .or_insert_with(|| antenna::Baseline { stations: pair(row), ..Default::default() });
                    b.time.push(data.time[row]);
                    let base = b.vis.len();
                    b.vis.resize(base + nf, Complex::new(0.0, 0.0));
                    b.weight.resize(base + nf, 0.0);
                    for chan in 0..n_chan {
                        let (vis, w) = if which < 2 {
                            let at = cell(row, which, band, chan);
                            (data.vis[at], data.weight[at])
                        } else {
                            let at = ((row * 2 + which - 2) * n_band + band) * n_chan + chan;
                            (data.cross[at], data.cross_weight[at])
                        };
                        let to = base + group.cell[0][chan];
                        (b.vis[to], b.weight[to]) = (Complex::new(f64::from(vis.re), f64::from(vis.im)), f64::from(w));
                    }
                }
                antenna::Scan { stations: ns, freq: group.freq.clone(), baselines: baselines.into_values().collect() }
            };
            // (the scan, the baseline, its time, the ratio, and what a cross hand that is not
            // detected is under, as a ratio)
            type Sample = (usize, (usize, usize), f64, f64, f64);
            let samples = |scans: &[Vec<usize>]| -> Vec<Vec<Sample>> {
                let jobs: Vec<(usize, usize)> =
                    (0..scans.len()).flat_map(|k| (0..n_band).map(move |b| (k, b))).collect();
                jobs.par_iter()
                    .map(|&(k, band)| {
                        let products: Vec<antenna::Scan> =
                            (0..4).map(|which| product(&scans[k], band, which)).collect();
                        let mut ratios = Vec::new();
                        for (at, b) in products[0].baselines.iter().enumerate() {
                            let peak = |which: usize| {
                                let of =
                                    products[which].baselines.get(at).filter(|other| other.stations == b.stations)?;
                                antenna::peak(of, &products[which].freq, opt.limit).ok().flatten()
                            };
                            let (rr, ll) = (peak(0), peak(1));
                            let crosses: Vec<antenna::Peak> = [peak(2), peak(3)].into_iter().flatten().collect();
                            let time = b.time.iter().sum::<f64>() / b.time.len().max(1) as f64;
                            match (&rr, &ll) {
                                (Some(rr), Some(ll)) if rr.detection.min(ll.detection) >= CROSS_DETECTION => {
                                    // a cross hand that is not detected is nothing: it is under the
                                    // highest peak of its own search, which is one of the noise
                                    let cross: Vec<f64> =
                                        crosses.iter().map(|p| if p.detected { p.amplitude } else { 0.0 }).collect();
                                    if !cross.is_empty() {
                                        let parallel = (rr.amplitude + ll.amplitude) / 2.0;
                                        let ratio = cross.iter().sum::<f64>() / cross.len() as f64 / parallel;
                                        let noise = crosses
                                            .iter()
                                            .filter(|p| !p.detected)
                                            .map(|p| p.amplitude)
                                            .fold(0.0, f64::max);
                                        ratios.push((k, b.stations, time, ratio, noise / parallel));
                                    }
                                }
                                // a cross hand that is that strong where a parallel hand is not: feeds
                                // that are crossed, or one that is dead, and no circular feeds
                                _ if crosses.iter().any(|p| p.detected && p.detection >= CROSS_DETECTION) => {
                                    let cross = crosses.iter().filter(|p| p.detected).map(|p| p.amplitude).sum::<f64>()
                                        / crosses.len() as f64;
                                    let parallel: f64 =
                                        [&rr, &ll].into_iter().map(|p| p.as_ref().map_or(0.0, |p| p.amplitude)).sum();
                                    ratios.push((k, b.stations, time, cross * 2.0 / parallel, 0.0));
                                }
                                _ => {}
                            }
                        }
                        ratios
                    })
                    .collect()
            };
            // on the source of the alignment; where that one says nothing (crossed linear feeds
            // leave it no parallel hands to align on), on another source that was there to align on
            let (mut on, mut scans) = (aligned_on, scans_of(aligned_on.id));
            let mut ratios = samples(&scans);
            if ratios.iter().all(|r| r.is_empty()) {
                for other in considered.iter().filter(|s| s.id != aligned_on.id) {
                    let of = scans_of(other.id);
                    let found = samples(&of);
                    if found.iter().any(|r| !r.is_empty()) {
                        (on, scans, ratios) = (other, of, found);
                        break;
                    }
                }
            }
            let of_station = |s: usize| -> Vec<f64> {
                let mut of: Vec<f64> =
                    ratios.iter().flatten().filter(|(_, pair, ..)| pair.0 == s || pair.1 == s).map(|r| r.3).collect();
                of.sort_by(f64::total_cmp);
                of
            };
            // what a cross hand that is not detected is under, at the station: the median
            let under = |s: usize| -> f64 {
                let mut of: Vec<f64> =
                    ratios.iter().flatten().filter(|r| (r.1.0 == s || r.1.1 == s) && r.3 == 0.0).map(|r| r.4).collect();
                of.sort_by(f64::total_cmp);
                of.get(of.len() / 2).copied().unwrap_or(f64::NAN)
            };
            // a station is over the limit where half of its baselines and bands or more are, in
            // any one of its scans: feeds that are parallel in one scan are not in the next
            let over = |s: usize, ratio: &dyn Fn(&Sample) -> f64| -> bool {
                (0..scans.len()).any(|k| {
                    let of = ratios.iter().flatten().filter(|r| r.0 == k && (r.1.0 == s || r.1.1 == s));
                    let (above, all) =
                        of.fold((0, 0), |(above, all), r| (above + usize::from(ratio(r) > CROSS_LIMIT), all + 1));
                    above > 0 && 2 * above >= all
                })
            };
            let found = CrossHands {
                source: on.name.clone(),
                stations: (0..ns)
                    .map(|s| {
                        let of = of_station(s);
                        (!of.is_empty()).then(|| (of[of.len() / 2], of.len(), over(s, &|r| r.3)))
                    })
                    .collect(),
            };
            let shown = |pick: &dyn Fn(&(f64, usize, bool)) -> bool| -> Vec<String> {
                let of = found.stations.iter().enumerate().filter_map(|(s, x)| x.filter(|x| pick(x)).map(|x| (s, x)));
                of.map(|(s, x)| match x.0 {
                    0.0 => format!("{} not detected (under {:.2})", stations[s], under(s)),
                    ratio => format!("{} {ratio:.2}", stations[s]),
                })
                .collect()
            };
            let linear = shown(&|x| x.2);
            if !linear.is_empty() {
                let above = linear.iter().map(|x| x.split(' ').next().unwrap_or("")).collect::<Vec<_>>().join(", ");
                let scans = scans.len();
                let detail = match &made {
                    None => format!(
                        "{NOT_CIRCULAR}: on {} the cross hands (RL, LR) are this fraction of the \
                         parallel hands (RR, LL), the median over the baselines of a station in the bands of its \
                         {scans} scans where RR and LL are detected at {CROSS_DETECTION}: {}; above the limit \
                         of {CROSS_LIMIT} on half or more of its baselines in a scan: {above}. Circular feeds leave \
                         a few percent on a source that is not polarized. Linear feeds under these labels are made \
                         into circular hands where their cross hands say what they are (--feeds names the kind of a \
                         station); why that was not done is said at the end. Hands that are not one signal in two \
                         copies are not fitted together: --combine bands fits the bands of one hand",
                        on.name,
                        shown(&|_| true).join(", "),
                    ),
                    Some(feeds) => format!(
                        "{NOT_CIRCULAR} after the products of the linear ones ({}) were made into \
                         circular hands: on {} the cross hands (RL, LR) are still this fraction of the parallel \
                         hands (RR, LL), the median over the baselines of a station in the bands of its {scans} \
                         scans where RR and LL are detected at {CROSS_DETECTION}: {}; above the limit of \
                         {CROSS_LIMIT} on half or more of its baselines in a scan: {above}. That is what a source \
                         polarized by that much leaves, or a phase between X and Y that changed where nothing \
                         measured it, or feeds of another kind than was taken (--feeds), or mounts other than those \
                         taken (--mount), or feeds that are turned in their dish by an angle that is not a quarter \
                         turn; --align names another source",
                        feeds.linear().iter().map(|s| stations[*s].as_str()).collect::<Vec<_>>().join(", "),
                        on.name,
                        shown(&|_| true).join(", "),
                    ),
                };
                return Err(Error::out_of_range("RR and LL fitted together", detail));
            }
            // cross hands that are empty are those of circular feeds, and of linear feeds that are
            // parallel: where linear feeds on the mounts of the stations would have passed as well,
            // the labels are all there is, and they are not taken where the result hangs on them
            let named = |s: usize| opt.feeds.iter().any(|f| f.0.eq_ignore_ascii_case(&stations[s]));
            let measured = ratios.iter().any(|r| !r.is_empty());
            if let (None, true, true, Ok(angles)) =
                (&made, measured, (0..ns).any(|s| !named(s)), linear::Angles::of(data, opt))
            {
                let apart = |r: &Sample| angles.between(r.1.0, r.1.1, on, r.2);
                let linear = |r: &Sample| match (named(r.1.0), named(r.1.1)) {
                    (true, true) => 0.0,
                    (false, false) => apart(r).tan().abs(),
                    _ => 1.0,
                };
                if !(0..ns).any(|s| over(s, &linear)) {
                    // how far from parallel linear feeds would be on the sources of the run, with
                    // the sign that each baseline has on the source of the alignment
                    let sign = |pair: (usize, usize)| {
                        let on = ratios.iter().flatten().find(|r| r.1 == pair);
                        on.map_or(1.0, |r| apart(r).cos().signum())
                    };
                    let step = (data.rows() / 20_000).max(1);
                    let mut least = (1.0f64, String::new());
                    for row in (0..data.rows()).step_by(step) {
                        let Some((_, source)) = wanted.iter().find(|(_, s)| s.id == data.source[row]) else {
                            continue;
                        };
                        let (a, b) = pair(row);
                        if named(a) || named(b) {
                            continue;
                        }
                        let held = angles.between(a, b, source, data.time[row]).cos() * sign((a, b));
                        if held < least.0 {
                            least = (held, format!("{}-{} on {}", stations[a], stations[b], source.name));
                        }
                    }
                    let widest = ratios
                        .iter()
                        .flatten()
                        .filter(|r| !named(r.1.0) && !named(r.1.1))
                        .map(|r| apart(r).tan().atan().abs().to_degrees())
                        .fold(0.0, f64::max);
                    let all: Vec<String> =
                        (0..ns).filter(|s| !named(*s)).map(|s| format!("{}=circular", stations[s])).collect();
                    let same = format!(
                        "{NOT_TOLD}: on {} linear feeds on the mounts of these stations would be within {widest:.0} \
                         deg of parallel on the baselines that count, and leave as little in the cross hands (RL, \
                         LR) as circular feeds do",
                        on.name
                    );
                    if least.0 < LINEAR_SAME {
                        return Err(Error::out_of_range(
                            "RR and LL fitted together",
                            format!(
                                "{same}. Were the feeds linear, RR and LL would be XX and YY, which hold a source by \
                                 the cosine of the angle between the feeds of the two stations: {:.2} at the least \
                                 on the sources of this run ({}), so that amplitudes and positions would be wrong. \
                                 The labels of the file are not taken for it: --feeds names the kind of every \
                                 station (--feeds {} where they are circular), and a bright source at other feed \
                                 angles tells (--align)",
                                least.0,
                                least.1,
                                all.join(",")
                            ),
                        ));
                    }
                    not_told = Some(format!(
                        "{same}. The feeds are taken as circular, as the file labels them. Were they linear, RR and \
                         LL would be XX and YY, which hold a source by the cosine of the angle between the feeds of \
                         the two stations: {:.3} at the least on the sources of this run ({}), so the result is \
                         the same within that either way; --feeds names the kinds",
                        least.0,
                        if least.1.is_empty() {
                            "no baseline between two stations that are not named"
                        } else {
                            &least.1
                        }
                    ));
                }
            }
            notes.push(match shown(&|_| true) {
                all if all.is_empty() => format!(
                    "whether the feeds are circular could not be told from the cross hands: no baseline of {} is \
                     detected at {CROSS_DETECTION} in RR and in LL of a band; it is taken from the labels",
                    on.name
                ),
                all if made.is_some() => format!(
                    "after the linear feeds were made into circular hands the cross hands (RL, LR) on {} are this \
                     fraction of the parallel hands, the median over the baselines of a station in the bands of its \
                     {} scans where RR and LL are detected at {CROSS_DETECTION}: {} (what the polarization of the \
                     source and the leakage of the feeds leave; refused above {CROSS_LIMIT})",
                    on.name,
                    scans.len(),
                    all.join(", ")
                ),
                all => format!(
                    "the feeds look circular: on {} the cross hands (RL, LR) are this fraction of the parallel hands, \
                     the median over the baselines of a station: {} (above {CROSS_LIMIT} they are taken for linear \
                     feeds under circular labels)",
                    on.name,
                    all.join(", ")
                ),
            });
            cross_hands = Some(found);
        }
    }

    // 1. the fringe fit of every interval in every group of bands: the solution, and what each
    // station's bands and hands are left at with it taken out
    let jobs: Vec<(usize, usize)> = (0..intervals.len()).flat_map(|i| (0..n_group).map(move |g| (i, g))).collect();
    let all_hands: Vec<usize> = (0..n_hand).collect();
    let residuals = |rows: &[usize], group: &Group, alignment: Option<&Alignment>, fit: &antenna::Solution| {
        let mut out = vec![Residual::default(); ns * n_window];
        let mut weights = vec![0.0; ns * n_window];
        // the variance of a visibility of unit weight, from channels next to each other
        let mut noise = vec![(0.0, 0usize); n_window];
        for &row in rows {
            let (i, j) = pair(row);
            let (Some(first), Some(second)) = (fit.stations[i].solved(), fit.stations[j].solved()) else { continue };
            let d = [second.phase - first.phase, second.delay - first.delay, second.rate - first.rate];
            let dt = data.time[row] - fit.time;
            for hand in 0..n_hand {
                for &band in &group.bands {
                    let Some((phase, delay)) = correction(row, hand, band, alignment) else { continue };
                    let window = hand * n_band + band;
                    let (mut sum, mut weight) = (Complex::new(0.0, 0.0), 0.0);
                    let mut last: Option<(Complex<f64>, f64)> = None;
                    for chan in 0..n_chan {
                        let at = cell(row, hand, band, chan);
                        let w = f64::from(data.weight[at]);
                        if w <= 0.0 {
                            last = None;
                            continue;
                        }
                        let nu = data.bands[band].channel(chan);
                        let model = phase - TAU * (nu - middle[band]) * delay + d[0]
                            - TAU * (nu - fit.freq) * d[1]
                            - TAU * nu * dt * d[2];
                        let vis = Complex::new(f64::from(data.vis[at].re), f64::from(data.vis[at].im));
                        let left = vis * Complex::from_polar(1.0, -model);
                        (sum, weight) = (sum + left * w, weight + w);
                        if let Some((before, wb)) = last {
                            noise[window].0 += (left - before).norm_sqr() / (1.0 / w + 1.0 / wb);
                            noise[window].1 += 1;
                        }
                        last = Some((left, w));
                    }
                    out[j * n_window + window].sum += sum;
                    out[i * n_window + window].sum += sum.conj();
                    weights[j * n_window + window] += weight;
                    weights[i * n_window + window] += weight;
                }
            }
        }
        for (k, r) in out.iter_mut().enumerate() {
            let (sum, pairs) = noise[k % n_window];
            r.variance = if pairs > 0 { sum / pairs as f64 * weights[k] } else { 0.0 };
        }
        out
    };
    type Fitted = Result<(antenna::Solution, Vec<Residual>)>;
    const KINDS: usize = 3;
    let fit_against = |reference: usize, alignment: Option<&Alignment>| -> Vec<Fitted> {
        let solve_options = SolveOptions { reference, limit: opt.limit, ..Default::default() };
        jobs.par_iter()
            .map(|&(interval, group)| {
                let scan = gather(&rows_of[interval], &groups[group], &all_hands, alignment);
                if !fittable(&scan) {
                    return Err(Error::Missing("two integrations on a baseline: no rate to fit".into()));
                }
                let solution = antenna::solve(&scan, &solve_options)?;
                let left = if aligning {
                    residuals(&rows_of[interval], &groups[group], alignment, &solution)
                } else {
                    Vec::new()
                };
                Ok((solution, left))
            })
            .collect()
    };
    let solved_in = |fits: &[Fitted]| {
        let solved = |s: &antenna::Solution| s.stations.iter().filter(|o| o.solved().is_some()).count() - 1;
        fits.iter().flatten().map(|f| solved(&f.0)).sum::<usize>()
    };
    let mut fitted = fit_against(reference, alignment.as_ref());
    if opt.reference.is_none() {
        // The station with the most visibilities is not the one to hang the others on if it is
        // the one that fails: a station is at fault in a fit where it has no solution, the
        // reference where its own rate is not unique, where it is not there, or where stations
        // are detected and none of them with it. The station with the fewest takes over if the
        // others then have more solutions.
        let mut faults = vec![0usize; ns];
        let lost = |solution: &antenna::Solution| {
            let alone = solution.stations.iter().filter(|o| o.solved().is_some()).count() <= 1;
            solution.stations.contains(&Outcome::Unsure(Why::Reference))
                || (alone && solution.stations.contains(&Outcome::Unsure(Why::Untied)))
        };
        for fit in &fitted {
            match fit {
                Ok((solution, _)) if !lost(solution) => {
                    let unsolved = |s: &usize| *s != reference && solution.stations[*s].solved().is_none();
                    (0..ns).filter(unsolved).for_each(|s| faults[s] += 1);
                }
                _ => faults[reference] += 1,
            }
        }
        let better = (0..ns).min_by_key(|s| (faults[*s], std::cmp::Reverse(count[*s]), *s)).unwrap_or(0);
        // bands and hands are aligned against the reference: another reference, another alignment
        let other = if aligning { align(&candidates, better) } else { None };
        if faults[better] < faults[reference] && (other.is_some() || !aligning) {
            let again = fit_against(better, other.as_ref());
            if solved_in(&again) > solved_in(&fitted) {
                notes.push(format!(
                    "reference station {}: {} has the most visibilities of the calibrator and no solution to hang \
                     the others on in {} of {} fits",
                    stations[better],
                    stations[reference],
                    faults[reference],
                    jobs.len()
                ));
                (reference, fitted) = (better, again);
                if aligning {
                    alignment = other;
                }
            }
        }
    }

    // 2. the solutions of each station in each group, connected
    let (mut solutions, mut failed, mut dropped) = (Vec::new(), Vec::new(), 0);
    let mut points: Vec<Vec<Point>> = vec![Vec::new(); ns * n_group];
    // the fit each solution of a series came from, and the covariance of each fit
    let mut origin: Vec<Vec<usize>> = vec![Vec::new(); ns * n_group];
    let mut covariances: Vec<Vec<f64>> = vec![Vec::new(); jobs.len()];
    let mut left: Vec<Vec<Vec<Residual>>> = vec![Vec::new(); ns * n_group];
    let spans: Vec<Interval> = rows_of
        .iter()
        .zip(&intervals)
        .map(|(rows, i)| match (rows.first(), rows.last()) {
            (Some(first), Some(last)) => Interval { start: data.time[*first], stop: data.time[*last] },
            _ => Interval { start: i.0, stop: i.1 },
        })
        .collect();
    for (job, (&(interval, group), fit)) in jobs.iter().zip(fitted).enumerate() {
        match fit {
            Err(e) => failed.push(Failed { interval, band: group, reason: e.to_string() }),
            Ok((solution, residuals)) => {
                dropped += solution.dropped.len();
                covariances[job] = solution.covariance.clone();
                for (station, outcome) in solution.stations.iter().enumerate() {
                    solutions.push(StationSolution {
                        interval,
                        band: group,
                        station,
                        time: solution.time,
                        outcome: *outcome,
                    });
                    if let Outcome::Solved(s) = outcome {
                        origin[station * n_group + group].push(job);
                        points[station * n_group + group].push(Point {
                            time: solution.time,
                            start: spans[interval].start,
                            stop: spans[interval].stop,
                            phase: s.phase,
                            delay: s.delay,
                            rate: s.rate,
                            sigma_phase: s.sigma_phase,
                            sigma_delay: s.sigma_delay,
                            sigma_rate: s.sigma_rate,
                        });
                        if station != reference && !residuals.is_empty() {
                            left[station * n_group + group]
                                .push(residuals[station * n_window..(station + 1) * n_window].to_vec());
                        }
                    }
                }
            }
        }
    }
    let mut series: Vec<Series> = points
        .into_par_iter()
        .enumerate()
        .map(|(k, points)| Series::connect(reference_frequency[k % n_group], points, &opt.connect))
        .collect();
    // runs too short to show what the phase does inside a gap show it together
    for group in 0..n_group {
        let of: Vec<usize> = (0..ns)
            .filter(|s| *s != reference)
            .map(|s| s * n_group + group)
            .filter(|k| matches!(series[*k].short, Some(Unseen::Walk(_))) && series[*k].points.len() > 1)
            .collect();
        let found = transfer::walk(&of.iter().map(|k| &series[*k]).collect::<Vec<_>>());
        for k in of {
            // (a station whose own rates ask for more than the usual allowance keeps that)
            let own = match series[k].short {
                Some(Unseen::Walk(own)) if own > transfer::WANDER => own,
                _ => 0.0,
            };
            series[k].short = Some(Unseen::Walk(found.max(own)));
        }
        // (the phase of the reference station is zero by definition: its walk is in the others)
        let reference = &mut series[reference * n_group + group];
        if let Some(Unseen::Walk(walk)) = &mut reference.short {
            *walk = 0.0;
        }
    }
    let coherence: Vec<Coherence> =
        (0..ns * n_group).filter_map(|k| align::coherence(k / n_group, k % n_group, &left[k])).collect();

    // 3. the sources, turned back by the phases of their stations
    let day = Epoch::<Utc>::new(data.day0, 0.0);
    let mut sources = Vec::new();
    for (role, s) in &wanted {
        let range = match (role, opt.target_channels) {
            (Role::Target, Some(range)) => range,
            _ => (0, n_chan),
        };
        let out_bands: Vec<Band> = data
            .bands
            .iter()
            .map(|b| {
                let width = b.ch_width * (range.1 - range.0) as f64;
                let freq = (b.channel(range.0) + b.channel(range.1 - 1)) / 2.0;
                Band { freq, ch_width: width, bandwidth: width, sideband: 1 }
            })
            .collect();
        let mut set = VisSet { mjd0: data.day0, ..Default::default() };
        let (mut left_out, mut scans, mut seen, mut sigmas) = (LeftOut::default(), Vec::new(), Vec::new(), Vec::new());
        // how a fitted offset takes the errors of the calibration: the normal matrix of the
        // offset, and its right-hand side for a unit error of every parameter of every fit and
        // of every measurement of the alignment
        let mut normal = [0.0; 3];
        let mut response = vec![[0.0; 2]; jobs.len() * ns * KINDS];
        let mut gap_response = vec![[0.0; 2]; jobs.len() * ns];
        // of a walk in the gaps of runs too short to be asked, per interval, wave and station
        let mut walk_response = vec![[0.0; 2]; intervals.len() * WAVES * ns];
        let measured: Vec<usize> = alignment.as_ref().map_or_else(Vec::new, |a| {
            a.offsets.iter().scan(0, |total, o| Some(std::mem::replace(total, *total + o.len()))).collect()
        });
        let mut aligned_response = vec![[0.0; 2]; 2 * alignment.as_ref().map_or(0, Alignment::measurements)];
        for row in (0..data.rows()).filter(|r| data.source[*r] == s.id) {
            let pair = pair(row);
            for band in 0..n_band {
                let group = group_of[band];
                let of = |station: usize| {
                    let series = &series[station * n_group + group];
                    series.value(data.time[row]).map_err(|why| if series.points.is_empty() { None } else { Some(why) })
                };
                let (first, second) = match (of(pair.0), of(pair.1)) {
                    (Ok(first), Ok(second)) => (first, second),
                    (Err(why), _) | (_, Err(why)) => {
                        match why {
                            None => left_out.unsolved += 1,
                            Some(Refused::Outside) => left_out.outside += 1,
                            Some(Refused::Unconnected) => left_out.unconnected += 1,
                        }
                        continue;
                    }
                };
                let (phase, delay) = (second.phase - first.phase, second.delay - first.delay);
                let (mut sum, mut weight, mut aligned) = (Complex::new(0.0, 0.0), 0.0, false);
                for hand in 0..n_hand {
                    let Some((own, own_delay)) = correction(row, hand, band, alignment.as_ref()) else { continue };
                    aligned = true;
                    for chan in range.0..range.1 {
                        let at = cell(row, hand, band, chan);
                        let w = f64::from(data.weight[at]);
                        if w > 0.0 {
                            let nu = data.bands[band].channel(chan);
                            let model = phase - TAU * (nu - reference_frequency[group]) * delay + own
                                - TAU * (nu - middle[band]) * own_delay;
                            let vis = Complex::new(f64::from(data.vis[at].re), f64::from(data.vis[at].im));
                            sum += vis * Complex::from_polar(w, -model);
                            weight += w;
                        }
                    }
                }
                if weight > 0.0 {
                    let freq = out_bands[band].freq;
                    let away = TAU * (freq - reference_frequency[group]);
                    // the noise of the solutions, and of the alignment in the hands that are averaged
                    let own = |station: usize| {
                        let Some(a) = alignment.as_ref() else { return 0.0 };
                        let hands = (0..n_hand).filter_map(|hand| a.at(station, hand, band, data.time[row]));
                        hands.map(|x| x[2] * x[2]).sum::<f64>().sqrt() / n_hand as f64
                    };
                    let sigma = |v: &doppio_fringe::transfer::Value, station: usize| {
                        v.sigma_phase.hypot(away * v.sigma_delay).hypot(own(station))
                    };
                    // seconds to wavelengths
                    let uvw = data.uvw[row].map(|x| x * freq);
                    let numbers = (data.baseline[row].0 as u16, data.baseline[row].1 as u16);
                    set.push(uvw, sum / weight, weight, data.time[row], numbers, band as u16);
                    let (wu, wv) = (weight * uvw[0], weight * uvw[1]);
                    normal = [normal[0] + wu * uvw[0], normal[1] + wu * uvw[1], normal[2] + wv * uvw[1]];
                    for (station, sign) in [(pair.0, -1.0), (pair.1, 1.0)] {
                        let q = station * n_group + group;
                        let Ok(shares) = series[q].shares(data.time[row]) else { continue };
                        // The same station error is in every baseline and channel that uses
                        // this gap. Sum their signed responses before forming the variance.
                        let [(first, _, _), (second, x, _)] = shares;
                        if let (true, Some(Unseen::Walk(diffusion))) = (first != second, series[q].short) {
                            // A walk pinned at both scans is a sum of independent sines. The
                            // delay is the same in all bands, so the bands add up.
                            let length = series[q].points[second].time - series[q].points[first].time;
                            let size = sign * TAU * series[q].freq * (2.0 * diffusion * length).sqrt();
                            for wave in 0..WAVES {
                                let turn = PI * (wave + 1) as f64;
                                let excursion = size * (turn * x).sin() / turn;
                                let at = (jobs[origin[q][first]].0 * WAVES + wave) * ns + station;
                                walk_response[at][0] += excursion * wu;
                                walk_response[at][1] += excursion * wv;
                            }
                        } else if first != second {
                            let at = origin[q][first] * ns + station;
                            let excursion = sign * series[q].between(first, x);
                            gap_response[at][0] += excursion * wu;
                            gap_response[at][1] += excursion * wv;
                        }
                        for (k, share, along) in shares {
                            let at = (origin[q][k] * ns + station) * KINDS;
                            let takes = [share, -share * away, -TAU * freq * along];
                            for (kind, c) in takes.into_iter().enumerate() {
                                response[at + kind][0] += sign * c * wu;
                                response[at + kind][1] += sign * c * wv;
                            }
                        }
                        // An error of the alignment of one band and hand is in the hands of this band
                        // that are averaged, and, through the calibrator's fit of all of them, in every
                        // band and hand by its share with the other sign.
                        let Some(a) = alignment.as_ref() else { continue };
                        let windows = (n_hand * groups[group].bands.len()) as f64;
                        for hand in 0..n_hand {
                            for &other in &groups[group].bands {
                                let Some(shares) = a.shares(station, hand, other, data.time[row]) else { continue };
                                let own = if other == band { 1.0 / n_hand as f64 } else { 0.0 };
                                for (k, share) in shares {
                                    let at = 2 * (measured[a.index(station, hand, other)] + k);
                                    let takes =
                                        [share * (own - 1.0 / windows), -share * own * TAU * (freq - middle[band])];
                                    for (kind, c) in takes.into_iter().enumerate() {
                                        aligned_response[at + kind][0] += sign * c * wu;
                                        aligned_response[at + kind][1] += sign * c * wv;
                                    }
                                }
                            }
                        }
                    }
                    scans.push(scan[row]);
                    seen.extend([pair.0, pair.1]);
                    sigmas.push(sigma(&first, pair.0).hypot(sigma(&second, pair.1)));
                } else if aligned {
                    left_out.flagged += 1;
                } else {
                    left_out.unsolved += 1;
                }
            }
        }
        // the scans of the set, numbered from 0
        let mut numbers = scans.clone();
        numbers.sort_unstable();
        numbers.dedup();
        set.scan = scans.iter().map(|s| numbers.binary_search(s).unwrap_or(0) as u32).collect();
        seen.sort_unstable();
        seen.dedup();
        sigmas.sort_by(f64::total_cmp);
        let weight: f64 = set.weight.iter().sum();
        let mean = set.time.iter().zip(&set.weight).map(|(t, w)| t * w).sum::<f64>() / weight.max(f64::MIN_POSITIVE);
        let (start, stop) =
            set.time.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), t| (a.min(*t), b.max(*t)));
        let frame = if s.equinox.trim().is_empty() { NO_FRAME.to_string() } else { s.equinox.trim().to_string() };
        let mut warnings = Vec::new();
        let total = set.len() + left_out.uncalibrated();
        if left_out.uncalibrated() > 0 {
            warnings.push(format!(
                "{} of {total} visibilities of {} are not calibrated and left out: {} outside the calibrator scans, \
                 {} in a gap that is not connected, {} of a station without solutions",
                left_out.uncalibrated(),
                s.name,
                left_out.outside,
                left_out.unconnected,
                left_out.unsolved
            ));
        }
        let frequencies = out_bands.iter().map(|b| b.freq);
        let info = VisInfo {
            format: data.format,
            source: s.name.clone(),
            ra: s.ra,
            dec: s.dec,
            equinox: equinox_of(&frame),
            frame,
            polarization: data.polarization,
            antennas: seen.iter().map(|k| stations[*k].clone()).collect(),
            frequency: [frequencies.clone().fold(f64::INFINITY, f64::min), frequencies.fold(0.0, f64::max)],
            start: day.shift(if set.is_empty() { 0.0 } else { start }),
            stop: day.shift(if set.is_empty() { 0.0 } else { stop }),
            epoch: day.shift(if set.is_empty() { 0.0 } else { mean }),
            flagged: left_out.flagged,
            scans: numbers.len(),
            warnings,
            calibrator: Some(calibrator.clone()),
            input: data.input.clone(),
        };
        sources.push(Calibrated {
            role: *role,
            known: known.filter(|_| *role == Role::Check),
            vis: set,
            info,
            bands: out_bands,
            left_out,
            integration,
            calibration_sigma: sigmas.get(sigmas.len() / 2).copied().unwrap_or(0.0),
            position_noise: {
                let det = normal[0] * normal[2] - normal[1] * normal[1];
                // the offset [rad] that a right-hand side moves the fit by
                let moved = |g: [f64; 2]| {
                    [
                        (normal[2] * g[0] - normal[1] * g[1]) / det / TAU,
                        (normal[0] * g[1] - normal[1] * g[0]) / det / TAU,
                    ]
                };
                let mut noise = [0.0; 3];
                let mut add = |a: [f64; 2], b: [f64; 2], covariance: f64| {
                    noise[0] += a[0] * b[0] * covariance;
                    noise[1] += a[0] * b[1] * covariance;
                    noise[2] += a[1] * b[1] * covariance;
                };
                let side = ns * KINDS;
                for g in gap_response.into_iter().filter(|g| *g != [0.0; 2]) {
                    let offset = moved(g);
                    add(offset, offset, 1.0);
                }
                // (half of the variance between two stations is that of the reference, which all share)
                for stations in walk_response.chunks(ns) {
                    let sum = stations.iter().fold([0.0; 2], |a, g| [a[0] + g[0], a[1] + g[1]]);
                    for g in stations.iter().chain([&sum]).filter(|g| **g != [0.0; 2]) {
                        let offset = moved(*g);
                        add(offset, offset, 0.5);
                    }
                }
                for (job, covariance) in covariances.iter().enumerate().filter(|(_, c)| !c.is_empty()) {
                    let takes: Vec<(usize, [f64; 2])> = (0..side)
                        .filter(|p| response[job * side + p] != [0.0; 2])
                        .map(|p| (p, moved(response[job * side + p])))
                        .collect();
                    for (p, a) in &takes {
                        takes.iter().for_each(|(q, b)| add(*a, *b, covariance[p * side + q]));
                    }
                }
                if let Some(a) = alignment.as_ref() {
                    for (at, o) in a.offsets.iter().flatten().enumerate() {
                        let (phase, delay) = (moved(aligned_response[2 * at]), moved(aligned_response[2 * at + 1]));
                        add(phase, phase, o.sigma_phase * o.sigma_phase);
                        add(delay, delay, o.sigma_delay * o.sigma_delay);
                    }
                }
                (*role != Role::Calibrator && det > 0.0 && noise.iter().all(|x| x.is_finite())).then_some(noise)
            },
        });
    }
    let mut result = PhaseRef {
        format: data.format,
        input: data.input.clone(),
        options: opt.clone(),
        polarization: data.polarization,
        hands: data.hands.clone(),
        parallel_hands: data.parallel_hands,
        stations,
        station_numbers: numbers,
        reference,
        bands: data.bands.clone(),
        band_numbers: data.band_numbers.clone(),
        groups: groups.iter().map(|g| g.bands.clone()).collect(),
        reference_frequency,
        n_chan,
        calibrator,
        day0: data.day0,
        intervals: spans,
        solutions,
        failed,
        dropped,
        series,
        mounts,
        alignment,
        cross_hands,
        coherence,
        sources,
        notes,
        warnings: data
            .warnings
            .iter()
            .cloned()
            .chain(made.iter().flat_map(|f| f.warnings.iter().cloned()))
            .chain(not_told)
            .chain(as_it_is)
            .chain(left_in)
            .collect(),
        feeds: made,
    };
    result.remarks(groups.iter().any(Group::gapped), &count);
    if let Some(run) = result.whole_run() {
        result.notes.push(run.summary());
        result.notes.extend(run.rest());
    }
    let by_run = result.whole_run();
    if let Some((rms, ratio, gaps)) = result.misses() {
        // (misses that the errors of the fits predict say nothing against them, however large:
        // two scans then decide little, and the whole run is asked)
        if result.misses_are_random() && result.misses_are_beyond_the_errors() {
            result.warnings.push(format!(
                "between its scans the calibrator's phases miss what the rates predict by {:.0} deg rms over {gaps} \
                 gaps, {ratio:.1} times the errors of the fits: that is what phases without any relation to the \
                 predictions give ({:.0} deg rms). The rates carry nothing from one scan to the next, and no \
                 --connect-sigma makes them; a shorter cycle, or a calibrator that is detected in less time, would",
                rms.to_degrees(),
                RANDOM_MISS.to_degrees()
            ));
        } else if result.misses_are_beyond_the_errors() && opt.connect.sigmas * rms >= PI {
            result.warnings.push(format!(
                "between its scans the calibrator's phases miss what the rates predict by {:.0} deg rms, {ratio:.1} \
                 times the errors of the fits: those do not hold what happens between scans, and the number of \
                 turns across a gap that two scans bridged with them is not certain; a shorter cycle would tell",
                rms.to_degrees()
            ));
        }
    }
    if let Some(run) = by_run.filter(WholeRun::rates_are_beyond_their_errors) {
        let opened = match run.reopened {
            0 => String::new(),
            n => format!(": {n} gaps that they bridged so were opened again"),
        };
        result.warnings.push(format!(
            "the rates of the calibrator's scans miss by more than their errors allow: by {:.1} times them or more \
             in half of the stations and bands, as the whole run finds, which takes the errors that much larger \
             (an atmosphere that moves the phase within a scan does that, or fits surer than they should be). Two \
             scans by themselves take the errors as stated{opened}",
            run.rates[1]
        ));
    }
    result.warnings.extend(result.unchecked_warning());
    // One noisy station can lose a whole turn per cycle while the median still looks good.
    // Give the worst case even with pair-only connection or when all pairs passed.
    let worst = result
        .series
        .iter()
        .enumerate()
        .filter(|(k, _)| k / n_group != reference)
        .map(|(k, s)| {
            let fitted = s.whole.as_ref().map_or(1.0, |w| w.rates);
            let scatter = s.rate_scatter().unwrap_or(0.0);
            (k, fitted.max(scatter), fitted > scatter)
        })
        .max_by(|a, b| a.1.total_cmp(&b.1));
    if let Some((k, factor, fitted)) = worst.filter(|(_, factor, _)| *factor >= 3.0) {
        let measure = if fitted { "the fitted rate errors are" } else { "successive rates differ by" };
        result.warnings.push(format!(
            "at {} in bands {:?}, {measure} {factor:.1} times the stated errors rms. Rapid drift or underestimated \
             noise can make even a connected run wrong by a turn per cycle. Check the phases on an independent source",
            result.stations[k / n_group],
            result.groups[k % n_group]
        ));
    }
    Ok(result)
}

/// A normal deviate (a 64-bit mix, and Box and Muller).
fn normal(state: &mut u64) -> f64 {
    let mut uniform = || {
        *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = *state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    };
    (-2.0 * (1.0 - uniform()).ln()).sqrt() * (TAU * uniform()).cos()
}

/// Read a file and calibrate it: [`Data::read_with`], then [`calibrate`]. Where bands or hands
/// are fitted together and no source is named to align them on, every source of the file is read.
pub fn phaseref(path: impl AsRef<Path>, opt: &Options) -> Result<PhaseRef> {
    let mut wanted = vec![opt.calibrator.as_str(), opt.target.as_str()];
    wanted.extend(opt.check.as_deref());
    wanted.extend(opt.align.as_deref());
    if opt.combine.hands() && matches!(opt.polarization, Some(Polarization::Product(_))) {
        return Err(Error::out_of_range(
            "phase referencing",
            "one polarization product and both hands fitted together: it is one or the other",
        ));
    }
    let sources = if opt.combine != Combine::None && opt.align.is_none() { None } else { Some(wanted.as_slice()) };
    let reading = Reading { polarization: opt.polarization, bands: &opt.bands, sources, apart: opt.combine.hands() };
    calibrate(&Data::read_with(path, &reading)?, opt)
}

impl Calibrated {
    /// The errors of an offset [rad], east and north: the larger of the Fisher and the bootstrap
    /// error, with what the noise of the calibration adds.
    pub fn total_error(&self, fit: &crate::image::PositionFit) -> [f64; 2] {
        let calibration = self.calibration_error().unwrap_or([0.0; 2]);
        [0, 1].map(|k| {
            let own = fit.bootstrap.as_ref().map_or(fit.fisher.sigma[k], |b| b.sigma[k].max(fit.fisher.sigma[k]));
            own.hypot(calibration[k])
        })
    }

    /// How far the check source is from where it is known to be [rad]: the position that was given,
    /// or its phase center.
    pub fn miss(&self, fit: &crate::image::PositionFit) -> [f64; 2] {
        let known = self.known.unwrap_or([0.0; 2]);
        [0, 1].map(|k| fit.offset[k] - known[k])
    }

    /// [`Calibrated::miss`] in units of its errors.
    pub fn in_sigmas(&self, fit: &crate::image::PositionFit) -> [f64; 2] {
        let (miss, total) = (self.miss(fit), self.total_error(fit));
        [0, 1].map(|k| miss[k] / total[k])
    }

    /// The fields that a check source has in the report of its position.
    pub fn add_miss_to(&self, position: &mut Value, fit: &crate::image::PositionFit) {
        let ([east, north], miss) = (self.in_sigmas(fit), self.miss(fit));
        position["offset_in_sigma"] = json!({ "east": east, "north": north });
        if self.known.is_some() {
            position["offset_from_known_position"] =
                json!({ "east_mas": miss[0] / doppio_image::MAS, "north_mas": miss[1] / doppio_image::MAS });
        }
    }

    /// The source as a UVFITS file of one source and one channel per band, which `doppio image`
    /// and `doppio position` read; it names the calibrator ([`Uvfits::calibrator`]). `antennas`:
    /// numbers and names for its antenna table.
    pub fn uvfits(&self, antennas: &[(i32, String)]) -> Uvfits {
        let (vis, n_band) = (&self.vis, self.bands.len());
        let day = Epoch::<Utc>::new(vis.mjd0, 0.0);
        let mut uv = Uvfits {
            object: self.info.source.clone(),
            telescope: String::new(),
            ra: self.info.ra,
            dec: self.info.dec,
            equinox: self.info.equinox,
            stokes: vec![match self.info.polarization {
                Polarization::I => 1,
                Polarization::Product(code) => code,
            }],
            n_chan: 1,
            bands: self.bands.clone(),
            antennas: antennas.to_vec(),
            time: Vec::new(),
            baseline: Vec::new(),
            uvw: Vec::new(),
            inttim: Vec::new(),
            source: Vec::new(),
            sources: Vec::new(),
            calibrator: self.info.calibrator.clone(),
            standing: None,
            data: Vec::new(),
        };
        let mut last = None;
        for i in 0..vis.len() {
            let key = (vis.time[i].to_bits(), vis.baseline[i]);
            if last != Some(key) {
                last = Some(key);
                let freq = self.bands[usize::from(vis.band[i])].freq;
                uv.time.push(day.shift(vis.time[i]));
                uv.baseline.push((i32::from(vis.baseline[i].0), i32::from(vis.baseline[i].1)));
                uv.uvw.push([vis.u[i], vis.v[i], vis.w[i]].map(|x| x / freq));
                uv.inttim.push(self.integration as f32);
                uv.source.push(0);
                uv.data.extend(std::iter::repeat_n([0.0f32; 3], n_band));
            }
            let at = uv.data.len() - n_band + usize::from(vis.band[i]);
            // a UVFITS file has the conjugate (`doppio::image`)
            uv.data[at] = [vis.vis[i].re as f32, -vis.vis[i].im as f32, vis.weight[i] as f32];
        }
        uv
    }
}

impl PhaseRef {
    pub fn source(&self, role: Role) -> Option<&Calibrated> {
        self.sources.iter().find(|s| s.role == role)
    }

    /// Antenna numbers and names, for [`Calibrated::uvfits`].
    pub fn antennas(&self) -> Vec<(i32, String)> {
        self.station_numbers.iter().copied().zip(self.stations.iter().cloned()).collect()
    }

    /// The gaps between the solutions of all stations but the reference, in all bands.
    pub fn connection(&self) -> Connection {
        let n_band = self.groups.len();
        let mut c = Connection::default();
        for series in self.series.iter().enumerate().filter(|(k, _)| k / n_band != self.reference).map(|(_, s)| s) {
            c.gaps += series.gaps.len();
            c.connected += series.count(Link::Connected);
            c.not_unique += series.count(Link::NotUnique);
            c.jumps += series.count(Link::Jump);
            c.by_run += series.by_run().0;
            c.jumps_by_run += series.by_run().1;
        }
        c
    }

    /// The wander of the phase that a gap has to allow for in a run too short to show it.
    fn allowed(&self) -> &'static str {
        match self.options.connect.stiffness {
            Some(_) => "the stiffness that was stated",
            None => "30 ps in the square root of an hour at each station",
        }
    }

    /// The walk that the errors inside the gaps of short runs are made with, for one station [ps in
    /// the square root of an hour]: the most over the stations and bands.
    fn wander_found(&self) -> Option<f64> {
        let walks = self.series.iter().filter(|s| s.points.len() > 1).filter_map(|s| match s.short {
            Some(Unseen::Walk(diffusion)) => Some((diffusion / 2.0 * 3600.0).sqrt() * 1e12),
            _ => None,
        });
        walks.reduce(f64::max)
    }

    /// Gaps that are bridged in runs of fewer than [`FEWEST`] solutions, where nothing in the data
    /// tells a wrong number of turns, and the fewest and the most solutions of those runs; `None`
    /// without any.
    pub fn unchecked(&self) -> Option<(usize, [usize; 2])> {
        let n_band = self.groups.len();
        let others = self.series.iter().enumerate().filter(|(k, _)| k / n_band != self.reference);
        let short = others.filter(|(_, s)| s.short.is_some()).map(|(_, s)| (s.count(Link::Connected), s.points.len()));
        short.filter(|(gaps, _)| *gaps > 0).fold(None, |all, (gaps, n)| {
            let (sum, [least, most]) = all.unwrap_or((0, [n, n]));
            Some((sum + gaps, [least.min(n), most.max(n)]))
        })
    }

    /// What [`PhaseRef::unchecked`] means for a position, in a sentence.
    pub fn unchecked_warning(&self) -> Option<String> {
        let (gaps, [least, most]) = self.unchecked()?;
        let scans = if least == most { least.to_string() } else { format!("{least} to {most}") };
        let connection = self.connection();
        Some(format!(
            "the number of turns of the calibrator's phase rests on {scans} calibrator scans and could not be checked \
             from the data ({gaps} of the {} bridged gaps; it takes {FEWEST} scans). It is right if the phase wanders \
             by no more than {}. One wrong turn moves the position by a whole fringe lobe",
            connection.connected,
            self.allowed()
        ))
    }

    /// How often the noise and the walk that the phases of a short run have inside its gaps
    /// ([`Series::short`]) move the highest point of the image of `source` to another lobe than that
    /// of `fit`: the share of [`LOBE_TRIALS`] draws, the walks per station and gap and alike in all bands.
    /// The visibilities of one or two scans have lobes that differ by little, and the errors of
    /// a position hold for the lobe it is in. `None` where no visibility is in such a gap.
    pub fn other_lobe(
        &self,
        source: &Calibrated,
        fit: &crate::image::PositionFit,
        image: &ImageOptions,
    ) -> Option<f64> {
        let mut group_of = vec![0; self.bands.len()];
        self.groups.iter().enumerate().for_each(|(g, bands)| bands.iter().for_each(|b| group_of[*b] = g));
        // per visibility: the sines of its gap at its time, and which walk of which station with
        // what size turns it; walks are told apart by station and by the scan that opens the gap
        let mut walks: Vec<(usize, u64)> = Vec::new();
        let mut index = |station: usize, scan: f64| {
            let key = (station, scan.to_bits());
            walks.iter().position(|w| *w == key).unwrap_or_else(|| {
                walks.push(key);
                walks.len() - 1
            })
        };
        let mut turns: Vec<(usize, usize, [f64; WAVES])> = Vec::new();
        for (row, (time, pair)) in source.vis.time.iter().zip(&source.vis.baseline).enumerate() {
            let group = group_of[source.vis.band[row] as usize];
            for (number, sign) in [(pair.0, -1.0), (pair.1, 1.0)] {
                let Some(station) = self.station_numbers.iter().position(|n| *n == i32::from(number)) else { continue };
                let series = &self.series[station * self.groups.len() + group];
                let Some(Unseen::Walk(diffusion)) = series.short.filter(|_| station != self.reference) else {
                    continue;
                };
                let Ok([(first, _, _), (second, x, _)]) = series.shares(*time) else { continue };
                if first == second || diffusion <= 0.0 {
                    continue;
                }
                let length = series.points[second].time - series.points[first].time;
                // (half of the variance is the station's, half that of the reference)
                let size = sign * TAU * series.freq * (diffusion * length).sqrt();
                let sines = std::array::from_fn(|wave| {
                    let turn = PI * (wave + 1) as f64;
                    size * (turn * x).sin() / turn
                });
                for walker in [station, self.reference] {
                    turns.push((row, index(walker, series.points[first].time), sines));
                }
            }
        }
        if turns.is_empty() {
            return None;
        }
        // the lobes: the maxima of the image that reach half of the highest, each at its place
        let vis = &source.vis;
        let natural = ImageOptions { weighting: doppio_image::Weighting::Natural, ..*image };
        let map = doppio_image::dirty_image(vis, &natural).ok()?;
        let place = |start: [f64; 2]| {
            let mut at = start;
            for _ in 0..5 {
                let (mut g, mut h) = ([0.0; 2], [0.0; 3]);
                for k in 0..vis.len() {
                    let v =
                        vis.vis[k] * Complex::from_polar(vis.weight[k], TAU * (vis.u[k] * at[0] + vis.v[k] * at[1]));
                    let (u, v_) = (TAU * vis.u[k], TAU * vis.v[k]);
                    g = [g[0] - u * v.im, g[1] - v_ * v.im];
                    h = [h[0] + u * u * v.re, h[1] + u * v_ * v.re, h[2] + v_ * v_ * v.re];
                }
                let det = h[0] * h[2] - h[1] * h[1];
                let step = [(h[2] * g[0] - h[1] * g[1]) / det, (h[0] * g[1] - h[1] * g[0]) / det];
                if !(det > 0.0 && step[0].hypot(step[1]) < map.cell) {
                    break;
                }
                at = [at[0] + step[0], at[1] + step[1]];
            }
            at
        };
        let n = map.n;
        let mut maxima: Vec<(f64, usize, usize)> = (1..n - 1)
            .flat_map(|y| (1..n - 1).map(move |x| (x, y)))
            .filter_map(|(x, y)| {
                let value = map.image[y * n + x];
                let around = (y - 1..=y + 1).flat_map(|b| (x - 1..=x + 1).map(move |a| (a, b)));
                let highest = around.into_iter().all(|(a, b)| map.image[b * n + a] <= value);
                (highest && value >= 0.5 * map.peak.value).then_some((value, x, y))
            })
            .collect();
        maxima.sort_by(|a, b| b.0.total_cmp(&a.0));
        maxima.truncate(doppio_image::fit::MAX_LOBES);
        let apart = 0.5 / vis.uv_max();
        let mut lobes = vec![fit.offset];
        for found in maxima
            .into_par_iter()
            .map(|(_, x, y)| {
                let (l, m) = map.offset(x as f64, y as f64);
                place([l, m])
            })
            .collect::<Vec<_>>()
        {
            if lobes.iter().all(|l| (l[0] - found[0]).hypot(l[1] - found[1]) > apart) {
                lobes.push(found);
            }
        }
        // what turns each visibility to each lobe, with its weight
        let turned: Vec<Vec<Complex<f64>>> = lobes
            .par_iter()
            .map(|at| {
                let to = |k: usize| Complex::from_polar(vis.weight[k], TAU * (vis.u[k] * at[0] + vis.v[k] * at[1]));
                (0..vis.len()).map(to).collect()
            })
            .collect();
        let noise: Vec<f64> = vis.weight.iter().map(|w| (fit.chi2_reduced / w).sqrt()).collect();
        let moved = |trial: usize| {
            let mut state = 0xD1B5_4A32_D192_ED03u64.wrapping_mul(trial as u64 + 1);
            let sizes: Vec<[f64; WAVES]> = walks.iter().map(|_| std::array::from_fn(|_| normal(&mut state))).collect();
            let mut phase = vec![0.0; vis.len()];
            for (row, walk, sines) in &turns {
                phase[*row] += sines.iter().zip(&sizes[*walk]).map(|(a, b)| a * b).sum::<f64>();
            }
            let mut seen = |k: usize| {
                let error = Complex::new(noise[k] * normal(&mut state), noise[k] * normal(&mut state));
                (vis.vis[k] + error) * Complex::from_polar(1.0, phase[k])
            };
            let seen: Vec<Complex<f64>> = (0..vis.len()).map(&mut seen).collect();
            let height = |lobe: &Vec<Complex<f64>>| {
                lobe.iter().zip(&seen).map(|(to, v)| v.re * to.re - v.im * to.im).sum::<f64>()
            };
            let first = height(&turned[0]);
            turned[1..].iter().any(|lobe| height(lobe) > first)
        };
        let others = (0..LOBE_TRIALS).into_par_iter().filter(|trial| moved(*trial)).count();
        Some(others as f64 / LOBE_TRIALS as f64)
    }

    /// Why a position is not given although one was fitted: [`PhaseRef::other_lobe`] is above
    /// [`LOBE_SHARE`].
    pub fn lobe_not_certain(
        &self,
        source: &Calibrated,
        fit: &crate::image::PositionFit,
        image: &ImageOptions,
    ) -> Option<String> {
        let share = self.other_lobe(source, fit, image).filter(|share| *share > LOBE_SHARE)?;
        Some(format!(
            "the lobe is not certain: the noise and what the calibrator's phase can do between its scans (up to {:.0} ps \
             in the square root of an hour at a station, as far as so few scans show) put the source in another \
             lobe in {:.0} % of the cases. More calibrator scans, or closer ones, would tell",
            self.wander_found().unwrap_or(0.0),
            (100.0 * share).max(1.0)
        ))
    }

    /// Why there is no position of `source` although one was fitted: it is not detected, or its lobe
    /// is not certain. (The calibrator sits at its phase center by construction.)
    pub fn withheld(
        &self,
        source: &Calibrated,
        fit: &crate::image::PositionFit,
        image: &ImageOptions,
    ) -> Option<String> {
        not_detected(fit).or_else(|| match source.role {
            Role::Calibrator => None,
            _ => self.lobe_not_certain(source, fit, image),
        })
    }

    /// The position of `source`, or why there is none. A source that is not detected has its fit, for
    /// [`not_detected`] to tell. An error only for options out of range.
    pub fn locate(&self, source: &Calibrated, image: &ImageOptions, fit: &crate::image::FitOptions) -> Result<Located> {
        if source.vis.is_empty() {
            return Ok(Err("no visibilities are calibrated".to_string()));
        }
        match crate::image::locate(&source.vis, image, fit) {
            Ok(found) if not_detected(&found.1).is_some() => Ok(Ok(found)),
            Ok(found) => Ok(match self.withheld(source, &found.1, image) {
                Some(reason) => Err(reason),
                None => Ok(found),
            }),
            Err(e @ Error::OutOfRange { .. }) => Err(e),
            Err(e) => Ok(Err(e.to_string())),
        }
    }

    /// The positions of all sources but the calibrator, in the order of the sources.
    pub fn locate_all(&self, image: &ImageOptions, fit: &crate::image::FitOptions) -> Result<Vec<Option<Located>>> {
        let one = |s: &Calibrated| (s.role != Role::Calibrator).then(|| self.locate(s, image, fit)).transpose();
        self.sources.iter().map(one).collect()
    }

    /// What speaks against the position `found` of `source`; `check`: that of the check source.
    pub fn trust(&self, source: &Calibrated, found: &Located, check: Option<&Located>) -> Trust {
        let unchecked = self.unchecked_warning();
        let (withheld, fit) = match found {
            Err(reason) => (Some(reason.clone()), None),
            Ok((_, fit)) => (not_detected(fit), Some(fit)),
        };
        let doubts = match fit.filter(|_| withheld.is_none() && source.role == Role::Target) {
            Some(fit) => {
                let check = self.source(Role::Check).zip(check.and_then(|found| found.as_ref().ok()));
                let check = check.filter(|(_, (_, fit))| not_detected(fit).is_none());
                let check = check.map(|(s, (_, fit))| {
                    let offset = s.miss(fit);
                    let (name, sigmas) = (s.info.source.as_str(), s.in_sigmas(fit));
                    Miss { name, offset, sigmas, given: s.known.is_some() }
                });
                doubts(fit, in_jy(fit), check)
            }
            None => Vec::new(),
        };
        Trust { withheld, doubts, unchecked }
    }

    /// [`PhaseRef::trust`] of every source, in their order; nothing for one without a position asked.
    pub fn trusts(&self, positions: &[Option<Located>]) -> Vec<Trust> {
        let check = self.sources.iter().position(|s| s.role == Role::Check).and_then(|i| positions[i].as_ref());
        let of = |(source, found): (&Calibrated, &Option<Located>)| {
            found.as_ref().map_or_else(Trust::default, |found| self.trust(source, found, check))
        };
        self.sources.iter().zip(positions).map(of).collect()
    }

    /// The solution table as it is written to a file: with what speaks against the positions.
    pub fn solutions_file(&self, trusts: &[Trust]) -> Value {
        let mut table = self.solutions_json();
        let of = |(source, trust): (&Calibrated, &Trust)| {
            let standing = trust.standing();
            json!({
                "source": source.info.source,
                "role": source.role.name(),
                "status": standing.as_ref().map(|s| s.status.to_lowercase()),
                "reason": standing.as_ref().map(|s| s.reason.as_str()),
            })
        };
        let others = self.sources.iter().zip(trusts).filter(|(s, _)| s.role != Role::Calibrator);
        table["positions"] = others.map(of).collect();
        table
    }

    /// What the whole run made of the gaps that two scans left open; `None` where it was not
    /// asked or two scans left none open.
    pub fn whole_run(&self) -> Option<WholeRun> {
        let n_band = self.groups.len();
        let others = self.series.iter().enumerate().filter(|(k, _)| k / n_band != self.reference);
        let asked: Vec<&Whole> = others.filter_map(|(_, s)| s.whole.as_ref()).filter(|w| w.tried > 0).collect();
        if asked.is_empty() {
            return None;
        }
        let median = |mut values: Vec<f64>| {
            values.sort_by(f64::total_cmp);
            values.get(values.len() / 2).copied().unwrap_or(0.0)
        };
        let fitted: Vec<&&Whole> = asked.iter().filter(|w| w.why.is_none()).collect();
        // the most that any of them asks: the shortest cycle, the longest scan, the widest band;
        // none where one of them is not decided by any
        let needs: Vec<Needed> = asked.iter().filter_map(|w| w.needed).collect();
        let most = |of: fn(&Needed) -> Option<f64>, least: bool| -> Option<f64> {
            let all: Option<Vec<f64>> = needs.iter().map(of).collect();
            all.map(|v| {
                v.into_iter().fold(if least { f64::INFINITY } else { 0.0 }, if least { f64::min } else { f64::max })
            })
        };
        let needed = needs.first().map(|first| Needed {
            cycle: most(|n| n.cycle, true),
            cycle_now: median(needs.iter().map(|n| n.cycle_now).collect()),
            scan: most(|n| n.scan, false),
            scan_now: median(needs.iter().map(|n| n.scan_now).collect()),
            bandwidth: most(|n| n.bandwidth, false),
            sigma: first.sigma,
            sigma_now: needs.iter().map(|n| n.sigma_now).fold(0.0, f64::max),
            two_scans: needs.iter().all(|n| n.two_scans),
            pair_target: PairTarget {
                cycle: most(|n| n.pair_target.cycle, true).filter(|c| needs.iter().all(|n| c.floor() > n.scan_now)),
                scan: most(|n| n.pair_target.scan, false).filter(|s| needs.iter().all(|n| s.ceil() < n.cycle_now)),
                bandwidth: most(|n| n.pair_target.bandwidth, false),
            },
        });
        let most_rates = fitted.iter().map(|w| w.rates).fold(1.0, f64::max);
        Some(WholeRun {
            tried: asked.iter().map(|w| w.tried).sum(),
            bridged: asked.iter().map(|w| w.bridged).sum(),
            jumps: asked.iter().map(|w| w.jumps).sum(),
            series: asked.len(),
            too_few: asked.len() - fitted.len(),
            walk: median(fitted.iter().map(|w| w.stiffness.walk).collect()),
            scatter: median(fitted.iter().map(|w| w.stiffness.scatter).collect()),
            rates: [
                fitted.iter().map(|w| w.rates).fold(f64::INFINITY, f64::min).min(most_rates),
                median(fitted.iter().map(|w| w.rates).collect()).max(1.0),
                most_rates,
            ],
            reopened: asked.iter().map(|w| w.reopened).sum(),
            cycle: median(asked.iter().map(|w| w.cycle).collect()),
            margin: asked[0].margin,
            allowed: self.allowed(),
            needed,
        })
    }

    /// How far the phases miss what the rates predict across the gaps between solutions, bridged
    /// or not: the rms of the misses [rad] (each within half a turn), of the misses over what
    /// their errors make them (a miss is within half a turn whatever its error: [`wrapped`]), and
    /// how many gaps that is of. The errors of the fits hold the noise of the scans; what the
    /// atmosphere does between scans is in the misses alone. `None` without gaps.
    pub fn misses(&self) -> Option<(f64, f64, usize)> {
        let n_band = self.groups.len();
        let others = self.series.iter().enumerate().filter(|(k, _)| k / n_band != self.reference);
        let gaps = others.flat_map(|(_, s)| &s.gaps).filter(|g| g.sigma > 0.0 && g.remainder.is_finite());
        let (n, miss, scaled) = gaps.fold((0usize, 0.0, 0.0), |(n, miss, scaled), g| {
            (n + 1, miss + g.remainder * g.remainder, scaled + g.remainder * g.remainder / wrapped(g.sigma))
        });
        (n > 0).then(|| ((miss / n as f64).sqrt(), (scaled / n as f64).sqrt(), n))
    }

    /// Whether the misses of [`PhaseRef::misses`] are beyond what the errors of the fits make
    /// them: [`BEYOND`] times or more, in enough gaps for that not to be chance (3 standard
    /// deviations of what that many give).
    pub fn misses_are_beyond_the_errors(&self) -> bool {
        self.misses().is_some_and(|(_, ratio, n)| beyond(ratio, n, 2.0))
    }

    /// Whether the misses of [`PhaseRef::misses`] are what phases without any relation to the
    /// predictions give: an rms of [`RANDOM_MISS`], or within two standard deviations of what
    /// that many random phases scatter by below it (from [`RANDOM_GAPS`] gaps on). The rates then
    /// carry nothing from one scan of the calibrator to the next.
    pub fn misses_are_random(&self) -> bool {
        self.misses().is_some_and(|(rms, _, n)| {
            // the rms of n phases spread evenly over a turn scatters by 0.447 / sqrt(n) of itself
            n >= RANDOM_GAPS && rms >= RANDOM_MISS * (1.0 - 2.0 * 0.447 / (n as f64).sqrt())
        })
    }

    /// Station solutions (the reference station apart) that are solved, weak (not detected),
    /// unsure (detected, and the fit is not to be trusted) and absent.
    pub fn outcomes(&self) -> [usize; 4] {
        let mut count = [0; 4];
        for s in self.solutions.iter().filter(|s| s.station != self.reference) {
            count[match s.outcome {
                Outcome::Solved(_) => 0,
                Outcome::Weak(_) => 1,
                Outcome::Unsure(_) => 2,
                Outcome::Absent => 3,
            }] += 1;
        }
        count
    }

    /// The unsure solutions by why, in the order of [`Why::ALL`].
    pub fn unsure(&self) -> [usize; 7] {
        let mut count = [0; 7];
        for s in self.solutions.iter().filter(|s| s.station != self.reference) {
            if let Outcome::Unsure(why) = s.outcome {
                count[Why::ALL.iter().position(|w| *w == why).unwrap_or(0)] += 1;
            }
        }
        count
    }

    /// Median one-sigma errors of the solved stations: phase [rad], delay [s], rate [s/s].
    pub fn typical_errors(&self) -> [f64; 3] {
        let solved = self.solutions.iter().filter(|s| s.station != self.reference).filter_map(|s| s.outcome.solved());
        let solved: Vec<&antenna::Station> = solved.collect();
        let median = |of: &dyn Fn(&antenna::Station) -> f64| {
            let mut values: Vec<f64> = solved.iter().map(|s| of(s)).collect();
            values.sort_by(f64::total_cmp);
            values.get(values.len() / 2).copied().unwrap_or(0.0)
        };
        [median(&|s| s.sigma_phase), median(&|s| s.sigma_delay), median(&|s| s.sigma_rate)]
    }

    fn stamp(&self, seconds: f64) -> String {
        Epoch::<Utc>::new(self.day0, 0.0).shift(seconds).to_string()
    }

    /// The solution table: every station of every calibrator interval and band, and every gap
    /// between two solutions with how it was connected.
    pub fn solutions_json(&self) -> Value {
        let n_band = self.groups.len();
        // one band by its number in the file; bands that were fitted together have none
        let band = |group: usize| match self.groups[group][..] {
            [one] => json!(self.band_numbers[one]),
            _ => Value::Null,
        };
        let bands = |group: usize| self.groups[group].iter().map(|b| self.band_numbers[*b]).collect::<Vec<_>>();
        let solution = |s: &StationSolution| {
            let mut row = json!({
                "interval": s.interval,
                "time": self.stamp(s.time),
                "seconds": s.time,
                "band": band(s.band),
                "station": self.stations[s.station],
                "status": match s.outcome {
                    Outcome::Solved(_) if s.station == self.reference => "reference",
                    Outcome::Solved(_) => "solved",
                    Outcome::Weak(_) => "weak",
                    Outcome::Unsure(why) => why.name(),
                    Outcome::Absent => "absent",
                },
            });
            match s.outcome {
                Outcome::Solved(x) => {
                    row["phase_deg"] = json!(x.phase.to_degrees());
                    row["delay_ns"] = json!(x.delay * 1e9);
                    row["rate_ps_per_s"] = json!(x.rate * 1e12);
                    row["phase_sigma_deg"] = json!(x.sigma_phase.to_degrees());
                    row["delay_sigma_ns"] = json!(x.sigma_delay * 1e9);
                    row["rate_sigma_ps_per_s"] = json!(x.sigma_rate * 1e12);
                    row["detection"] = json!(x.detection);
                }
                Outcome::Weak(detection) => row["detection"] = json!(detection),
                Outcome::Unsure(_) | Outcome::Absent => {}
            }
            row
        };
        let mut gaps = Vec::new();
        for (k, series) in self.series.iter().enumerate().filter(|(k, _)| k / n_band != self.reference) {
            for (g, (gap, pair)) in series.gaps.iter().zip(series.points.windows(2)).enumerate() {
                let mut row = json!({
                    "station": self.stations[k / n_band],
                    "band": band(k % n_band),
                    "from": self.stamp(pair[0].time),
                    "to": self.stamp(pair[1].time),
                    "seconds": pair[1].time - pair[0].time,
                    "link": match gap.link {
                        Link::Connected => "connected",
                        Link::NotUnique => "not unique",
                        Link::Jump => "jump",
                    },
                    "turns": gap.turns,
                    "remainder_deg": gap.remainder.to_degrees(),
                    "prediction_sigma_deg": gap.sigma.to_degrees(),
                });
                // what a run too short to be asked allows for on top
                if series.short.is_some() {
                    row["wander_allowed_deg"] = json!(gap.wander.to_degrees());
                }
                // a gap that its two scans left open: what the whole run made of it (the link above),
                // and by how much the next best turns are worse
                if let Some(decided) = series.whole.as_ref().and_then(|w| w.gaps[g]) {
                    row["whole_run"] = json!({"min_chi2": decided.margin});
                }
                gaps.push(row);
            }
        }
        let interval = |(k, i): (usize, &Interval)| json!({"interval": k, "start": self.stamp(i.start), "stop": self.stamp(i.stop), "seconds": [i.start, i.stop]});
        let failed = |f: &Failed| json!({"interval": f.interval, "band": band(f.band), "reason": f.reason});
        json!({
            "is": "station phase psi, delay tau and delay rate rho against the reference station: a signal at \
                   the frequency nu and the time t has the phase psi - 2 pi (nu - nu_ref) tau - 2 pi nu (t - t_ref) rho \
                   at a station, and a visibility that of its second station minus that of its first; a positive \
                   delay is a signal that is late",
            "calibrator": calibrator_json(&self.calibrator),
            "reference_station": self.stations[self.reference],
            "bands": (0..n_band)
                .map(|g| json!({"band": band(g), "bands": bands(g), "reference_frequency_hz": self.reference_frequency[g]}))
                .collect::<Vec<_>>(),
            "combined": self.options.combine.name(),
            "alignment": self.alignment_json(),
            "intervals": self.intervals.iter().enumerate().map(interval).collect::<Vec<_>>(),
            "solutions": self.solutions.iter().map(solution).collect::<Vec<_>>(),
            "gaps": gaps,
            "failed": self.failed.iter().map(failed).collect::<Vec<_>>(),
            "seconds_since": self.stamp(0.0),
            "input": self.input,
            "doppio_version": env!("CARGO_PKG_VERSION"),
        })
    }

    /// What was done, in numbers: the report of `doppio phaseref --json` without the positions.
    pub fn report(&self) -> Value {
        let connection = self.connection();
        let [solved, weak, unsure, absent] = self.outcomes();
        let why = self.unsure();
        let [phase, delay, rate] = self.typical_errors();
        let source = |s: &Calibrated| {
            let mut entry = json!({
                "name": s.info.source,
                "role": s.role.name(),
                "visibilities": s.vis.len(),
                "scans": s.info.scans,
                "left_out": {
                    "outside_calibrator_scans": s.left_out.outside,
                    "unconnected_gap": s.left_out.unconnected,
                    "station_without_solutions": s.left_out.unsolved,
                    "flagged_in_file": s.left_out.flagged,
                },
                "calibration_phase_sigma_deg": s.calibration_sigma.to_degrees(),
                "calibration_position_sigma_mas": s.calibration_error().map(|e| json!({
                    "east": e[0] / doppio_image::MAS,
                    "north": e[1] / doppio_image::MAS,
                    "is": "what the noise of the calibrator's solutions and of the alignment adds to the errors \
                           of an offset fitted to the visibilities, in quadrature",
                })),
                "warnings": s.info.warnings,
            });
            if let Some([east, north]) = s.known {
                let (ra, dec) = crate::image::sky_position(s.info.ra, s.info.dec, east, north);
                entry["known_position"] = json!({
                    "is": "where the check source is, given by the user: its offset in units of its errors is counted from here",
                    "ra_deg": ra.to_degrees(),
                    "dec_deg": dec.to_degrees(),
                    "east_mas": east / doppio_image::MAS,
                    "north_mas": north / doppio_image::MAS,
                });
            }
            entry
        };
        json!({
            "input": {
                "file": self.input,
                "format": self.format,
                "polarization": self.polarization.name(),
                "stations": self.stations,
                "bands": self.band_numbers,
                "channels": self.n_chan,
                "frequency_hz": self.reference_frequency,
            },
            "calibrator": calibrator_json(&self.calibrator),
            "reference_station": self.stations[self.reference],
            "combined": {
                "what": self.options.combine.name(),
                "hands": self.hands.iter().map(|code| Polarization::Product(*code).name()).collect::<Vec<_>>(),
                "fits_of_bands": self.groups.iter()
                    .map(|g| g.iter().map(|b| self.band_numbers[*b]).collect::<Vec<_>>()).collect::<Vec<_>>(),
                "gain_expected": ((self.hands.len() * self.groups[0].len()) as f64).sqrt(),
            },
            "feed_rotation": if self.mounts.is_empty() { Value::Null } else {
                json!({
                    "removed": true,
                    "mounts": self.mounts.iter().map(|(name, mount)| (name.clone(), json!(mount.name())))
                        .collect::<serde_json::Map<String, Value>>(),
                })
            },
            "alignment": self.alignment_json(),
            "coherence": self.coherence.iter().map(|c| json!({
                "station": self.stations[c.station],
                "bands": self.groups[c.group].iter().map(|b| self.band_numbers[*b]).collect::<Vec<_>>(),
                "figure": c.figure,
                "below_limit": c.figure < align::COHERENCE_LIMIT,
                "offsets_deg": c.offsets.iter().map(|x| x.map(f64::to_degrees)).collect::<Vec<_>>(),
            })).collect::<Vec<_>>(),
            "coherence_limit": align::COHERENCE_LIMIT,
            "feeds": self.feeds_json(),
            "cross_hands": self.cross_hands.as_ref().map(|c| json!({
                "is": "the amplitude of the cross hands (RL, LR) over that of the parallel hands (RR, LL) on the \
                       source of the alignment, the median over the baselines, bands and scans of a station: a \
                       few percent for circular feeds; above the limit RR and LL are not fitted together",
                "source": c.source,
                "limit": CROSS_LIMIT,
                "stations": c.stations.iter().enumerate().filter_map(|(s, x)| x.map(|x| json!({
                    "station": self.stations[s], "ratio": x.0, "measurements": x.1,
                }))).collect::<Vec<_>>(),
            })),
            "solutions": {
                "intervals": self.intervals.len(),
                "solution_interval_s": self.options.solint,
                "solved": solved,
                "weak": weak,
                "unsure": unsure,
                "unsure_why": Why::ALL.iter().zip(why).map(|(w, n)| (w.name().to_string(), json!(n))).collect::<serde_json::Map<String, Value>>(),
                "absent": absent,
                "failed_fits": self.failed.len(),
                "baselines_left_out": self.dropped,
                "detection_limit": self.options.limit,
                "median_phase_sigma_deg": phase.to_degrees(),
                "median_delay_sigma_ns": delay * 1e9,
                "median_rate_sigma_ps_per_s": rate * 1e12,
            },
            "connection": {
                "gaps": connection.gaps,
                "connected": connection.connected,
                "not_unique": connection.not_unique,
                "jumps": connection.jumps,
                "sigmas": self.options.connect.sigmas,
                "max_jump_deg": self.options.connect.max_jump.to_degrees(),
                "miss_rms_deg": self.misses().map(|m| m.0.to_degrees()),
                "miss_over_sigma_rms": self.misses().map(|m| m.1),
                "miss_gaps": self.misses().map(|m| m.2),
                "miss_is_random": self.misses_are_random(),
                "miss_is_beyond_the_errors": self.misses_are_beyond_the_errors(),
                "miss_rms_of_random_phases_deg": RANDOM_MISS.to_degrees(),
                "whole_run": self.whole_run().map(|w| w.json()),
                "unchecked": self.unchecked().map(|(gaps, [least, most])| json!({
                    "is": "gaps bridged in runs with too few calibrator scans for the data to show a wrong number \
                           of turns",
                    "gaps": gaps,
                    "calibrator_scans": { "least": least, "most": most },
                    "fewest_scans_to_check": FEWEST,
                    "allowed_for": self.allowed(),
                    "wander_found_ps_per_root_hour": self.wander_found(),
                    "warning": self.unchecked_warning(),
                })),
            },
            "sources": self.sources.iter().map(source).collect::<Vec<_>>(),
            "notes": self.notes,
            "warnings": self.warnings,
            "not_removed": "station errors that differ between the calibrator and the source (troposphere and \
                            ionosphere through the difference in elevation and direction), and the calibrator's \
                            position and structure; the check source shows their size",
            "doppio_version": env!("CARGO_PKG_VERSION"),
        })
    }

    /// What was made of linear feeds, as a table; null where the file has none.
    fn feeds_json(&self) -> Value {
        let Some(f) = &self.feeds else { return Value::Null };
        let mut rows = Vec::new();
        for station in f.linear() {
            for band in 0..f.xy.bands {
                for o in f.xy.of(station, 0, band) {
                    rows.push(json!({
                        "station": self.stations[station],
                        "band": self.band_numbers[band],
                        "scan": o.scan,
                        "time": self.stamp(o.time),
                        "seconds": o.time,
                        "phase_deg": o.phase.to_degrees(),
                        "delay_ns": o.delay * 1e9,
                        "phase_sigma_deg": o.sigma_phase.to_degrees(),
                        "delay_sigma_ns": o.sigma_delay * 1e9,
                    }));
                }
            }
        }
        let moved = |m: &align::Moved| {
            json!({
                "station": self.stations[m.station],
                "band": self.band_numbers[m.band],
                "from": self.stamp(m.from),
                "to": self.stamp(m.to),
                "phase_deg": m.phase.to_degrees(),
                "delay_ns": m.delay * 1e9,
                "sigmas": m.sigmas,
            })
        };
        let measurements: Vec<Value> = f
            .raw
            .iter()
            .map(|m| {
                let p = m.point;
                let measured = p.sigma_delay.is_finite();
                let center = if p.offset == 0.0 {
                    Some(p.phase)
                } else {
                    measured.then_some(p.phase + std::f64::consts::TAU * p.delay * p.offset)
                };
                json!({
                    "station": self.stations[m.station],
                    "band": self.band_numbers[m.band],
                    "source": f.track.sources[p.source],
                    "method": m.method,
                    "time": self.stamp(p.time),
                    "seconds": p.time,
                    "span_seconds": [p.span.0, p.span.1],
                    "frequency_hz": m.center_hz + p.offset,
                    "band_center_hz": m.center_hz,
                    "phase_deg": p.phase.to_degrees(),
                    "center_phase_deg": center.map(f64::to_degrees),
                    "phase_sigma_deg": p.sigma.to_degrees(),
                    "delay_ns": measured.then_some(p.delay * 1e9),
                    "delay_sigma_ns": measured.then_some(p.sigma_delay * 1e9),
                    "feed_angle_deg": m.angle.to_degrees(),
                    "elevation_deg": m.elevation.to_degrees(),
                })
            })
            .collect();
        let mut track = Vec::new();
        for station in f.linear() {
            for band in 0..f.track.bands {
                for p in f.track.of(station, band) {
                    track.push(json!({
                        "station": self.stations[station],
                        "band": self.band_numbers[band],
                        "source": f.track.sources[p.source],
                        "time": self.stamp(p.time),
                        "seconds": p.time,
                        "span_seconds": [p.span.0, p.span.1],
                        "phase_deg": p.phase.to_degrees(),
                        "phase_sigma_deg": p.sigma.to_degrees(),
                        "delay_ns": if p.sigma_delay.is_finite() { json!(p.delay * 1e9) } else { Value::Null },
                        "delay_sigma_ns": if p.sigma_delay.is_finite() { json!(p.sigma_delay * 1e9) } else { Value::Null },
                        "offset_mhz": p.offset / 1e6,
                    }));
                }
            }
        }
        let steps: Vec<Value> = f
            .track
            .steps
            .iter()
            .map(|s| {
                json!({
                    "station": self.stations[s.station],
                    "band": self.band_numbers[s.band],
                    "from": self.stamp(s.from),
                    "to": self.stamp(s.to),
                    "seconds": [s.from, s.to],
                    "phase_deg": s.phase.to_degrees(),
                    "sigmas": s.sigmas,
                    "before": f.track.sources.get(s.before),
                    "after": f.track.sources.get(s.after),
                })
            })
            .collect();
        let left_out: Vec<Value> = f
            .left_out
            .iter()
            .map(|w| {
                json!({
                    "station": self.stations[w.station],
                    "of": w.of,
                    "in_a_step": w.stepped,
                    "unmeasured": w.unmeasured,
                    "poor": w.poor,
                })
            })
            .collect();
        let tone = f.tone.as_ref().map_or(Value::Null, |t| {
            json!({
                "source": t.source,
                "sources": t.sources,
                "hand": t.hand.name(),
                "hand_borne_out": t.confirmed,
                "levels": t.levels.iter().map(|l| json!({
                    "station": self.stations[l.station],
                    "band": self.band_numbers[l.band],
                    "offset_deg": l.offset.to_degrees(),
                    "offset_sigma_deg": l.sigma.to_degrees(),
                    "offset_at": self.stamp(l.time),
                    "offset_deg_per_hour": l.rate.to_degrees() * 3600.0,
                    "scans": l.measurements,
                    "taken_out": l.taken,
                })).collect::<Vec<_>>(),
                "file": t.file,
                "bands": t.bands.iter().map(|(band, channels, freq, n)| json!({
                    "band": self.band_numbers[*band],
                    "channels": [channels.0, channels.1],
                    "frequency_hz": freq,
                    "integrations": if *n == usize::MAX { Value::Null } else { json!(n) },
                })).collect::<Vec<_>>(),
            })
        });
        json!({
            "is": "stations with linear feeds: the four products of their baselines were made into the circular \
                   hands RR and LL before anything else, R = (X + i exp(-i d) Y) / sqrt 2 and L = (X - i exp(-i d) Y) \
                   / sqrt 2, with the phase d by which the Y feed of a station is ahead of its X feed followed in \
                   time per station and band (track): on the scans of bright sources, on the scans of the \
                   calibrator with all products and bands of a baseline searched together, and on a target that \
                   is a circularly polarized tone. At a time it is the mean of the measurements around it (their \
                   line where they show a slope), within the steps that were found; what has no phase is left out",
            "measurements": measurements,
            "track": track,
            "steps": steps,
            "carried": f.track.carried.iter().map(|c| json!({
                "station": self.stations[c.station],
                "band": self.band_numbers[c.band],
                "from_band": self.band_numbers[c.from],
                "stretch": c.stretch,
                "level_deg": c.level.to_degrees(),
                "level_sigma_deg": c.sigma.to_degrees(),
                "measurements": c.measurements,
            })).collect::<Vec<_>>(),
            "delays": f.track.delays.iter().map(|d| json!({
                "station": self.stations[d.station],
                "band": self.band_numbers[d.band],
                "stretch": d.stretch,
                "delay_ns": d.delay * 1e9,
                "delay_sigma_ns": d.sigma * 1e9,
                "scans": d.measurements,
            })).collect::<Vec<_>>(),
            "left_out": left_out,
            "tone": tone,
            "step_limits": {"phase_deg": crate::xy::XY_STEP.to_degrees(), "sigmas": crate::xy::STEP_SIGMAS},
            "xy_poor_limit_deg": linear::XY_POOR.to_degrees(),
            "cross_hands_of": f.cross_of,
            "stations": f.stations.iter().enumerate().map(|(s, x)| json!({
                "station": self.stations[s],
                "feeds": x.kind.name(),
                "known_from": x.known.name(),
                "quarter_turn": x.turned,
            })).collect::<Vec<_>>(),
            "source": f.source,
            "chosen": f.chosen,
            "scans": f.xy.scans.iter().map(|s| json!({"start": self.stamp(s.0), "stop": self.stamp(s.1), "seconds": [s.0, s.1]})).collect::<Vec<_>>(),
            "xy": rows,
            "moved": f.xy.moved().iter().map(moved).collect::<Vec<_>>(),
            "moved_sigmas": align::MOVED_SIGMAS,
            "undetermined": f.undetermined.iter().map(|(station, band)| json!({
                "station": self.stations[*station], "band": self.band_numbers[*band],
            })).collect::<Vec<_>>(),
            "xy_sigma_limit_deg": linear::XY_SIGMA.to_degrees(),
            "xy_least_part": linear::XY_PART,
            "cross_hands_as_labeled": f.cross_as_labeled,
            "cross_hands_converted": f.cross_converted,
        })
    }

    /// A band and hand by name: `band 3 RR`.
    pub fn window(&self, hand: usize, band: usize) -> String {
        let hand =
            self.hands.get(hand).map_or_else(String::new, |code| format!(" {}", Polarization::Product(*code).name()));
        format!("band {}{}", self.band_numbers[band], if self.hands.len() > 1 { hand.as_str() } else { "" })
    }

    /// The alignment as a table: the scans, and every measurement of every station.
    fn alignment_json(&self) -> Value {
        let Some(a) = &self.alignment else { return Value::Null };
        let mut rows = Vec::new();
        for station in (0..self.stations.len()).filter(|s| *s != a.reference) {
            for hand in 0..a.hands {
                for band in 0..a.bands {
                    for o in a.of(station, hand, band) {
                        rows.push(json!({
                            "station": self.stations[station],
                            "band": self.band_numbers[band],
                            "hand": Polarization::Product(self.hands[hand]).name(),
                            "scan": o.scan,
                            "time": self.stamp(o.time),
                            "seconds": o.time,
                            "phase_deg": o.phase.to_degrees(),
                            "delay_ns": o.delay * 1e9,
                            "phase_sigma_deg": o.sigma_phase.to_degrees(),
                            "delay_sigma_ns": o.sigma_delay * 1e9,
                        }));
                    }
                }
            }
        }
        let moved = |m: &align::Moved| {
            json!({
                "station": self.stations[m.station],
                "band": self.band_numbers[m.band],
                "hand": Polarization::Product(self.hands[m.hand]).name(),
                "from": self.stamp(m.from),
                "to": self.stamp(m.to),
                "phase_deg": m.phase.to_degrees(),
                "delay_ns": m.delay * 1e9,
                "sigmas": m.sigmas,
            })
        };
        json!({
            "is": "what the electronics of a station add in a band and hand, against the reference station and \
                   apart from what all bands and hands that are fitted together share: a phase at the middle of \
                   the band and a delay, taken out of every source before the fit; linear in time between two \
                   scans, constant before the first and after the last",
            "source": a.source,
            "chosen": a.chosen,
            "scans": a.scans.iter().map(|s| json!({"start": self.stamp(s.0), "stop": self.stamp(s.1), "seconds": [s.0, s.1]})).collect::<Vec<_>>(),
            "stations": (0..self.groups.len()).flat_map(|g| a.aligned(self.stations.len(), &self.groups[g])).map(|s| self.stations[s].clone())
                .collect::<std::collections::BTreeSet<_>>(),
            "offsets": rows,
            "moved": a.moved().iter().map(moved).collect::<Vec<_>>(),
            "moved_sigmas": align::MOVED_SIGMAS,
            "on_calibrator": a.source == self.calibrator.name,
            "missed": {
                "is": "bands and hands that a station is aligned in and has no solution of in a scan of the \
                       alignment: there its alignment is what its other scans give",
                "list": a.missed(self.stations.len(), &self.groups.iter().flatten().copied().collect::<Vec<_>>()).iter().map(|(station, scan, without)| json!({
                    "station": self.stations[*station],
                    "scan": scan,
                    "without": without.iter().map(|(hand, band)| self.window(*hand, *band)).collect::<Vec<_>>(),
                })).collect::<Vec<_>>(),
            },
            "left_out": a.left_out.iter().map(|(station, (from, to))| json!({
                "station": self.stations[*station], "start": self.stamp(*from), "stop": self.stamp(*to),
            })).collect::<Vec<_>>(),
        })
    }

    /// The notes and warnings on what was fitted together: the mounts, the scans of the
    /// alignment, what it left out, where it moved, and the stations whose bands and hands do not
    /// add up. `count`: the visibilities of the calibrator that each station has.
    fn remarks(&mut self, gapped: bool, count: &[usize]) {
        if !self.mounts.is_empty() {
            let mut by_mount: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
            self.mounts.iter().for_each(|(name, mount)| by_mount.entry(mount.name()).or_default().push(name));
            let list: Vec<String> =
                by_mount.iter().map(|(mount, names)| format!("{mount} {}", names.join(" "))).collect();
            self.notes.push(format!(
                "the rotation of the feeds is taken out, by mount: {}; a mount that the file has wrong can be named",
                list.join(", ")
            ));
        }
        let Some(a) = &self.alignment else { return };
        let clock = |t: f64| self.stamp(t).split('T').nth(1).map_or_else(String::new, |x| x.chars().take(8).collect());
        let scans: Vec<String> = a.scans.iter().map(|s| format!("{} to {}", clock(s.0), clock(s.1))).collect();
        let shown = if scans.len() > 6 {
            format!("{} scans from {} to {}", scans.len(), clock(a.scans[0].0), clock(a.scans[scans.len() - 1].1))
        } else {
            format!("its scan{} of {}", if scans.len() == 1 { "" } else { "s" }, scans.join(", "))
        };
        let mut notes = vec![format!(
            "bands and hands are aligned on {} ({}): {shown}. What the electronics of a station add to each band \
             and hand is taken to be the same on every source, linear in time between two scans and constant \
             outside them",
            a.source,
            if a.chosen {
                "chosen: its alignment has the smallest errors over the stations, bands and hands"
            } else {
                "as named"
            },
        )];
        if gapped && self.options.combine.bands() {
            notes.push(
                "the bands leave gaps between them: a delay across them is ambiguous by one over their spacing, \
                 settled by the delay each band has by itself or refused (delay_ambiguous)"
                    .into(),
            );
        }
        let (mut warnings, mut partial) = (Vec::new(), Vec::new());
        for group in &self.groups {
            let aligned = a.aligned(self.stations.len(), group);
            // (a station that the calibrator has and the alignment does not)
            let lacking = |s: &usize| !aligned.contains(s) && count[*s] > 0;
            let names: Vec<&str> =
                (0..self.stations.len()).filter(lacking).map(|s| self.stations[s].as_str()).collect();
            if !names.is_empty() {
                warnings.push(format!(
                    "{} {} no scan of {} in which {} solved in a band and hand by itself{}: not aligned, and left out",
                    names.join(", "),
                    if names.len() == 1 { "has" } else { "have" },
                    a.source,
                    if names.len() == 1 { "it is" } else { "they are" },
                    if self.groups.len() > 1 {
                        format!(" in band {}", self.band_numbers[group[0]])
                    } else {
                        String::new()
                    }
                ));
            }
            // aligned in some and not in others: those are left out of its fits
            for s in aligned.iter().filter(|s| **s != a.reference) {
                let lacking = a.lacking(*s, group);
                if !lacking.is_empty() {
                    let list: Vec<String> = lacking.iter().map(|(hand, band)| self.window(*hand, *band)).collect();
                    partial.push(format!("{} without {}", self.stations[*s], list.join(", ")));
                }
            }
        }
        if !partial.is_empty() {
            notes.push(format!(
                "aligned in the bands and hands that {} has a solution in by itself, and fitted in those: {}",
                a.source,
                partial.join("; ")
            ));
        }
        // a scan that lacks bands or hands of a station, or that could not be used for it
        let all_bands: Vec<usize> = self.groups.iter().flatten().copied().collect();
        let mut by_station: BTreeMap<usize, Vec<String>> = BTreeMap::new();
        for (station, scan, without) in a.missed(self.stations.len(), &all_bands) {
            let list: Vec<String> = without.iter().map(|(hand, band)| self.window(*hand, *band)).collect();
            let (from, to) = a.scans[scan];
            by_station.entry(station).or_default().push(format!(
                "{} in its scan of {} to {}",
                if list.len() > 6 { format!("{} bands and hands", list.len()) } else { list.join(", ") },
                clock(from),
                clock(to)
            ));
        }
        for (station, lists) in by_station {
            let shown = if lists.len() > 4 {
                format!("{}, and in {} more scans", lists[..3].join("; "), lists.len() - 3)
            } else {
                lists.join("; ")
            };
            warnings.push(format!(
                "{} has no solution on {} in {shown}: there its alignment is what its other scans give, and a change \
                 in those bands and hands goes unseen",
                self.stations[station], a.source
            ));
        }
        for (station, (from, to)) in &a.left_out {
            warnings.push(format!(
                "the scan of {} of {} to {} is not used for {}: it has none of the bands and hands of the scans \
                 before it, and nothing ties the two together",
                a.source,
                clock(*from),
                clock(*to),
                self.stations[*station]
            ));
        }
        if a.source == self.calibrator.name {
            notes.push(
                "the alignment is measured on the calibrator itself: the coherence is then 1 by construction and \
                 checks nothing; a scan of another bright source (--align) makes it a check"
                    .into(),
            );
        }
        let moved = a.moved();
        let mut told = Vec::new();
        for m in &moved {
            if told.contains(&m.station) {
                continue;
            }
            told.push(m.station);
            let more = moved.iter().filter(|other| other.station == m.station).count() - 1;
            warnings.push(format!(
                "the alignment of {} in {} moved by {:.0} deg and {:.2} ns between {} and {}, {:.0} times its \
                 errors{}: it is taken to go linearly from one to the other, which nothing shows",
                self.stations[m.station],
                self.window(m.hand, m.band),
                m.phase.to_degrees(),
                m.delay * 1e9,
                clock(m.from),
                clock(m.to),
                m.sigmas,
                if more > 0 { format!(" ({more} more of its bands and hands moved too)") } else { String::new() },
            ));
        }
        for c in self.coherence.iter().filter(|c| c.figure < align::COHERENCE_LIMIT) {
            let worst = c
                .offsets
                .iter()
                .enumerate()
                .filter_map(|(k, x)| x.map(|x| (k, x)))
                .max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()));
            let worst = worst.map_or_else(String::new, |(k, x)| {
                format!("; the furthest off is {} at {:.0} deg", self.window(k / a.bands, k % a.bands), x.to_degrees())
            });
            // hands that were joined on the word of their labels: linear feeds do this too
            let unchecked = self.hands.len() > 1 && self.cross_hands.is_none();
            let feeds = if unchecked {
                "; so do feeds that are not circular, which this file has no cross hands to tell (--combine bands \
                 joins the bands of one hand)"
            } else {
                ""
            };
            warnings.push(format!(
                "the {} of {} add up to {:.2} of what they have one by one, below {:.2}: the alignment \
                 does not hold on the calibrator{worst}{feeds}",
                match (&self.groups[c.group][..], self.hands.len()) {
                    ([one], _) => format!("hands of band {}", self.band_numbers[*one]),
                    (_, 1) => "bands".to_string(),
                    _ => "bands and hands".to_string(),
                },
                self.stations[c.station],
                c.figure,
                align::COHERENCE_LIMIT,
            ));
        }
        self.notes.extend(notes);
        self.warnings.extend(warnings);
    }
}

/// A synthetic phase-referencing run ([`doppio_image::synth::Array::nod`]) as the tables of a
/// FITS-IDI file and its visibilities, for [`doppio_io::idi::write`]: tests and examples run the
/// commands on what a correlator would have written. `stations`: a name for each; `start`: the
/// time the run starts at. The weights are `1 / sigma^2` of a channel (1 without noise). The one
/// hand is RR and the mounts are equatorial: no rotation of the feeds ([`synthetic_hands`] has it).
pub fn synthetic_idi(run: &Nodded, stations: &[&str], start: Epoch<Utc>) -> (Idi, Visibilities) {
    let rdate = Epoch::<Utc>::new(start.day(), 0.0);
    let mut idi = Idi::new("SYNTH", "NODDING", rdate);
    idi.stokes = vec![-1];
    idi.n_chan = run.channels;
    let width = run.channel_width;
    idi.bands = run
        .freq
        .iter()
        .map(|freq| Band { freq: *freq, ch_width: width, bandwidth: width * run.channels as f64, sideband: 1 })
        .collect();
    // the Earth of the run is turned to where the date has it: what the file states then agrees
    // with its projections, as in a correlator's file
    let (sin, cos) = (run.sidereal_time - sidereal_time(start.mjd())).sin_cos();
    let turned = |p: [f64; 3]| [p[0] * cos - p[1] * sin, p[0] * sin + p[1] * cos, p[2]];
    idi.antennas = (0..run.stations)
        .map(|k| Antenna {
            no: k as i32 + 1,
            name: stations.get(k).map_or_else(|| format!("S{:02}", k + 1), |s| s.to_string()),
            xyz: run.positions.get(k).copied().map_or([0.0; 3], turned),
            velocity: [0.0; 3],
            // equatorial: feeds that do not turn, as these visibilities have none that do
            mount: 1,
            axis_offset: 0.0,
        })
        .collect();
    let source = |(k, s): (usize, &doppio_image::synth::Pointing)| Source {
        id: k as i32 + 1,
        name: s.name.clone(),
        ra: s.ra,
        dec: s.dec,
        equinox: "J2000".into(),
    };
    idi.sources = run.sources.iter().enumerate().map(source).collect();
    let n_band = run.freq.len();
    let weight = if run.sigma > 0.0 { (1.0 / (run.sigma * run.sigma)) as f32 } else { 1.0 };
    let vis = Visibilities {
        stokes: -1,
        n_band,
        n_chan: run.channels,
        time: run.time.iter().map(|t| start.shift(*t)).collect(),
        baseline: run.baseline.iter().map(|b| (i32::from(b.0), i32::from(b.1))).collect(),
        source: run.source.iter().map(|s| *s as i32 + 1).collect(),
        inttim: vec![run.integration as f32; run.rows()],
        // station 1 minus station 2, as the file counts
        uvw: run.uvw.clone(),
        weight: vec![weight; run.rows() * n_band],
        data: run.vis.iter().map(|v| [v.re as f32, v.im as f32]).collect(),
    };
    (idi, vis)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A correlator's file has both hands, not aligned: one is read where nothing is asked for,
    /// and their mean, where it is asked for, comes with a warning.
    #[test]
    fn one_hand_is_read_where_nothing_is_asked_for() {
        let (chosen, notes, warnings) = choose(&[-1, -2, -3, -4], None);
        assert!(chosen == Polarization::Product(-1) && notes[0].contains("RR alone") && warnings.is_empty());
        let (chosen, notes, warnings) = choose(&[-1, -2], Some(Polarization::I));
        assert!(chosen == Polarization::I && notes.is_empty() && warnings[0].contains("RR and LL are averaged"));
        // what is asked for is read; Stokes I of a file is I; the only hand is that hand
        assert_eq!(choose(&[-1, -2], Some(Polarization::Product(-2))), (Polarization::Product(-2), vec![], vec![]));
        assert_eq!(choose(&[1], None), (Polarization::I, vec![], vec![]));
        assert_eq!(choose(&[1], Some(Polarization::I)), (Polarization::I, vec![], vec![]));
        assert_eq!(choose(&[-2], None), (Polarization::Product(-2), vec![], vec![]));
        assert_eq!(choose(&[-6, -5], None).0, Polarization::Product(-5));
    }
}

/// What the two hands of a synthetic run differ by, for [`synthetic_hands`].
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Hands {
    /// The mount of every station; a station past the list is alt-azimuth.
    pub mounts: Vec<Mount>,
    /// What the electronics of a station add in a band and hand: a phase [rad] at the middle of
    /// the band and a delay [s], `electronics[(station * 2 + hand) * bands + band]` with the
    /// hands RR, LL. Empty: nothing.
    pub electronics: Vec<[f64; 2]>,
    /// The same per second of the run: electronics that drift. Empty: they do not.
    pub drift: Vec<[f64; 2]>,
    /// Noise of the real and of the imaginary part of every visibility of a hand [Jy], and the
    /// seed of its realization.
    pub sigma: f64,
    pub seed: u64,
    /// The cross hands of circular feeds, as a fraction of the parallel hands.
    pub leakage: f64,
    /// Linear feeds under the labels of circular ones.
    pub linear: bool,
    /// From here on the feeds are simulated one by one ([`crate::feed::response`]) where any of
    /// the four is given, and `leakage` is not used. The kind of the feeds of every station; a
    /// station past the list is linear with `linear`, else circular.
    pub feeds: Vec<Kind>,
    /// What each hand of a station takes of its other hand, first and second hand; a station past
    /// the list leaks nothing.
    pub leak: Vec<[Complex<f64>; 2]>,
    /// The linear polarization of every source of the run as fractions of its flux, Q and U
    /// (north-south against east-west, and the diagonals); a source past the list has none.
    pub polarization: Vec<[f64; 2]>,
    /// The angle [rad] by which the feeds of a station are turned in its dish beyond the feed
    /// angle of its mount; a station past the list is not turned.
    pub turned: Vec<f64>,
    /// The circular polarization of every source as a fraction of its flux, positive for the
    /// hand R ([`feed::polarized`]); a source past the list has none.
    pub circular: Vec<f64>,
    /// Electronics that are set anew: from `time` [s of the run] on, a hand of a station has
    /// `change[band]` more (phase [rad] at the middle of the band, delay [s]); a band past the
    /// list has what the last one has.
    pub steps: Vec<Reset>,
}

/// A step of the electronics of one hand of a station ([`Hands::steps`]).
#[derive(Clone, Debug, PartialEq)]
pub struct Reset {
    pub station: usize,
    pub hand: usize,
    pub time: f64,
    pub change: Vec<[f64; 2]>,
}

impl Hands {
    /// The feed angle [rad] of a station of `mount` at the latitude `lat` that sees a source of
    /// declination `dec` at the hour angle `hour` and the elevation `elevation` [rad]: the
    /// formulas of the textbooks, apart from the vectors of [`crate::feed`].
    pub fn feed_angle(mount: Mount, lat: f64, dec: f64, hour: f64, elevation: f64) -> f64 {
        let ((sl, cl), (sd, cd), (sh, ch)) = (lat.sin_cos(), dec.sin_cos(), hour.sin_cos());
        let parallactic = (cl * sh).atan2(sl * cd - cl * sd * ch);
        match mount {
            Mount::AltAz => parallactic,
            Mount::Equatorial => 0.0,
            Mount::XyEast => ch.atan2(sd * sh),
            Mount::XyNorth => (-sl * sh).atan2(cl * cd + sl * sd * ch),
            Mount::NasmythRight => parallactic + elevation,
            Mount::NasmythLeft => parallactic - elevation,
        }
    }
}

/// A synthetic run as a FITS-IDI file with RR and LL, for [`doppio_io::idi::write_products`]:
/// the visibilities of `run` (without noise) in each hand with the rotation of the feeds, the
/// electronics and noise of its own. The feed angle `chi` of a station is in its phase as `-chi`
/// in RR and `+chi` in LL ([`crate::feed`]).
pub fn synthetic_hands(run: &Nodded, hands: &Hands, stations: &[&str], start: Epoch<Utc>) -> (Idi, Vec<Visibilities>) {
    synthetic_products(run, hands, stations, start, &[-1, -2])
}

/// [`synthetic_hands`] for any of the four products of two hands, by their Stokes codes: RR, LL,
/// RL, LR (-1 to -4), or the same four under the labels of linear feeds, XX, YY, XY, YX (-5 to
/// -8). With [`Hands::feeds`] and what follows it the feeds are simulated one by one. The cross hands of circular feeds are the parallel hands times
/// [`Hands::leakage`]; with [`Hands::linear`] the feeds are linear ones under these labels, and
/// every product is what a source that is not polarized gives them: the cosine of the angle
/// between the feeds of the two stations in the parallel hands, its sine in the cross hands.
pub fn synthetic_products(
    run: &Nodded,
    hands: &Hands,
    stations: &[&str],
    start: Epoch<Utc>,
    codes: &[i32],
) -> (Idi, Vec<Visibilities>) {
    let (n_band, n_chan) = (run.freq.len(), run.channels);
    let mount = |station: usize| hands.mounts.get(station).copied().unwrap_or(Mount::AltAz);
    // the stations where the file has them, and the sky where the date has it: the hour angles
    // and the latitudes of the textbook formulas
    let tables = synthetic_idi(run, stations, start).0;
    let place: Vec<(f64, f64)> = tables
        .antennas
        .iter()
        .map(|a| {
            let geodetic =
                doppio_station::geodesy::geodetic_from_itrs(doppio_core::Vec3::new(a.xyz[0], a.xyz[1], a.xyz[2]));
            (geodetic.lat, geodetic.lon)
        })
        .collect();
    let day = start.day();
    let since = |time: f64| (start.mjd() - f64::from(day)) * 86400.0 + time;
    let sky = Sky::new(day, since(run.time.last().copied().unwrap_or(0.0) / 2.0));
    let middle = |band: usize| run.frequency(band, 0) + run.channel_width * (n_chan - 1) as f64 / 2.0;
    let one_by_one = !(hands.feeds.is_empty()
        && hands.leak.is_empty()
        && hands.polarization.is_empty()
        && hands.turned.is_empty()
        && hands.circular.is_empty());
    let mut out = Vec::new();
    for &code in codes {
        let mut one = run.clone();
        // the hand of the first station and of the second
        let of = match code {
            -1 | -5 => [0, 0],
            -2 | -6 => [1, 1],
            -3 | -7 => [0, 1],
            _ => [1, 0],
        };
        let sign = of.map(|hand| feed::hand(-1 - hand as i32).unwrap_or(0.0));
        for row in 0..one.rows() {
            let ((a, b), time) = (one.baseline[row], one.time[row]);
            let (a, b) = (usize::from(a) - 1, usize::from(b) - 1);
            let source = &one.sources[one.source[row]];
            let toward = sky.toward(source.ra, source.dec, since(time));
            let dec = toward.z.asin();
            let angle = |station: usize| {
                let (lat, lon) = place[station];
                let hour = lon - toward.y.atan2(toward.x);
                let elevation = (lat.sin() * dec.sin() + lat.cos() * dec.cos() * hour.cos()).asin();
                Hands::feed_angle(mount(station), lat, dec, hour, elevation)
            };
            // what the feeds make of a source that is not polarized: a factor and a turn
            let (factor, turn) = match (hands.linear, of[0] == of[1]) {
                _ if one_by_one => {
                    let station = |k: usize| {
                        let kind = hands.feeds.get(k).copied().unwrap_or(if hands.linear {
                            Kind::Linear
                        } else {
                            Kind::Circular
                        });
                        let leak = hands.leak.get(k).copied().unwrap_or([Complex::new(0.0, 0.0); 2]);
                        let one = Complex::new(1.0, 0.0);
                        let turned = hands.turned.get(k).copied().unwrap_or(0.0);
                        feed::times(&[[one, leak[0]], [leak[1], one]], &feed::response(kind, angle(k) + turned))
                    };
                    let [q, u] = hands.polarization.get(one.source[row]).copied().unwrap_or([0.0; 2]);
                    let sky = feed::polarized(q, u, hands.circular.get(one.source[row]).copied().unwrap_or(0.0));
                    let product = feed::products(&station(a), &sky, &station(b))[of[0]][of[1]];
                    (product.norm(), product.arg())
                }
                (false, true) => (1.0, sign[1] * angle(b) - sign[0] * angle(a)),
                (false, false) => (hands.leakage, sign[1] * angle(b) - sign[0] * angle(a)),
                (true, true) => ((angle(a) - angle(b)).cos(), 0.0),
                (true, false) => ((angle(a) - angle(b)).sin() * if of[0] == 0 { 1.0 } else { -1.0 }, 0.0),
            };
            for band in 0..n_band {
                let own = |station: usize, hand: usize| {
                    let at = (station * 2 + hand) * n_band + band;
                    let (fixed, drift) = (hands.electronics.get(at), hands.drift.get(at));
                    let set_anew = |k: usize| -> f64 {
                        let of = |r: &&Reset| r.station == station && r.hand == hand && time >= r.time;
                        let change = |r: &Reset| r.change.get(band).or(r.change.last()).map_or(0.0, |x| x[k]);
                        hands.steps.iter().filter(of).map(change).sum()
                    };
                    [0, 1].map(|k| fixed.map_or(0.0, |x| x[k]) + drift.map_or(0.0, |x| x[k]) * time + set_anew(k))
                };
                let (first, second) = (own(a, of[0]), own(b, of[1]));
                for chan in 0..n_chan {
                    let away = TAU * (one.frequency(band, chan) - middle(band));
                    let phase = turn + second[0] - first[0] - away * (second[1] - first[1]);
                    one.vis[(row * n_band + band) * n_chan + chan] *= Complex::from_polar(factor, phase);
                }
            }
        }
        if hands.sigma > 0.0 {
            // (the same noise under the codes of linear feeds as under those of circular ones)
            one.add_noise(hands.sigma, hands.seed.wrapping_mul(2).wrapping_add(((-1 - code) % 4) as u64));
        }
        let mut vis = synthetic_idi(&one, stations, start).1;
        vis.stokes = code;
        out.push(vis);
    }
    let mut idi = tables;
    idi.stokes = codes.to_vec();
    idi.antennas.iter_mut().enumerate().for_each(|(k, a)| a.mount = mount(k).code());
    (idi, out)
}

/// The run that fitting bands and hands together is for ([`weak_calibrator`]), before noise.
#[derive(Clone, Debug)]
pub struct WeakRun {
    /// The visibilities of one hand without feeds, electronics or noise: clocks alone.
    pub run: Nodded,
    /// The mounts, the electronics and the noise, for [`synthetic_hands`].
    pub hands: Hands,
    pub stations: [&'static str; 3],
    pub start: Epoch<Utc>,
    /// The clocks of the stations: what the solutions hold besides the electronics.
    pub clocks: StationErrors,
}

impl WeakRun {
    /// The run as the tables and the two hands of a FITS-IDI file.
    pub fn file(&self) -> (Idi, Vec<Visibilities>) {
        synthetic_hands(&self.run, &self.hands, &self.stations, self.start)
    }

    /// The cross hands RL and LR of the same run.
    pub fn cross(&self) -> Vec<Visibilities> {
        synthetic_products(&self.run, &self.hands, &self.stations, self.start, &[-3, -4]).1
    }
}

/// A calibrator too weak for one band in one hand, as a simulated run: three stations (two
/// alt-azimuth, one equatorial) of an array 550 to 1500 km across observe 4 bands of 32 MHz at
/// 8.4 GHz in RR and LL for an hour. The calibrator CAL has scans of 60 s every 300 s with a
/// signal-to-noise ratio, in one band and hand over a scan, of 9 on the baseline AA-BB and of
/// 3.6 on the two to CC; between them the target (0.3 Jy against the calibrator's 1 Jy, 0.8
/// mas east and 0.5 mas south of its phase center) and the check source (1 Jy, at its own) take
/// turns. BRIGHT, 30 deg away, is observed for 3 minutes at the
/// start and at the end, 55 minutes later: 115 on AA-BB and 40 on the others. Every station has
/// a phase and a delay of its own in every band and hand, and a clock that is off and runs.
/// `seed`: of the noise.
pub fn weak_calibrator(seed: u64) -> WeakRun {
    weak_run(seed, 32, 4.0)
}

/// [`weak_calibrator`] with `channels` in each band of 32 MHz and integrations of `integration`
/// seconds, the signal-to-noise ratios of a scan as they are there: a small file of the same run.
pub fn weak_run(seed: u64, channels: usize, integration: f64) -> WeakRun {
    weak_bands(seed, &[8.400e9, 8.432e9, 8.464e9, 8.496e9], 32e6, channels, integration)
}

/// [`weak_run`] with its four bands elsewhere: the first channel of each at `freq` [Hz], each
/// `width` Hz wide.
pub fn weak_bands(seed: u64, freq: &[f64; 4], width: f64, channels: usize, integration: f64) -> WeakRun {
    let array = Array::at(&[(36.0, -106.0), (31.0, -104.0), (40.0, -90.0)]);
    let mut sources = vec![
        Pointing::new("CAL", 150.0, 30.0, 1.0, 60.0),
        Pointing::new("TARGET", 150.0, 31.5, 0.3, 210.0),
        Pointing::new("CHECK", 151.0, 29.0, 1.0, 210.0),
        Pointing::new("BRIGHT", 120.0, 45.0, 7.4, 180.0),
    ];
    sources[1].offset = [0.8 * doppio_image::MAS, -0.5 * doppio_image::MAS];
    let mut schedule = vec![3];
    (0..5).for_each(|_| schedule.extend([0, 1, 0, 2]));
    schedule.extend([0, 3]);
    let plan = Nodding {
        sources,
        schedule,
        slew: 15.0,
        integration,
        freq: freq.to_vec(),
        channel_width: width / channels as f64,
        channels,
        // the calibrator is 20 deg east of the meridian of the first station when the run starts
        sidereal_time: (150.0f64 + 106.0 - 20.0).to_radians(),
        ..Default::default()
    };
    let clocks =
        StationErrors { clock: vec![0.0, 31e-9, -18e-9], clock_rate: vec![0.0, 3e-13, -2e-13], ..Default::default() };
    let mut run = array.nod(&plan);
    run.corrupt(&clocks);
    // the calibrator and the bright source are resolved on the baselines to the third station
    let per_row = run.freq.len() * run.channels;
    for row in (0..run.rows()).filter(|r| run.baseline[*r].1 == 3) {
        let seen = match run.source[row] {
            0 => 0.4,
            3 => 0.35,
            _ => 1.0,
        };
        run.vis[row * per_row..(row + 1) * per_row].iter_mut().for_each(|v| *v *= seen);
    }
    // a phase anywhere on the circle and a delay of a few ns, for every station, hand and band
    let electronics = (0..3 * 2 * 4).map(|k| [3.0 * (2.4 * k as f64).sin(), 4e-9 * (1.3 * k as f64).cos()]).collect();
    // 9 = 1 Jy sqrt(integrations of a scan of 60 s x channels) / sigma
    let sigma = ((60.0 / integration).round() * channels as f64).sqrt() / 9.0;
    let hands = Hands {
        mounts: vec![Mount::AltAz, Mount::AltAz, Mount::Equatorial],
        electronics,
        drift: Vec::new(),
        sigma,
        seed,
        leakage: 0.03,
        ..Default::default()
    };
    WeakRun { run, hands, stations: ["AA", "BB", "CC"], start: Epoch::from_ymd(2026, 3, 1, 3600.0), clocks }
}
