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
//! Each band is solved on its own: phase and delay offsets between bands need no calibration
//! first, at the price of a fringe fit that has only the sensitivity of one band.

use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};
use std::fs::File;
use std::path::Path;

use doppio_core::{Epoch, Error, Result, Utc};
use doppio_fringe::antenna::{self, Outcome, SolveOptions, Why};
use doppio_fringe::fit::DETECTION_LIMIT;
use doppio_fringe::transfer::{Link, Point, Refused, Series};
use doppio_image::synth::Nodded;
use doppio_image::{Complex, VisSet};
use doppio_io::idi::{Antenna, Band, Idi, Source, Visibilities};
use doppio_io::uvfits::{Uvfits, equinox_of, is_uvfits};
use rayon::prelude::*;
use serde_json::{Value, json};

use crate::fringe::InputFile;
use crate::idi::input_file;
use crate::image::{
    NO_FRAME, Polarization, VisInfo, bands_of, calibrator_json, combine, conjugate, direction, median_positive,
    products, sidereal_time,
};

pub use doppio_fringe::transfer::ConnectOptions;

/// What to calibrate, and how.
#[derive(Clone, Debug)]
pub struct Options {
    pub calibrator: String,
    pub target: String,
    pub check: Option<String>,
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
}

impl Options {
    pub fn new(calibrator: &str, target: &str) -> Options {
        Options {
            calibrator: calibrator.into(),
            target: target.into(),
            check: None,
            reference: None,
            solint: None,
            polarization: None,
            bands: Vec::new(),
            scan_gap: None,
            target_channels: None,
            limit: DETECTION_LIMIT,
            connect: ConnectOptions::default(),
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
    /// Row-major `rows x bands x channels`, channels as stored; a weight of 0 is a flagged channel.
    pub vis: Vec<Complex<f32>>,
    pub weight: Vec<f32>,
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

impl Data {
    /// Read the sources `wanted` (by name, whatever the case) of a FITS-IDI or a multi-source
    /// UVFITS file.
    pub fn read(
        path: impl AsRef<Path>,
        polarization: Option<Polarization>,
        bands: &[usize],
        wanted: &[&str],
    ) -> Result<Data> {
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
            let ids = wanted.iter().map(|name| find(&uv.sources, name, "UVFITS", path).map(|s| s.id));
            let ids = ids.collect::<Result<Vec<i32>>>()?;
            let (polarization, notes, warnings) = choose(&uv.stokes, polarization);
            let picked = products(&uv.stokes, polarization, path)?;
            let numbers = bands_of(bands, uv.bands.len(), path)?;
            let mut data = Data::empty("UVFITS", input, polarization, uv.n_chan);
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
            let ids = wanted.iter().map(|name| find(&idi.sources, name, "FITS-IDI", path).map(|s| s.id));
            let ids = ids.collect::<Result<Vec<i32>>>()?;
            let (polarization, notes, warnings) = choose(&idi.stokes, polarization);
            let picked = products(&idi.stokes, polarization, path)?;
            let numbers = bands_of(bands, idi.bands.len(), path)?;
            let keep = |a: i32, b: i32, source: i32| a != b && ids.contains(&source);
            let hands = picked.iter().map(|p| idi.visibilities(&mut file, *p, keep).map_err(named));
            let hands = hands.collect::<Result<Vec<_>>>()?;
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
            day0: 0,
            time: Vec::new(),
            baseline: Vec::new(),
            source: Vec::new(),
            uvw: Vec::new(),
            inttim: Vec::new(),
            vis: Vec::new(),
            weight: Vec::new(),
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
        let first = hands.first().ok_or_else(|| Error::Missing("a polarization product".into()))?;
        if first.rows() > 0 && first.uvw.len() != first.rows() {
            return Err(Error::Missing(format!(
                "UU, VV and WW columns in the UV_DATA table of {}: the baseline projections",
                input.path
            )));
        }
        let mut data = Data::empty("FITS-IDI", input, polarization, idi.n_chan);
        data.antennas = idi.antennas.iter().map(|a| (a.no, a.name.clone())).collect();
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
            for &band in bands {
                for chan in 0..idi.n_chan {
                    // a channel of zeros is one the correlator did not fill
                    let part = |hand: &Visibilities| {
                        let c = hand.spectrum(row, band)[chan];
                        let weight =
                            if c[0] != 0.0 || c[1] != 0.0 { hand.weight[row * hand.n_band + band] } else { 0.0 };
                        [f64::from(c[0]), f64::from(c[1]), f64::from(weight)]
                    };
                    data.push(combine(hands.iter().map(part)));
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
}

/// What phase referencing made of a file.
#[derive(Clone, Debug)]
pub struct PhaseRef {
    pub format: &'static str,
    pub input: InputFile,
    pub options: Options,
    /// The polarization that was read.
    pub polarization: Polarization,
    /// Names of the stations with data; solutions index them.
    pub stations: Vec<String>,
    /// Their numbers in the file.
    pub station_numbers: Vec<i32>,
    pub reference: usize,
    /// The bands that were read, their numbers in the file and the frequency their phases are at [Hz].
    pub bands: Vec<Band>,
    pub band_numbers: Vec<usize>,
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
    /// The connected solutions of every station in every band: `series[station * bands + band]`.
    pub series: Vec<Series>,
    /// The calibrated sources: the calibrator itself, the target, the check source.
    pub sources: Vec<Calibrated>,
    /// What was chosen where nothing was asked for.
    pub notes: Vec<String>,
    /// What the run cannot vouch for, apart from the warnings of each source.
    pub warnings: Vec<String>,
}

/// Frequencies of the channels of a band in ascending order, and the stored channel of each.
fn ascending(band: &Band, n_chan: usize) -> Vec<(usize, f64)> {
    let mut channels: Vec<(usize, f64)> = (0..n_chan).map(|c| (c, band.channel(c))).collect();
    if band.sideband < 0 {
        channels.reverse();
    }
    channels
}

/// Calibrate the sources of `opt` in `data`, which holds them.
pub fn calibrate(data: &Data, opt: &Options) -> Result<PhaseRef> {
    let path = Path::new(&data.input.path);
    let source = |name: &str| find(&data.sources, name, data.format, path);
    let calibrator = source(&opt.calibrator)?.clone();
    let mut wanted = vec![(Role::Calibrator, calibrator.clone()), (Role::Target, source(&opt.target)?.clone())];
    if let Some(check) = &opt.check {
        wanted.push((Role::Check, source(check)?.clone()));
    }
    for (k, (role, s)) in wanted.iter().enumerate() {
        if wanted[..k].iter().any(|(_, other)| other.id == s.id) {
            let detail = format!("{} is named twice: the {} is another source", s.name, role.name());
            return Err(Error::out_of_range("phase referencing", detail));
        }
    }
    if let Some((from, to)) = opt.target_channels
        && !(from < to && to <= data.n_chan)
    {
        let detail = format!("channels {from} to {to} of the target: the bands have channels 0 to {}", data.n_chan);
        return Err(Error::out_of_range("phase referencing", detail));
    }
    if opt.solint.is_some_and(|s| s.is_nan() || s <= 0.0) {
        return Err(Error::out_of_range("phase referencing", "a solution interval that is not positive"));
    }
    let (n_band, n_chan) = (data.bands.len(), data.n_chan);
    let per_row = n_band * n_chan;

    // stations: the antennas with data, in the order of their numbers
    let mut numbers: Vec<i32> = data.baseline.iter().flat_map(|b| [b.0, b.1]).collect();
    numbers.sort_unstable();
    numbers.dedup();
    let station = |no: i32| numbers.binary_search(&no).unwrap_or(0);
    let name = |no: &i32| data.antennas.iter().find(|a| a.0 == *no).map_or_else(|| no.to_string(), |a| a.1.clone());
    let stations: Vec<String> = numbers.iter().map(name).collect();
    let cal_rows: Vec<usize> = (0..data.rows()).filter(|r| data.source[*r] == calibrator.id).collect();
    if cal_rows.is_empty() {
        return Err(Error::Missing(format!(
            "visibilities of the calibrator {} in {}",
            calibrator.name,
            path.display()
        )));
    }
    let mut count = vec![0usize; stations.len()];
    for &row in &cal_rows {
        count[station(data.baseline[row].0)] += 1;
        count[station(data.baseline[row].1)] += 1;
    }
    let most = |of: &dyn Fn(usize) -> usize| (0..stations.len()).max_by_key(|s| (of(*s), std::cmp::Reverse(*s)));
    let mut reference = match &opt.reference {
        Some(wanted) => stations.iter().position(|s| s.eq_ignore_ascii_case(wanted)).ok_or_else(|| {
            Error::Missing(format!("reference station {wanted}: {} has {}", path.display(), stations.join(", ")))
        })?,
        None => most(&|s| count[s]).unwrap_or(0),
    };

    // the calibrator's scans, cut into solution intervals
    let scan = data.scans(opt.scan_gap);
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

    // 1. the fringe fit of every interval in every band
    let jobs: Vec<(usize, usize)> = (0..intervals.len()).flat_map(|i| (0..n_band).map(move |b| (i, b))).collect();
    let fit_against = |reference: usize| -> Vec<Result<antenna::Solution>> {
        let solve_options = SolveOptions { reference, limit: opt.limit, ..Default::default() };
        jobs.par_iter()
            .map(|&(interval, band)| {
                let channels = ascending(&data.bands[band], n_chan);
                let mut baselines: BTreeMap<(usize, usize), antenna::Baseline> = BTreeMap::new();
                for &row in &rows_of[interval] {
                    let pair = (station(data.baseline[row].0), station(data.baseline[row].1));
                    let b = baselines
                        .entry(pair)
                        .or_insert_with(|| antenna::Baseline { stations: pair, ..Default::default() });
                    b.time.push(data.time[row]);
                    for (chan, _) in &channels {
                        let at = row * per_row + band * n_chan + chan;
                        b.vis.push(Complex::new(f64::from(data.vis[at].re), f64::from(data.vis[at].im)));
                        b.weight.push(f64::from(data.weight[at]));
                    }
                }
                let scan = antenna::Scan {
                    stations: stations.len(),
                    freq: channels.iter().map(|c| c.1).collect(),
                    baselines: baselines.into_values().collect(),
                };
                if scan.baselines.iter().all(|b| b.time.len() < 2) {
                    return Err(Error::Missing("two integrations on a baseline: no rate to fit".into()));
                }
                antenna::solve(&scan, &solve_options)
            })
            .collect()
    };
    let solved_in = |fits: &[Result<antenna::Solution>]| {
        let solved = |s: &antenna::Solution| s.stations.iter().filter(|o| o.solved().is_some()).count() - 1;
        fits.iter().flatten().map(solved).sum::<usize>()
    };
    let mut fitted = fit_against(reference);
    let mut notes = data.notes.clone();
    if opt.reference.is_none() {
        // The station with the most visibilities is not the one to hang the others on if it is
        // the one that fails: a station is at fault in a fit where it has no solution, the
        // reference where its own rate is not unique, where it is not there, or where stations
        // are detected and none of them with it. The station with the fewest takes over if the
        // others then have more solutions.
        let mut faults = vec![0usize; stations.len()];
        let lost = |solution: &antenna::Solution| {
            let alone = solution.stations.iter().filter(|o| o.solved().is_some()).count() <= 1;
            solution.stations.contains(&Outcome::Unsure(Why::Reference))
                || (alone && solution.stations.contains(&Outcome::Unsure(Why::Untied)))
        };
        for fit in &fitted {
            match fit {
                Ok(solution) if !lost(solution) => {
                    let unsolved = |s: &usize| *s != reference && solution.stations[*s].solved().is_none();
                    (0..stations.len()).filter(unsolved).for_each(|s| faults[s] += 1);
                }
                _ => faults[reference] += 1,
            }
        }
        let better = (0..stations.len()).min_by_key(|s| (faults[*s], std::cmp::Reverse(count[*s]), *s)).unwrap_or(0);
        if faults[better] < faults[reference] {
            let again = fit_against(better);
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
            }
        }
    }

    // 2. the solutions of each station in each band, connected
    let reference_frequency: Vec<f64> =
        data.bands.iter().map(|b| (b.channel(0) + b.channel(n_chan.saturating_sub(1))) / 2.0).collect();
    let (mut solutions, mut failed, mut dropped) = (Vec::new(), Vec::new(), 0);
    let mut points: Vec<Vec<Point>> = vec![Vec::new(); stations.len() * n_band];
    let spans: Vec<Interval> = rows_of
        .iter()
        .zip(&intervals)
        .map(|(rows, i)| match (rows.first(), rows.last()) {
            (Some(first), Some(last)) => Interval { start: data.time[*first], stop: data.time[*last] },
            _ => Interval { start: i.0, stop: i.1 },
        })
        .collect();
    for (&(interval, band), fit) in jobs.iter().zip(fitted) {
        match fit {
            Err(e) => failed.push(Failed { interval, band, reason: e.to_string() }),
            Ok(solution) => {
                dropped += solution.dropped.len();
                for (station, outcome) in solution.stations.iter().enumerate() {
                    solutions.push(StationSolution { interval, band, station, time: solution.time, outcome: *outcome });
                    if let Outcome::Solved(s) = outcome {
                        points[station * n_band + band].push(Point {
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
                    }
                }
            }
        }
    }
    let series: Vec<Series> = points
        .into_iter()
        .enumerate()
        .map(|(k, points)| Series::connect(reference_frequency[k % n_band], points, &opt.connect))
        .collect();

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
        for row in (0..data.rows()).filter(|r| data.source[*r] == s.id) {
            let pair = (station(data.baseline[row].0), station(data.baseline[row].1));
            for band in 0..n_band {
                let of = |station: usize| {
                    let series = &series[station * n_band + band];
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
                let (mut sum, mut weight) = (Complex::new(0.0, 0.0), 0.0);
                for chan in range.0..range.1 {
                    let at = row * per_row + band * n_chan + chan;
                    let w = f64::from(data.weight[at]);
                    if w > 0.0 {
                        let model = phase - TAU * (data.bands[band].channel(chan) - reference_frequency[band]) * delay;
                        let vis = Complex::new(f64::from(data.vis[at].re), f64::from(data.vis[at].im));
                        sum += vis * Complex::from_polar(w, -model);
                        weight += w;
                    }
                }
                if weight > 0.0 {
                    let freq = out_bands[band].freq;
                    let away = TAU * (freq - reference_frequency[band]);
                    let sigma = |v: &doppio_fringe::transfer::Value| v.sigma_phase.hypot(away * v.sigma_delay);
                    // seconds to wavelengths
                    let uvw = data.uvw[row].map(|x| x * freq);
                    let numbers = (data.baseline[row].0 as u16, data.baseline[row].1 as u16);
                    set.push(uvw, sum / weight, weight, data.time[row], numbers, band as u16);
                    scans.push(scan[row]);
                    seen.extend([pair.0, pair.1]);
                    sigmas.push(sigma(&first).hypot(sigma(&second)));
                } else {
                    left_out.flagged += 1;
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
            vis: set,
            info,
            bands: out_bands,
            left_out,
            integration,
            calibration_sigma: sigmas.get(sigmas.len() / 2).copied().unwrap_or(0.0),
        });
    }
    let mut result = PhaseRef {
        format: data.format,
        input: data.input.clone(),
        options: opt.clone(),
        polarization: data.polarization,
        stations,
        station_numbers: numbers,
        reference,
        bands: data.bands.clone(),
        band_numbers: data.band_numbers.clone(),
        reference_frequency,
        n_chan,
        calibrator,
        day0: data.day0,
        intervals: spans,
        solutions,
        failed,
        dropped,
        series,
        sources,
        notes,
        warnings: data.warnings.clone(),
    };
    if let Some((rms, ratio)) = result.misses()
        && opt.connect.sigmas * rms >= PI
    {
        result.warnings.push(format!(
            "between its scans the calibrator's phases miss what the rates predict by {:.0} deg rms, {ratio:.1} times \
             the errors of the fits: those do not hold what happens between scans, and the number of turns across \
             a gap is not certain, bridged or not; a shorter cycle would tell",
            rms.to_degrees()
        ));
    }
    Ok(result)
}

/// Read a file and calibrate it: [`Data::read`], then [`calibrate`].
pub fn phaseref(path: impl AsRef<Path>, opt: &Options) -> Result<PhaseRef> {
    let mut wanted = vec![opt.calibrator.as_str(), opt.target.as_str()];
    wanted.extend(opt.check.as_deref());
    calibrate(&Data::read(path, opt.polarization, &opt.bands, &wanted)?, opt)
}

impl Calibrated {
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
        let n_band = self.bands.len();
        let mut c = Connection::default();
        for series in self.series.iter().enumerate().filter(|(k, _)| k / n_band != self.reference).map(|(_, s)| s) {
            c.gaps += series.gaps.len();
            c.connected += series.count(Link::Connected);
            c.not_unique += series.count(Link::NotUnique);
            c.jumps += series.count(Link::Jump);
        }
        c
    }

    /// How far the phases miss what the rates predict across the gaps whose prediction the fits'
    /// errors call certain (bridged, or a jump): the rms of the misses [rad], and of the misses
    /// over their expected errors. The errors of the fits hold the noise of the scans; what the
    /// atmosphere does between scans is in the misses alone. `None` without such gaps.
    pub fn misses(&self) -> Option<(f64, f64)> {
        let n_band = self.bands.len();
        let others = self.series.iter().enumerate().filter(|(k, _)| k / n_band != self.reference);
        let gaps = others.flat_map(|(_, s)| &s.gaps).filter(|g| g.link != Link::NotUnique && g.sigma > 0.0);
        let (n, miss, scaled) = gaps.fold((0.0, 0.0, 0.0), |(n, miss, scaled), g| {
            (n + 1.0, miss + g.remainder * g.remainder, scaled + (g.remainder / g.sigma).powi(2))
        });
        (n > 0.0).then(|| ((miss / n).sqrt(), (scaled / n).sqrt()))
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
    pub fn unsure(&self) -> [usize; 6] {
        let mut count = [0; 6];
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
        let n_band = self.bands.len();
        let solution = |s: &StationSolution| {
            let mut row = json!({
                "interval": s.interval,
                "time": self.stamp(s.time),
                "seconds": s.time,
                "band": self.band_numbers[s.band],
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
            for (gap, pair) in series.gaps.iter().zip(series.points.windows(2)) {
                gaps.push(json!({
                    "station": self.stations[k / n_band],
                    "band": self.band_numbers[k % n_band],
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
                }));
            }
        }
        let interval = |(k, i): (usize, &Interval)| json!({"interval": k, "start": self.stamp(i.start), "stop": self.stamp(i.stop), "seconds": [i.start, i.stop]});
        let failed =
            |f: &Failed| json!({"interval": f.interval, "band": self.band_numbers[f.band], "reason": f.reason});
        json!({
            "is": "station phase psi, delay tau and delay rate rho against the reference station: a signal at \
                   the frequency nu and the time t has the phase psi - 2 pi (nu - nu_ref) tau - 2 pi nu (t - t_ref) rho \
                   at a station, and a visibility that of its second station minus that of its first; a positive \
                   delay is a signal that is late",
            "calibrator": calibrator_json(&self.calibrator),
            "reference_station": self.stations[self.reference],
            "bands": self.band_numbers.iter().zip(&self.reference_frequency)
                .map(|(band, freq)| json!({"band": band, "reference_frequency_hz": freq})).collect::<Vec<_>>(),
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
            json!({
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
                "warnings": s.info.warnings,
            })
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
}

/// A synthetic phase-referencing run ([`doppio_image::synth::Array::nod`]) as the tables of a
/// FITS-IDI file and its visibilities, for [`doppio_io::idi::write`]: tests and examples run the
/// commands on what a correlator would have written. `stations`: a name for each; `start`: the
/// time the run starts at. The weights are `1 / sigma^2` of a channel (1 without noise).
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
            mount: 0,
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
