//! Calibrated visibilities to a dirty image and to the position of a compact source
//! (`doppio image`, `doppio position`): the files of [`doppio_io`] into the visibility set of
//! [`doppio_image`], and its results into a FITS image and a report.
//!
//! Two kinds of file are read ([`read_visibilities`]):
//!
//! * **UVFITS** (random groups): what surveys and AIPS, Difmap and CASA write for one calibrated
//!   source. Every channel of every IF is a visibility at its own frequency.
//! * **FITS-IDI**: a correlator's output, or what AIPS writes with calibration applied. The
//!   channels of a band are averaged into one visibility at the band's center. A file straight
//!   from a correlator is not calibrated: its image is of the phases the correlator's model left.
//!
//! Total intensity is `(RR + LL) / 2` (or `(XX + YY) / 2`) where both hands are there, and the one
//! hand that is where the other is flagged. Baseline projections are taken from the file, times
//! the frequency; nothing is computed from a station catalog.
//!
//! Sign. [`doppio_image`] has `(u, v)` of station 1 minus station 2 and a source `(l, m)` east and
//! north of the phase center at the phase `-2 pi (u l + v m)`. A FITS-IDI file is that as it is
//! written: its projections are station 1 minus station 2 and its phases those of the correlator.
//! A UVFITS file as AIPS writes it has the same baseline and the opposite phase (AIPS Memo 114,
//! section 2.1): its visibilities are conjugated on reading, and on writing ([`conjugate`]). What
//! real files showed: a public survey UVFITS file fits the survey's own CLEAN model with a
//! reduced chi^2 of 1.25 this way and of 27 the other way, and a public EVN FITS-IDI file has
//! `WW` equal to the delay of station 1 minus station 2 from its station coordinates and gives
//! two sources at their published offsets (`docs/VERIFICATION.md`). An image cannot tell a
//! conjugate from a baseline counted the other way; the station delays of `doppio phaseref` can,
//! and their sign from a UVFITS file rests on the memo: no UVFITS file with known station delays
//! was at hand. The direction of the projections of a FITS-IDI file is checked against its
//! station coordinates on reading ([`projections`]).

use std::collections::BTreeSet;
use std::fs::File;
use std::path::Path;

use doppio_core::{Epoch, Error, Result, Utc};
use doppio_image::{Complex, MAS};
use doppio_io::idi::{Idi, Source};
use doppio_io::text::{format_dec_vex, format_ra_vex};
use doppio_io::uvfits::{Uvfits, equinox_of, frame_name, is_uvfits};
use doppio_io::{FitsImage, fits_image};
use serde_json::{Value, json};

use crate::fringe::InputFile;
use crate::idi::input_file;

pub use doppio_image::fit::{AMBIGUOUS_RATIO, AMBIGUOUS_SHARE, FEW_SCANS, MAX_DROPPED};
pub use doppio_image::{
    Algorithm, Beam, DirtyImage, Errors, FitOptions, ImageOptions, Lobe, LobeSearch, Method, Model, Peak, PositionFit,
    Precision, ReconstructionOptions, VisSet, Weighting, dirty_image, fit_position, fit_source, locate, reconstruct,
};

/// A visibility `[re, im, weight]` between the phase convention of FITS-IDI, which
/// [`doppio_image`] has, and that of a UVFITS file: the conjugate, both ways.
pub fn conjugate(cell: [f64; 3]) -> [f64; 3] {
    [cell[0], -cell[1], cell[2]]
}

/// Greenwich sidereal time [rad] at an MJD (UTC), to a degree: enough for the sign of a projection.
pub fn sidereal_time(mjd: f64) -> f64 {
    (280.460_618_37 + 360.985_647_366_29 * (mjd - 51544.5)).to_radians()
}

/// Do the baseline projections of a FITS-IDI file run as the format has them, station 1 minus
/// station 2? Told from `WW` against the delay that the station coordinates of the file and the
/// rotation of the Earth give, over up to 500 rows. `None` where the file has no station
/// coordinates or the two do not agree in either direction.
pub fn projections(idi: &Idi, vis: &doppio_io::idi::Visibilities) -> Option<bool> {
    let place =
        |no: i32| idi.antennas.iter().find(|a| a.no == no).map(|a| a.xyz).filter(|x| x.iter().any(|c| *c != 0.0));
    let step = (vis.rows() / 500).max(1);
    let (mut same, mut both) = (0.0, 0.0);
    for row in (0..vis.rows().min(vis.uvw.len())).step_by(step) {
        let (Some(a), Some(b)) = (place(vis.baseline[row].0), place(vis.baseline[row].1)) else { continue };
        let Some(source) = idi.sources.iter().find(|s| s.id == vis.source[row]) else { continue };
        // the direction of the source as the Earth sees it
        let hour_angle = sidereal_time(vis.time[row].mjd()) - source.ra;
        let toward = [source.dec.cos() * hour_angle.cos(), -source.dec.cos() * hour_angle.sin(), source.dec.sin()];
        let w: f64 = (0..3).map(|k| (a[k] - b[k]) * toward[k]).sum::<f64>() / 299_792_458.0;
        same += w * vis.uvw[row][2];
        both += (w * vis.uvw[row][2]).abs();
    }
    (both > 0.0 && same.abs() > 0.9 * both).then_some(same > 0.0)
}

/// What brings the projections of a FITS-IDI file to station 1 minus station 2: the factor to
/// take them with, and a warning where it is not 1 or could not be found ([`projections`]). A
/// file with the baselines counted the other way gives every source mirrored through its phase
/// center, at full strength: nothing else shows it.
pub fn direction(idi: &Idi, vis: &doppio_io::idi::Visibilities) -> (f64, Option<String>) {
    match projections(idi, vis) {
        Some(true) => (1.0, None),
        Some(false) => (
            -1.0,
            Some(
                "the baseline projections (UU, VV, WW) of this file run from station 1 to station 2 by its own \
                 station coordinates, the opposite of FITS-IDI: they are turned around; taken as written they \
                 would mirror every source through its phase center"
                    .into(),
            ),
        ),
        None if vis.rows() == 0 => (1.0, None),
        None => (
            1.0,
            Some(
                "the direction of the baseline projections (UU, VV, WW) could not be checked: the file has no \
                 station coordinates that agree with them; they are taken as FITS-IDI has them, station 1 minus \
                 station 2, and a file that counts the other way gives every source mirrored through its phase \
                 center"
                    .into(),
            ),
        ),
    }
}

/// Which polarization is imaged.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Polarization {
    /// Total intensity: Stokes I of the file, or the mean of its parallel hands.
    #[default]
    I,
    /// One product by its Stokes code (-1 RR, -2 LL, -5 XX, -6 YY, ...).
    Product(i32),
}

impl Polarization {
    /// `I`, `RR`, `LL`, `XX`, `YY` and the cross hands, whatever the case.
    pub fn parse(text: &str) -> Option<Polarization> {
        const NAMES: [&str; 8] = ["RR", "LL", "RL", "LR", "XX", "YY", "XY", "YX"];
        let text = text.trim();
        if text.eq_ignore_ascii_case("I") {
            return Some(Polarization::I);
        }
        NAMES.iter().position(|n| n.eq_ignore_ascii_case(text)).map(|i| Polarization::Product(-(i as i32) - 1))
    }

    pub fn name(self) -> &'static str {
        match self {
            Polarization::I => "I",
            Polarization::Product(code) => {
                ["RR", "LL", "RL", "LR", "XX", "YY", "XY", "YX"].get((-code - 1) as usize).copied().unwrap_or("?")
            }
        }
    }
}

/// What to read of a file.
#[derive(Clone, Debug, Default)]
pub struct Selection {
    pub polarization: Polarization,
    /// The source of a FITS-IDI file with several; `None`: the only one.
    pub source: Option<String>,
    /// Bands (IFs) to read, counted from 0; empty: all.
    pub bands: Vec<usize>,
    /// Seconds without data that end a scan; `None`: see [`VisSet::assign_scans`].
    pub scan_gap: Option<f64>,
}

/// The frame of a file that names none.
pub(crate) const NO_FRAME: &str = "not stated in the file";

/// What a visibility set was read from.
#[derive(Clone, Debug)]
pub struct VisInfo {
    /// `"UVFITS"` or `"FITS-IDI"`.
    pub format: &'static str,
    pub source: String,
    /// The phase center [rad], as the file gives it.
    pub ra: f64,
    pub dec: f64,
    /// What the file says of the frame of those coordinates: `"J2000"`, `"B1950"`, ..., or
    /// that it does not say.
    pub frame: String,
    /// The equinox of that frame [yr]; `None` where the file states none.
    pub equinox: Option<f64>,
    pub polarization: Polarization,
    /// Names of the antennas with data (numbers where the file has no names).
    pub antennas: Vec<String>,
    /// Lowest and highest frequency of the visibilities [Hz].
    pub frequency: [f64; 2],
    /// First and last time, in the time system of the file.
    pub start: Epoch<Utc>,
    pub stop: Epoch<Utc>,
    /// The mean time of the visibilities, by their weights: the epoch of a position fitted to them.
    pub epoch: Epoch<Utc>,
    /// Visibilities of the selection that were flagged in the file and left out.
    pub flagged: usize,
    pub scans: usize,
    /// What the file leaves in doubt, in words for whoever uses the result.
    pub warnings: Vec<String>,
    /// The calibrator the visibilities are phase-referenced to, at the coordinates it was assumed
    /// at ([`crate::phaseref`]); `None` for data that do not say.
    pub calibrator: Option<Source>,
    pub input: InputFile,
}

/// The polarization products of a file that make the selected one: one index, or the two hands.
pub(crate) fn products(stokes: &[i32], want: Polarization, path: &Path) -> Result<Vec<usize>> {
    let at = |code: i32| stokes.iter().position(|s| *s == code);
    let found = match want {
        Polarization::Product(code) => at(code).map(|i| vec![i]),
        Polarization::I => at(1).map(|i| vec![i]).or_else(|| {
            let hands: Vec<usize> =
                [[-1, -2], [-5, -6]].iter().flat_map(|pair| pair.iter().filter_map(|c| at(*c))).collect();
            (!hands.is_empty()).then(|| hands.into_iter().take(2).collect())
        }),
    };
    found.ok_or_else(|| {
        Error::Missing(format!("polarization {} in {}: its Stokes codes are {stokes:?}", want.name(), path.display()))
    })
}

/// One visibility from the selected products, each (re, im, weight): the mean of those that are
/// not flagged, with the weight of a mean.
pub(crate) fn combine(parts: impl Iterator<Item = [f64; 3]>) -> Option<(Complex<f64>, f64)> {
    let (mut sum, mut variance, mut n) = (Complex::new(0.0, 0.0), 0.0, 0.0);
    for [re, im, weight] in parts {
        if weight > 0.0 && weight.is_finite() {
            sum += Complex::new(re, im);
            variance += 1.0 / weight;
            n += 1.0;
        }
    }
    (n > 0.0).then(|| (sum / n, n * n / variance))
}

pub(crate) fn bands_of(selected: &[usize], n: usize, path: &Path) -> Result<Vec<usize>> {
    if let Some(bad) = selected.iter().find(|b| **b >= n) {
        let detail = format!("band {bad}: the file has bands 0 to {}", n.saturating_sub(1));
        return Err(Error::parse(path.display().to_string(), detail));
    }
    // a band read twice would count every visibility twice and shrink the errors
    if let Some((_, twice)) = selected.iter().enumerate().find(|(i, b)| selected[..*i].contains(b)) {
        return Err(Error::parse(path.display().to_string(), format!("band {twice} is named twice")));
    }
    Ok(if selected.is_empty() { (0..n).collect() } else { selected.to_vec() })
}

/// The median of the values above zero; 0 where there is none.
pub(crate) fn median_positive(values: impl Iterator<Item = f64>) -> f64 {
    let mut values: Vec<f64> = values.filter(|x| *x > 0.0 && x.is_finite()).collect();
    values.sort_by(f64::total_cmp);
    values.get(values.len() / 2).copied().unwrap_or(0.0)
}

/// The source of a UVFITS file that is read: the number its groups carry (`None`: all groups),
/// where its phase center is, and what the file leaves in doubt.
struct Chosen {
    id: Option<i32>,
    name: String,
    ra: f64,
    dec: f64,
    frame: String,
    warning: Option<String>,
}

/// Which source of a UVFITS file `wanted` is, or the one it holds. Where the groups are numbered
/// (the `SOURCE` parameter) the position is that of the `AIPS SU` table; otherwise that of the
/// `RA` and `DEC` axes of the header, and the table's when those read zero.
fn uvfits_source(uv: &Uvfits, wanted: Option<&str>, path: &Path) -> Result<Chosen> {
    let file = path.display().to_string();
    let mut ids = uv.source.clone();
    ids.sort_unstable();
    ids.dedup();
    let numbered = ids.iter().any(|id| *id != 0);
    let same = |a: &str, b: &str| a.trim().eq_ignore_ascii_case(b.trim());
    let known = || match uv.sources.as_slice() {
        [] => uv.object.clone(),
        sources => sources.iter().map(|s| s.name.as_str()).collect::<Vec<_>>().join(", "),
    };
    let row: Option<&Source> = match wanted {
        Some(name) => match uv.sources.iter().find(|s| same(&s.name, name)) {
            Some(source) => Some(source),
            None if same(&uv.object, name) && ids.len() <= 1 => uv.sources.iter().find(|s| ids.contains(&s.id)),
            None => return Err(Error::Missing(format!("UVFITS source {name}: {file} has {}", known()))),
        },
        None => match ids.as_slice() {
            [only] if numbered => uv.sources.iter().find(|s| s.id == *only),
            [] | [_] => match uv.sources.as_slice() {
                [only] => Some(only),
                _ => None,
            },
            _ if uv.sources.is_empty() => {
                let detail = format!("{} sources and no AIPS SU table to name them: split one out first", ids.len());
                return Err(Error::parse(file, detail));
            }
            _ => {
                let detail = format!("the file has several sources ({}): name the one to image", known());
                return Err(Error::parse(file, detail));
            }
        },
    };
    let stated = |frame: String| if frame.trim().is_empty() { NO_FRAME.to_string() } else { frame.trim().to_string() };
    let header = stated(frame_name(uv.equinox.unwrap_or(0.0)));
    let unset = uv.ra == 0.0 && uv.dec == 0.0;
    Ok(match row {
        Some(s) if numbered || unset => Chosen {
            id: numbered.then_some(s.id),
            name: s.name.clone(),
            ra: s.ra,
            dec: s.dec,
            frame: if s.equinox.trim().is_empty() { header } else { stated(s.equinox.clone()) },
            warning: None,
        },
        _ => Chosen {
            id: (numbered && ids.len() == 1).then(|| ids[0]),
            name: uv.object.clone(),
            ra: uv.ra,
            dec: uv.dec,
            frame: header,
            warning: unset.then(|| {
                format!(
                    "the phase center of {file} reads RA 0, Dec 0 and no AIPS SU table gives the source: \
                     the offsets hold, a sky position made of them does not"
                )
            }),
        },
    })
}

/// Read the calibrated visibilities of one source from a UVFITS or FITS-IDI file.
pub fn read_visibilities(path: impl AsRef<Path>, select: &Selection) -> Result<(VisSet, VisInfo)> {
    let path = path.as_ref();
    let named = |e: Error| match e {
        Error::Parse { detail, .. } => Error::parse(path.display().to_string(), detail),
        other => other,
    };
    let mut file = File::open(path).map_err(|e| Error::Missing(format!("{}: {e}", path.display())))?;
    let mut set = VisSet::default();
    let mut flagged = 0;
    let mut frequency = [f64::INFINITY, 0.0f64];
    let mut seen = BTreeSet::new();
    let mut note =
        |set: &mut VisSet, uvw: [f64; 3], freq: f64, vis: (Complex<f64>, f64), time: f64, pair: (i32, i32), band| {
            frequency = [frequency[0].min(freq), frequency[1].max(freq)];
            seen.extend([pair.0, pair.1]);
            // seconds to wavelengths: station 1 minus station 2, the sign of the module documentation
            set.push(uvw.map(|x| x * freq), vis.0, vis.1, time, (pair.0 as u16, pair.1 as u16), band as u16);
        };
    let (format, source, ra, dec, frame, names, day0, integration);
    let mut warnings = Vec::new();
    let mut calibrator = None;
    if is_uvfits(&mut file).map_err(named)? {
        let uv = Uvfits::read(&mut file).map_err(named)?;
        let chosen = uvfits_source(&uv, select.source.as_deref(), path)?;
        let picked = products(&uv.stokes, select.polarization, path)?;
        let bands = bands_of(&select.bands, uv.bands.len(), path)?;
        day0 = uv.time.first().map_or(0, |t| t.day());
        for row in 0..uv.rows() {
            let (a, b) = uv.baseline[row];
            if a == b || chosen.id.is_some_and(|id| uv.source[row] != id) {
                continue;
            }
            let time = uv.time[row].since(Epoch::new(day0, 0.0));
            for &band in &bands {
                for chan in 0..uv.n_chan {
                    // the conjugate of what a FITS-IDI file has on the same baseline (see the top)
                    let cell = |p: &usize| conjugate(uv.cell(row, band, chan, *p).map(f64::from));
                    match combine(picked.iter().map(cell)) {
                        Some(vis) => note(&mut set, uv.uvw[row], uv.bands[band].channel(chan), vis, time, (a, b), band),
                        None => flagged += 1,
                    }
                }
            }
        }
        integration = median_positive(uv.inttim.iter().map(|t| f64::from(*t)));
        (format, source, ra, dec, frame) = ("UVFITS", chosen.name, chosen.ra, chosen.dec, chosen.frame);
        warnings.extend(chosen.warning);
        names = uv.antennas.clone();
        calibrator = uv.calibrator.clone();
    } else {
        let idi = Idi::read(&mut file).map_err(named)?;
        let known = || idi.sources.iter().map(|s| s.name.as_str()).collect::<Vec<_>>().join(", ");
        let chosen =
            match &select.source {
                Some(name) => idi.sources.iter().find(|s| s.name.eq_ignore_ascii_case(name)).ok_or_else(|| {
                    Error::Missing(format!("FITS-IDI source {name}: {} has {}", path.display(), known()))
                })?,
                None => match idi.sources.as_slice() {
                    [only] => only,
                    _ => {
                        return Err(Error::parse(
                            path.display().to_string(),
                            format!("the file has several sources ({}): name the one to image", known()),
                        ));
                    }
                },
            };
        let picked = products(&idi.stokes, select.polarization, path)?;
        let bands = bands_of(&select.bands, idi.bands.len(), path)?;
        let keep = |a: i32, b: i32, source: i32| a != b && source == chosen.id;
        let hands = picked.iter().map(|p| idi.visibilities(&mut file, *p, keep).map_err(named));
        let hands = hands.collect::<Result<Vec<_>>>()?;
        let first = &hands[0];
        if first.rows() > 0 && first.uvw.len() != first.rows() {
            return Err(Error::Missing(format!(
                "UU, VV and WW columns in the UV_DATA table of {}: the baseline projections",
                path.display()
            )));
        }
        day0 = first.time.first().map_or(0, |t| t.day());
        let (sign, turned) = direction(&idi, first);
        warnings.extend(turned);
        for row in 0..first.rows() {
            let time = first.time[row].since(Epoch::new(day0, 0.0));
            let uvw = first.uvw[row].map(|x| x * sign);
            for &band in &bands {
                // the mean of the channels that hold data, at the center of the band
                let center = idi.bands[band].freq
                    + f64::from(idi.bands[band].sideband) * idi.bands[band].ch_width * (idi.n_chan as f64 - 1.0) / 2.0;
                let part = |hand: &doppio_io::idi::Visibilities| {
                    let (mut sum, mut n) = (Complex::new(0.0, 0.0), 0.0);
                    for c in hand.spectrum(row, band).iter().filter(|c| c[0] != 0.0 || c[1] != 0.0) {
                        sum += Complex::new(f64::from(c[0]), f64::from(c[1]));
                        n += 1.0;
                    }
                    let weight = f64::from(hand.weight[row * hand.n_band + band]) * n / idi.n_chan as f64;
                    if n > 0.0 { [sum.re / n, sum.im / n, weight] } else { [0.0; 3] }
                };
                match combine(hands.iter().map(part)) {
                    Some(vis) => note(&mut set, uvw, center, vis, time, first.baseline[row], band),
                    None => flagged += 1,
                }
            }
        }
        integration = median_positive(first.inttim.iter().map(|t| f64::from(*t)));
        (format, source, ra, dec) = ("FITS-IDI", chosen.name.clone(), chosen.ra, chosen.dec);
        frame = if chosen.equinox.trim().is_empty() { NO_FRAME.to_string() } else { chosen.equinox.trim().to_string() };
        names = idi.antennas.iter().map(|a| (a.no, a.name.clone())).collect();
    }
    if set.is_empty() {
        return Err(Error::Missing(format!(
            "visibilities of the selection in {}: {flagged} were flagged, none is left",
            path.display()
        )));
    }
    set.mjd0 = day0;
    // the integration time the file states, and the step of the data where that is longer
    let scans = set.assign_scans(Some(select.scan_gap.unwrap_or_else(|| set.scan_gap(integration))));
    let weight: f64 = set.weight.iter().sum();
    let mean = set.time.iter().zip(&set.weight).map(|(t, w)| t * w).sum::<f64>() / weight;
    let (first, last) = set.time.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), t| (a.min(*t), b.max(*t)));
    let antennas = seen
        .iter()
        .map(|no| names.iter().find(|(n, _)| n == no).map_or_else(|| no.to_string(), |(_, name)| name.clone()))
        .collect();
    let info = VisInfo {
        format,
        source,
        ra,
        dec,
        equinox: equinox_of(&frame),
        frame,
        polarization: select.polarization,
        antennas,
        frequency,
        start: Epoch::new(day0, 0.0).shift(first),
        stop: Epoch::new(day0, 0.0).shift(last),
        epoch: Epoch::new(day0, 0.0).shift(mean),
        flagged,
        scans,
        warnings,
        calibrator,
        input: input_file(path)?,
    };
    Ok((set, info))
}

/// The sky position [rad] of an offset `(l, m)` [rad] (east, north) from the phase center: the
/// tangent-plane (SIN) projection undone.
pub fn sky_position(ra0: f64, dec0: f64, l: f64, m: f64) -> (f64, f64) {
    let n = (1.0 - l * l - m * m).max(0.0).sqrt();
    let (sin, cos) = dec0.sin_cos();
    ((ra0 + l.atan2(n * cos - m * sin)).rem_euclid(std::f64::consts::TAU), (m * cos + n * sin).asin())
}

/// What an image or a fit was made from and with: goes into the report and the FITS header.
#[derive(Clone, Debug, serde::Serialize)]
pub struct ImageProvenance {
    pub doppio_version: String,
    pub options: String,
    pub inputs: Vec<InputFile>,
}

impl ImageProvenance {
    /// `info`: the file the visibilities came from; `None` for visibilities given as arrays.
    pub fn new(info: Option<&VisInfo>, options: String) -> ImageProvenance {
        ImageProvenance {
            doppio_version: env!("CARGO_PKG_VERSION").into(),
            options,
            inputs: info.map(|i| i.input.clone()).into_iter().collect(),
        }
    }
}

/// Requested reconstruction, as entered by a command-line or Python user.
#[derive(Debug, Clone, Copy, Default)]
pub struct ReconstructionRequest<'a> {
    pub deconvolve: Option<&'a str>,
    pub iterations: Option<usize>,
    pub threshold: Option<f64>,
    pub self_cal: bool,
    pub regularization: Option<f64>,
    pub smoothness: Option<f64>,
}

/// Shared image command and Python binding, including the settings written into FITS history.
pub fn make_image(
    vis: &VisSet,
    info: Option<&VisInfo>,
    opt: &ImageOptions,
    request: ReconstructionRequest<'_>,
) -> Result<(DirtyImage, ImageProvenance)> {
    let ReconstructionRequest { deconvolve, iterations, threshold, self_cal, regularization, smoothness } = request;
    let mut options = format!("{opt:?}");
    let image = if let Some(name) = deconvolve {
        let algorithm = match name {
            "clean" => Algorithm::Clean,
            "rml" => {
                if info.is_some_and(|source| source.polarization != Polarization::I) {
                    return Err(Error::out_of_range(
                        "polarization",
                        "RML assumes nonnegative total intensity. Select Stokes I",
                    ));
                }
                Algorithm::Rml
            }
            _ => return Err(Error::out_of_range("deconvolve", "expected clean or rml")),
        };
        let cfg = ReconstructionOptions {
            algorithm,
            threshold,
            self_cal,
            regularization,
            smoothness,
            iterations: iterations.unwrap_or(ReconstructionOptions::default().iterations),
        };
        options.push_str(&format!(" {cfg:?}"));
        reconstruct(vis, opt, &cfg)?
    } else {
        if iterations.is_some() || threshold.is_some() || self_cal || regularization.is_some() || smoothness.is_some() {
            return Err(Error::out_of_range(
                "deconvolution",
                "iterations, threshold, penalties and self-calibration require deconvolve",
            ));
        }
        dirty_image(vis, opt)?
    };
    Ok((image, ImageProvenance::new(info, options)))
}

/// Preflight a set of image destinations before writing any plane. Existing
/// aliases include hard links. For new files resolve the parent directory,
/// which can itself contain symlinks, before comparing the leaf names.
pub fn check_image_outputs<'a>(input: &Path, outputs: impl IntoIterator<Item = &'a Path>) -> Result<()> {
    let mut paths = vec![input.to_owned()];
    for path in outputs {
        let absolute = std::path::absolute(path)?;
        let resolved = if let (Some(parent), Some(name)) = (absolute.parent(), absolute.file_name()) {
            parent.canonicalize()?.join(name)
        } else {
            absolute
        };
        for prior in &paths {
            if *prior == resolved
                || (prior.is_file() && resolved.is_file() && same_file::is_same_file(prior, &resolved)?)
            {
                return Err(Error::out_of_range(
                    "image output",
                    format!("give the input and each output a different path: {}", path.display()),
                ));
            }
        }
        paths.push(resolved);
    }
    Ok(())
}

/// Which plane of a [`DirtyImage`] to write.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Plane {
    Image,
    Beam,
}

/// The image or its dirty beam as a FITS image about the phase center.
pub fn fits(image: &DirtyImage, info: &VisInfo, plane: Plane, provenance: &ImageProvenance) -> FitsImage {
    let (data, name) = match plane {
        Plane::Image => (&image.image, if image.reconstruction.is_some() { "restored image" } else { "dirty image" }),
        Plane::Beam => (&image.beam, "dirty beam"),
    };
    write_plane(image, info, provenance, data, name)
}

/// The unconvolved model [Jy/pixel] or residual [Jy/beam].
pub fn component_fits(
    image: &DirtyImage,
    info: &VisInfo,
    plane: &str,
    provenance: &ImageProvenance,
) -> Result<FitsImage> {
    let sky =
        image.reconstruction.as_ref().ok_or_else(|| Error::Missing("model and residual need deconvolution".into()))?;
    let data = match plane {
        "model" => &sky.model,
        "residual" => &sky.residual,
        _ => return Err(Error::out_of_range("plane", "expected model or residual")),
    };
    Ok(write_plane(image, info, provenance, data, plane))
}

fn write_plane(
    image: &DirtyImage,
    info: &VisInfo,
    provenance: &ImageProvenance,
    data: &[f64],
    name: &str,
) -> FitsImage {
    let n = image.n;
    let input = &info.input;
    let mut history = vec![
        format!("doppio {}: {name} ({} weighting, {})", provenance.doppio_version, image.weighting, image.method),
        format!(
            "input {}",
            Path::new(&input.path).file_name().map_or(input.path.clone(), |n| n.to_string_lossy().into_owned())
        ),
        format!("sha256 {}", input.sha256),
        format!(
            "polarization {}, {:.6} to {:.6} GHz",
            info.polarization.name(),
            info.frequency[0] / 1e9,
            info.frequency[1] / 1e9
        ),
    ];
    history.extend(provenance.options.as_bytes().chunks(72).map(|c| String::from_utf8_lossy(c).into_owned()));
    for message in reconstruction_warnings(image) {
        // One FITS HISTORY card carries at most 72 ASCII bytes.
        history.extend(message.as_bytes().chunks(72).map(|c| String::from_utf8_lossy(c).into_owned()));
    }
    fits_image::FitsImage {
        nx: n,
        ny: n,
        data: data.iter().map(|x| *x as f32).collect(),
        ra: info.ra,
        dec: info.dec,
        crpix: [(n / 2 + 1) as f64; 2],
        equinox: info.equinox,
        cdelt: [-image.cell, image.cell],
        unit: if name == "model" { "JY/PIXEL" } else { "JY/BEAM" }.into(),
        object: info.source.clone(),
        beam: image.restoring.filter(|_| name != "model").map(|b| (b.major, b.minor, b.pa)),
        history,
    }
}

fn input_json(info: Option<&VisInfo>, vis: &VisSet) -> Value {
    let mut input = json!({
        "visibilities": vis.len(),
        "scans": vis.n_scans(),
        "uv_max_wavelengths": vis.uv_max(),
    });
    if let Some(info) = info {
        let file = json!({
            "file": info.input.path,
            "format": info.format,
            "source": info.source,
            "ra": format_ra_vex(info.ra, 7),
            "dec": format_dec_vex(info.dec, 6),
            "ra_deg": info.ra.to_degrees(),
            "dec_deg": info.dec.to_degrees(),
            "polarization": info.polarization.name(),
            "antennas": info.antennas,
            "frequency_hz": info.frequency,
            "start": info.start.to_string(),
            "stop": info.stop.to_string(),
            "flagged": info.flagged,
        });
        for (key, value) in file.as_object().into_iter().flatten() {
            input[key] = value.clone();
        }
    }
    input
}

fn beam_json(beam: Option<Beam>) -> Value {
    beam.map_or(
        Value::Null,
        |b| json!({"major_mas": b.major / MAS, "minor_mas": b.minor / MAS, "pa_deg": b.pa.to_degrees()}),
    )
}

pub const SELF_CAL_WARNING: &str =
    "phase self-calibration can shift the image origin. Use the original phase-referenced visibilities for astrometry.";

/// Distinguish an unfinished fit from a strong prior. The smoothness cost
/// of one isolated interior pixel with flux S is 2 gamma S².
pub fn reconstruction_warnings(image: &DirtyImage) -> Vec<&'static str> {
    let mut warnings = Vec::new();
    if let Some(sky) = &image.reconstruction {
        if !sky.phases.is_empty() {
            warnings.push(SELF_CAL_WARNING);
        }
        if let Some(r) = sky.rml {
            if !sky.converged {
                warnings.push("RML did not converge. Check the projected gradient and increase the iteration cap.");
            }
            if 2. * r.smoothness * image.peak.value.abs() > r.regularization {
                warnings.push("RML smoothness can spread compact flux into a halo on sparse baselines. Compare with smoothness zero.");
            }
        }
    }
    warnings
}

/// The report of `doppio image`: one JSON object, angles in mas and degrees as their keys say.
/// `info`: the file the visibilities came from, `None` for arrays.
pub fn image_report(info: Option<&VisInfo>, vis: &VisSet, image: &DirtyImage, provenance: &ImageProvenance) -> Value {
    let mut report = json!({
        "input": input_json(info, vis),
        "image": {
            "pixels": image.n,
            "cell_mas": image.cell / MAS,
            "weighting": image.weighting.to_string(),
            "method": image.method,
        },
        "beam": beam_json(image.restoring),
        "peak": {
            "jy_per_beam": image.peak.value,
            "east_mas": image.peak.l / MAS,
            "north_mas": image.peak.m / MAS,
        },
        "rms_jy_per_beam": image.rms,
        "noise_jy_per_beam": image.noise,
        "warnings": info.map_or(Vec::new(), |info| info.warnings.clone()),
        "provenance": provenance,
    });
    if let Some(sky) = &image.reconstruction {
        report["reconstruction"] = json!({
            "algorithm":sky.algorithm.name(),
            "iterations":sky.iterations,
            "converged":sky.converged,
            "threshold_jy_per_beam":sky.threshold,
            "model_flux_jy":sky.model.iter().sum::<f64>(),
            "residual_rms_jy_per_beam":sky.residual_rms,
            "phases":sky.phases.iter().map(|phase|json!({
                "scan":phase.scan,"antenna":phase.antenna,"reference":phase.reference,"radians":phase.radians
            })).collect::<Vec<_>>(),
        });
        if let Some(r) = sky.rml {
            report["reconstruction"]["rml"] = json!({
                "regularization_jy":r.regularization, "smoothness":r.smoothness,
                "initial_objective":r.initial_objective, "objective":r.objective,
                "coordinate_steps":r.coordinate_steps, "projected_gradient":r.projected_gradient, "tolerance":r.tolerance
            });
        }
        if let Some(warnings) = report["warnings"].as_array_mut() {
            warnings.extend(reconstruction_warnings(image).into_iter().map(|message| json!(message)));
        }
    }
    report
}

fn errors_json(e: &Errors) -> Value {
    json!({
        "east_mas": e.sigma[0] / MAS,
        "north_mas": e.sigma[1] / MAS,
        "correlation": e.correlation,
        "ellipse": {"major_mas": e.major / MAS, "minor_mas": e.minor / MAS, "pa_deg": e.pa.to_degrees()},
        "flux_jy": e.flux,
    })
}

/// What the phase center of a data set stands for: the reference of every offset.
pub const REFERENCE_MEANING: &str = "the direction the data were correlated and calibrated to: the catalog coordinates of a natural source; for a spacecraft the trajectory given to the correlator, which the coordinates only label";

/// What a phase-referenced position hangs on.
pub const CALIBRATOR_MEANING: &str = "the calibrator the data are phase-referenced to, at the coordinates it was assumed at: the position is relative to them, and an error of them moves it by as much";

/// The calibrator of phase-referenced data, for a report.
pub fn calibrator_json(c: &Source) -> Value {
    json!({
        "is": CALIBRATOR_MEANING,
        "name": c.name,
        "ra": format_ra_vex(c.ra, 7),
        "dec": format_dec_vex(c.dec, 6),
        "ra_deg": c.ra.to_degrees(),
        "dec_deg": c.dec.to_degrees(),
        "frame": if c.equinox.trim().is_empty() { NO_FRAME } else { c.equinox.trim() },
    })
}

/// What to know before a fitted position is used, each in a sentence: what the file leaves in
/// doubt, lobes that compete, a bootstrap over too few scans or with replicates that failed.
pub fn position_warnings(info: Option<&VisInfo>, fit: &PositionFit) -> Vec<String> {
    let mut warnings = info.map_or(Vec::new(), |info| info.warnings.clone());
    if let Some(search) = fit.lobes.as_ref().filter(|search| search.ambiguous) {
        let unfitted = match search.unfitted {
            0 => String::new(),
            n => format!(", {n} could not be fitted"),
        };
        warnings.push(format!(
            "the position is ambiguous: the data do not single out one lobe ({} other fit nearly as well{unfitted}); \
             a wider field shows more of them, more stations, time or bandwidth remove them",
            search.competing
        ));
    }
    let asked = fit.replicates + fit.dropped;
    if fit.dropped > 0 && fit.bootstrap.is_none() {
        warnings.push(format!(
            "no bootstrap errors: {} of {asked} replicates did not converge, and the rest are a selected sample",
            fit.dropped
        ));
    } else if fit.dropped > 0 {
        warnings.push(format!("{} of {asked} bootstrap replicates did not converge and are left out", fit.dropped));
    }
    if fit.bootstrap.is_some() && fit.scans < FEW_SCANS {
        warnings.push(format!(
            "the bootstrap draws from {} scans: with fewer than {FEW_SCANS} its errors come out low; \
             take the larger of the Fisher and the bootstrap error",
            fit.scans
        ));
    }
    warnings
}

/// The report of `doppio position`. `offset` is from the phase center, east (`d RA cos Dec`) and
/// north; `fisher` and `bootstrap` are one-sigma statistical errors (see [`doppio_image::fit`]).
pub fn position_report(
    info: Option<&VisInfo>,
    vis: &VisSet,
    image: &DirtyImage,
    fit: &PositionFit,
    provenance: &ImageProvenance,
) -> Value {
    // on the sky, where the phase center is known
    let position = info.map(|info| {
        let (ra, dec) = sky_position(info.ra, info.dec, fit.offset[0], fit.offset[1]);
        json!({
            "ra": format_ra_vex(ra, 8),
            "dec": format_dec_vex(dec, 7),
            "ra_deg": ra.to_degrees(),
            "dec_deg": dec.to_degrees(),
            "frame": info.frame,
        })
    });
    // what the offset is counted from, and when
    let reference = match info {
        Some(info) => json!({
            "is": "the phase center of the data",
            "meaning": REFERENCE_MEANING,
            "ra": format_ra_vex(info.ra, 7),
            "dec": format_dec_vex(info.dec, 6),
            "ra_deg": info.ra.to_degrees(),
            "dec_deg": info.dec.to_degrees(),
            "frame": info.frame,
        }),
        None => json!({"is": "the phase center of the arrays", "meaning": REFERENCE_MEANING}),
    };
    let relative_to = info.and_then(|info| info.calibrator.as_ref()).map(calibrator_json);
    let epoch = info.map(|info| {
        json!({
            "mean": info.epoch.to_string(),
            "start": info.start.to_string(),
            "stop": info.stop.to_string(),
            "is": "the mean time of the visibilities by their weights, in the time system of the file",
        })
    });
    let lobes = fit.lobes.as_ref().map(|search| {
        let lobe = |l: &Lobe| {
            json!({
                "east_mas": l.offset[0] / MAS,
                "north_mas": l.offset[1] / MAS,
                "flux_jy": l.flux,
                "delta_chi2": l.delta_chi2,
                "likelihood_ratio": l.likelihood_ratio,
                "bootstrap_share": l.share,
            })
        };
        json!({
            "field_mas": search.field / MAS,
            "maxima": search.maxima,
            "fitted": search.lobes.len(),
            "competing": search.competing,
            "ambiguous": search.ambiguous,
            "limits": {"likelihood_ratio": AMBIGUOUS_RATIO, "bootstrap_share": AMBIGUOUS_SHARE},
            "lobes": search.lobes.iter().map(lobe).collect::<Vec<_>>(),
        })
    });
    json!({
        "input": input_json(info, vis),
        "model": match fit.model { Model::Point => "point", Model::Gaussian => "gaussian" },
        "reference": reference,
        "relative_to": relative_to,
        "epoch": epoch,
        "offset": {
            "east_mas": fit.offset[0] / MAS,
            "north_mas": fit.offset[1] / MAS,
            "is": "east = d RA cos Dec, north = d Dec, from the reference, in the tangent plane there",
        },
        "position": position,
        "ambiguous": fit.lobes.as_ref().map(|search| search.ambiguous),
        "lobes": lobes,
        "flux_jy": fit.flux,
        "fwhm_mas": fit.fwhm.map(|w| w / MAS),
        "fwhm_sigma_mas": fit.fwhm_sigma.map(|w| w / MAS),
        "fisher": errors_json(&fit.fisher),
        "bootstrap": fit.bootstrap.as_ref().map(errors_json),
        "bootstrap_replicates": fit.replicates,
        "bootstrap_dropped": fit.dropped,
        "warnings": position_warnings(info, fit),
        "chi2_reduced": fit.chi2_reduced,
        "iterations": fit.iterations,
        "beam": beam_json(image.restoring),
        "dirty_peak": {
            "jy_per_beam": image.peak.value,
            "east_mas": image.peak.l / MAS,
            "north_mas": image.peak.m / MAS,
        },
        "systematics": "not included: delay error times the separation from the calibrator, ionosphere, calibrator position and structure",
        "provenance": provenance,
    })
}

/// What says where the scans of arrays are.
#[derive(Clone, Copy, Debug, Default)]
pub struct ArrayScans<'a> {
    /// The scan of every visibility: nothing is detected.
    pub scan: Option<&'a [u32]>,
    /// The two antennas of every visibility: the integration time is then the step along one
    /// baseline, as for a file.
    pub baseline: Option<&'a [(u16, u16)]>,
    /// Seconds without data that end a scan.
    pub gap: Option<f64>,
}

/// A visibility set from arrays: `u`, `v` [wavelengths] counted as [`VisSet`] counts them (a
/// source at `(l, m)` has the phase `-2 pi (u l + v m)`), visibilities [Jy], weights (`None`: all
/// 1) and times [s] (`None`: all 0, one scan).
///
/// Scans. The bootstrap draws scans, so it matters what one is. With `scans.scan` they are given.
/// With `scans.gap`, or with the antennas, they are found as for a file. With times alone the
/// steps between all times are all there is to go by, and time stamps that differ between
/// baselines by milliseconds then look like integrations: the scans found that way come back
/// with a warning that says how many they are and what ended them.
pub fn visibilities_from_arrays(
    u: &[f64],
    v: &[f64],
    vis: &[Complex<f64>],
    weight: Option<&[f64]>,
    time: Option<&[f64]>,
    scans: ArrayScans,
) -> Result<(VisSet, Option<String>)> {
    let n = vis.len();
    let lengths = [
        Some(u.len()),
        Some(v.len()),
        weight.map(<[f64]>::len),
        time.map(<[f64]>::len),
        scans.scan.map(<[u32]>::len),
        scans.baseline.map(<[(u16, u16)]>::len),
    ];
    if lengths.iter().flatten().any(|l| *l != n) {
        return Err(Error::out_of_range(
            "visibilities",
            format!("u, v, vis, weight, time, scan and antennas of different lengths ({n} visibilities)"),
        ));
    }
    let mut set = VisSet::default();
    for i in 0..n {
        let (weight, time) = (weight.map_or(1.0, |w| w[i]), time.map_or(0.0, |t| t[i]));
        set.push([u[i], v[i], 0.0], vis[i], weight, time, scans.baseline.map_or((0, 0), |b| b[i]), 0);
    }
    set.check()?;
    if let Some(scan) = scans.scan {
        // numbered from 0 without holes, in the order of their numbers
        let mut numbers: Vec<u32> = scan.to_vec();
        numbers.sort_unstable();
        numbers.dedup();
        set.scan = scan.iter().map(|s| numbers.binary_search(s).unwrap_or(0) as u32).collect();
        return Ok((set, None));
    }
    let gap = scans.gap.unwrap_or_else(|| set.scan_gap(0.0));
    let found = set.assign_scans(Some(gap));
    let guessed = time.is_some() && scans.gap.is_none() && scans.baseline.is_none();
    let warning = guessed.then(|| {
        format!(
            "the scans were found from the times alone: {found}, each ended by {gap:.3} s without data (three \
             times the typical step between all times, 5 s or more); the bootstrap draws scans, so give scan, \
             the antennas or scan_gap if that is not what a scan is"
        )
    });
    Ok((set, warning))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn polarization_names() {
        assert_eq!(Polarization::parse(" i "), Some(Polarization::I));
        assert_eq!(Polarization::parse("ll"), Some(Polarization::Product(-2)));
        assert_eq!(Polarization::parse("YX").map(Polarization::name), Some("YX"));
        assert_eq!(Polarization::parse("Q"), None);
        let path = Path::new("x.uvf");
        assert_eq!(products(&[-1, -2, -3, -4], Polarization::I, path).unwrap(), [0, 1]);
        assert_eq!(products(&[-2], Polarization::I, path).unwrap(), [0]);
        assert_eq!(products(&[1], Polarization::I, path).unwrap(), [0]);
        assert_eq!(products(&[-5, -6, -7], Polarization::Product(-6), path).unwrap(), [1]);
        assert!(products(&[-3, -4], Polarization::I, path).is_err());
    }

    /// Two hands of equal weight halve the variance; a flagged hand leaves the other as it is.
    #[test]
    fn hands_combine_into_total_intensity() {
        let (vis, weight) = combine([[1.0, 2.0, 4.0], [3.0, 0.0, 4.0]].into_iter()).unwrap();
        assert_eq!((vis, weight), (Complex::new(2.0, 1.0), 8.0));
        let (vis, weight) = combine([[1.0, 2.0, 4.0], [3.0, 0.0, 0.0]].into_iter()).unwrap();
        assert_eq!((vis, weight), (Complex::new(1.0, 2.0), 4.0));
        assert!(combine([[1.0, 2.0, -1.0], [3.0, 0.0, f64::NAN]].into_iter()).is_none());
    }

    /// An offset on the sky and back: at the pole of the projection and far from it.
    #[test]
    fn offsets_become_sky_positions() {
        let (ra0, dec0) = (1.0, 0.7);
        let (ra, dec) = sky_position(ra0, dec0, 0.0, 0.0);
        assert!(ra == ra0 && (dec - dec0).abs() < 1e-15);
        let (ra, dec) = sky_position(ra0, dec0, 3.0 * MAS, -2.0 * MAS);
        assert!(((ra - ra0) * dec0.cos() / MAS - 3.0).abs() < 1e-6 && ((dec - dec0) / MAS + 2.0).abs() < 1e-6);
        let (ra, _) = sky_position(0.0, 0.2, -1e-6, 0.0);
        assert!(ra > 6.2);
    }
}
