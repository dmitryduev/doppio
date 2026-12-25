//! `doppio.phaseref`: a multi-source file of a phase-referenced observation to calibrated
//! visibilities of the target and a check source, the station solutions, and positions relative
//! to the calibrator, as `doppio phaseref` does it.

use std::path::{Path, PathBuf};

use doppio::doppio_image::MAS;
use doppio::doppio_io::uvfits;
use doppio::doppio_station::source::{parse_dec, parse_ra};
use doppio::feed::{Hand, Kind, Mount};
use doppio::image::{self as pipeline, FitOptions, ImageOptions, ImageProvenance, Model, Polarization};
use doppio::outputs::check_outputs;
use doppio::phaseref::{self as calibration, Calibrated, Combine, ConnectOptions, Options, Role, Trust};
use numpy::{Complex64, PyArray1};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

use crate::err;
use crate::image::{Image, Position, dict};

/// A phase-referenced observation, calibrated (`phaseref()`).
#[pyclass(frozen, module = "doppio")]
pub struct PhaseRef {
    result: calibration::PhaseRef,
    /// The files that were read, absolute: the input, then the tone file if one was given.
    inputs: Vec<PathBuf>,
}

impl PhaseRef {
    /// What speaks against the position of each source, for the files: as `doppio phaseref -o` fits
    /// them with its default options.
    fn trusts(&self) -> PyResult<Vec<Trust>> {
        let positions = self.result.locate_all(&ImageOptions::default(), &FitOptions::default()).map_err(err)?;
        Ok(self.result.trusts(&positions))
    }

    /// Refuse to write over a file that was read.
    fn check_output(&self, path: &Path) -> PyResult<()> {
        check_outputs("output", self.inputs.iter().map(PathBuf::as_path), [path]).map_err(err)
    }

    /// A source by its role (`"target"`, `"check"`, `"calibrator"`) or by its name.
    fn find(&self, source: &str) -> PyResult<&Calibrated> {
        let sources = &self.result.sources;
        let by_role = sources.iter().find(|s| s.role.name() == source);
        let found = by_role.or_else(|| sources.iter().find(|s| s.info.source.eq_ignore_ascii_case(source)));
        found.ok_or_else(|| {
            let names: Vec<String> = sources.iter().map(|s| format!("{} ({})", s.info.source, s.role.name())).collect();
            PyValueError::new_err(format!("source {source:?}: this calibration has {}", names.join(", ")))
        })
    }
}

#[pymethods]
impl PhaseRef {
    /// Names of the stations with data.
    #[getter]
    fn stations(&self) -> Vec<String> {
        self.result.stations.clone()
    }
    /// The reference station: its phase, delay and rate are zero. Where none was asked for, the
    /// station in most visibilities of the calibrator, or another that has solutions in more of
    /// its scans (`summary["notes"]` then says so).
    #[getter]
    fn reference(&self) -> String {
        self.result.stations[self.result.reference].clone()
    }
    /// The calibrator as it was assumed: `name`, `ra_deg`, `dec_deg`, `frame`. Positions are
    /// relative to these coordinates.
    #[getter]
    fn calibrator<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        dict(py, &pipeline::calibrator_json(&self.result.calibrator))
    }
    /// The sources that were calibrated: (name, role), the calibrator first.
    #[getter]
    fn sources(&self) -> Vec<(String, &'static str)> {
        self.result.sources.iter().map(|s| (s.info.source.clone(), s.role.name())).collect()
    }
    /// The report of `doppio phaseref --json`, without the positions: `solutions` (how many
    /// stations were solved, not detected (`weak`), detected and not to be trusted (`unsure`, by
    /// reason in `unsure_why`), without data), `connection` (gaps bridged, not unique, jumps)
    /// and per source what was calibrated and what was `left_out`, by reason.
    #[getter]
    fn summary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        dict(py, &self.result.report())
    }
    /// How well the bands and hands of each station add up where they were fitted together
    /// (`combine=`): one dict per station and fit with `figure`, the amplitude of all together
    /// over the sum of the amplitudes one by one (1 when the alignment is right;
    /// `summary["coherence_limit"]` is where a warning starts), and `offsets_deg`, how far each
    /// band and hand is from the rest over the run. Empty where each band was fitted by itself.
    #[getter]
    fn coherence<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        dict(py, &self.result.report()["coherence"])
    }
    /// The alignment of bands and hands on the bright source (`combine=`): `source`, `chosen`
    /// (not named with `align=`), `scans`, `stations` and `offsets`, one dict per station, hand,
    /// band and scan with `phase_deg` and `delay_ns` against what the bands and hands of the
    /// station have in common, and their errors. `None` where each band was fitted by itself.
    #[getter]
    fn alignment<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        dict(py, &self.result.solutions_json()["alignment"])
    }
    /// What was made of linear feeds (`doppio phaseref --json`, `feeds`): `stations` (`feeds`,
    /// `known_from`: named, file, cross hands or labels; `quarter_turn`), the `track` of the
    /// phase between X and Y (one dict per station, band and measurement with `source`,
    /// `phase_deg` and its error: how far the Y feed is ahead of the X feed), its `steps`, the
    /// `tone` it was followed on, what was `left_out` for want of a phase, the `source` of the
    /// delays and its `scans` with `xy`, what `moved` between two of them, the bands left
    /// `undetermined`, and the cross hands over the parallel hands before and after. `None`
    /// where no station has linear feeds.
    #[getter]
    fn feeds<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        dict(py, &self.result.report()["feeds"])
    }
    /// What the noise of the calibrator's solutions and of the alignment adds to the errors of a
    /// position of `source`: (east, north) [mas], to be added in quadrature to those of
    /// `position()`. Small where the calibrator is strong; with a weak one it can be most of
    /// the error. `None` where no visibilities are calibrated.
    #[pyo3(signature = (source="target"))]
    fn calibration_error(&self, source: &str) -> PyResult<Option<(f64, f64)>> {
        Ok(self.find(source)?.calibration_error().map(|e| (e[0] / MAS, e[1] / MAS)))
    }
    /// The table of `--solutions`: `solutions`, one dict per interval, band and station
    /// (`status`, `phase_deg`, `delay_ns`, `rate_ps_per_s` with their errors, `detection`,
    /// `seconds`), and `gaps` between them (`link`, `turns`, `remainder_deg`,
    /// `prediction_sigma_deg`). A delay is positive when the station's signal is late.
    #[getter]
    fn solutions<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        dict(py, &self.result.solutions_json())
    }
    /// The calibrated visibilities of a source (`"target"`, `"check"`, `"calibrator"` or its
    /// name) as arrays, the channels of each band averaged: `u`, `v`, `w` [wavelengths, counted so
    /// that a source `(l, m)` east and north of the phase center has the phase
    /// `-2 pi (u l + v m)`], `vis` [complex], `weight`, `time` [s since 0 h of the day `mjd0`],
    /// `scan`, `antenna1`, `antenna2`, `band`. They go to `position()` and `image()` as they are.
    #[pyo3(signature = (source="target"))]
    fn visibilities<'py>(&self, py: Python<'py>, source: &str) -> PyResult<Bound<'py, PyDict>> {
        let vis = &self.find(source)?.vis;
        let out = PyDict::new(py);
        out.set_item("u", PyArray1::from_slice(py, &vis.u))?;
        out.set_item("v", PyArray1::from_slice(py, &vis.v))?;
        out.set_item("w", PyArray1::from_slice(py, &vis.w))?;
        let complex: Vec<Complex64> = vis.vis.iter().map(|c| Complex64::new(c.re, c.im)).collect();
        out.set_item("vis", PyArray1::from_vec(py, complex))?;
        out.set_item("weight", PyArray1::from_slice(py, &vis.weight))?;
        out.set_item("time", PyArray1::from_slice(py, &vis.time))?;
        out.set_item("scan", PyArray1::from_slice(py, &vis.scan))?;
        out.set_item("antenna1", PyArray1::from_vec(py, vis.baseline.iter().map(|b| b.0).collect()))?;
        out.set_item("antenna2", PyArray1::from_vec(py, vis.baseline.iter().map(|b| b.1).collect()))?;
        out.set_item("band", PyArray1::from_slice(py, &vis.band))?;
        out.set_item("mjd0", vis.mjd0)?;
        Ok(out)
    }
    /// The position of a calibrated source, as `position()` gives it for a file: the offset from
    /// its phase center, relative to the calibrator as assumed (`summary["relative_to"]`).
    /// Statistical errors only: what differs between the calibrator and the source is not in
    /// them, and the check source shows how large that is. A source whose fitted flux is below 5
    /// of its errors is not detected and has no position: `MissingError`. So has one whose lobe is
    /// not certain, in a run of fewer than five calibrator scans. As in the JSON of
    /// `doppio phaseref`, `summary` has `turns_not_checked` (the warning, or `None`) and for the
    /// target `do_not_trust` and `do_not_trust_because` (the check source, fitted too, is not where
    /// it should be, or the reduced chi-square is far above 1); each is also a `UserWarning` and in
    /// `warnings`.
    #[pyo3(signature = (source="target", *, npix=512, cell_mas=None, model="point", bootstrap=200, seed=1, lobes=5))]
    #[allow(clippy::too_many_arguments)]
    fn position(
        &self,
        py: Python,
        source: &str,
        npix: usize,
        cell_mas: Option<f64>,
        model: &str,
        bootstrap: usize,
        seed: u64,
        lobes: usize,
    ) -> PyResult<Position> {
        let found = self.find(source)?;
        let opt = ImageOptions { n: npix, cell: cell_mas.map(|c| c * MAS), ..Default::default() };
        let fit_options = FitOptions {
            model: match model {
                "point" => Model::Point,
                "gaussian" => Model::Gaussian,
                other => return Err(PyValueError::new_err(format!("model {other:?}: \"point\" or \"gaussian\""))),
            },
            bootstrap,
            seed,
            lobes,
            ..Default::default()
        };
        let result = &self.result;
        if found.vis.is_empty() {
            let reason = "no visibilities are calibrated";
            return Err(crate::MissingError::new_err(format!("{}: {reason}", found.info.source)));
        }
        let (dirty, fit) = py.detach(|| pipeline::locate(&found.vis, &opt, &fit_options)).map_err(err)?;
        // no position: the fit of noise, or of a lobe that is not certain, gives one all the same
        if let Some(reason) = py.detach(|| result.withheld(found, &fit, &opt)) {
            return Err(crate::MissingError::new_err(format!("{}: {reason}", found.info.source)));
        }
        // the check source is a point, as the command fits it
        let point = FitOptions { model: Model::Point, ..fit_options };
        let check = result.source(Role::Check).filter(|_| found.role == Role::Target);
        let check = py.detach(|| check.map(|check| result.locate(check, &opt, &point)).transpose()).map_err(err)?;
        let located = Ok((dirty, fit));
        let trust = match found.role {
            Role::Calibrator => Trust::default(),
            _ => result.trust(found, &located, check.as_ref()),
        };
        let (dirty, fit) = located.map_err(PyValueError::new_err)?;
        let provenance = ImageProvenance::new(Some(&found.info), format!("{:?} {fit_options:?}", self.result.options));
        let mut report = pipeline::position_report(Some(&found.info), &found.vis, &dirty, &fit, &provenance);
        trust.add_to(&mut report, found.role);
        if found.known.is_some() {
            found.add_miss_to(&mut report, &fit);
        }
        for warning in trust.distrust(&found.info.source).into_iter().chain(trust.unchecked) {
            let category = py.get_type::<pyo3::exceptions::PyUserWarning>();
            PyErr::warn(py, &category, &std::ffi::CString::new(warning.as_str()).unwrap_or_default(), 1)?;
            if let Some(list) = report["warnings"].as_array_mut() {
                list.push(serde_json::json!(warning));
            }
        }
        Ok(Position { fit, report })
    }
    /// The dirty image of a calibrated source, as `image()` gives it for a file.
    #[pyo3(signature = (source="target", *, npix=512, cell_mas=None))]
    fn image(&self, py: Python, source: &str, npix: usize, cell_mas: Option<f64>) -> PyResult<Image> {
        let found = self.find(source)?;
        let opt = ImageOptions { n: npix, cell: cell_mas.map(|c| c * MAS), ..Default::default() };
        let dirty = py.detach(|| pipeline::dirty_image(&found.vis, &opt)).map_err(err)?;
        let provenance = ImageProvenance::new(Some(&found.info), format!("{:?} {opt:?}", self.result.options));
        let report = pipeline::image_report(Some(&found.info), &found.vis, &dirty, &provenance);
        // absolute, so that `write_fits` still knows the input after a chdir
        let mut info = found.info.clone();
        info.input.path = self.inputs[0].display().to_string();
        let also = self.inputs[1..].to_vec();
        Ok(Image { dirty, info: Some(info), also, provenance, report })
    }
    /// Write the calibrated visibilities of a source as a UVFITS file of one source, which
    /// `position()`, `image()` and other packages read. It names the calibrator in its header (`PHSREF`) and says what speaks
    /// against a position fitted to it (`PHSREFST`, the reason in `PHSREF01`, ...).
    #[pyo3(signature = (path, source="target"))]
    fn write(&self, py: Python, path: PathBuf, source: &str) -> PyResult<()> {
        let found = self.find(source)?;
        if found.vis.is_empty() {
            return Err(PyValueError::new_err(format!("{}: no visibilities are calibrated", found.info.source)));
        }
        let antennas = self.result.antennas();
        self.check_output(&path)?;
        let trusts = py.detach(|| self.trusts())?;
        let trust = self.result.sources.iter().zip(&trusts).find(|(s, _)| std::ptr::eq(*s, found)).map(|(_, t)| t);
        let file = uvfits::Uvfits { standing: trust.and_then(Trust::standing), ..found.uvfits(&antennas) };
        py.detach(|| std::fs::write(&path, uvfits::write(&file)))?;
        Ok(())
    }
    /// Write the table of solutions and gaps as JSON, with what speaks against the positions
    /// (`positions`: `status` and `reason` per source).
    fn write_solutions(&self, py: Python, path: PathBuf) -> PyResult<()> {
        self.check_output(&path)?;
        let trusts = py.detach(|| self.trusts())?;
        py.detach(|| std::fs::write(&path, format!("{}\n", self.result.solutions_file(&trusts))))?;
        Ok(())
    }
    fn __repr__(&self) -> String {
        let (connection, [solved, weak, unsure, absent]) = (self.result.connection(), self.result.outcomes());
        let sources: Vec<String> =
            self.result.sources.iter().skip(1).map(|s| format!("{} ({})", s.info.source, s.vis.len())).collect();
        format!(
            "PhaseRef(calibrator {}, reference {}, {solved} solutions ({} not found), {} of {} gaps bridged, {})",
            self.result.calibrator.name,
            self.result.stations[self.result.reference],
            weak + unsure + absent,
            connection.connected,
            connection.gaps,
            sources.join(", ")
        )
    }
}

/// Phase-reference a target to its calibrator: `file` is a FITS-IDI file with channels (as DiFX
/// and SFXC write) or a multi-source UVFITS file. In every scan of `calibrator` (or every
/// `solint` seconds of it) the phase, delay and rate of each station against the `reference`
/// station are fitted to all baselines, each band on its own; the solutions are joined in time
/// with the help of the rates, and applied to `target` and `check` at the time of each visibility
/// and the frequency of each channel. A gap where the number of turns is not certain (within
/// `connect_sigma`) or the phase misses its prediction by more than `max_jump_deg` is not
/// bridged by its two scans. Such gaps are then put to the whole run (`connect_run`, on by
/// default): the turns of all of them are decided together from all the scans of the station,
/// and taken where they are unique by a chi-square of `4 connect_sigma^2` against the next
/// best for every stiffness of the phase that the run allows. The visibilities in a gap that
/// stays open are left out and counted. The target is never calibrated on itself. `target_channels=(first, end)` keeps those channels of the target: a spacecraft
/// carrier. `polarization`: one product, or `"I"` for the mean of the two hands before the fit
/// (right for hands that are aligned); `None` is Stokes I where the file has it, else its first
/// parallel hand.
///
/// `combine="bands"`, `"hands"` or `"all"` fits the bands, RR and LL, or all of them of a station
/// together, for a calibrator too weak for a band and a hand alone: one phase at the middle of
/// the bands, one delay across them, one rate. The bands and hands are first aligned on the
/// scans of a bright source (`align=`; `None` takes the source of the file that aligns the most
/// stations), and the rotation of the feeds is taken out by the mount of each station
/// (`feed_rotation=False` leaves it in; `mounts={"YS": "nasmyth-right"}` where the file has one
/// wrong). `feed_rotation=True` takes it out of one hand too. `coherence` says how well the
/// bands and hands add up.
///
/// Linear feeds: with `combine="hands"` or `"all"` and a file with all four products, those of
/// every baseline of a linear station are made into circular hands first, with the phase and the
/// delay between its X and Y feeds measured on the bright source (`PhaseRef.feeds`). Which
/// stations are linear: `feeds={"AA": "linear", "BB": "circular"}`, else as the file says, else
/// those whose cross hands show it, whatever the labels. What cannot be done is an error: no
/// cross products, a phase between X and Y that nothing determines, a bright source polarized by
/// more than 0.25. The phase between X and Y is followed in time: on the bright scans, on the
/// calibrator's own scans, and with `target_circular="R"` (or `"L"`) on a target that is a
/// circularly polarized tone, a spacecraft carrier, in its channels of the file or of
/// `tone_file` (another file of the run that has it: a zoom band). Every source with the line
/// of the target is the tone, and what the tone has beyond the scans of unpolarized sources is
/// taken out per station (`PhaseRef.feeds["tone"]["levels"]`). Steps are found and not
/// smoothed over; what has no phase is left out and counted (`PhaseRef.feeds`).
/// `xy_calibrator=False` leaves out the search of the calibrator's scans with all products
/// together (scans that are detected product by product are used all the same).
///
/// `check_position=("18:09:15.06918", "+50:07:28.2016")`: where the check source is known to be
/// (J2000, right ascension in hours), where the file has it elsewhere. What it says of the errors
/// and of the trust in the target is then counted from there.
#[pyfunction]
#[pyo3(signature = (file, *, calibrator, target, check=None, reference=None, solint=None, polarization=None,
    bands=None, scan_gap=None, target_channels=None, detection=None, connect_sigma=3.0, max_jump_deg=90.0,
    connect_run=true, combine=None, align=None, feed_rotation=None, mounts=None, feeds=None,
    target_circular=None, tone_file=None, xy_calibrator=true, check_position=None))]
#[allow(clippy::too_many_arguments)]
pub fn phaseref(
    py: Python,
    file: PathBuf,
    calibrator: &str,
    target: &str,
    check: Option<String>,
    reference: Option<String>,
    solint: Option<f64>,
    polarization: Option<&str>,
    bands: Option<Vec<usize>>,
    scan_gap: Option<f64>,
    target_channels: Option<(usize, usize)>,
    detection: Option<f64>,
    connect_sigma: f64,
    max_jump_deg: f64,
    connect_run: bool,
    combine: Option<&str>,
    align: Option<String>,
    feed_rotation: Option<bool>,
    mounts: Option<std::collections::BTreeMap<String, String>>,
    feeds: Option<std::collections::BTreeMap<String, String>>,
    target_circular: Option<&str>,
    tone_file: Option<PathBuf>,
    xy_calibrator: bool,
    check_position: Option<(String, String)>,
) -> PyResult<PhaseRef> {
    let check_position = check_position
        .map(|(ra, dec)| Ok((parse_ra(&ra)?, parse_dec(&dec)?)))
        .transpose()
        .map_err(|e: doppio::doppio_core::Error| PyValueError::new_err(format!("check_position: {e}")))?;
    let target_circular = target_circular
        .map(|text| {
            Hand::parse(text).ok_or_else(|| PyValueError::new_err(format!("target_circular {text:?}: \"R\" or \"L\"")))
        })
        .transpose()?;
    if tone_file.is_some() && target_circular.is_none() {
        return Err(PyValueError::new_err(
            "tone_file: the tone of the target is read where its hand is said (target_circular=)",
        ));
    }
    let combine = match combine {
        None => Combine::None,
        Some(text) => Combine::parse(text)
            .ok_or_else(|| PyValueError::new_err(format!("combine {text:?}: \"bands\", \"hands\", \"all\" or None")))?,
    };
    if align.is_some() && combine == Combine::None {
        return Err(PyValueError::new_err(
            "align: bands and hands are aligned where they are fitted together (combine=)",
        ));
    }
    let mounts = mounts
        .unwrap_or_default()
        .into_iter()
        .map(|(station, mount)| match Mount::parse(&mount) {
            Some(found) => Ok((station, found)),
            None => {
                let known: Vec<&str> = Mount::ALL.iter().map(|m| m.name()).collect();
                Err(PyValueError::new_err(format!("mount {mount:?} of {station}: one of {}", known.join(", "))))
            }
        })
        .collect::<PyResult<Vec<_>>>()?;
    let feeds = feeds
        .unwrap_or_default()
        .into_iter()
        .map(|(station, kind)| match Kind::parse(&kind) {
            Some(found) => Ok((station, found)),
            None => Err(PyValueError::new_err(format!("feeds {kind:?} of {station}: \"linear\" or \"circular\""))),
        })
        .collect::<PyResult<Vec<_>>>()?;
    if target_circular.is_some() && !combine.hands() {
        return Err(PyValueError::new_err(
            "target_circular: a tone of the target shows the phase between X and Y of linear feeds where their \
             products are put together (combine=\"hands\" or \"all\")",
        ));
    }
    if feeds.iter().any(|f| f.1 == Kind::Linear) && !combine.hands() {
        return Err(PyValueError::new_err(
            "feeds: the products of linear feeds are put together where the hands are fitted together \
             (combine=\"hands\" or \"all\")",
        ));
    }
    let polarization = polarization
        .map(|text| {
            Polarization::parse(text).ok_or_else(|| {
                PyValueError::new_err(format!("polarization {text:?}: I, RR, LL, RL, LR, XX, YY, XY or YX"))
            })
        })
        .transpose()?;
    let positive = |what: &str, x: f64| match x.is_finite() && x > 0.0 {
        true => Ok(x),
        false => Err(PyValueError::new_err(format!("{what} {x}: a positive number"))),
    };
    if max_jump_deg >= 180.0 {
        return Err(PyValueError::new_err("max_jump_deg: a miss of half a turn cannot be told from none"));
    }
    let defaults = Options::new(calibrator, target);
    let options = Options {
        check,
        check_position,
        reference,
        solint: solint.map(|s| positive("solint", s)).transpose()?,
        polarization,
        bands: bands.unwrap_or_default(),
        scan_gap: scan_gap.map(|s| positive("scan_gap", s)).transpose()?,
        target_channels,
        limit: detection.map(|x| positive("detection", x)).transpose()?.unwrap_or(defaults.limit),
        connect: ConnectOptions {
            sigmas: positive("connect_sigma", connect_sigma)?,
            max_jump: positive("max_jump_deg", max_jump_deg)?.to_radians(),
            whole: connect_run,
            ..Default::default()
        },
        combine,
        align,
        feed_rotation,
        mounts,
        feeds,
        target_circular,
        tone_file,
        xy_calibrator,
        ..defaults
    };
    let inputs = [Some(&file), options.tone_file.as_ref()]
        .into_iter()
        .flatten()
        .map(std::path::absolute)
        .collect::<std::io::Result<_>>()?;
    let result = py.detach(|| calibration::phaseref(&file, &options)).map_err(err)?;
    Ok(PhaseRef { result, inputs })
}
