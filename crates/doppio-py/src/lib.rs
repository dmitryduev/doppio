//! Python bindings of doppio: the package `doppio`, built with maturin (see `docs/PYTHON.md`).
//!
//! A thin layer. Every number is computed by the `doppio` pipeline crate; this crate converts the
//! arguments (configuration, epochs, station and target names), releases the GIL around the Rust
//! computation and hands the results back as frozen objects, numpy arrays or Arrow tables.

// units are written in square brackets ([m], [s], [rad], [Hz]) as in doppio-core
#![allow(rustdoc::broken_intra_doc_links)]

mod astrometry;
mod fringe;
mod fx;
mod image;
mod phaseref;
mod planning;
mod results;
mod table;

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

use doppio::doppio_core::{Epoch, Error, Ramp, RampSegment, Utc};
use doppio::doppio_io::UplinkTable;
use doppio::{Config, DopplerLink, Link, Observer, Plan, Provenance, Target};
use numpy::{AllowTypeChange, PyArray1, PyArrayLike1, PyReadonlyArrayDyn, PyUntypedArrayMethods};
use pyo3::exceptions::{PyArithmeticError, PyLookupError, PyRuntimeError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::pybacked::PyBackedStr;
use pyo3::types::{PyDict, PyMapping, PyTuple};
use rayon::prelude::*;

use results::{Delay, Doppler, Field, Pointing, Uvw};
use table::{Experiment, Table};

/// The name under which the geocenter is an observer (pypride's, and SFXC's phase center).
const GEOCENTER: &str = "GEOCENTR";

pyo3::create_exception!(
    doppio,
    MissingError,
    PyLookupError,
    "Something a computation needs is not there: a data file (the message names it, the data \
     store and the URL to get it from), a station, a source, a spacecraft."
);

/// A doppio error as the Python exception a caller expects.
fn err(e: Error) -> PyErr {
    let text = e.to_string();
    match e {
        Error::Io(e) => e.into(),
        Error::Parse { .. } | Error::OutOfRange { .. } => PyValueError::new_err(text),
        Error::Missing(_) => MissingError::new_err(text),
        Error::Convergence(_) => PyArithmeticError::new_err(text),
        Error::Other(_) => PyRuntimeError::new_err(text),
    }
}

fn mjd_sec(utc: Epoch<Utc>) -> (i32, f64) {
    (utc.day(), utc.sec())
}

/// A provenance record as a Python dict (through its JSON form, the one Parquet files carry).
fn provenance_dict<'py>(py: Python<'py>, provenance: &Provenance) -> PyResult<Bound<'py, PyAny>> {
    let json = serde_json::to_string(provenance).map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    py.import("json")?.call_method1("loads", (json,))
}

// ---------------------------------------------------------------------------------------------
// arguments

/// Text from Python: an `os.PathLike`, or a one-line `str` that names an existing file, is read;
/// any other `str` is the text itself.
fn text_of(obj: &Bound<PyAny>) -> PyResult<String> {
    if let Ok(text) = obj.extract::<String>()
        && (text.contains('\n') || !Path::new(&text).is_file())
    {
        return Ok(text);
    }
    Ok(std::fs::read_to_string(obj.extract::<PathBuf>()?)?)
}

/// A configuration from Python: `None` (the defaults), a mapping, TOML text or the path of a
/// TOML file. `legacy.enable` is applied and the result validated, as for a file; a key the
/// caller set that an enabled id would override is an error, in a mapping as in a file.
fn config_from(obj: Option<&Bound<PyAny>>) -> PyResult<Config> {
    let Some(obj) = obj.filter(|o| !o.is_none()) else { return Ok(Config::default()) };
    if obj.cast::<PyMapping>().is_ok() {
        // nested mappings of any kind, through the one format both sides speak; the mapping's
        // own keys, not a complete configuration, so that the ids know what the caller set
        let kwargs = PyDict::new(obj.py());
        kwargs.set_item("default", obj.py().get_type::<PyDict>())?;
        let json: String = obj.py().import("json")?.call_method("dumps", (obj,), Some(&kwargs))?.extract()?;
        return Config::from_json(&json).map_err(err);
    }
    Config::from_toml(&text_of(obj)?).map_err(err)
}

const NS_PER_DAY: i64 = 86_400_000_000_000;
/// MJD of 1970-01-01, the origin of `numpy.datetime64`.
const UNIX_MJD: i64 = 40_587;

/// `numpy.asarray(obj)` as `datetime64[ns]`: nanoseconds since 1970-01-01, read as UTC. Bare
/// numbers are refused (numpy would take 56655 for 56655 ns after 1970).
fn datetime_ns<'py>(obj: &Bound<'py, PyAny>) -> PyResult<PyReadonlyArrayDyn<'py, i64>> {
    let array = obj.py().import("numpy")?.call_method1("asarray", (obj,))?;
    let kind: String = array.getattr("dtype")?.getattr("kind")?.extract()?;
    if !matches!(kind.as_str(), "M" | "O" | "U") {
        return Err(PyTypeError::new_err(format!(
            "an epoch is a str, a datetime, a numpy.datetime64 or (mjd, sec), not a bare number (dtype kind {kind:?})"
        )));
    }
    array.call_method1("astype", ("datetime64[ns]",))?.call_method1("view", ("int64",))?.extract()
}

fn epoch_from_ns(ns: i64) -> PyResult<Epoch<Utc>> {
    if ns == i64::MIN {
        return Err(PyValueError::new_err("NaT is not an epoch"));
    }
    Ok(Epoch::new((UNIX_MJD + ns.div_euclid(NS_PER_DAY)) as i32, ns.rem_euclid(NS_PER_DAY) as f64 / 1e9))
}

fn epoch_from_mjd_sec(mjd: i64, sec: f64) -> PyResult<Epoch<Utc>> {
    match i32::try_from(mjd) {
        Ok(day) if sec.is_finite() => Ok(Epoch::new(day, sec)),
        _ => Err(PyValueError::new_err(format!("(mjd, sec) = ({mjd}, {sec}) is not an epoch"))),
    }
}

/// One UTC epoch from Python: a `str` (ISO 8601 or VEX, parsed by doppio), `(mjd, sec)` (MJD day
/// and seconds of day: the full two-part resolution, and the only way to name a leap second), or
/// anything `numpy.datetime64` takes (`datetime`, `datetime64`, ...; nanosecond resolution).
fn epoch(obj: &Bound<PyAny>) -> PyResult<Epoch<Utc>> {
    if let Ok(text) = obj.extract::<PyBackedStr>() {
        return Epoch::parse(&text).map_err(err);
    }
    if let Ok((mjd, sec)) = obj.extract::<(i64, f64)>() {
        return epoch_from_mjd_sec(mjd, sec);
    }
    let ns = datetime_ns(obj)?;
    let ns_is_scalar = ns.ndim() == 0;
    match ns.as_array().first() {
        Some(&ns) if ns_is_scalar => epoch_from_ns(ns),
        _ => Err(PyTypeError::new_err("expected one epoch: a str, (mjd, sec), a datetime or a numpy.datetime64")),
    }
}

/// UTC epochs from Python, one-dimensional: a `(mjd, sec)` tuple of an integer and a float array
/// (full resolution), or anything `numpy.asarray(..., dtype="datetime64[ns]")` takes.
fn epochs(obj: &Bound<PyAny>) -> PyResult<Vec<Epoch<Utc>>> {
    if let Ok(pair) = obj.cast::<PyTuple>()
        && pair.len() == 2
    {
        let mjd = obj.py().import("numpy")?.call_method1("asarray", (pair.get_item(0)?,))?;
        let kind: String = mjd.getattr("dtype")?.getattr("kind")?.extract()?;
        if kind == "i" || kind == "u" {
            let mjd: PyArrayLike1<i64, AllowTypeChange> = mjd.extract()?;
            let sec: PyArrayLike1<f64, AllowTypeChange> = pair.get_item(1)?.extract()?;
            let (mjd, sec) = (mjd.as_array(), sec.as_array());
            if mjd.len() != sec.len() {
                return Err(PyValueError::new_err(format!("{} days but {} seconds", mjd.len(), sec.len())));
            }
            return mjd.iter().zip(sec).map(|(&d, &s)| epoch_from_mjd_sec(d, s)).collect();
        }
    }
    let ns = datetime_ns(obj)?;
    if ns.ndim() != 1 {
        return Err(PyTypeError::new_err(format!("epochs must be one-dimensional, got {} dimensions", ns.ndim())));
    }
    ns.as_array().iter().map(|&ns| epoch_from_ns(ns)).collect()
}

/// An uplink frequency history from Python: a constant [Hz], or ramp segments
/// `(start, stop, f0 [Hz], rate [Hz/s])` on the transmitting station's UTC clock.
fn ramp(obj: &Bound<PyAny>) -> PyResult<Ramp> {
    if let Ok(f) = obj.extract::<f64>() {
        return Ok(Ramp::constant(f));
    }
    let mut segments = Vec::new();
    for segment in obj.try_iter()? {
        let (start, end, f0, rate): (Bound<PyAny>, Bound<PyAny>, f64, f64) = segment?.extract()?;
        segments.push(RampSegment { start: epoch(&start)?, end: epoch(&end)?, f0, rate });
    }
    Ramp::new(segments).map_err(err)
}

/// The radio link of an observation-level Doppler call, owning what `doppio::Link` borrows.
enum OwnedLink {
    OneWay(f64),
    Uplink { ramp: Ramp, turnaround: f64, tx: Option<Observer> },
}

impl OwnedLink {
    fn link(&self) -> Link<'_> {
        match self {
            OwnedLink::OneWay(frequency) => Link::OneWay { frequency: *frequency },
            OwnedLink::Uplink { ramp, turnaround, tx: Some(tx) } => {
                Link::ThreeWay { tx, uplink: ramp, turnaround: *turnaround }
            }
            OwnedLink::Uplink { ramp, turnaround, tx: None } => Link::TwoWay { uplink: ramp, turnaround: *turnaround },
        }
    }
}

const LINK_HELP: &str = "give either frequency (one-way: the proper transmitted frequency), or uplink and \
                         turnaround (two-way; three-way with tx, the transmitting station)";

// ---------------------------------------------------------------------------------------------
// the context

/// Everything a job needs for a UTC time span, loaded once: leap seconds, ephemerides, Earth
/// orientation, station and source catalogs, troposphere and ionosphere tables.
///
/// `Context(config=None, *, start, stop)`. `config` is `None` (the defaults: the correct modern
/// physics), a mapping, TOML text or the path of a TOML file (`doppio.config()` prints every key).
/// `start` and `stop` are epochs: a `str`, `(mjd, sec)`, a `datetime` or a `numpy.datetime64`,
/// UTC. Data come from the store `$DOPPIO_DATA` (else `~/.doppio`) and are fetched on first use;
/// what is missing offline raises `MissingError` naming the file and its URL.
///
/// Stations are catalog names, aliases or codes (`doppio.GEOCENTER` for the geocenter); targets
/// are spacecraft of the configuration, solar-system bodies, ICRF3 sources, or `(ra, dec)` in
/// radians for a far-field source. All values are SI: seconds, hertz, radians, meters. Thread
/// safe; every call releases the GIL while Rust computes.
#[pyclass(frozen, module = "doppio")]
struct Context(doppio::Context, Mutex<HashMap<String, Observer>>);

impl Context {
    /// A station by name. Building one (catalog entry, ocean-loading model) costs about as much
    /// as a delay (150 us measured), so each is built once and reused by later calls on this context.
    fn observer(&self, name: &str) -> PyResult<Observer> {
        if name.eq_ignore_ascii_case(GEOCENTER) {
            return Ok(self.0.geocenter());
        }
        // The first lookup can fetch several grid files. Release the GIL before taking the
        // cache lock, so another thread waiting for this station cannot block the interpreter.
        Python::attach(|py| {
            py.detach(|| {
                let mut built = self.1.lock().unwrap();
                if let Some(observer) = built.get(name) {
                    return Ok(observer.clone());
                }
                let observer = self.0.observer(name)?;
                built.insert(name.to_string(), observer.clone());
                Ok(observer)
            })
        })
        .map_err(err)
    }

    fn target(&self, obj: &Bound<PyAny>) -> PyResult<Target> {
        if let Ok(name) = obj.extract::<PyBackedStr>() {
            return self.0.target(&name).map_err(err);
        }
        let (ra, dec): (f64, f64) =
            obj.extract().map_err(|_| PyTypeError::new_err("target: a name, or (ra, dec) in radians"))?;
        Ok(Target::source(&format!("ra {ra} dec {dec}"), ra, dec))
    }

    fn link(
        &self,
        frequency: Option<f64>,
        uplink: Option<&Bound<PyAny>>,
        turnaround: Option<f64>,
        tx: Option<&str>,
    ) -> PyResult<OwnedLink> {
        match (frequency, uplink, turnaround, tx) {
            (Some(f), None, None, None) => Ok(OwnedLink::OneWay(f)),
            (None, Some(uplink), Some(turnaround), tx) => {
                Ok(OwnedLink::Uplink { ramp: ramp(uplink)?, turnaround, tx: tx.map(|n| self.observer(n)).transpose()? })
            }
            _ => Err(PyTypeError::new_err(LINK_HELP)),
        }
    }

    /// The rows an experiment-level product has (`doppio::Plan`); `near_field` keeps the order of
    /// the mapping (the first matching pattern wins).
    fn plan(
        step: f64,
        padding: f64,
        stations: Option<Vec<String>>,
        frequency: Option<f64>,
        near_field: Option<&Bound<PyDict>>,
    ) -> PyResult<Plan> {
        let near_field = match near_field {
            Some(map) => map
                .iter()
                .map(|(source, target)| Ok((source.extract()?, target.extract()?)))
                .collect::<PyResult<_>>()?,
            None => Vec::new(),
        };
        Ok(Plan { step, padding, stations: stations.unwrap_or_default(), frequency, near_field })
    }

    fn table(
        &self,
        py: Python,
        compute: impl FnOnce() -> doppio::doppio_core::Result<doppio::RecordBatch> + Send,
    ) -> PyResult<Table> {
        let batch = py.detach(compute).map_err(err)?;
        Ok(Table { batch, provenance: self.0.provenance() })
    }
}

/// `compute` at every epoch on all cores, GIL released; the float fields of the results as a
/// dict of numpy arrays (nested fields joined with `_`, `None` as NaN).
fn columns<'py, T: Field + Send>(
    py: Python<'py>,
    utc: &Bound<'py, PyAny>,
    compute: impl Fn(Epoch<Utc>) -> doppio::doppio_core::Result<T> + Sync,
) -> PyResult<Bound<'py, PyDict>> {
    let utc = epochs(utc)?;
    let rows = py.detach(|| utc.par_iter().map(|&t| compute(t)).collect::<Result<Vec<T>, _>>()).map_err(err)?;
    let mut names = Vec::new();
    T::names("", &mut names);
    let mut values = Vec::with_capacity(rows.len() * names.len());
    rows.iter().for_each(|row| row.values(&mut values));
    let out = PyDict::new(py);
    for (k, name) in names.iter().enumerate() {
        let column: Vec<f64> = values.iter().skip(k).step_by(names.len()).copied().collect();
        out.set_item(name, PyArray1::from_vec(py, column))?;
    }
    Ok(out)
}

#[pymethods]
impl Context {
    #[new]
    #[pyo3(signature = (config=None, *, start, stop))]
    fn new(py: Python, config: Option<&Bound<PyAny>>, start: &Bound<PyAny>, stop: &Bound<PyAny>) -> PyResult<Self> {
        let (config, t0, t1) = (config_from(config)?, epoch(start)?, epoch(stop)?);
        let context = py.detach(|| doppio::Context::new(config, t0, t1)).map_err(err)?;
        Ok(Context(context, Mutex::default()))
    }

    /// The configuration in force, as TOML (legacy ids applied).
    #[getter]
    fn config(&self) -> String {
        self.0.config().to_toml()
    }
    /// The UTC span the context was built for: ((mjd, sec), (mjd, sec)).
    #[getter]
    fn span(&self) -> ((i32, f64), (i32, f64)) {
        let (t0, t1) = self.0.span();
        (mjd_sec(t0), mjd_sec(t1))
    }
    /// Names of the stations of the catalog.
    #[getter]
    fn stations(&self) -> Vec<&str> {
        self.0.stations().stations().iter().map(|s| s.name.as_str()).collect()
    }
    /// Names of the near-field targets of the configuration.
    #[getter]
    fn spacecraft(&self) -> Vec<&str> {
        self.0.spacecraft()
    }
    /// Where the numbers come from, as a dict: configuration and its hash, every data file with
    /// its SHA-256, EOP kinds, stations that ran without a term (grows as stations are used).
    fn provenance<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        provenance_dict(py, &self.0.provenance())
    }
    fn __repr__(&self) -> String {
        let (t0, t1) = self.0.span();
        format!("Context({t0} .. {t1}, ephemeris {})", self.0.provenance().ephemeris)
    }

    // --- observation level: one epoch -> a result object

    /// The delay `t2 - t1` [s] between two stations for the wavefront of `target` that reaches
    /// `station1` at `utc`. `frequency` [Hz] enables the dispersive terms (ionosphere, plasma).
    #[pyo3(signature = (station1, station2, target, utc, *, frequency=None))]
    fn delay(
        &self,
        py: Python,
        station1: &str,
        station2: &str,
        target: &Bound<PyAny>,
        utc: &Bound<PyAny>,
        frequency: Option<f64>,
    ) -> PyResult<Delay> {
        let (o1, o2, target, utc) =
            (self.observer(station1)?, self.observer(station2)?, self.target(target)?, epoch(utc)?);
        py.detach(|| self.0.delay(&o1, &o2, &target, utc, frequency)).map(|d| Delay::from(&d)).map_err(err)
    }

    /// (u, v, w) [m] of the baseline `station1 -> station2`, without any media computation.
    fn uvw(
        &self,
        py: Python,
        station1: &str,
        station2: &str,
        target: &Bound<PyAny>,
        utc: &Bound<PyAny>,
    ) -> PyResult<Uvw> {
        let (o1, o2, target, utc) =
            (self.observer(station1)?, self.observer(station2)?, self.target(target)?, epoch(utc)?);
        py.detach(|| self.0.uvw(&o1, &o2, &target, utc)).map(|b| Uvw { u: b.x, v: b.y, w: b.z }).map_err(err)
    }

    /// The frequency [Hz] `station` receives from `target` at `utc` on its clock: instantaneous,
    /// or the mean over `count` seconds centered on `utc`. One-way: `frequency` (proper transmitted
    /// frequency). Two-way: `uplink` (a constant [Hz], or ramp segments `(start, stop, f0, rate)`)
    /// and `turnaround` (transponder ratio). Three-way: also `tx`, the transmitting station.
    #[pyo3(signature = (station, target, utc, *, frequency=None, uplink=None, turnaround=None, tx=None, count=None))]
    #[allow(clippy::too_many_arguments)]
    fn doppler(
        &self,
        py: Python,
        station: &str,
        target: &Bound<PyAny>,
        utc: &Bound<PyAny>,
        frequency: Option<f64>,
        uplink: Option<&Bound<PyAny>>,
        turnaround: Option<f64>,
        tx: Option<&str>,
        count: Option<f64>,
    ) -> PyResult<Doppler> {
        let (rx, target, utc) = (self.observer(station)?, self.target(target)?, epoch(utc)?);
        let link = self.link(frequency, uplink, turnaround, tx)?;
        py.detach(|| self.0.doppler(&rx, &target, &link.link(), utc, count)).map(|d| Doppler::from(&d)).map_err(err)
    }

    /// Where `station` sees `target` at `utc`; `refraction=True` adds the tropospheric bending.
    #[pyo3(signature = (station, target, utc, *, refraction=false))]
    fn pointing(
        &self,
        py: Python,
        station: &str,
        target: &Bound<PyAny>,
        utc: &Bound<PyAny>,
        refraction: bool,
    ) -> PyResult<Pointing> {
        let (obs, target, utc) = (self.observer(station)?, self.target(target)?, epoch(utc)?);
        py.detach(|| self.0.pointing(&obs, &target, utc, refraction)).map(|p| Pointing::from(&p)).map_err(err)
    }

    // --- observation level: an array of epochs -> a dict of numpy arrays

    /// `delay` at every epoch of `utc` (a datetime64 array, or `(mjd, sec)` arrays).
    #[pyo3(signature = (station1, station2, target, utc, *, frequency=None))]
    fn delays<'py>(
        &self,
        py: Python<'py>,
        station1: &str,
        station2: &str,
        target: &Bound<'py, PyAny>,
        utc: &Bound<'py, PyAny>,
        frequency: Option<f64>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let (o1, o2, target) = (self.observer(station1)?, self.observer(station2)?, self.target(target)?);
        columns(py, utc, |t| self.0.delay(&o1, &o2, &target, t, frequency).map(|d| Delay::from(&d)))
    }

    /// `uvw` at every epoch of `utc`.
    fn uvws<'py>(
        &self,
        py: Python<'py>,
        station1: &str,
        station2: &str,
        target: &Bound<'py, PyAny>,
        utc: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let (o1, o2, target) = (self.observer(station1)?, self.observer(station2)?, self.target(target)?);
        columns(py, utc, |t| self.0.uvw(&o1, &o2, &target, t).map(|b| Uvw { u: b.x, v: b.y, w: b.z }))
    }

    /// `doppler` at every epoch of `utc`.
    #[pyo3(signature = (station, target, utc, *, frequency=None, uplink=None, turnaround=None, tx=None, count=None))]
    #[allow(clippy::too_many_arguments)]
    fn dopplers<'py>(
        &self,
        py: Python<'py>,
        station: &str,
        target: &Bound<'py, PyAny>,
        utc: &Bound<'py, PyAny>,
        frequency: Option<f64>,
        uplink: Option<&Bound<'py, PyAny>>,
        turnaround: Option<f64>,
        tx: Option<&str>,
        count: Option<f64>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let (rx, target) = (self.observer(station)?, self.target(target)?);
        let link = self.link(frequency, uplink, turnaround, tx)?;
        columns(py, utc, |t| self.0.doppler(&rx, &target, &link.link(), t, count).map(|d| Doppler::from(&d)))
    }

    /// `pointing` at every epoch of `utc`.
    #[pyo3(signature = (station, target, utc, *, refraction=false))]
    fn pointings<'py>(
        &self,
        py: Python<'py>,
        station: &str,
        target: &Bound<'py, PyAny>,
        utc: &Bound<'py, PyAny>,
        refraction: bool,
    ) -> PyResult<Bound<'py, PyDict>> {
        let (obs, target) = (self.observer(station)?, self.target(target)?);
        columns(py, utc, |t| self.0.pointing(&obs, &target, t, refraction).map(|p| Pointing::from(&p)))
    }

    // --- experiment level: scans x stations of a VEX experiment -> an Arrow table

    /// Delays of every station against the geocenter in SFXC's convention: row epoch = UTC arrival
    /// at the geocenter, `delay = t_station - t_geocenter` (group delay, no clock). One row every
    /// `step` seconds of every scan (`padding` seconds added before and after), for the VEX station
    /// codes in `stations` (default: all). `frequency` [Hz] of the dispersive terms (default: the
    /// center of the station's channels). `near_field` maps VEX source names (a trailing `*`
    /// matches any ending) to targets: `{"M36*": "mex"}`; use `{"@target": "mex"}`
    /// only if all sources marked `source_type = target` refer to this spacecraft. With
    /// `reference` (a VEX station code) that station is station 1 instead of the geocenter: row
    /// epoch = UTC arrival there, per-station columns are station minus reference.
    #[pyo3(signature = (experiment, *, step=1.0, padding=0.0, stations=None, frequency=None, near_field=None, reference=None))]
    #[allow(clippy::too_many_arguments)]
    fn delay_table(
        &self,
        py: Python,
        experiment: &Experiment,
        step: f64,
        padding: f64,
        stations: Option<Vec<String>>,
        frequency: Option<f64>,
        near_field: Option<&Bound<PyDict>>,
        reference: Option<&str>,
    ) -> PyResult<Table> {
        let plan = Self::plan(step, padding, stations, frequency, near_field)?;
        self.table(py, || match reference {
            Some(code) => doppio::delays_against(&self.0, &experiment.0, &plan, code),
            None => doppio::delays(&self.0, &experiment.0, &plan),
        })
    }

    /// (u, v, w) [m] of every station against the geocenter (or `reference`); rows as for
    /// `delay_table`.
    #[pyo3(signature = (experiment, *, step=1.0, padding=0.0, stations=None, near_field=None, reference=None))]
    #[allow(clippy::too_many_arguments)]
    fn uvw_table(
        &self,
        py: Python,
        experiment: &Experiment,
        step: f64,
        padding: f64,
        stations: Option<Vec<String>>,
        near_field: Option<&Bound<PyDict>>,
        reference: Option<&str>,
    ) -> PyResult<Table> {
        let plan = Self::plan(step, padding, stations, None, near_field)?;
        self.table(py, || match reference {
            Some(code) => doppio::uvw_against(&self.0, &experiment.0, &plan, code),
            None => doppio::uvw(&self.0, &experiment.0, &plan),
        })
    }

    /// Pointings of every station (row epoch = UTC at the station); rows as for `delay_table`.
    #[pyo3(signature = (experiment, *, step=1.0, padding=0.0, stations=None, near_field=None, refraction=false))]
    #[allow(clippy::too_many_arguments)]
    fn pointing_table(
        &self,
        py: Python,
        experiment: &Experiment,
        step: f64,
        padding: f64,
        stations: Option<Vec<String>>,
        near_field: Option<&Bound<PyDict>>,
        refraction: bool,
    ) -> PyResult<Table> {
        let plan = Self::plan(step, padding, stations, None, near_field)?;
        self.table(py, || doppio::pointings(&self.0, &experiment.0, &plan, refraction))
    }

    /// Doppler predictions for the scans on near-field targets (row epoch = UTC reception,
    /// mid-count). One-way: `frequency`. Two-/three-way: `uplink`, a mapping from transmitting
    /// station to its frequency history (see `doppler`; `doppio.read_uplink` reads a legacy
    /// table), and `turnaround`; the station whose history covers the transmission epoch is the
    /// transmitter, epochs without an uplink give no row.
    #[pyo3(signature = (experiment, *, step=1.0, padding=0.0, stations=None, near_field=None, frequency=None, uplink=None, turnaround=None, count=None))]
    #[allow(clippy::too_many_arguments)]
    fn doppler_table(
        &self,
        py: Python,
        experiment: &Experiment,
        step: f64,
        padding: f64,
        stations: Option<Vec<String>>,
        near_field: Option<&Bound<PyDict>>,
        frequency: Option<f64>,
        uplink: Option<&Bound<PyDict>>,
        turnaround: Option<f64>,
        count: Option<f64>,
    ) -> PyResult<Table> {
        let link = match (frequency, uplink, turnaround) {
            (Some(frequency), None, None) => DopplerLink::OneWay { frequency },
            (None, Some(uplink), Some(turnaround)) => {
                let stations = uplink.iter().map(|(name, history)| Ok((name.extract()?, ramp(&history)?)));
                DopplerLink::Uplink { stations: stations.collect::<PyResult<_>>()?, turnaround }
            }
            _ => return Err(PyTypeError::new_err(LINK_HELP)),
        };
        let plan = Self::plan(step, padding, stations, None, near_field)?;
        self.table(py, || doppio::doppler(&self.0, &experiment.0, &plan, &link, count))
    }
}

// ---------------------------------------------------------------------------------------------
// module functions

/// The complete configuration as TOML: every key with its value. `config` is `None` (the
/// defaults), a mapping, TOML text or the path of a TOML file; unknown keys are an error.
/// `legacy=True` then switches on every defect of `DEFECTS`, in order: pypride's behavior.
#[pyfunction]
#[pyo3(signature = (config=None, *, legacy=false))]
fn config(config: Option<&Bound<PyAny>>, legacy: bool) -> PyResult<String> {
    let mut config = config_from(config)?;
    if legacy {
        for defect in &doppio::legacy::DEFECTS {
            config.enable_legacy(defect.id).map_err(err)?;
        }
    }
    Ok(config.to_toml())
}

/// Read a legacy uplink table (`ramp.<spacecraft>`: text or path): per transmitting station its
/// ramp segments `(start, stop, f0 [Hz], rate [Hz/s])`, epochs as (mjd, sec) UTC. The values are
/// what `Context.doppler(uplink=...)` and `Context.doppler_table(uplink=...)` take.
#[pyfunction]
fn read_uplink<'py>(py: Python<'py>, table: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyDict>> {
    let table = UplinkTable::parse(&text_of(table)?).map_err(err)?;
    let out = PyDict::new(py);
    for station in table.stations() {
        let ramp = table.ramp(station).map_err(err)?;
        let segments: Vec<_> =
            ramp.segments().iter().map(|s| (mjd_sec(s.start), mjd_sec(s.end), s.f0, s.rate)).collect();
        out.set_item(station, segments)?;
    }
    Ok(out)
}

/// doppio: VLBI delays (far and near field), Doppler (1-, 2-, 3-way), pointings and uvw for
/// natural radio sources and spacecraft. Python bindings of the Rust pipeline.
///
/// SI units throughout: seconds, hertz, radians, meters. A delay is `t2 - t1` for the wavefront
/// that reaches station 1 at the given UTC. Start with `Context`; `config()` prints every
/// configuration key, `DEFECTS` lists the pypride defects that can be switched back on.
///
/// Before an experiment exists: `spacecraft()`, `calibrators()` and `stations()` are the library,
/// `track()` follows a spacecraft across the sky, `plan()` is the observation planner of
/// `doppio plan`, and `write_proposals()` / `read_decision()` are the files by which candidate
/// plans go to a person and the decision comes back (`crema --proposals FILE`).
#[pymodule]
#[pyo3(name = "doppio")]
fn python_module(m: &Bound<PyModule>) -> PyResult<()> {
    let py = m.py();
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add("GEOCENTER", GEOCENTER)?;
    m.add("GEOCENTRE", GEOCENTER)?; // the name up to 0.4.0
    m.add("DEFECTS", PyTuple::new(py, results::defects())?)?;
    m.add("MissingError", py.get_type::<MissingError>())?;
    m.add_class::<Context>()?;
    m.add_class::<Experiment>()?;
    m.add_class::<Table>()?;
    m.add_class::<Delay>()?;
    m.add_class::<results::StationTerms>()?;
    m.add_class::<Uvw>()?;
    m.add_class::<Doppler>()?;
    m.add_class::<results::LegTerms>()?;
    m.add_class::<Pointing>()?;
    m.add_class::<results::Defect>()?;
    m.add_class::<fringe::FringeTable>()?;
    m.add_function(wrap_pyfunction!(fringe::fringe, m)?)?;
    m.add_function(wrap_pyfunction!(fx::fx, m)?)?;
    m.add_class::<image::Image>()?;
    m.add_class::<image::Position>()?;
    m.add_function(wrap_pyfunction!(image::image, m)?)?;
    m.add_function(wrap_pyfunction!(image::position, m)?)?;
    m.add_class::<phaseref::PhaseRef>()?;
    m.add_function(wrap_pyfunction!(astrometry::_astrometry, m)?)?;
    m.add_function(wrap_pyfunction!(phaseref::phaseref, m)?)?;
    m.add_function(wrap_pyfunction!(config, m)?)?;
    m.add_function(wrap_pyfunction!(read_uplink, m)?)?;
    m.add_function(wrap_pyfunction!(table::read_parquet, m)?)?;
    m.add_function(wrap_pyfunction!(table::read_del, m)?)?;
    let band_center = planning::band_centers(py)?;
    m.add("BAND_CENTER", &band_center)?;
    m.add("BAND_CENTRE", band_center)?; // the name up to 0.4.0
    m.add("PROPOSALS_VERSION", doppio::proposals::VERSION)?;
    m.add_function(wrap_pyfunction!(planning::spacecraft, m)?)?;
    m.add_function(wrap_pyfunction!(planning::calibrators, m)?)?;
    m.add_function(wrap_pyfunction!(planning::stations, m)?)?;
    m.add_function(wrap_pyfunction!(planning::track, m)?)?;
    m.add_function(wrap_pyfunction!(planning::plan, m)?)?;
    m.add_function(wrap_pyfunction!(planning::complete_request, m)?)?;
    m.add_function(wrap_pyfunction!(planning::read_proposals, m)?)?;
    m.add_function(wrap_pyfunction!(planning::write_proposals, m)?)?;
    m.add_function(wrap_pyfunction!(planning::read_decision, m)?)?;
    m.add_function(wrap_pyfunction!(planning::write_decision, m)?)?;
    m.add_function(wrap_pyfunction!(planning::decision_path, m)?)?;
    // what `from doppio import *` (maturin's package __init__) re-exports
    let all = [
        "__version__",
        "GEOCENTER",
        "GEOCENTRE",
        "DEFECTS",
        "MissingError",
        "Context",
        "Experiment",
        "Table",
        "Delay",
        "StationTerms",
        "Uvw",
        "Doppler",
        "LegTerms",
        "Pointing",
        "Defect",
        "config",
        "read_uplink",
        "read_parquet",
        "read_del",
        "BAND_CENTER",
        "BAND_CENTRE",
        "PROPOSALS_VERSION",
        "spacecraft",
        "calibrators",
        "stations",
        "track",
        "plan",
        "complete_request",
        "read_proposals",
        "write_proposals",
        "read_decision",
        "write_decision",
        "decision_path",
        "fx",
        "fringe",
        "FringeTable",
        "image",
        "position",
        "Image",
        "Position",
        "phaseref",
        "PhaseRef",
    ];
    m.add("__all__", all)?;
    Ok(())
}
