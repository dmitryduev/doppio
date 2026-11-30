//! The library and the observation planner from Python: what there is to observe, with what and
//! against which calibrators, a plan for a request, and the proposals / decision files by which
//! an agent hands candidate plans to a person (`doppio::proposals`).
//!
//! Plain data both ways. A request is a mapping and/or keyword arguments in the vocabulary of
//! `doppio plan` and of the proposals files (`doppio::proposals::RequestSpec`: degrees, hours,
//! seconds, Jy). What comes back is what `doppio plan --json` prints, as dicts and lists: SI
//! units (radians, seconds, metres, hertz), flux densities in Jy.

use std::path::PathBuf;

use doppio::Config;
use doppio::doppio_core::constants::DEG;
use doppio::doppio_core::{Error, Result};
use doppio::doppio_data::Store;
use doppio::library::{self, Band, Status};
use doppio::plan::{plan_observation, sky_track};
use doppio::proposals::{Decision, Proposals, RequestSpec, VERSION};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyMapping};
use serde_json::{Value, json};

use super::{config_from, epoch, err};

/// The data store of a configuration, found as the command line finds it.
fn store(config: &Config) -> Result<Store> {
    let mut store = if config.data.dir.is_empty() { Store::open()? } else { Store::at(&config.data.dir) };
    store.offline |= config.data.offline;
    Ok(store)
}

fn other(e: impl ToString) -> Error {
    Error::Other(e.to_string())
}

/// JSON text as Python data (dicts, lists, floats, None).
fn loads(py: Python<'_>, json: String) -> PyResult<Bound<'_, PyAny>> {
    py.import("json")?.call_method1("loads", (json,))
}

fn dumps(obj: &Bound<PyAny>) -> PyResult<String> {
    obj.py().import("json")?.call_method1("dumps", (obj,))?.extract()
}

fn mapping<'a, 'py>(what: &str, obj: &'a Bound<'py, PyAny>) -> PyResult<&'a Bound<'py, PyMapping>> {
    obj.cast::<PyMapping>().map_err(|_| PyTypeError::new_err(format!("{what}: expected a mapping")))
}

/// A planner request from Python: a mapping, keyword arguments, or both (the keywords win). The
/// keys are the fields of `RequestSpec`; an unknown key is an error. `from` is a Python keyword:
/// as a keyword argument it is written `from_`.
fn request_from<'py>(
    py: Python<'py>,
    request: Option<&Bound<'py, PyAny>>,
    fields: Option<&Bound<'py, PyDict>>,
) -> PyResult<RequestSpec> {
    let all = PyDict::new(py);
    if let Some(request) = request.filter(|r| !r.is_none()) {
        all.update(mapping("plan request", request)?)?;
    }
    if let Some(fields) = fields {
        all.update(fields.as_mapping())?;
    }
    if let Some(from) = all.get_item("from_")? {
        all.del_item("from_")?;
        all.set_item("from", from)?;
    }
    serde_json::from_str(&dumps(&all)?).map_err(|e| PyValueError::new_err(format!("plan request: {e}")))
}

/// A request with every field stated: the planner's defaults filled in, in the units of the
/// request. What a decision file records; two requests compare field by field in this form.
#[pyfunction]
#[pyo3(signature = (request=None, **fields))]
pub fn complete_request<'py>(
    py: Python<'py>,
    request: Option<&Bound<'py, PyAny>>,
    fields: Option<&Bound<'py, PyDict>>,
) -> PyResult<Bound<'py, PyAny>> {
    let full = RequestSpec::from_request(&request_from(py, request, fields)?.to_request().map_err(err)?);
    loads(py, serde_json::to_string(&full).map_err(|e| err(other(e)))?)
}

/// Plan an observation: when the array sees the spacecraft, which calibrators lie along its
/// track, and a scan-by-scan schedule (`doppio plan`). Returns the whole plan as plain data, what
/// `doppio plan --json` prints: `request`, `setup`, `stations`, `track`, `windows`, `window`,
/// `calibrators`, `calibrator`, `fringe_finders`, `sources`, `scans`, `uv`, `precision`, `notes`.
/// `vex` writes the schedule as VEX 1.5 (a TEMPLATE frequency set-up, see `notes`).
#[pyfunction]
#[pyo3(signature = (request=None, *, vex=None, config=None, **fields))]
pub fn plan<'py>(
    py: Python<'py>,
    request: Option<&Bound<'py, PyAny>>,
    vex: Option<PathBuf>,
    config: Option<&Bound<'py, PyAny>>,
    fields: Option<&Bound<'py, PyDict>>,
) -> PyResult<Bound<'py, PyAny>> {
    let (spec, config) = (request_from(py, request, fields)?, config_from(config)?);
    let compute = || {
        let request = spec.to_request()?;
        if request.to <= request.from {
            return Err(Error::parse("plan request", "`to` must be later than `from`"));
        }
        let store = store(&config)?;
        let (_, plan) = plan_observation(config, &store, &request)?;
        if let Some(path) = vex {
            if plan.scans.is_empty() {
                let why = plan.notes.last().map_or("", String::as_str);
                return Err(Error::Other(format!("no schedule to write: {why}")));
            }
            std::fs::write(path, plan.vex())?;
        }
        serde_json::to_string(&plan).map_err(other)
    };
    loads(py, py.detach(compute).map_err(err)?)
}

/// The geocentric track of a spacecraft over a long range, before any array is chosen
/// (`doppio::plan::sky_track`): `track` is a list of points `utc`, `ra`, `dec` [rad], `distance`
/// [m], `sun_separation` [rad], `rate` [rad/s], one every `step` seconds. `orbit` names the orbit
/// source (`"horizons:-28"`, `"esa:MEX"`; default: the library's order of preference). The
/// `orbit` entry of the result, as `config={"spacecraft": [...]}`, makes later plans use the
/// same orbit without fetching anything more.
#[pyfunction]
#[pyo3(signature = (spacecraft, start, stop, *, step=3600.0, orbit=None, config=None))]
pub fn track<'py>(
    py: Python<'py>,
    spacecraft: &str,
    start: &Bound<'py, PyAny>,
    stop: &Bound<'py, PyAny>,
    step: f64,
    orbit: Option<&str>,
    config: Option<&Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyAny>> {
    let (span, config) = ((epoch(start)?, epoch(stop)?), config_from(config)?);
    let compute = || {
        let store = store(&config)?;
        serde_json::to_string(&sky_track(config, &store, spacecraft, orbit, span, step)?).map_err(other)
    };
    loads(py, py.detach(compute).map_err(err)?)
}

/// The spacecraft library: the curated table (radio parameters, each with its source), and with
/// `horizons=True` every other spacecraft JPL Horizons has a trajectory for (names and id only).
#[pyfunction]
#[pyo3(signature = (*, horizons=false, config=None))]
pub fn spacecraft<'py>(
    py: Python<'py>,
    horizons: bool,
    config: Option<&Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyAny>> {
    let config = config_from(config)?;
    let list = py
        .detach(|| if horizons { library::all_spacecraft(&store(&config)?) } else { library::spacecraft() })
        .map_err(err)?;
    let status = |s: Status| match s {
        Status::Active => "active",
        Status::Ended => "ended",
        Status::NoContact => "no-contact",
        Status::Unknown => "unknown",
    };
    let entry = |sc: &library::Spacecraft| {
        json!({
            "slug": sc.slug, "name": sc.name, "naif_id": sc.naif_id, "agency": sc.agency, "launch": sc.launch,
            "status": status(sc.status), "location": sc.location, "ephemeris": sc.ephemeris,
            "mass_kg": sc.mass_kg, "mass_kind": sc.mass_kind, "bus_m": sc.bus_m, "hga_m": sc.hga_m,
            "bands": sc.bands, "downlink_hz": sc.downlink_hz, "turnaround": sc.turnaround, "radio": sc.radio,
            "sources": sc.sources, "designation": sc.designation, "aliases": sc.aliases, "curated": sc.curated,
        })
    };
    loads(py, Value::Array(list.iter().map(entry).collect()).to_string())
}

/// Calibrators of the Radio Fundamental Catalogue within `radius_deg` of (`ra`, `dec`) [rad]
/// whose unresolved flux density in `band` (`S`, `C`, `X`, `U`, `K`; `Ka` reads the K-band
/// values, as the planner does) is at least `min_flux_jy`, nearest first: `name`, `ivs`, `ra`,
/// `dec`, `separation` [rad], `flux_total`, `flux_unresolved` [Jy], `icrf3`, `nobs`.
#[pyfunction]
#[pyo3(signature = (ra, dec, radius_deg, *, band="X", min_flux_jy=0.0, config=None))]
pub fn calibrators<'py>(
    py: Python<'py>,
    ra: f64,
    dec: f64,
    radius_deg: f64,
    band: &str,
    min_flux_jy: f64,
    config: Option<&Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyAny>> {
    let band = match band.to_ascii_uppercase().as_str() {
        "S" => Band::S,
        "C" => Band::C,
        "X" => Band::X,
        "U" => Band::U,
        "K" | "KA" => Band::K,
        _ => return Err(PyValueError::new_err(format!("band {band:?} is not one of S, C, X, U, K, Ka"))),
    };
    let config = config_from(config)?;
    let search = || {
        let list = library::calibrators(&store(&config)?)?;
        let entry = |(c, separation): (&library::Calibrator, f64)| {
            let flux = c.flux(band);
            json!({
                "name": c.name, "ivs": c.ivs, "ra": c.ra, "dec": c.dec, "separation": separation,
                "flux_total": flux.total, "flux_unresolved": flux.unresolved, "icrf3": c.icrf3, "nobs": c.nobs,
            })
        };
        let found = library::cone_search(&list, ra, dec, radius_deg * DEG, band, min_flux_jy);
        Ok(Value::Array(found.into_iter().map(entry).collect()).to_string())
    };
    loads(py, py.detach(search).map_err(err)?)
}

/// Planning metadata of the antennas the planner knows (the EVN Observation Planner station
/// catalogue joined to doppio's): `station` (the name a request takes), `name` and `code` of the
/// planner catalogue, `networks`, `country`, `diameter` [m], `mount`, `position` [m, ITRF, as
/// listed], `elevation_limits` [rad], `slew` [rad/s, both axes], `decommissioned`, and `sefd`
/// [Jy] at the centre of each deep-space band (`BAND_CENTRE`; `None`: no receiver listed).
#[pyfunction]
#[pyo3(signature = (*, config=None))]
pub fn stations<'py>(py: Python<'py>, config: Option<&Bound<'py, PyAny>>) -> PyResult<Bound<'py, PyAny>> {
    let config = config_from(config)?;
    let list = || {
        let infos = library::station_infos(&store(&config)?)?;
        let catalog = doppio::station_catalogue(&config)?;
        let entry = |sp: &library::StationPlan| {
            let info = sp.info?;
            let sefd = |band: &str| library::band_centre(band).and_then(|f| info.tabulated_sefd(f));
            Some(json!({
                "station": sp.station.name, "name": info.name, "code": info.code, "networks": info.networks,
                "country": info.country, "diameter": sp.diameter, "mount": info.mount.map(|m| format!("{m:?}")),
                "position": info.position.to_array(), "elevation_limits": info.elevation_limits(),
                "slew": info.axis1_rate.zip(info.axis2_rate), "decommissioned": info.decommissioned,
                "sefd": { "S": sefd("S"), "X": sefd("X"), "Ka": sefd("Ka") },
            }))
        };
        Ok(Value::Array(library::plan_stations(&catalog, &infos).iter().filter_map(entry).collect()).to_string())
    };
    loads(py, py.detach(list).map_err(err)?)
}

/// A proposals or decision file from Python data, as JSON for the Rust types: an unknown key or a
/// missing one is then an error here, not in the reader on the other side. `version` may be
/// left out.
fn versioned(what: &str, obj: &Bound<PyAny>) -> PyResult<String> {
    let all = PyDict::new(obj.py());
    all.set_item("version", VERSION)?;
    all.update(mapping(what, obj)?)?;
    dumps(&all)
}

fn invalid(what: &str, e: impl ToString) -> PyErr {
    PyValueError::new_err(format!("{what}: {}", e.to_string()))
}

fn this_version(what: &str, version: u32) -> PyResult<()> {
    match version == VERSION {
        true => Ok(()),
        false => Err(invalid(what, format!("version {version} (this build writes {VERSION})"))),
    }
}

/// Read a proposals file: `version`, `author`, `created`, `question` and `proposals`, each with
/// `id`, `title`, `rationale`, `request` (the fields that were stated) and `claims`.
#[pyfunction]
pub fn read_proposals(py: Python<'_>, path: PathBuf) -> PyResult<Bound<'_, PyAny>> {
    let file = Proposals::load(path).map_err(err)?;
    loads(py, serde_json::to_string(&file).map_err(|e| err(other(e)))?)
}

/// Write a proposals file (beside the target, then renamed: a reader may be watching it).
#[pyfunction]
pub fn write_proposals(path: PathBuf, proposals: &Bound<PyAny>) -> PyResult<()> {
    let file: Proposals =
        serde_json::from_str(&versioned("proposals", proposals)?).map_err(|e| invalid("proposals", e))?;
    this_version("proposals", file.version)?;
    file.save(path).map_err(err)
}

/// Read a decision file: `chosen` (the id of a proposal, or None), `edited`, `request` (every
/// field stated), `vex`, `decided`, `note`.
#[pyfunction]
pub fn read_decision(py: Python<'_>, path: PathBuf) -> PyResult<Bound<'_, PyAny>> {
    let file = Decision::load(path).map_err(err)?;
    loads(py, serde_json::to_string(&file).map_err(|e| err(other(e)))?)
}

/// Write a decision file (what `crema --proposals` does when the scientist chooses).
#[pyfunction]
pub fn write_decision(path: PathBuf, decision: &Bound<PyAny>) -> PyResult<()> {
    let file: Decision = serde_json::from_str(&versioned("decision", decision)?).map_err(|e| invalid("decision", e))?;
    this_version("decision", file.version)?;
    file.save(path).map_err(err)
}

/// Where the decision for a proposals file goes: `plans.json` -> `plans.decision.json`.
#[pyfunction]
pub fn decision_path(proposals: PathBuf) -> PathBuf {
    Decision::path_for(proposals)
}

/// The centres of the deep-space downlink allocations [Hz], the planner's carrier for a
/// spacecraft without one on record.
pub fn band_centres(py: Python<'_>) -> PyResult<Bound<'_, PyDict>> {
    let out = PyDict::new(py);
    for band in ["S", "X", "Ka"] {
        out.set_item(band, library::band_centre(band))?;
    }
    Ok(out)
}
