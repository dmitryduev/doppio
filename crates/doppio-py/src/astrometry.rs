//! Marshal the per-pointing arrays used by doppio.astrometry.
use std::path::PathBuf;

use doppio::feed::{Hand, Mount};
use doppio::phaseref::Options;
use numpy::PyArray1;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

use crate::{Context, err};

#[pyfunction]
#[pyo3(signature=(file, calibrator, carrier, hand, linear, mounts, mapping, context=None))]
#[allow(clippy::too_many_arguments)]
pub fn _astrometry<'py>(
    py: Python<'py>,
    file: PathBuf,
    calibrator: &str,
    carrier: &str,
    hand: &str,
    linear: bool,
    mounts: Vec<(String, String)>,
    mapping: Vec<(String, String)>,
    context: Option<&Context>,
) -> PyResult<Bound<'py, PyDict>> {
    let hand = Hand::parse(hand).ok_or_else(|| PyValueError::new_err("choose R or L"))?;
    let mut options = Options::new(calibrator, carrier);
    options.target_circular = Some(hand);
    for (station, name) in mounts {
        let mount = Mount::parse(&name).ok_or_else(|| PyValueError::new_err(format!("unknown mount {name}")))?;
        options.mounts.push((station, mount));
    }
    let model = context.map(|c| (&c.0, mapping.as_slice()));
    let s = py.detach(|| doppio::astrometry::read(&file, &options, hand, linear, model)).map_err(err)?;
    let d = s.data;
    let out = PyDict::new(py);
    out.set_item("stations", s.stations)?;
    out.set_item("day", d.day0)?;
    out.set_item("names", d.sources.iter().map(|s| (s.id, s.name.clone(), s.ra, s.dec)).collect::<Vec<_>>())?;
    out.set_item("source", PyArray1::from_vec(py, d.source))?;
    out.set_item("time", PyArray1::from_vec(py, d.time))?;
    out.set_item("a", PyArray1::from_vec(py, s.first))?;
    out.set_item("b", PyArray1::from_vec(py, s.second))?;
    out.set_item("uvw", PyArray1::from_vec(py, d.uvw.into_flattened()))?;
    out.set_item("freq", PyArray1::from_vec(py, s.frequency))?;
    out.set_item("elevation", PyArray1::from_vec(py, s.elevation.into_flattened()))?;
    out.set_item("vis", PyArray1::from_vec(py, s.values))?;
    out.set_item("weight", PyArray1::from_vec(py, s.weights))?;
    out.set_item("warnings", d.warnings)?;
    Ok(out)
}
