//! `doppio.fringe`: fringe fitting of correlated spectra (the `doppio fringe` command).

use std::path::PathBuf;
use std::sync::Arc;

use arrow_array::{ArrayIterator, ArrayRef, RecordBatch, StructArray};
use arrow_schema::Field;
use doppio::doppio_core::{Epoch, Utc};
use doppio::doppio_fringe::flag::Flagging;
use doppio::doppio_fringe::legacy::FringeOptions;
use doppio::doppio_fringe::{Peak, RateSearch};
use doppio::fringe::{BaselineFringes, FringeProvenance, fringe_baseline, read_spectra, write_fringe_parquet};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyCapsule, PyTuple};
use pyo3_arrow::ffi::{to_array_pycapsules, to_schema_pycapsule, to_stream_pycapsule};

use crate::{err, table::Experiment};

/// Residual delays and phases of one baseline and source: an Arrow table (columns `scan`, `mjd`,
/// `sec`, `delay` [s], `phase` [rad], `phase_connected` [rad, null where flagged], `snr`,
/// `interval` [s], `flagged`) for `pyarrow.table(t)` or `polars.DataFrame(t)`.
#[pyclass(frozen, module = "doppio")]
pub struct FringeTable {
    fringes: BaselineFringes,
    batch: RecordBatch,
    provenance: FringeProvenance,
}

#[pymethods]
impl FringeTable {
    fn __arrow_c_schema__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyCapsule>> {
        Ok(to_schema_pycapsule(py, self.batch.schema_ref().as_ref())?)
    }
    #[pyo3(signature = (requested_schema=None))]
    fn __arrow_c_array__<'py>(
        &self,
        py: Python<'py>,
        requested_schema: Option<Bound<'py, PyCapsule>>,
    ) -> PyResult<Bound<'py, PyTuple>> {
        let (field, array) = as_struct(&self.batch);
        Ok(to_array_pycapsules(py, field, array.as_ref(), requested_schema)?)
    }
    #[pyo3(signature = (requested_schema=None))]
    fn __arrow_c_stream__<'py>(
        &self,
        py: Python<'py>,
        requested_schema: Option<Bound<'py, PyCapsule>>,
    ) -> PyResult<Bound<'py, PyCapsule>> {
        let (field, array) = as_struct(&self.batch);
        Ok(to_stream_pycapsule(py, Box::new(ArrayIterator::new([Ok(array)], field)), requested_schema)?)
    }
    fn __len__(&self) -> usize {
        self.batch.num_rows()
    }
    fn __repr__(&self) -> String {
        let f = &self.fringes;
        let flagged = f.keep.iter().filter(|k| !**k).count();
        format!(
            "FringeTable({}-{} {}: {} fringes, {flagged} flagged, {} of them not detected)",
            f.st1,
            f.st2,
            f.source,
            f.keep.len(),
            f.undetected
        )
    }
    /// Fringes below the detection limit; they are among the flagged.
    #[getter]
    fn undetected(&self) -> usize {
        self.fringes.undetected
    }
    /// Scans that could not be fitted: (scan, why).
    #[getter]
    fn skipped(&self) -> Vec<(String, String)> {
        self.fringes.skipped.clone()
    }
    /// Spectra outside every scan of the baseline.
    #[getter]
    fn outside(&self) -> usize {
        self.fringes.outside
    }
    /// What the table was made from (files with SHA-256) and with (options, frifit defects).
    #[getter]
    fn provenance<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let json = serde_json::to_string(&self.provenance).map_err(|e| PyValueError::new_err(e.to_string()))?;
        py.import("json")?.call_method1("loads", (json,))
    }
    /// Write the table as Parquet (zstd) with the provenance in the file metadata.
    fn write_parquet(&self, py: Python, path: PathBuf) -> PyResult<()> {
        py.detach(|| write_fringe_parquet(&path, &self.batch, &self.provenance)).map_err(err)
    }
    /// frifit's two text files: (delay.txt, phase.txt) contents, kept points only.
    fn frifit_text(&self) -> (String, String) {
        // stamped with the time of the call, as `doppio fringe --txt` stamps its files
        let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0.0, |d| d.as_secs_f64());
        let utc: Epoch<Utc> = Epoch::from_mjd(40587.0 + now / 86400.0);
        self.fringes.frifit_text(utc.to_string().trim_end_matches(" UTC"))
    }
}

fn as_struct(batch: &RecordBatch) -> (Arc<Field>, ArrayRef) {
    let schema = batch.schema_ref();
    let field = Field::new_struct("", schema.fields().clone(), false).with_metadata(schema.metadata().clone());
    (Arc::new(field), Arc::new(StructArray::from(batch.clone())))
}

/// Fringe-fit a spectra directory (`time.npy`, `weight.npy`, `data.npy`) of baseline `st1`-`st2`
/// against the scans of `experiment`. `peak` is "parabola" or "poly9"; `flagging` "robust" or "none"
/// [default: robust; frifit's with the defect `flag-tenth`]; `detection` is the height a lag peak
/// needs above its background, in robust standard deviations, to count as a fringe [default: 7; 0,
/// which keeps every peak, with the defect `no-detection-limit`]; `rate_search` ("auto", "always" or
/// "never") looks for the fringe rate of a scan and removes it before averaging [default: auto;
/// never with that defect]; `frifit` switches frifit defects back on (ids, or ["all"]).
#[pyfunction]
#[pyo3(signature = (spectra, experiment, st1, st2, source, *, bandwidth=16e6, n_av=20, peak="parabola", flagging=None, detection=None, rate_search=None, frifit=vec![]))]
#[allow(clippy::too_many_arguments)]
pub fn fringe(
    py: Python,
    spectra: PathBuf,
    experiment: &Experiment,
    st1: &str,
    st2: &str,
    source: &str,
    bandwidth: f64,
    n_av: usize,
    peak: &str,
    flagging: Option<&str>,
    detection: Option<f64>,
    rate_search: Option<&str>,
    frifit: Vec<String>,
) -> PyResult<FringeTable> {
    let mut opt = FringeOptions::default();
    if frifit.iter().any(|i| i == "all") {
        opt = FringeOptions::legacy();
    } else {
        opt.enable_legacy(&frifit.iter().map(String::as_str).collect::<Vec<_>>()).map_err(err)?;
    }
    opt.fit.bandwidth = bandwidth;
    opt.fit.n_av = n_av;
    opt.fit.peak = match peak {
        "parabola" => Peak::Parabola,
        "poly9" => Peak::Poly9,
        _ => return Err(PyValueError::new_err(format!("peak {peak:?}: parabola or poly9"))),
    };
    if let Some(limit) = detection {
        if !(limit.is_finite() && limit >= 0.0) {
            return Err(PyValueError::new_err(format!("detection {limit}: zero or a positive number")));
        }
        opt.min_detection = limit;
    }
    if let Some(when) = rate_search {
        opt.fit.rate_search = match when {
            "auto" => RateSearch::Auto,
            "always" => RateSearch::Always,
            "never" => RateSearch::Never,
            _ => return Err(PyValueError::new_err(format!("rate_search {when:?}: auto, always or never"))),
        };
    }
    if let Some(f) = flagging {
        opt.flagging = match f {
            "robust" => Flagging::default(),
            "none" => Flagging::None,
            _ => return Err(PyValueError::new_err(format!("flagging {f:?}: robust or none"))),
        };
    }
    let exp = &experiment.0;
    let (fringes, batch, inputs) = py
        .detach(|| {
            let (spec, inputs) = read_spectra(&spectra)?;
            let b = fringe_baseline(&spec, exp, st1, st2, source, &opt)?;
            let t = b.table()?;
            Ok::<_, doppio::doppio_core::Error>((b, t, inputs))
        })
        .map_err(err)?;
    let provenance = FringeProvenance {
        doppio_version: env!("CARGO_PKG_VERSION").into(),
        legacy: frifit,
        options: format!("{opt:?}"),
        inputs,
    };
    Ok(FringeTable { fringes, batch, provenance })
}
