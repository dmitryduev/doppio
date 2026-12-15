//! Experiment-level products: a VEX experiment in, Arrow tables out through the Arrow PyCapsule
//! interface (pyarrow, polars, ... import them without copying the buffers).

use std::path::PathBuf;
use std::sync::Arc;

use arrow_array::{ArrayIterator, ArrayRef, RecordBatch, StructArray};
use arrow_schema::Field;
use doppio::doppio_io::{DelFormat, DelTable};
use doppio::{Config, Dispersive, Provenance};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyCapsule, PyTuple};
use pyo3_arrow::ffi::{to_array_pycapsules, to_schema_pycapsule, to_stream_pycapsule};

use crate::{err, mjd_sec, provenance_dict, text_of};

/// A parsed VEX experiment: what the experiment-level calls of `Context` run over.
///
/// `Experiment(vex)` takes the VEX text, or the path of a VEX file.
#[pyclass(frozen, module = "doppio")]
pub struct Experiment(pub doppio::doppio_io::Experiment);

#[pymethods]
impl Experiment {
    #[new]
    fn new(vex: &Bound<PyAny>) -> PyResult<Self> {
        doppio::doppio_io::Experiment::parse(&text_of(vex)?).map(Experiment).map_err(err)
    }
    #[getter]
    fn name(&self) -> &str {
        &self.0.name
    }
    /// Start of the first scan: (MJD day, seconds of day), UTC. With `stop`, the span a `Context`
    /// for this experiment must be built for.
    #[getter]
    fn start(&self) -> PyResult<(i32, f64)> {
        doppio::experiment_span(&self.0).map(|(t0, _)| mjd_sec(t0)).map_err(err)
    }
    /// End of the last scan: (MJD day, seconds of day), UTC.
    #[getter]
    fn stop(&self) -> PyResult<(i32, f64)> {
        doppio::experiment_span(&self.0).map(|(_, t1)| mjd_sec(t1)).map_err(err)
    }
    /// VEX station codes with their site names, in file order.
    #[getter]
    fn stations(&self) -> Vec<(&str, &str)> {
        self.0.stations.iter().map(|s| (s.code.as_str(), s.site_name.as_str())).collect()
    }
    /// VEX source names, in file order.
    #[getter]
    fn sources(&self) -> Vec<&str> {
        self.0.sources.iter().map(|s| s.name.as_str()).collect()
    }
    /// Number of scans.
    #[getter]
    fn scans(&self) -> usize {
        self.0.scans.len()
    }
    fn __repr__(&self) -> String {
        let e = &self.0;
        format!(
            "Experiment({:?}, {} scans, {} stations, {} sources)",
            e.name,
            e.scans.len(),
            e.stations.len(),
            e.sources.len()
        )
    }
}

/// An experiment-level product: an Arrow record batch (key columns `mjd`, `sec`, `scan`, `station`,
/// `source`, then Float64 columns in SI units, null = not modelled) with the provenance of its
/// numbers. Hand it to anything that speaks the Arrow PyCapsule interface: `pyarrow.table(t)`,
/// `pyarrow.record_batch(t)`, `polars.DataFrame(t)`. The schema metadata `doppio.product` says
/// what the table was computed for (product, experiment, plan, link, count).
#[pyclass(frozen, module = "doppio")]
pub struct Table {
    pub batch: RecordBatch,
    pub provenance: Provenance,
}

impl Table {
    /// The batch as one struct array and its field (how the C data interface carries a batch),
    /// with the schema metadata (`doppio.product`: what the table was computed for).
    fn as_struct(&self) -> (Arc<Field>, ArrayRef) {
        let schema = self.batch.schema_ref();
        let field = Field::new_struct("", schema.fields().clone(), false).with_metadata(schema.metadata().clone());
        (Arc::new(field), Arc::new(StructArray::from(self.batch.clone())))
    }
}

#[pymethods]
impl Table {
    fn __arrow_c_schema__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyCapsule>> {
        Ok(to_schema_pycapsule(py, self.batch.schema_ref().as_ref())?)
    }
    #[pyo3(signature = (requested_schema=None))]
    fn __arrow_c_array__<'py>(
        &self,
        py: Python<'py>,
        requested_schema: Option<Bound<'py, PyCapsule>>,
    ) -> PyResult<Bound<'py, PyTuple>> {
        let (field, array) = self.as_struct();
        Ok(to_array_pycapsules(py, field, array.as_ref(), requested_schema)?)
    }
    #[pyo3(signature = (requested_schema=None))]
    fn __arrow_c_stream__<'py>(
        &self,
        py: Python<'py>,
        requested_schema: Option<Bound<'py, PyCapsule>>,
    ) -> PyResult<Bound<'py, PyCapsule>> {
        let (field, array) = self.as_struct();
        Ok(to_stream_pycapsule(py, Box::new(ArrayIterator::new([Ok(array)], field)), requested_schema)?)
    }

    #[getter]
    fn num_rows(&self) -> usize {
        self.batch.num_rows()
    }
    #[getter]
    fn column_names(&self) -> Vec<String> {
        self.batch.schema_ref().fields().iter().map(|f| f.name().clone()).collect()
    }
    fn __len__(&self) -> usize {
        self.batch.num_rows()
    }
    fn __repr__(&self) -> String {
        format!("Table({} rows: {})", self.batch.num_rows(), self.column_names().join(", "))
    }
    /// Where the numbers come from: configuration, data files with their hashes, EOP kinds,
    /// stations that ran without a term (the `doppio.provenance` metadata of the Parquet file).
    #[getter]
    fn provenance<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        provenance_dict(py, &self.provenance)
    }

    /// Write the table as Parquet (zstd) with the provenance in the file metadata.
    fn write_parquet(&self, py: Python, path: PathBuf) -> PyResult<()> {
        py.detach(|| doppio::write_parquet(&path, &self.batch, &self.provenance)).map_err(err)
    }

    /// Write SFXC delay tables `<directory>/<experiment>_<St>.del`, one per station, from a table
    /// of `Context.delay_table`; returns the paths. `format` is `"v0"`, `"legacy"` or `"v1"`
    /// (`padding` rows before and after each scan: the table must have been computed with that
    /// padding at a 1 s step, and a table against a reference station is no input: `ValueError`
    /// otherwise). `ionosphere` says what the delay column does with the dispersive
    /// terms (ionosphere, solar plasma): `"off"` leaves them out (geometry, troposphere and
    /// antenna terms only), `"group"` and `"phase"` put them in with that sign. `None`: `"off"`,
    /// or `"group"` (what pypride wrote) if the table's configuration has the legacy defect
    /// `iono-group-sign-for-phase`. A correlator applies one delay to the sample shift and to the
    /// fringe phase, and a dispersive delay has opposite signs for the two.
    #[pyo3(signature = (directory, experiment, *, format="v0", padding=0, ionosphere=None))]
    fn write_del(
        &self,
        py: Python,
        directory: PathBuf,
        experiment: &str,
        format: &str,
        padding: i32,
        ionosphere: Option<&str>,
    ) -> PyResult<Vec<PathBuf>> {
        let format = match format {
            "legacy" => DelFormat::Legacy,
            "v0" => DelFormat::V0,
            "v1" => DelFormat::V1 { n_padding: padding },
            other => return Err(PyValueError::new_err(format!("format {other:?}: expected legacy, v0 or v1"))),
        };
        // the legacy choices (del-negate-phase, the group sign) travel with the configuration of the run
        let config = Config::from_toml(&self.provenance.config_toml).map_err(err)?;
        let dispersive = match ionosphere {
            None => Dispersive::of(&config),
            Some("off") => Dispersive::Off,
            Some("group") => Dispersive::Group,
            Some("phase") => Dispersive::Phase,
            Some(other) => {
                return Err(PyValueError::new_err(format!("ionosphere {other:?}: expected off, group or phase")));
            }
        };
        let negate = config.legacy.del_negate_phase;
        py.detach(|| doppio::write_del(&directory, experiment, &self.batch, format, dispersive, negate)).map_err(err)
    }
}

/// Read a Parquet file written by `Table.write_parquet` (or by the Rust pipeline): the table with
/// its provenance.
#[pyfunction]
pub fn read_parquet(py: Python, path: PathBuf) -> PyResult<Table> {
    let (batch, provenance) = py.detach(|| doppio::read_parquet(&path)).map_err(err)?;
    Ok(Table { batch, provenance })
}

/// Read an SFXC delay table (`.del`: version 1, version 0 or pypride's layout), whoever wrote it.
/// One row per time tag: `mjd`, `sec` (UTC), `scan` (empty in pypride's layout, which has no scan
/// names), `station`, `source`, `u`, `v`, `w` [m], `delay` [s], `phase` [rad], `amplitude`. The
/// schema metadata `doppio.product` names the station and the header flavour. A `.del` file
/// carries no provenance, so that of the table is empty.
#[pyfunction]
pub fn read_del(py: Python, path: PathBuf) -> PyResult<Table> {
    let batch = py.detach(|| doppio::del_rows(&DelTable::parse(&std::fs::read(&path)?)?)).map_err(err)?;
    Ok(Table { batch, provenance: Provenance::default() })
}
