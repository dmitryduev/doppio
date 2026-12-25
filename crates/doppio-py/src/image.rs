//! `doppio.image` and `doppio.position`: calibrated visibilities (a UVFITS or FITS-IDI file, or
//! arrays) to an image and to the position of a compact source, as `doppio image` and
//! `doppio position` do it.

use std::path::PathBuf;

use doppio::doppio_image::MAS;
use doppio::image::{
    self as pipeline, ArrayScans, DirtyImage, FitOptions, ImageOptions, ImageProvenance, Method, Model, Plane,
    Polarization, PositionFit, Precision, Selection, VisInfo, VisSet, Weighting,
};
use doppio::outputs::check_outputs;
use numpy::{AllowTypeChange, Complex64, PyArray1, PyArray2, PyArrayLike1, PyArrayMethods, PyReadonlyArray1};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use crate::err;

/// A report as a Python dict.
pub(crate) fn dict<'py>(py: Python<'py>, report: &serde_json::Value) -> PyResult<Bound<'py, PyAny>> {
    py.import("json")?.call_method1("loads", (report.to_string(),))
}

/// A dirty or restored image with its beam (`image()`).
#[pyclass(frozen, module = "doppio")]
pub struct Image {
    pub(crate) dirty: DirtyImage,
    pub(crate) info: Option<VisInfo>,
    /// Files that were read besides `info.input`.
    pub(crate) also: Vec<PathBuf>,
    pub(crate) provenance: ImageProvenance,
    pub(crate) report: serde_json::Value,
}

#[pymethods]
impl Image {
    /// The image [Jy/beam], `npix x npix`: `image[iy, ix]` with north up (`iy`) and east to the
    /// left (`ix`), the phase center at `[npix // 2, npix // 2]`.
    #[getter]
    fn image<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyArray2<f64>>> {
        PyArray1::from_slice(py, &self.dirty.image).reshape([self.dirty.n, self.dirty.n])
    }
    /// Unconvolved model [Jy/pixel], or None for a dirty image.
    #[getter]
    fn model<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyArray2<f64>>>> {
        self.dirty
            .reconstruction
            .as_ref()
            .map(|s| PyArray1::from_slice(py, &s.model).reshape([self.dirty.n, self.dirty.n]))
            .transpose()
    }
    /// Residual [Jy/dirty beam], or None for a dirty image.
    #[getter]
    fn residual<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyArray2<f64>>>> {
        self.dirty
            .reconstruction
            .as_ref()
            .map(|s| PyArray1::from_slice(py, &s.residual).reshape([self.dirty.n, self.dirty.n]))
            .transpose()
    }
    /// The dirty beam, 1 at its center.
    #[getter]
    fn beam<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyArray2<f64>>> {
        PyArray1::from_slice(py, &self.dirty.beam).reshape([self.dirty.n, self.dirty.n])
    }
    #[getter]
    fn npix(&self) -> usize {
        self.dirty.n
    }
    /// Pixel size [mas].
    #[getter]
    fn cell_mas(&self) -> f64 {
        self.dirty.cell / MAS
    }
    /// Brightness of the peak [Jy/beam], refined between pixels.
    #[getter]
    fn peak(&self) -> f64 {
        self.dirty.peak.value
    }
    /// Offset of the peak from the phase center [mas]: (east, north).
    #[getter]
    fn peak_offset_mas(&self) -> (f64, f64) {
        (self.dirty.peak.l / MAS, self.dirty.peak.m / MAS)
    }
    /// Robust rms of the whole image [Jy/beam], sources included.
    #[getter]
    fn rms(&self) -> f64 {
        self.dirty.rms
    }
    /// The thermal noise the weights predict [Jy/beam].
    #[getter]
    fn noise(&self) -> f64 {
        self.dirty.noise
    }
    /// The Gaussian fitted to the main lobe of the beam: (major [mas], minor [mas], position angle
    /// [deg, north through east]); None if the beam has no lobe to fit.
    #[getter]
    fn restoring_beam(&self) -> Option<(f64, f64, f64)> {
        self.dirty.restoring.map(|b| (b.major / MAS, b.minor / MAS, b.pa.to_degrees()))
    }
    /// The report of `doppio image --json`.
    #[getter]
    fn summary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        dict(py, &self.report)
    }
    /// Write the image, beam, model or residual as a FITS file with a tangent-plane
    /// WCS about the phase center. Needs the phase center: an image made from a file.
    #[pyo3(signature = (path, plane="image"))]
    fn write_fits(&self, py: Python, path: PathBuf, plane: &str) -> PyResult<()> {
        let info = self.info.as_ref().ok_or_else(|| {
            PyValueError::new_err(
                "an image made from arrays has no phase center to write: use .image with your own WCS",
            )
        })?;
        py.detach(|| {
            pipeline::check_image_outputs(std::path::Path::new(&info.input.path), [path.as_path()]).map_err(err)?;
            check_outputs("image output", self.also.iter().map(PathBuf::as_path), [path.as_path()]).map_err(err)?;
            let fits = match plane {
                "image" => pipeline::fits(&self.dirty, info, Plane::Image, &self.provenance),
                "beam" => pipeline::fits(&self.dirty, info, Plane::Beam, &self.provenance),
                "model" | "residual" => {
                    pipeline::component_fits(&self.dirty, info, plane, &self.provenance).map_err(err)?
                }
                _ => return Err(PyValueError::new_err("plane must be image, beam, model or residual")),
            };
            let bytes = fits.write(&format!("doppio {}", env!("CARGO_PKG_VERSION")));
            std::fs::write(&path, bytes).map_err(PyErr::from)
        })?;
        Ok(())
    }
    fn __repr__(&self) -> String {
        format!(
            "Image({} x {} pixels of {:.4} mas, peak {:.4} Jy/beam, {})",
            self.dirty.n,
            self.dirty.n,
            self.dirty.cell / MAS,
            self.dirty.peak.value,
            self.dirty.method
        )
    }
}

/// The fitted position of a compact source (`position()`).
#[pyclass(frozen, module = "doppio")]
pub struct Position {
    pub(crate) fit: PositionFit,
    pub(crate) report: serde_json::Value,
}

#[pymethods]
impl Position {
    /// Offset from the phase center [mas]: (east = d RA cos Dec, north = d Dec).
    #[getter]
    fn offset_mas(&self) -> (f64, f64) {
        (self.fit.offset[0] / MAS, self.fit.offset[1] / MAS)
    }
    /// One-sigma Fisher errors of the offset [mas], the weights scaled to a reduced chi^2 of 1.
    #[getter]
    fn sigma_mas(&self) -> (f64, f64) {
        (self.fit.fisher.sigma[0] / MAS, self.fit.fisher.sigma[1] / MAS)
    }
    /// One-sigma errors from the scan bootstrap [mas]; None without one.
    #[getter]
    fn bootstrap_sigma_mas(&self) -> Option<(f64, f64)> {
        self.fit.bootstrap.map(|b| (b.sigma[0] / MAS, b.sigma[1] / MAS))
    }
    /// The Fisher error ellipse: (semi-major [mas], semi-minor [mas], position angle [deg]).
    #[getter]
    fn ellipse_mas(&self) -> (f64, f64, f64) {
        let e = &self.fit.fisher;
        (e.major / MAS, e.minor / MAS, e.pa.to_degrees())
    }
    /// Flux density [Jy] and its Fisher error.
    #[getter]
    fn flux(&self) -> f64 {
        self.fit.flux
    }
    #[getter]
    fn flux_sigma(&self) -> f64 {
        self.fit.fisher.flux
    }
    /// Gaussian model: full width at half maximum [mas]; None for a point, or when not resolved.
    #[getter]
    fn fwhm_mas(&self) -> Option<f64> {
        self.fit.fwhm.map(|w| w / MAS)
    }
    /// Reduced chi^2 with the weights as given.
    #[getter]
    fn chi2_reduced(&self) -> f64 {
        self.fit.chi2_reduced
    }
    /// What to know before the position is used, each in a sentence: lobes that compete, a
    /// bootstrap over fewer than 5 scans or with replicates that failed, a file without a phase
    /// center. Empty when there is nothing.
    #[getter]
    fn warnings(&self) -> Vec<String> {
        let list = self.report["warnings"].as_array();
        list.into_iter().flatten().filter_map(|w| w.as_str().map(str::to_string)).collect()
    }
    /// True when the data do not single out one lobe: another maximum of the likelihood in the
    /// field is more than 1 % as likely as the best, or wins more than 5 % of the scan
    /// resamplings. None when the lobes were not compared (`lobes=1`).
    #[getter]
    fn ambiguous(&self) -> Option<bool> {
        self.fit.lobes.as_ref().map(|search| search.ambiguous)
    }
    /// The maxima of the likelihood that were fitted, the best first: dicts with `east_mas`,
    /// `north_mas`, `flux_jy`, `delta_chi2`, `likelihood_ratio`, `bootstrap_share`. Empty when
    /// they were not compared.
    #[getter]
    fn lobes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        match &self.report["lobes"]["lobes"] {
            serde_json::Value::Null => dict(py, &serde_json::json!([])),
            fitted => dict(py, fitted),
        }
    }
    /// The report of `doppio position --json`.
    #[getter]
    fn summary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        dict(py, &self.report)
    }
    fn __repr__(&self) -> String {
        let (f, s) = (&self.fit, &self.fit.fisher.sigma);
        format!(
            "Position(east {:+.6} +- {:.6} mas, north {:+.6} +- {:.6} mas, {:.4} Jy, reduced chi2 {:.3})",
            f.offset[0] / MAS,
            s[0] / MAS,
            f.offset[1] / MAS,
            s[1] / MAS,
            f.flux,
            f.chi2_reduced
        )
    }
}

/// What both functions take, beyond the visibilities.
struct Common<'a> {
    source: Option<String>,
    polarization: &'a str,
    bands: Option<Vec<usize>>,
    scan_gap: Option<f64>,
    npix: usize,
    cell_mas: Option<f64>,
    weighting: &'a str,
    robust: f64,
    method: &'a str,
    precision: &'a str,
}

/// The arrays of visibilities given in place of a file:
/// `[u, v, vis, weight, time, scan, antenna1, antenna2]`.
type Arrays<'py> = [Option<Bound<'py, PyAny>>; 8];

/// Visibilities, what the file said of them, and what to know of scans found in bare arrays.
type Read = (VisSet, Option<VisInfo>, Option<String>);

impl Common<'_> {
    fn options(&self) -> PyResult<ImageOptions> {
        let choice = |what: &str, given: &str, allowed: &str| {
            PyValueError::new_err(format!("{what} {given:?}: one of {allowed}"))
        };
        Ok(ImageOptions {
            n: self.npix,
            cell: self.cell_mas.map(|c| c * MAS),
            weighting: match self.weighting {
                "natural" => Weighting::Natural,
                "uniform" => Weighting::Uniform,
                "robust" => Weighting::Robust(self.robust),
                other => return Err(choice("weighting", other, "\"natural\", \"uniform\", \"robust\"")),
            },
            method: match self.method {
                "auto" => Method::Auto,
                "direct" => Method::Direct,
                "nufft" => Method::Nufft,
                other => return Err(choice("method", other, "\"auto\", \"direct\", \"nufft\"")),
            },
            precision: match self.precision {
                "f64" => Precision::F64,
                "f32" => Precision::F32,
                other => return Err(choice("precision", other, "\"f64\", \"f32\"")),
            },
            tolerance: None,
        })
    }

    /// The visibilities: of the file, or the arrays.
    fn visibilities(&self, py: Python, file: Option<PathBuf>, arrays: Arrays) -> PyResult<Read> {
        let [u, v, vis, weight, time, scan, antenna1, antenna2] = arrays;
        match (file, u, v, vis) {
            (Some(file), None, None, None) => {
                let polarization = Polarization::parse(self.polarization).ok_or_else(|| {
                    let given = self.polarization;
                    PyValueError::new_err(format!("polarization {given:?}: I, RR, LL, RL, LR, XX, YY, XY or YX"))
                })?;
                let select = Selection {
                    polarization,
                    source: self.source.clone(),
                    bands: self.bands.clone().unwrap_or_default(),
                    scan_gap: self.scan_gap,
                };
                let (vis, info) = py.detach(|| pipeline::read_visibilities(&file, &select)).map_err(err)?;
                Ok((vis, Some(info), None))
            }
            (None, Some(u), Some(v), Some(vis)) => {
                let real =
                    |a: &Bound<PyAny>| Ok::<_, PyErr>(a.extract::<PyArrayLike1<f64, AllowTypeChange>>()?.to_vec()?);
                // numpy makes the complex array: of a list, of 64-bit complex numbers, of reals
                let complex = py.import("numpy")?.call_method1("ascontiguousarray", (vis, "complex128"))?;
                let complex = complex.extract::<PyReadonlyArray1<Complex64>>()?.to_vec()?;
                let (u, v) = (real(&u)?, real(&v)?);
                let weight = weight.as_ref().map(real).transpose()?;
                let time = time.as_ref().map(real).transpose()?;
                let whole = |a: &Bound<PyAny>, what: &str| {
                    let values = a.extract::<PyArrayLike1<i64, AllowTypeChange>>()?.to_vec()?;
                    if values.iter().any(|x| !(0..=i64::from(u16::MAX)).contains(x)) {
                        return Err(PyValueError::new_err(format!("{what}: numbers from 0 to 65535")));
                    }
                    Ok::<_, PyErr>(values)
                };
                let scan = scan.as_ref().map(|a| whole(a, "scan")).transpose()?;
                let scan = scan.map(|numbers| numbers.iter().map(|x| *x as u32).collect::<Vec<u32>>());
                let baseline = match (antenna1.as_ref(), antenna2.as_ref()) {
                    (Some(a), Some(b)) => {
                        let (a, b) = (whole(a, "antenna1")?, whole(b, "antenna2")?);
                        if a.len() != b.len() {
                            return Err(PyValueError::new_err("antenna1 and antenna2 of different lengths"));
                        }
                        Some(a.iter().zip(&b).map(|(a, b)| (*a as u16, *b as u16)).collect::<Vec<(u16, u16)>>())
                    }
                    (None, None) => None,
                    _ => return Err(PyValueError::new_err("give both antenna1 and antenna2, or neither")),
                };
                let scans = ArrayScans { scan: scan.as_deref(), baseline: baseline.as_deref(), gap: self.scan_gap };
                let (set, warning) =
                    pipeline::visibilities_from_arrays(&u, &v, &complex, weight.as_deref(), time.as_deref(), scans)
                        .map_err(err)?;
                Ok((set, None, warning))
            }
            _ => Err(PyValueError::new_err("give a file, or the arrays u, v and vis (and not both)")),
        }
    }
}

/// An image and beam of calibrated visibilities from `file` (UVFITS of one source, or
/// FITS-IDI), or arrays `u`, `v` [wavelengths], `vis` [Jy, complex] with optional `weight` and
/// `time` [s]. With arrays a source `(l, m)` east and north of the phase center has the phase
/// `-2 pi (u l + v m)`.
#[pyfunction]
#[pyo3(signature = (file=None, *, u=None, v=None, vis=None, weight=None, time=None, scan=None,
    antenna1=None, antenna2=None, source=None, polarization="I", bands=None, scan_gap=None, npix=512,
    cell_mas=None, weighting="natural", robust=0.0, method="auto", precision="f64", output=None,
    beam_output=None, deconvolve=None, iterations=None, threshold=None, self_cal=false, regularization=None, smoothness=None, backend="cpu"))]
#[allow(clippy::too_many_arguments)]
pub fn image<'py>(
    py: Python<'py>,
    file: Option<PathBuf>,
    u: Option<Bound<'py, PyAny>>,
    v: Option<Bound<'py, PyAny>>,
    vis: Option<Bound<'py, PyAny>>,
    weight: Option<Bound<'py, PyAny>>,
    time: Option<Bound<'py, PyAny>>,
    scan: Option<Bound<'py, PyAny>>,
    antenna1: Option<Bound<'py, PyAny>>,
    antenna2: Option<Bound<'py, PyAny>>,
    source: Option<String>,
    polarization: &str,
    bands: Option<Vec<usize>>,
    scan_gap: Option<f64>,
    npix: usize,
    cell_mas: Option<f64>,
    weighting: &str,
    robust: f64,
    method: &str,
    precision: &str,
    output: Option<PathBuf>,
    beam_output: Option<PathBuf>,
    deconvolve: Option<&str>,
    iterations: Option<usize>,
    threshold: Option<f64>,
    self_cal: bool,
    regularization: Option<f64>,
    smoothness: Option<f64>,
    backend: &str,
) -> PyResult<Image> {
    let common = Common { source, polarization, bands, scan_gap, npix, cell_mas, weighting, robust, method, precision };
    let opt = common.options()?.with_backend(backend).map_err(err)?;
    // Save the absolute input for delayed write_fits calls after chdir.
    // The report and provenance retain the name the caller supplied.
    let input = file.as_deref().map(std::path::absolute).transpose()?;
    if let Some(path) = &input {
        pipeline::check_image_outputs(path, [output.as_deref(), beam_output.as_deref()].into_iter().flatten())
            .map_err(err)?;
    }
    let (set, mut info, guessed) =
        common.visibilities(py, file, [u, v, vis, weight, time, scan, antenna1, antenna2])?;
    let request =
        pipeline::ReconstructionRequest { deconvolve, iterations, threshold, self_cal, regularization, smoothness };
    let (dirty, provenance) = py.detach(|| pipeline::make_image(&set, info.as_ref(), &opt, request)).map_err(err)?;
    let mut report = pipeline::image_report(info.as_ref(), &set, &dirty, &provenance);
    if self_cal {
        let category = py.get_type::<pyo3::exceptions::PyUserWarning>();
        // skipped, or done with the loss of registration: the result says which
        for warning in pipeline::reconstruction_warnings(&dirty).into_iter().chain(guessed.as_deref()) {
            PyErr::warn(py, &category, &std::ffi::CString::new(warning).unwrap_or_default(), 1)?;
        }
        if let (Some(text), Some(list)) = (guessed, report["warnings"].as_array_mut()) {
            list.push(serde_json::json!(text));
        }
    }
    if let (Some(info), Some(input)) = (&mut info, input) {
        info.input.path = input.display().to_string();
    }
    let made = Image { dirty, info, also: Vec::new(), provenance, report };
    for (path, plane) in [(output, "image"), (beam_output, "beam")] {
        if let Some(path) = path {
            made.write_fits(py, path, plane)?;
        }
    }
    Ok(made)
}

/// The position of a compact source from its visibilities: a point source (`model="point"`) or
/// a circular Gaussian (`"gaussian"`) fitted from the peak of the dirty image, with Fisher errors
/// and, over `bootstrap` resamplings of the scans, bootstrap errors. The fit starts at the highest
/// maximum of the likelihood in the field of the image; the `lobes` highest (and all that could
/// compete) are fitted and compared: see `ambiguous` and `lobes`. Offsets are from the phase
/// center of the data. Input as for `image()`.
///
/// The bootstrap draws scans. A file has them; with arrays give `scan` (a number per visibility),
/// or `antenna1` and `antenna2` (the scans are then found as in a file), or `scan_gap`. With
/// `time` alone the scans are found from the steps between all times, and the result says so:
/// a `UserWarning`, and a sentence in `warnings`.
#[pyfunction]
#[pyo3(signature = (file=None, *, u=None, v=None, vis=None, weight=None, time=None, scan=None,
    antenna1=None, antenna2=None, source=None, polarization="I", bands=None, scan_gap=None, npix=512,
    cell_mas=None, weighting="natural", robust=0.0, method="auto", precision="f64", model="point",
    bootstrap=200, seed=1, lobes=5, backend="cpu"))]
#[allow(clippy::too_many_arguments)]
pub fn position<'py>(
    py: Python<'py>,
    file: Option<PathBuf>,
    u: Option<Bound<'py, PyAny>>,
    v: Option<Bound<'py, PyAny>>,
    vis: Option<Bound<'py, PyAny>>,
    weight: Option<Bound<'py, PyAny>>,
    time: Option<Bound<'py, PyAny>>,
    scan: Option<Bound<'py, PyAny>>,
    antenna1: Option<Bound<'py, PyAny>>,
    antenna2: Option<Bound<'py, PyAny>>,
    source: Option<String>,
    polarization: &str,
    bands: Option<Vec<usize>>,
    scan_gap: Option<f64>,
    npix: usize,
    cell_mas: Option<f64>,
    weighting: &str,
    robust: f64,
    method: &str,
    precision: &str,
    model: &str,
    bootstrap: usize,
    seed: u64,
    lobes: usize,
    backend: &str,
) -> PyResult<Position> {
    let common = Common { source, polarization, bands, scan_gap, npix, cell_mas, weighting, robust, method, precision };
    let opt = common.options()?.with_backend(backend).map_err(err)?;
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
    let (set, info, guessed) = common.visibilities(py, file, [u, v, vis, weight, time, scan, antenna1, antenna2])?;
    let (dirty, fit) = py.detach(|| pipeline::locate(&set, &opt, &fit_options)).map_err(err)?;
    let provenance = ImageProvenance::new(info.as_ref(), format!("{opt:?} {fit_options:?}"));
    let mut report = pipeline::position_report(info.as_ref(), &set, &dirty, &fit, &provenance);
    // scans found from bare times decide what the bootstrap draws: never without a word
    if let Some(warning) = guessed.filter(|_| fit.replicates + fit.dropped > 0) {
        if let Some(list) = report["warnings"].as_array_mut() {
            list.insert(0, serde_json::json!(warning));
        }
        let category = py.get_type::<pyo3::exceptions::PyUserWarning>();
        PyErr::warn(py, &category, &std::ffi::CString::new(warning).unwrap_or_default(), 1)?;
    }
    Ok(Position { fit, report })
}
