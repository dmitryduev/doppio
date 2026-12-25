"""doppio: VLBI delays (far and near field), Doppler, pointings and uvw for spacecraft tracking.

Python bindings of the Rust pipeline. SI units throughout: seconds, hertz, radians, meters.
A delay is ``t2 - t1`` for the wavefront that reaches station 1 at the given UTC.
"""

import datetime
import os
import pathlib
from collections.abc import Iterable, Mapping, Sequence
from typing import Any, Final, Literal, TypeAlias, final

import numpy as np
import numpy.typing as npt

__version__: Final[str]

GEOCENTER: Final[str]
"""The station name of the geocenter (``"GEOCENTR"``)."""
GEOCENTRE: Final[str]
"""``GEOCENTER`` under its name up to 0.4.0."""

DEFECTS: Final[tuple[Defect, ...]]
"""The legacy-defect registry, in table order."""

ConfigLike: TypeAlias = Mapping[str, Any] | str | os.PathLike[str] | None
"""``None`` (the defaults), a mapping, TOML text, or the path of a TOML file.

A one-line ``str`` that names an existing file is read as that file.
"""

MjdSec: TypeAlias = tuple[int, float]
"""A UTC epoch as (MJD day, seconds of day): the full two-part resolution of the Rust core."""

EpochLike: TypeAlias = str | MjdSec | datetime.datetime | np.datetime64
"""One UTC epoch: ISO 8601 or VEX text, ``(mjd, sec)``, a datetime or a datetime64 (ns resolution).

Naive datetimes and datetime64 values are UTC.
"""

EpochsLike: TypeAlias = npt.NDArray[np.datetime64] | Sequence[Any] | tuple[npt.ArrayLike, npt.ArrayLike]
"""One-dimensional UTC epochs: a datetime64 array (or anything numpy converts to one), or a
``(mjd, sec)`` tuple of an integer array and a float array for the full resolution."""

TargetLike: TypeAlias = str | tuple[float, float]
"""A spacecraft of the configuration, a solar-system body, an ICRF3 source, or ``(ra, dec)`` [rad]."""

RampSegment: TypeAlias = tuple[EpochLike, EpochLike, float, float]
"""``(start, stop, f0 [Hz], rate [Hz/s])`` on the transmitting station's UTC clock."""

UplinkLike: TypeAlias = float | Iterable[RampSegment]
"""An uplink frequency history: a constant [Hz] or ramp segments."""

Columns: TypeAlias = dict[str, npt.NDArray[np.float64]]
"""The float attributes of a result class as arrays; nested ones joined with ``_``, None as NaN."""

BAND_CENTER: Final[dict[str, float]]
"""Centers of the deep-space downlink allocations [Hz], keys ``S``, ``X``, ``Ka``: the planner's
carrier for a spacecraft without one on record."""
BAND_CENTRE: Final[dict[str, float]]
"""``BAND_CENTER`` under its name up to 0.4.0."""

PROPOSALS_VERSION: Final[int]
"""Version of the proposals and decision files this build reads and writes."""

RequestLike: TypeAlias = Mapping[str, Any]
"""A planner request in the vocabulary of ``doppio plan`` and of the proposals files.

``spacecraft`` (library name), ``stations`` (names or codes) and/or ``network``, ``from`` and ``to``
(UTC, ``2027-03-01T18:00:00``), and optionally ``band`` (S, X, Ka), ``min_elevation_deg``,
``min_sun_deg``, ``max_separation_deg``, ``min_flux_jy``, ``cycle_s``, ``min_stations``,
``duration_h``, ``calibrator``, ``slew_s``, ``doppler_only``. An absent key is the planner's
default; an unknown key is an error. As keyword arguments the same names, with ``from_`` for
``from``.
"""

class MissingError(LookupError):
    """A data file (the message names it, the store and its URL), station, source or spacecraft is not there."""

@final
class Defect:
    """One pypride defect (or superseded input) that doppio can switch back on."""

    id: Final[str]
    title: Final[str]
    location: Final[str]
    affects: Final[Literal["delay", "doppler", "both"]]
    effect: Final[str]

@final
class StationTerms:
    """Per-station terms of a delay: arrival-time increments [s]. None = not modeled."""

    az: Final[float]
    el: Final[float]
    troposphere: Final[float | None]
    troposphere_hydrostatic: Final[float | None]
    troposphere_wet: Final[float | None]
    troposphere_gradient: Final[float | None]
    troposphere_source: Final[str | None]
    ionosphere: Final[float | None]
    stec: Final[float | None]
    solar_plasma: Final[float | None]
    axis_offset: Final[float | None]
    thermal: Final[float | None]
    antenna_gravity: Final[float | None]
    clock: Final[float]

@final
class Delay:
    """One delay [s], station 2 - station 1, with every contribution separate."""

    utc: Final[MjdSec]
    total: Final[float]
    geometric: Final[float]
    troposphere: Final[float]
    atmosphere_coupling: Final[float]
    ionosphere: Final[float]
    solar_plasma: Final[float]
    axis_offset: Final[float]
    thermal: Final[float]
    antenna_gravity: Final[float]
    clock: Final[float]
    phase_delay: Final[float]
    u: Final[float]
    v: Final[float]
    w: Final[float]
    d_range: Final[float | None]
    gradient: Final[tuple[float, float, float] | None]
    station1: Final[StationTerms]
    station2: Final[StationTerms]
    near_field: Final[bool]
    model: Final[dict[str, float]]
    gravitational: Final[dict[str, float]]

@final
class Uvw:
    """(u, v, w) [m] of a baseline."""

    u: Final[float]
    v: Final[float]
    w: Final[float]

@final
class LegTerms:
    """Media and antenna terms of one leg of a Doppler link, as shifts [Hz] of the received frequency."""

    carrier: Final[float]
    az: Final[float]
    el: Final[float]
    az_rate: Final[float]
    el_rate: Final[float]
    troposphere: Final[float | None]
    ionosphere: Final[float | None]
    solar_plasma: Final[float | None]
    axis_offset: Final[float | None]
    total: Final[float]
    light_time: Final[float]

@final
class Doppler:
    """One Doppler prediction [Hz]: ``frequency = vacuum + downlink.total + uplink.total``."""

    utc: Final[MjdSec]
    frequency: Final[float]
    vacuum: Final[float]
    ratio: Final[float]
    downlink: Final[LegTerms]
    uplink: Final[LegTerms | None]
    utc_tx: Final[MjdSec | None]

@final
class Pointing:
    """Where a station must point [rad]."""

    utc: Final[MjdSec]
    ra: Final[float]
    dec: Final[float]
    ra_apparent: Final[float]
    dec_apparent: Final[float]
    az: Final[float]
    el: Final[float]
    refraction: Final[float | None]
    light_time: Final[float | None]

@final
class Experiment:
    """A parsed VEX experiment."""

    def __init__(self, vex: str | os.PathLike[str]) -> None:
        """``vex`` is the VEX text or the path of a VEX file."""
    @property
    def name(self) -> str: ...
    @property
    def start(self) -> MjdSec:
        """Start of the first scan."""
    @property
    def stop(self) -> MjdSec:
        """End of the last scan."""
    @property
    def stations(self) -> list[tuple[str, str]]:
        """(VEX code, site name) of every station."""
    @property
    def sources(self) -> list[str]: ...
    @property
    def scans(self) -> int:
        """Number of scans."""

@final
class Table:
    """An experiment-level product: an Arrow record batch plus the provenance of its numbers.

    Key columns ``mjd`` (int32), ``sec`` (float64), ``scan``, ``station``, ``source``; the rest
    float64 in SI units, null = not modeled. Import it with ``pyarrow.table(t)``,
    ``pyarrow.record_batch(t)`` or ``polars.DataFrame(t)``: the buffers are shared, not copied.
    """

    def __arrow_c_schema__(self) -> object: ...
    def __arrow_c_array__(self, requested_schema: object | None = None) -> tuple[object, object]: ...
    def __arrow_c_stream__(self, requested_schema: object | None = None) -> object: ...
    def __len__(self) -> int: ...
    @property
    def num_rows(self) -> int: ...
    @property
    def column_names(self) -> list[str]: ...
    @property
    def provenance(self) -> dict[str, Any]: ...
    def write_parquet(self, path: str | os.PathLike[str]) -> None:
        """Parquet (zstd) with the provenance in the file metadata (key ``doppio.provenance``)."""
    def write_del(
        self,
        directory: str | os.PathLike[str],
        experiment: str,
        *,
        format: Literal["v0", "v1", "legacy"] = "v0",
        padding: int = 0,
        ionosphere: Literal["off", "group", "phase"] | None = None,
    ) -> list[pathlib.Path]:
        """SFXC delay tables ``<directory>/<experiment>_<St>.del`` from a delay table; the paths.
        ``ionosphere``: the dispersive terms in the delay column, left out by default.
        ``ValueError`` for a table that is not what the file would claim: delays against a
        reference station, ``"v1"`` on a table not computed at a 1 s step with this ``padding``."""

@final
class Context:
    """Everything a job needs for a UTC time span, loaded once. Thread safe; calls release the GIL."""

    def __init__(self, config: ConfigLike = None, *, start: EpochLike, stop: EpochLike) -> None: ...
    @property
    def config(self) -> str:
        """The configuration in force, as TOML."""
    @property
    def span(self) -> tuple[MjdSec, MjdSec]: ...
    @property
    def stations(self) -> list[str]: ...
    @property
    def spacecraft(self) -> list[str]: ...
    def provenance(self) -> dict[str, Any]: ...

    # one epoch -> a result object
    def delay(
        self, station1: str, station2: str, target: TargetLike, utc: EpochLike, *, frequency: float | None = None
    ) -> Delay: ...
    def uvw(self, station1: str, station2: str, target: TargetLike, utc: EpochLike) -> Uvw: ...
    def doppler(
        self,
        station: str,
        target: TargetLike,
        utc: EpochLike,
        *,
        frequency: float | None = None,
        uplink: UplinkLike | None = None,
        turnaround: float | None = None,
        tx: str | None = None,
        count: float | None = None,
    ) -> Doppler: ...
    def pointing(self, station: str, target: TargetLike, utc: EpochLike, *, refraction: bool = False) -> Pointing: ...

    # an array of epochs -> a dict of numpy arrays
    def delays(
        self, station1: str, station2: str, target: TargetLike, utc: EpochsLike, *, frequency: float | None = None
    ) -> Columns: ...
    def uvws(self, station1: str, station2: str, target: TargetLike, utc: EpochsLike) -> Columns: ...
    def dopplers(
        self,
        station: str,
        target: TargetLike,
        utc: EpochsLike,
        *,
        frequency: float | None = None,
        uplink: UplinkLike | None = None,
        turnaround: float | None = None,
        tx: str | None = None,
        count: float | None = None,
    ) -> Columns: ...
    def pointings(self, station: str, target: TargetLike, utc: EpochsLike, *, refraction: bool = False) -> Columns: ...

    # a VEX experiment -> an Arrow table
    def delay_table(
        self,
        experiment: Experiment,
        *,
        step: float = 1.0,
        padding: float = 0.0,
        stations: Sequence[str] | None = None,
        frequency: float | None = None,
        near_field: dict[str, str] | None = None,
        reference: str | None = None,
    ) -> Table: ...
    def uvw_table(
        self,
        experiment: Experiment,
        *,
        step: float = 1.0,
        padding: float = 0.0,
        stations: Sequence[str] | None = None,
        near_field: dict[str, str] | None = None,
        reference: str | None = None,
    ) -> Table: ...
    def pointing_table(
        self,
        experiment: Experiment,
        *,
        step: float = 1.0,
        padding: float = 0.0,
        stations: Sequence[str] | None = None,
        near_field: dict[str, str] | None = None,
        refraction: bool = False,
    ) -> Table: ...
    def doppler_table(
        self,
        experiment: Experiment,
        *,
        step: float = 1.0,
        padding: float = 0.0,
        stations: Sequence[str] | None = None,
        near_field: dict[str, str] | None = None,
        frequency: float | None = None,
        uplink: dict[str, UplinkLike] | None = None,
        turnaround: float | None = None,
        count: float | None = None,
    ) -> Table: ...

def config(config: ConfigLike = None, *, legacy: bool = False) -> str:
    """The complete configuration as TOML; ``legacy=True`` switches on every defect of DEFECTS."""

def read_uplink(table: str | os.PathLike[str]) -> dict[str, list[tuple[MjdSec, MjdSec, float, float]]]:
    """A legacy uplink table (``ramp.<spacecraft>``: text or path): ramp segments per station."""

def read_parquet(path: str | os.PathLike[str]) -> Table:
    """A Parquet file written by ``Table.write_parquet`` or by the Rust pipeline."""

def read_del(path: str | os.PathLike[str]) -> Table:
    """An SFXC delay table (``.del``: version 1, version 0 or pypride's layout), whoever wrote it.
    One row per time tag: ``mjd``, ``sec`` (UTC), ``scan`` (empty in pypride's layout), ``station``,
    ``source``, ``u``, ``v``, ``w`` [m], ``delay`` [s], ``phase`` [rad], ``amplitude``. The provenance
    is empty: the file carries none."""

def spacecraft(*, horizons: bool = False, config: ConfigLike = None) -> list[dict[str, Any]]:
    """The spacecraft library: the curated table; with ``horizons=True`` also every other spacecraft
    JPL Horizons has a trajectory for (needs the data store)."""

def calibrators(
    ra: float,
    dec: float,
    radius_deg: float,
    *,
    band: str = "X",
    min_flux_jy: float = 0.0,
    config: ConfigLike = None,
) -> list[dict[str, Any]]:
    """RFC calibrators within ``radius_deg`` of (``ra``, ``dec``) [rad], nearest first: ``name``,
    ``ivs``, ``ra``, ``dec``, ``separation`` [rad], ``flux_total``, ``flux_unresolved`` [Jy],
    ``icrf3``, ``nobs``."""

def stations(*, config: ConfigLike = None) -> list[dict[str, Any]]:
    """Planning metadata of the antennas the planner knows: ``station``, ``name``, ``code``,
    ``networks``, ``country``, ``diameter`` [m], ``mount``, ``position`` [m], ``elevation_limits``
    [rad], ``slew`` [rad/s], ``decommissioned``, ``sefd`` [Jy] per band of ``BAND_CENTER``."""

def track(
    spacecraft: str,
    start: EpochLike,
    stop: EpochLike,
    *,
    step: float = 3600.0,
    orbit: str | None = None,
    config: ConfigLike = None,
) -> dict[str, Any]:
    """The geocentric track of a spacecraft, one point every ``step`` seconds: ``track`` (``utc``,
    ``ra``, ``dec`` [rad], ``distance`` [m], ``sun_separation`` [rad], ``rate`` [rad/s]),
    ``orbit_source``, ``orbit`` (for ``config={"spacecraft": [...]}`` of later plans), ``notes``.
    ``orbit`` names the source (``"horizons:-28"``); default: the library's order of preference."""

def plan(
    request: RequestLike | None = None,
    *,
    vex: str | os.PathLike[str] | None = None,
    config: ConfigLike = None,
    **fields: Any,
) -> dict[str, Any]:
    """Plan an observation (``doppio plan``): the whole plan as plain data, what ``--json`` prints
    (SI units: radians, seconds, meters, hertz; Jy). ``vex`` writes the schedule as a VEX file."""

def complete_request(request: RequestLike | None = None, **fields: Any) -> dict[str, Any]:
    """The request with every field stated (the planner's defaults filled in), as a decision file
    records it."""

def read_proposals(path: str | os.PathLike[str]) -> dict[str, Any]:
    """A proposals file: ``version``, ``author``, ``created``, ``question``, ``proposals`` (each
    ``id``, ``title``, ``rationale``, ``request``, ``claims``)."""

def write_proposals(path: str | os.PathLike[str], proposals: Mapping[str, Any]) -> None:
    """Write a proposals file, checked against the Rust types; ``version`` may be left out."""

def read_decision(path: str | os.PathLike[str]) -> dict[str, Any]:
    """A decision file: ``chosen``, ``edited``, ``request`` (every field stated), ``vex``,
    ``decided``, ``note``."""

def write_decision(path: str | os.PathLike[str], decision: Mapping[str, Any]) -> None:
    """Write a decision file (what ``crema --proposals`` does when the scientist chooses)."""

def decision_path(proposals: str | os.PathLike[str]) -> pathlib.Path:
    """Where the decision for a proposals file goes: ``plans.json`` -> ``plans.decision.json``."""

def fx(
    vex: str | os.PathLike[str],
    inputs: Mapping[str, str | os.PathLike[str]],
    *,
    scan: str,
    start: str,
    seconds: float = 2.0,
    integrations: int = 1,
    channels: int = 1024,
    channel: str = "CH01",
    band: Literal["full", "inner", "outer"] = "full",
    source: str | None = None,
    near_field: str | None = None,
    far_field: bool = False,
    del_dir: str | os.PathLike[str] | None = None,
    zero_clock: bool = False,
    no_tropo: bool = False,
    shift: str | None = None,
    cuda: int | None = None,
    sfxc_delay_correction: bool = False,
    config: str | os.PathLike[str] | None = None,
    data_dir: str | os.PathLike[str] | None = None,
    offline: bool = False,
    spacecraft: str | None = None,
    live: bool | None = None,
    events: str | os.PathLike[str] | None = None,
    binary: str | os.PathLike[str] | None = None,
) -> dict[str, Any]:
    """Correlate recordings in mapping order via the vlbi wheel's CLI. Return the FX JSON report."""

class FringeTable:
    """Residual delays and phases of one baseline and source (``fringe()``): an Arrow table with
    columns ``scan``, ``mjd``, ``sec``, ``delay`` [s], ``phase`` [rad], ``phase_connected`` [rad,
    null where flagged], ``snr``, ``detection`` (the lag peak above its background, in robust
    standard deviations), ``rate`` [Hz, the fringe rate removed from the scan before averaging; 0:
    none], ``interval`` [s], ``flagged`` (not detected, or an outlier). Import it
    with ``pyarrow.table(t)`` or ``polars.DataFrame(t)``."""

    @property
    def skipped(self) -> list[tuple[str, str]]:
        """Scans that could not be fitted: (scan, why)."""
    @property
    def outside(self) -> int:
        """Spectra outside every scan of the baseline."""
    @property
    def undetected(self) -> int:
        """Fringes below the detection limit; they are among the flagged."""
    @property
    def provenance(self) -> dict[str, Any]:
        """Input files with SHA-256, options, frifit defects switched on."""
    def write_parquet(self, path: str | os.PathLike[str]) -> None:
        """Parquet (zstd), provenance in the file metadata (``doppio.fringe.provenance``)."""
    def frifit_text(self) -> tuple[str, str]:
        """frifit's ``.delay.txt`` and ``.phase.txt`` contents (kept points only)."""
    def __len__(self) -> int: ...
    def __arrow_c_schema__(self) -> object: ...
    def __arrow_c_array__(self, requested_schema: object | None = None) -> tuple[object, object]: ...
    def __arrow_c_stream__(self, requested_schema: object | None = None) -> object: ...

def fringe(
    spectra: str | os.PathLike[str],
    experiment: Experiment,
    st1: str,
    st2: str,
    source: str,
    *,
    bandwidth: float = 16e6,
    n_av: int = 20,
    peak: Literal["parabola", "poly9"] = "parabola",
    flagging: Literal["robust", "none"] | None = None,
    detection: float | None = None,
    rate_search: Literal["auto", "always", "never"] | None = None,
    frifit: list[str] = [],
) -> FringeTable:
    """Fringe-fit a spectra directory (``time.npy``, ``weight.npy``, ``data.npy``) of baseline
    ``st1``-``st2`` against the scans of ``experiment``: what ``doppio fringe`` does. A lag peak
    fewer than ``detection`` robust standard deviations above its background (7 by default, 0 keeps
    all) is flagged as noise. ``rate_search`` looks for the fringe rate of a scan and removes it
    before averaging: ``"auto"`` (the default) where an interval is not detected, ``"always"``,
    ``"never"``. ``frifit`` switches frifit defects back on (ids, or ``["all"]``:
    frifit 2015 as it was)."""

@final
class Image:
    """A dirty or restored image with its beam (`image()`)."""

    @property
    def image(self) -> npt.NDArray[np.float64]:
        """The image [Jy/beam], ``npix x npix``: ``image[iy, ix]`` with north up (``iy``) and east
        to the left (``ix``), the phase center at ``[npix // 2, npix // 2]``."""
    @property
    def model(self) -> npt.NDArray[np.float64] | None:
        """Model [Jy/pixel], or None before deconvolution."""
    @property
    def residual(self) -> npt.NDArray[np.float64] | None:
        """Residual [Jy/dirty beam], or None before deconvolution."""
    @property
    def beam(self) -> npt.NDArray[np.float64]:
        """The dirty beam, 1 at its center."""
    @property
    def npix(self) -> int: ...
    @property
    def cell_mas(self) -> float:
        """Pixel size [mas]."""
    @property
    def peak(self) -> float:
        """Brightness of the peak [Jy/beam], refined between pixels."""
    @property
    def peak_offset_mas(self) -> tuple[float, float]:
        """Offset of the peak from the phase center [mas]: (east, north)."""
    @property
    def rms(self) -> float:
        """Robust rms of the whole image [Jy/beam], sources included."""
    @property
    def noise(self) -> float:
        """The thermal noise the weights predict [Jy/beam]."""
    @property
    def restoring_beam(self) -> tuple[float, float, float] | None:
        """The Gaussian fitted to the main lobe of the beam down to half its maximum: (major [mas],
        minor [mas], position angle [deg, north through east])."""
    @property
    def summary(self) -> dict[str, Any]:
        """The report of ``doppio image --json``."""
    def write_fits(self, path: str | os.PathLike[str], plane: Literal["image", "beam", "model", "residual"] = "image") -> None:
        """Write the image or the beam as a FITS file with a tangent-plane WCS about the phase
        center. Needs an image made from a file."""

@final
class Position:
    """The fitted position of a compact source (`position()`)."""

    @property
    def offset_mas(self) -> tuple[float, float]:
        """Offset from the phase center [mas]: (east = d RA cos Dec, north = d Dec)."""
    @property
    def sigma_mas(self) -> tuple[float, float]:
        """One-sigma Fisher errors of the offset [mas], the weights scaled to a reduced chi^2 of 1."""
    @property
    def bootstrap_sigma_mas(self) -> tuple[float, float] | None:
        """One-sigma errors from the scan bootstrap [mas]; None without one."""
    @property
    def ellipse_mas(self) -> tuple[float, float, float]:
        """The Fisher error ellipse: (semi-major [mas], semi-minor [mas], position angle [deg])."""
    @property
    def flux(self) -> float:
        """Flux density [Jy]."""
    @property
    def flux_sigma(self) -> float: ...
    @property
    def fwhm_mas(self) -> float | None:
        """Gaussian model: full width at half maximum [mas]; None for a point, or when not resolved."""
    @property
    def chi2_reduced(self) -> float:
        """Reduced chi^2 with the weights as given."""
    @property
    def warnings(self) -> list[str]:
        """What to know before the position is used, each in a sentence: lobes that compete, a
        bootstrap over fewer than 5 scans or with replicates that failed, a file without a phase
        center. Empty when there is nothing."""
    @property
    def ambiguous(self) -> bool | None:
        """True when the data do not single out one lobe: another maximum of the likelihood in the
        field is more than 1 % as likely as the best, or wins more than 5 % of the scan
        resamplings. None when the lobes were not compared (``lobes=1``)."""
    @property
    def lobes(self) -> list[dict[str, Any]]:
        """The maxima of the likelihood that were fitted, the best first: ``east_mas``,
        ``north_mas``, ``flux_jy``, ``delta_chi2``, ``likelihood_ratio``, ``bootstrap_share``."""
    @property
    def summary(self) -> dict[str, Any]:
        """The report of ``doppio position --json``: with ``reference`` (what the offset is from),
        ``epoch`` and ``lobes``."""

def image(
    file: str | os.PathLike[str] | None = None,
    *,
    u: npt.ArrayLike | None = None,
    v: npt.ArrayLike | None = None,
    vis: npt.ArrayLike | None = None,
    weight: npt.ArrayLike | None = None,
    time: npt.ArrayLike | None = None,
    scan: npt.ArrayLike | None = None,
    antenna1: npt.ArrayLike | None = None,
    antenna2: npt.ArrayLike | None = None,
    source: str | None = None,
    polarization: str = "I",
    bands: Sequence[int] | None = None,
    scan_gap: float | None = None,
    npix: int = 512,
    cell_mas: float | None = None,
    weighting: Literal["natural", "uniform", "robust"] = "natural",
    robust: float = 0.0,
    method: Literal["auto", "direct", "nufft"] = "auto",
    precision: Literal["f64", "f32"] = "f64",
    output: str | os.PathLike[str] | None = None,
    beam_output: str | os.PathLike[str] | None = None,
    deconvolve: Literal["clean", "rml"] | None = None,
    iterations: int | None = None,
    threshold: float | None = None,
    self_cal: bool = False,
    regularization: float | None = None,
    smoothness: float | None = None,
    backend: Literal["cpu", "cuda"] = "cpu",
) -> Image:
    """An image and beam of calibrated visibilities from ``file`` (UVFITS of one source, or
    FITS-IDI), or arrays ``u``, ``v`` [wavelengths], ``vis`` [Jy, complex] with optional ``weight``
    and ``time`` [s]. With arrays a source ``(l, m)`` east and north of the phase center has the
    phase ``-2 pi (u l + v m)``."""

def position(
    file: str | os.PathLike[str] | None = None,
    *,
    u: npt.ArrayLike | None = None,
    v: npt.ArrayLike | None = None,
    vis: npt.ArrayLike | None = None,
    weight: npt.ArrayLike | None = None,
    time: npt.ArrayLike | None = None,
    scan: npt.ArrayLike | None = None,
    antenna1: npt.ArrayLike | None = None,
    antenna2: npt.ArrayLike | None = None,
    source: str | None = None,
    polarization: str = "I",
    bands: Sequence[int] | None = None,
    scan_gap: float | None = None,
    npix: int = 512,
    cell_mas: float | None = None,
    weighting: Literal["natural", "uniform", "robust"] = "natural",
    robust: float = 0.0,
    method: Literal["auto", "direct", "nufft"] = "auto",
    precision: Literal["f64", "f32"] = "f64",
    model: Literal["point", "gaussian"] = "point",
    bootstrap: int = 200,
    seed: int = 1,
    lobes: int = 5,
    backend: Literal["cpu", "cuda"] = "cpu",
) -> Position:
    """The position of a compact source from its visibilities: a point source or a circular
    Gaussian fitted from the peak of the dirty image, with Fisher errors and, over ``bootstrap``
    resamplings of the scans, bootstrap errors. Statistical errors only. The offset is from the
    phase center of the data. The ``lobes`` highest maxima of the likelihood in the field of the
    image (and all that could compete) are fitted and compared: see ``ambiguous``. Input as for
    `image()`.

    The bootstrap draws scans. A file has them; with arrays give ``scan`` (a number per
    visibility), or ``antenna1`` and ``antenna2`` (scans are then found as in a file), or
    ``scan_gap``. With ``time`` alone they are found from the steps between all times, and the
    result says so: a ``UserWarning`` and a sentence in ``warnings``."""

@final
class PhaseRef:
    """A phase-referenced observation, calibrated (`phaseref()`)."""

    @property
    def stations(self) -> list[str]: ...
    @property
    def reference(self) -> str:
        """The reference station: its phase, delay and rate are zero. Where none was asked for, the
        station in most visibilities of the calibrator, or another that has solutions in more of
        its scans (``summary["notes"]`` then says so)."""
    @property
    def calibrator(self) -> dict[str, Any]:
        """The calibrator as it was assumed: ``name``, ``ra_deg``, ``dec_deg``, ``frame``.
        Positions are relative to these coordinates."""
    @property
    def sources(self) -> list[tuple[str, str]]:
        """(name, role) of the calibrated sources, the calibrator first."""
    @property
    def summary(self) -> dict[str, Any]:
        """The report of ``doppio phaseref --json`` without the positions: ``solutions`` (stations
        ``solved``, ``weak``: not detected, ``unsure``: detected and not to be trusted, by reason in
        ``unsure_why``, ``absent``), ``connection`` and, per source, what was calibrated and what
        was ``left_out``."""
    @property
    def solutions(self) -> dict[str, Any]:
        """The table of station solutions (``solutions``: ``status``, ``phase_deg``, ``delay_ns``,
        ``rate_ps_per_s``, their errors, ``detection``, ``seconds``) and of the ``gaps`` between
        them (``link``, ``turns``, ``remainder_deg``). A late station has a positive delay."""
    @property
    def coherence(self) -> list[dict[str, Any]]:
        """Where bands and hands were fitted together (``combine=``): per station and fit, ``figure``,
        the amplitude of all together over the sum of the amplitudes one by one (1 when the
        alignment is right; a warning below ``summary["coherence_limit"]``), and ``offsets_deg``,
        how far each band and hand is from the rest. A check only where the alignment is from
        another source than the calibrator (``alignment["on_calibrator"]``). Empty otherwise."""
    @property
    def alignment(self) -> dict[str, Any] | None:
        """The alignment of bands and hands on the bright source (``combine=``): ``source``,
        ``chosen``, ``scans``, ``stations`` and ``offsets`` (``phase_deg``, ``delay_ns`` and their
        errors per station, hand, band and scan); ``on_calibrator`` (the coherence is then 1 by
        construction), and what a scan ``missed`` of a station's bands and hands. ``None`` where
        each band was fitted by itself."""
    @property
    def feeds(self) -> dict[str, Any] | None:
        """What was made of linear feeds: ``stations`` (``feeds``, ``known_from``: named, file,
        cross hands or labels; ``quarter_turn``), the ``track`` of the phase between X and Y
        (``source``, ``phase_deg`` and its error per station, band and measurement: how far the Y
        feed is ahead of the X feed), its ``steps``, the ``tone`` it was followed on, what was
        ``left_out`` for want of a phase, the ``source`` of the delays with its ``scans`` and
        ``xy``, what ``moved`` between two of them, the bands left ``undetermined``, and
        ``cross_hands_as_labeled`` and ``cross_hands_converted``, the cross hands over the
        parallel hands before and after. ``None`` where no station has linear feeds."""
    def calibration_error(self, source: str = "target") -> tuple[float, float] | None:
        """What the noise of the calibrator's solutions and of the alignment adds to the errors of
        a position of ``source``: (east, north) [mas], to add in quadrature to those of
        `position()`. With a weak calibrator it can be most of the error."""
    def visibilities(self, source: str = "target") -> dict[str, Any]:
        """The calibrated visibilities of a source (``"target"``, ``"check"``, ``"calibrator"`` or
        its name), channels averaged per band: arrays ``u``, ``v``, ``w`` [wavelengths], ``vis``,
        ``weight``, ``time`` [s since 0 h of the day ``mjd0``], ``scan``, ``antenna1``,
        ``antenna2``, ``band``. They go to `position()` and `image()` as they are."""
    def position(
        self,
        source: str = "target",
        *,
        npix: int = 512,
        cell_mas: float | None = None,
        model: Literal["point", "gaussian"] = "point",
        bootstrap: int = 200,
        seed: int = 1,
        lobes: int = 5,
    ) -> Position:
        """The position of a calibrated source: the offset from its phase center, relative to the
        calibrator as assumed (``summary["relative_to"]``). Statistical errors only. A source whose
        fitted flux is below 5 of its errors is not detected, and has no position: `MissingError`
        (the fit of noise gives a flux and a place all the same)."""
    def image(self, source: str = "target", *, npix: int = 512, cell_mas: float | None = None) -> Image:
        """The dirty image of a calibrated source."""
    def write(self, path: str | os.PathLike[str], source: str = "target") -> None:
        """Write the calibrated visibilities of a source as a UVFITS file of one source."""
    def write_solutions(self, path: str | os.PathLike[str]) -> None:
        """Write the table of solutions and gaps as JSON."""

def phaseref(
    file: str | os.PathLike[str],
    *,
    calibrator: str,
    target: str,
    check: str | None = None,
    reference: str | None = None,
    solint: float | None = None,
    polarization: str | None = None,
    bands: Sequence[int] | None = None,
    scan_gap: float | None = None,
    target_channels: tuple[int, int] | None = None,
    detection: float | None = None,
    connect_sigma: float = 3.0,
    max_jump_deg: float = 90.0,
    connect_run: bool = True,
    combine: Literal["bands", "hands", "all"] | None = None,
    align: str | None = None,
    feed_rotation: bool | None = None,
    mounts: Mapping[str, str] | None = None,
    feeds: Mapping[str, Literal["linear", "circular"]] | None = None,
    target_circular: Literal["R", "L"] | None = None,
    tone_file: str | os.PathLike[str] | None = None,
    xy_calibrator: bool = True,
    check_position: tuple[str, str] | None = None,
) -> PhaseRef:
    """Phase-reference a target to its calibrator, from a FITS-IDI file with channels or a
    multi-source UVFITS file: station phases, delays and rates are fitted on each scan of
    ``calibrator`` (or every ``solint`` seconds), joined in time with the help of the rates, and
    applied to ``target`` and ``check`` at the time of each visibility and the frequency of each
    channel. A gap that its two scans leave open is put to the whole run (``connect_run``): all
    scans of a station are fitted with a phase that changes smoothly, and the turns are taken
    where they are unique by a chi-square of ``4 connect_sigma**2`` for every stiffness the run
    allows (``summary["connection"]["whole_run"]``). A gap where the number of turns is not
    certain is not bridged: what is in it is left out and counted. The target is never
    calibrated on itself. ``target_channels=(first, end)``
    keeps those channels of the target: a spacecraft carrier. ``polarization``: one product, or
    ``"I"`` for the mean of the two hands before the fit (right for hands that are aligned);
    ``None`` is Stokes I where the file has it, else its first parallel hand.

    ``combine="bands"``, ``"hands"`` or ``"all"`` fits the bands, RR and LL, or all of them of a
    station together, for a calibrator too weak for a band and a hand alone. They are first
    aligned on the scans of a bright source (``align``; ``None`` takes the source that aligns the
    most stations), and the rotation of the feeds is taken out by the mount of each station
    (``feed_rotation=False`` leaves it in; ``mounts={"YS": "nasmyth-right"}`` where the file has
    one wrong; ``feed_rotation=True`` takes it out of a single hand too). `PhaseRef.coherence`
    says how well the bands and hands add up.

    Linear feeds: with ``combine="hands"`` or ``"all"`` and a file with all four products, those
    of every baseline of a linear station are made into circular hands first, with the phase and
    the delay between its X and Y feeds measured on the bright source (`PhaseRef.feeds`). Which
    stations are linear: ``feeds={"AA": "linear", "BB": "circular"}``, else as the file says,
    else those whose cross hands show it, whatever the labels. What cannot be done raises: no
    cross products, a phase between X and Y that nothing determines, a bright source polarized
    by more than 0.25. The phase between X and Y is followed in time: on the bright scans, on
    the calibrator's own scans, and with ``target_circular="R"`` (or ``"L"``) on a target that
    is a circularly polarized tone, a spacecraft carrier, in its channels of the file or of
    ``tone_file`` (another file of the run that has it: a zoom band). Steps are found and not
    smoothed over; what has no phase is left out and counted (`PhaseRef.feeds`).
    ``xy_calibrator=False`` leaves out the search of the calibrator's scans with all products
    together (scans that are detected product by product are used all the same).
    ``check_position=("18:09:15.06918", "+50:07:28.2016")``: where the check source is known to be
    (J2000, right ascension in hours), where the file has it elsewhere. What it says of the errors
    and of the trust in the target is then counted from there.
    """
