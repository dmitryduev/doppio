//! Typed view of one IVS vgosDB session: observables, Calc theoreticals with their per-term
//! contributions, and the a-priori model state Calc stored (rotation matrices, ERP, nutation,
//! ephemeris vectors, catalogues). SI units throughout: the conversions happen here.
//!
//! Traps handled here (all verified numerically against the sessions under `.notes/downloads`):
//! * file names vary -> everything is resolved through the newest wrapper ([`Wrapper`]);
//! * the `REPEAT` attribute (value stored once, logically repeated) is expanded;
//! * `Rot-CF2J2K` is written by Fortran: the stored 3x3 blocks are the transpose of TRF->CRF;
//! * station-based Calc terms change sign with the producer, see [`Session::station_sign`];
//! * cross-reference indices are 1-based and the catalogue order may differ from the
//!   cross-reference order -> every link is made by name.

// ponytail: only the X band and the quantities listed in the structs below have a typed view.
// S-band observables, channel/correlator info, gradient and ERP/nutation partials, and the
// per-station ocean-loading terms (whose stored sign depends on the station's role in db2vgosDB
// sessions) are reachable untyped through `Session::file` / `Session::station_file`; type them here
// when a comparison needs them.

use std::path::Path;

use doppio_core::constants::{DAY, JD_MJD, MAS};
use doppio_core::{Epoch, Error, Mat3, Result, Rotation, State, Tdb, Utc, Vec3};

use crate::netcdf::{self, Values, Var};
use crate::obs::{AxisType, Observations, WithRate, utc_epoch};
use crate::wrapper::Wrapper;

/// A station of the session: a-priori catalogue entry plus its per-scan tables
/// (struct-of-arrays over the scans this station took part in).
#[derive(Clone, Debug, PartialEq)]
pub struct Station {
    pub name: String,
    /// A-priori ITRF position used by Calc [m] (`Apriori/Station`).
    pub xyz: Vec3,
    pub axis_type: AxisType,
    /// Antenna axis offset [m].
    pub axis_offset: f64,
    /// Fixed-axis tilt [rad] (two components, as stored).
    pub axis_tilt: [f64; 2],
    /// `row[scan]`: index of that scan in this station's tables, `None` if it did not observe.
    pub row: Vec<Option<usize>>,
    /// Session scan index of every table row.
    pub scan: Vec<usize>,
    /// Calc azimuth and elevation [rad], [rad/s].
    pub az: WithRate,
    pub el: WithRate,
    /// Axis-offset delay of this station [s], [s/s], physical sign (`-AO cos(el)/c` for an az-el
    /// mount): the baseline contribution is `station 2 - station 1`.
    pub axis_delay: WithRate,
    /// NMF hydrostatic / wet slant delays from Calc's a-priori zenith delays [s], [s/s], positive.
    pub trop_dry: WithRate,
    pub trop_wet: WithRate,
    /// NMF hydrostatic / wet mapping functions (partials w.r.t. the zenith delay), positive.
    pub nmf_dry: WithRate,
    pub nmf_wet: WithRate,
    /// Cable calibration [s] (NaN if the station has none).
    pub cable: Vec<f64>,
    /// Surface meteorology: temperature [K], pressure [Pa], relative humidity [0..1] (NaN if absent).
    pub temperature: Vec<f64>,
    pub pressure: Vec<f64>,
    pub humidity: Vec<f64>,
}

/// A-priori source position (`Apriori/Source`), ICRF J2000.
#[derive(Clone, Debug, PartialEq)]
pub struct Source {
    pub name: String,
    /// Right ascension, declination [rad].
    pub ra: f64,
    pub dec: f64,
}

impl Source {
    /// Unit vector towards the source.
    pub fn unit(&self) -> Vec3 {
        Vec3::from_lon_lat(self.ra, self.dec)
    }
}

/// Per-scan a-priori model state stored by Calc (struct-of-arrays over scans).
#[derive(Clone, Debug, PartialEq)]
pub struct Scans {
    /// UTC tag of the scan (= the tag of its observations).
    pub epoch: Vec<Epoch<Utc>>,
    /// Index into [`Session::sources`].
    pub source: Vec<usize>,
    /// Crust-fixed (ITRF) -> J2000 rotation and its first time derivative [1/s], as Calc built it
    /// (already transposed from the stored Fortran layout: `r_crf = rot.m * r_trf`).
    pub rot: Vec<Rotation>,
    /// Second time derivative of the rotation matrix [1/s^2].
    pub rot_ddm: Vec<Mat3>,
    /// A-priori UT1 - TAI [s] interpolated to the scan.
    pub ut1_minus_tai: Vec<f64>,
    /// A-priori polar motion (xp, yp) [rad].
    pub polar_motion: Vec<[f64; 2]>,
    /// CIP coordinates and CIO locator (X, Y, s) [rad] and their rates [rad/s].
    pub nut_xys: Vec<[f64; 3]>,
    pub nut_xys_rate: Vec<[f64; 3]>,
    /// Barycentric state of the geocentre [m, m/s] and its acceleration [m/s^2].
    pub earth: Vec<State>,
    pub earth_acc: Vec<Vec3>,
    /// Geocentric states of the Sun and the Moon [m, m/s].
    pub sun: Vec<State>,
    pub moon: Vec<State>,
}

/// Calc theoreticals per observation. Every contribution is a baseline delay [s] and rate [s/s]
/// with the sign "station 2 minus station 1". What Calc *included* in `delay` is documented at
/// [`crate::stage_a`]; the other terms are stored for the analyst to apply.
#[derive(Clone, Debug, PartialEq)]
pub struct Theoreticals {
    /// `DelayTheoretical` [s] and `RateTheoretical` [s/s] (Calc "consensus" model).
    pub delay: Vec<f64>,
    pub rate: Vec<f64>,
    /// Coordinate time (TDB) at station 1 (`FractC`, stored as a fraction of the day).
    pub coord_time: Vec<Epoch<Tdb>>,
    /// Total gravitational delay ("consensus bending") - included in `delay`.
    pub bend: WithRate,
    /// Solid Earth tide - included in `delay`.
    pub earth_tide: WithRate,
    /// Pole tide - included in `delay`.
    pub pole_tide: WithRate,
    /// Solar part of `bend`, and its higher-order term.
    pub bend_sun: Option<WithRate>,
    pub bend_sun_higher: Option<WithRate>,
    /// Ocean loading (not in `delay`), and the same term as Calc 10 computed it (11-term harmonic
    /// formula). The file defines the latter as "add to Cal-OceanLoad to get Cal10 OceanLoading",
    /// but it has the size of the term itself and differs from `ocean_load` by 1 .. 3 ps rms.
    pub ocean_load: Option<WithRate>,
    pub ocean_load_old: Option<WithRate>,
    /// Ocean pole tide loading (not in `delay`).
    pub ocean_pole_tide_load: Option<WithRate>,
    /// Sub-daily ocean-tide ERP (`ORTHO_EOP`): polar motion and UT1 parts (not in `delay`).
    pub hf_wobble: Option<WithRate>,
    pub hf_ut1: Option<WithRate>,
    /// Libration: polar motion and UT1 parts (not in `delay`).
    pub libration_wobble: Option<WithRate>,
    pub libration_ut1: Option<WithRate>,
    /// Effect of the a-priori polar motion (x, y), for information.
    pub wobble_x: Option<WithRate>,
    pub wobble_y: Option<WithRate>,
    /// "Old pole tide restorer" and axis-tilt remover.
    pub pole_tide_old_restore: Option<WithRate>,
    pub tilt_remover: Option<WithRate>,
}

/// Partial derivatives of the theoretical delay and rate.
#[derive(Clone, Debug, PartialEq)]
pub struct Partials {
    /// d(delay)/d(r1) [s/m] and d(rate)/d(r1) [1/m] w.r.t. the crust-fixed position of station 1
    /// (station 2: opposite sign).
    pub site_delay: Vec<Vec3>,
    pub site_rate: Vec<Vec3>,
    /// d(delay)/d(ra, dec) [s/rad] and d(rate)/d(ra, dec) [1/rad].
    pub radec_delay: Vec<[f64; 2]>,
    pub radec_rate: Vec<[f64; 2]>,
}

/// The EOP table Calc interpolated (`Solve/CalcERP`), daily points.
///
/// The values are the USNO finals at 0h UTC (they equal finals2000A there to its print
/// resolution), but Calc reads the table with TT as the time argument: the per-scan a priori of
/// [`Scans`] is a cubic spline of this table evaluated TT - UTC (66 .. 69 s) late, to 0.012 us
/// and 0.03 uas in five sessions (`tools/oracle/validate_calc_end_to_end.py`). Interpolated at
/// the UTC epoch itself, the table gives UT1 0.7 .. 1.4 us larger than Calc's a priori.
#[derive(Clone, Debug, PartialEq)]
pub struct ErpTable {
    /// UT1 - TAI [s] at `ut1_start + i * ut1_step`.
    pub ut1_start: Epoch<Utc>,
    pub ut1_step: f64,
    pub ut1_minus_tai: Vec<f64>,
    /// Polar motion (xp, yp) [rad] at `wobble_start + i * wobble_step`.
    pub wobble_start: Epoch<Utc>,
    pub wobble_step: f64,
    pub wobble: Vec<[f64; 2]>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Session {
    /// Session code, e.g. `I13363`.
    pub name: String,
    pub wrapper: Wrapper,
    /// Program that wrote the theoreticals, e.g. `db2vgosDB 2018Sep12 ...` or `vgosDbCalc-0.5.3 ...`.
    pub producer: String,
    /// Calc version that computed the theoreticals, e.g. 10.02, 11.0, 11.02.
    pub calc_version: f64,
    /// Kind tag of the ephemeris file, e.g. `DE405JPL`.
    pub ephemeris: String,
    /// Kind tag of the X/Y/s nutation file, e.g. `IAU2006`.
    pub nutation: String,
    /// TAI - UTC [s] of the session (`Session/LeapSecond`).
    pub tai_minus_utc: f64,
    /// +1 if the station files store station-based Calc terms (axis offset, troposphere) with their
    /// physical sign (vgosDbCalc), -1 if negated (db2vgosDB-converted Mk3 databases). The typed view
    /// is already normalised: `stored = station_sign * typed`. Determined from the data (the
    /// hydrostatic slant delay is positive) and cross-checked against the axis-offset term.
    pub station_sign: f64,
    pub stations: Vec<Station>,
    pub sources: Vec<Source>,
    /// X-band observables; `obs.stations` / `obs.sources` are in catalogue order.
    pub obs: Observations,
    /// Scan index of every observation.
    pub obs_scan: Vec<usize>,
    /// Group delay as fringe-fitted, before ambiguity resolution [s]:
    /// `obs.delay = group_delay_raw + num_ambig * obs.ambiguity`.
    pub group_delay_raw: Vec<f64>,
    pub num_ambig: Vec<i64>,
    /// X-band signal-to-noise ratio and correlator quality code (ASCII digit/letter).
    pub snr: Vec<f64>,
    pub quality_code: Vec<u8>,
    pub scans: Scans,
    pub theo: Theoreticals,
    pub partials: Partials,
    pub erp_table: Option<ErpTable>,
}

impl Session {
    /// Open a session directory through its newest wrapper.
    pub fn open(dir: impl AsRef<Path>) -> Result<Session> {
        Session::open_wrapper(Wrapper::newest(dir)?)
    }

    /// Open the session version described by one wrapper file. The wrapper must describe a
    /// Calc'ed and edited session; a missing required file is an error.
    pub fn open_wrapper(path: impl AsRef<Path>) -> Result<Session> {
        load(Wrapper::open(path)?)
    }

    /// Any netCDF file of the session, resolved through the wrapper (for content that has no
    /// typed view): `dir` is the wrapper's `Default_Dir`, `stem` the file name up to the first `_`.
    pub fn file(&self, dir: &str, stem: &str, band: Option<&str>) -> Result<Option<netcdf::File>> {
        open(&self.wrapper, self.wrapper.find(dir, stem, band)?)
    }

    /// A per-station netCDF file, resolved through the wrapper.
    pub fn station_file(&self, station: usize, stem: &str) -> Result<Option<netcdf::File>> {
        open(&self.wrapper, self.wrapper.find_station(&self.stations[station].name, stem)?)
    }

    /// A station-based quantity as a baseline quantity, `station 2 - station 1`, for every
    /// observation; `f` picks the value from a station and its table row, e.g.
    /// `|st, row| st.trop_dry.value[row]`.
    pub fn baseline(&self, f: impl Fn(&Station, usize) -> f64) -> Vec<f64> {
        let at = |i: usize, which: usize| {
            let (sta, row) = self.station_row(i, which);
            f(&self.stations[sta], row)
        };
        (0..self.obs.len()).map(|i| at(i, 1) - at(i, 0)).collect()
    }

    /// (station index, row in that station's per-scan tables) of station 1 (`which = 0`) or
    /// station 2 (`which = 1`) of observation `i`.
    pub fn station_row(&self, i: usize, which: usize) -> (usize, usize) {
        let sta = if which == 0 { self.obs.sta1[i] } else { self.obs.sta2[i] };
        (sta, self.stations[sta].row[self.obs_scan[i]].expect("validated at load"))
    }
}

fn open(w: &Wrapper, entry: Option<&crate::wrapper::Entry>) -> Result<Option<netcdf::File>> {
    entry.map(|e| netcdf::File::open(w.path_of(e))).transpose()
}

fn missing(w: &Wrapper, what: &str) -> Error {
    Error::Missing(format!("{what} in wrapper {}", w.path.display()))
}

fn need(w: &Wrapper, dir: &str, stem: &str, band: Option<&str>) -> Result<netcdf::File> {
    open(w, w.find(dir, stem, band)?)?.ok_or_else(|| missing(w, &format!("{dir}/{stem}")))
}

fn bad(var: &Var, detail: String) -> Error {
    Error::parse("vgosDB", format!("variable {}: {detail}", var.name))
}

/// Numeric variable as `rows` logical rows (REPEAT expanded); returns (row-major data, row width).
fn table(var: &Var, rows: usize) -> Result<(Vec<f64>, usize)> {
    let stored = var.f64s()?;
    if let Some(rep) = var.attr_f64("REPEAT") {
        if rep as usize != rows {
            return Err(bad(var, format!("REPEAT = {rep}, expected {rows}")));
        }
        return Ok((stored.repeat(rows), stored.len()));
    }
    if var.shape.first() != Some(&rows) {
        return Err(bad(var, format!("shape {:?}, expected {rows} rows", var.shape)));
    }
    let width = stored.len().checked_div(rows).unwrap_or(0);
    Ok((stored, width))
}

/// Like [`table`] with a required row width.
fn cols(f: &netcdf::File, name: &str, rows: usize, width: usize) -> Result<Vec<f64>> {
    let var = f.var(name)?;
    let (data, w) = table(var, rows)?;
    if w != width && rows > 0 {
        return Err(bad(var, format!("{w} values per row, expected {width}")));
    }
    Ok(data)
}

/// A `(rows, 2)` Calc array: column 0 = value, column 1 = time derivative.
fn with_rate(f: &netcdf::File, name: &str, rows: usize) -> Result<WithRate> {
    let d = cols(f, name, rows, 2)?;
    Ok(WithRate { value: d.iter().step_by(2).copied().collect(), rate: d.iter().skip(1).step_by(2).copied().collect() })
}

/// Fixed-width strings as `rows` logical rows of `per_row` strings (REPEAT expanded).
fn names(f: &netcdf::File, name: &str, rows: usize, per_row: usize) -> Result<Vec<String>> {
    let var = f.var(name)?;
    let mut s = var.strings()?;
    if var.attr("REPEAT").is_some() {
        s = s.iter().cycle().take(s.len() * rows).cloned().collect();
    }
    if s.len() != rows * per_row {
        return Err(bad(var, format!("{} strings, expected {rows} x {per_row}", s.len())));
    }
    Ok(s)
}

/// A 1-based cross-reference index as a 0-based one below `len`.
fn index1(v: f64, len: usize, what: &str) -> Result<usize> {
    (v as usize)
        .checked_sub(1)
        .filter(|&i| i < len)
        .ok_or_else(|| Error::parse("vgosDB", format!("{what} index {v} out of 1..={len}")))
}

/// First value of a numeric variable.
fn scalar(f: &netcdf::File, name: &str) -> Result<f64> {
    let var = f.var(name)?;
    var.f64s()?.first().copied().ok_or_else(|| bad(var, "empty".into()))
}

fn index_of(list: &[String], name: &str, what: &str) -> Result<usize> {
    list.iter().position(|n| n == name).ok_or_else(|| Error::Missing(format!("{what} {name:?} in {list:?}")))
}

fn scale(v: &mut WithRate, k: f64) {
    v.value.iter_mut().chain(v.rate.iter_mut()).for_each(|x| *x *= k);
}

fn vec3s(d: &[f64]) -> Vec<Vec3> {
    d.chunks_exact(3).map(|c| Vec3::new(c[0], c[1], c[2])).collect()
}

fn epochs(f: &netcdf::File, rows: usize) -> Result<Vec<Epoch<Utc>>> {
    let ymdhm = cols(f, "YMDHM", rows, 5)?;
    let sec = cols(f, "Second", rows, 1)?;
    ymdhm
        .chunks_exact(5)
        .zip(sec)
        .map(|(c, s)| utc_epoch(c[0] as i64, c[1] as i64, c[2] as i64, c[3] as i64, c[4] as i64, s))
        .collect()
}

fn load(w: Wrapper) -> Result<Session> {
    let head = need(&w, "", "Head", None)?;
    let nobs = scalar(&head, "NumObs")? as usize;
    let nscan = scalar(&head, "NumScan")? as usize;
    let name = head.get("Session").and_then(|v| v.data.to_text()).unwrap_or_else(|| w.session.clone());

    // ---- catalogues (Apriori) --------------------------------------------------------------
    let f = need(&w, "Apriori", "Station", None)?;
    let sta_names = f.var("AprioriStationList")?.strings()?;
    let nsta = sta_names.len();
    let xyz = vec3s(&cols(&f, "AprioriStationXYZ", nsta, 3)?);
    let f = need(&w, "Apriori", "Antenna", None)?;
    let ant_names = f.var("AntennaStationList")?.strings()?;
    let nant = ant_names.len();
    let axis_type = f.var("AntennaAxisType")?;
    let axis_type =
        if axis_type.attr("REPEAT").is_some() { axis_type.i64s()?.repeat(nant) } else { axis_type.i64s()? };
    let axis_offset = cols(&f, "AntennaAxisOffset", nant, 1)?;
    let axis_tilt = cols(&f, "AntennaAxisTilt", nant, 2)?;
    if axis_type.len() != nant {
        return Err(Error::parse(
            "vgosDB",
            format!("AntennaAxisType: {} entries for {nant} antennas", axis_type.len()),
        ));
    }
    let f = need(&w, "Apriori", "Source", None)?;
    let src_names = f.var("AprioriSourceList")?.strings()?;
    let radec = cols(&f, "AprioriSource2000RaDec", src_names.len(), 2)?;
    let sources: Vec<Source> = src_names
        .iter()
        .zip(radec.chunks_exact(2))
        .map(|(n, c)| Source { name: n.clone(), ra: c[0], dec: c[1] })
        .collect();

    // ---- cross references (1-based, own name lists) ------------------------------------------
    let f = need(&w, "CrossReference", "ObsCrossRef", None)?;
    let obs_scan: Vec<usize> =
        cols(&f, "Obs2Scan", nobs, 1)?.iter().map(|&s| index1(s, nscan, "Obs2Scan")).collect::<Result<_>>()?;
    let f = need(&w, "CrossReference", "StationCrossRef", None)?;
    let xref_sta = f.var("CrossRefStationList")?.strings()?;
    let scan2station = cols(&f, "Scan2Station", nscan, xref_sta.len())?;
    let f = need(&w, "CrossReference", "SourceCrossRef", None)?;
    let xref_src = f.var("CrossRefSourceList")?.strings()?;
    let scan_source = cols(&f, "Scan2Source", nscan, 1)?;
    let scan_source: Vec<usize> = scan_source
        .iter()
        .map(|&k| index_of(&src_names, &xref_src[index1(k, xref_src.len(), "Scan2Source")?], "source"))
        .collect::<Result<_>>()?;

    // ---- observables (X band) ----------------------------------------------------------------
    let epoch = epochs(&need(&w, "Observables", "TimeUTC", None)?, nobs)?;
    let baseline = names(&need(&w, "Observables", "Baseline", None)?, "Baseline", nobs, 2)?;
    let sta1: Vec<usize> =
        baseline.iter().step_by(2).map(|n| index_of(&sta_names, n, "station")).collect::<Result<_>>()?;
    let sta2: Vec<usize> =
        baseline.iter().skip(1).step_by(2).map(|n| index_of(&sta_names, n, "station")).collect::<Result<_>>()?;
    let src: Vec<usize> = names(&need(&w, "Observables", "Source", None)?, "Source", nobs, 1)?
        .iter()
        .map(|n| index_of(&src_names, n, "source"))
        .collect::<Result<_>>()?;
    let x = Some("X");
    let f = need(&w, "Observables", "GroupDelay", x)?;
    let group_delay_raw = cols(&f, "GroupDelay", nobs, 1)?;
    let delay_sigma = cols(&f, "GroupDelaySig", nobs, 1)?;
    let f = need(&w, "Observables", "GroupRate", x)?;
    let (rate, rate_sigma) = (cols(&f, "GroupRate", nobs, 1)?, cols(&f, "GroupRateSig", nobs, 1)?);
    let ambiguity = cols(&need(&w, "Observables", "AmbigSize", x)?, "AmbigSize", nobs, 1)?;
    let snr = cols(&need(&w, "Observables", "SNR", x)?, "SNR", nobs, 1)?;
    let f = need(&w, "Observables", "QualityCode", x)?;
    let qc = f.var("QualityCode")?;
    let quality_code = match &qc.data {
        // one character per observation: a 1-D char variable, not a string
        Values::Char(b) if qc.attr("REPEAT").is_some() => b.repeat(nobs),
        Values::Char(b) => b.clone(),
        _ => return Err(bad(qc, "not a char variable".into())),
    };
    if quality_code.len() != nobs {
        return Err(bad(qc, format!("{} codes for {nobs} observations", quality_code.len())));
    }
    let delay = cols(&need(&w, "ObsEdit", "GroupDelayFull", x)?, "GroupDelayFull", nobs, 1)?;
    let num_ambig =
        cols(&need(&w, "ObsEdit", "NumGroupAmbig", x)?, "NumGroupAmbig", nobs, 1)?.iter().map(|&n| n as i64).collect();
    let delay_flag =
        cols(&need(&w, "ObsEdit", "Edit", None)?, "DelayFlag", nobs, 1)?.iter().map(|&v| v as i16).collect();
    let nan = || vec![f64::NAN; nobs];
    let (mut iono, mut iono_sigma, mut iono_flag) =
        (WithRate { value: nan(), rate: nan() }, WithRate { value: nan(), rate: nan() }, vec![-1i16; nobs]);
    if let Some(f) = open(&w, w.find("ObsDerived", "Cal-SlantPathIonoGroup", x)?)? {
        iono = with_rate(&f, "Cal-SlantPathIonoGroup", nobs)?;
        iono_sigma = with_rate(&f, "Cal-SlantPathIonoGroupSigma", nobs)?;
        iono_flag = match f.get("Cal-SlantPathIonoGroupDataFlag") {
            Some(_) => cols(&f, "Cal-SlantPathIonoGroupDataFlag", nobs, 1)?.iter().map(|&v| v as i16).collect(),
            None => vec![0; nobs],
        };
    }

    // ---- scans: Calc's a-priori model state --------------------------------------------------
    let scan_epoch = epochs(&need(&w, "Scan", "TimeUTC", None)?, nscan)?;
    if (0..nobs).any(|i| scan_epoch[obs_scan[i]] != epoch[i]) {
        return Err(Error::parse("vgosDB", "observation and scan time tags disagree"));
    }
    let f = need(&w, "Scan", "ERPApriori", None)?;
    let ut1_minus_tai = cols(&f, "UT1", nscan, 1)?;
    let polar_motion = cols(&f, "PolarMotion", nscan, 2)?.chunks_exact(2).map(|c| [c[0], c[1]]).collect();
    let nut_entry = w.find("Scan", "NutationNRO", None)?.ok_or_else(|| missing(&w, "Scan/NutationNRO"))?;
    let nut = cols(&netcdf::File::open(w.path_of(nut_entry))?, "NutationNRO", nscan, 6)?;
    let eph_entry = w.find("Scan", "Ephemeris", None)?.ok_or_else(|| missing(&w, "Scan/Ephemeris"))?;
    let f = netcdf::File::open(w.path_of(eph_entry))?;
    let states = |d: Vec<f64>, width: usize| -> Vec<State> {
        d.chunks_exact(width)
            .map(|c| State { pos: Vec3::new(c[0], c[1], c[2]), vel: Vec3::new(c[3], c[4], c[5]) })
            .collect()
    };
    let earth = cols(&f, "EarthXYZ", nscan, 9)?;
    let (sun, moon) = (states(cols(&f, "SunXYZ", nscan, 6)?, 6), states(cols(&f, "MoonXYZ", nscan, 6)?, 6));
    let rot = cols(&need(&w, "Scan", "Rot-CF2J2K", None)?, "Rot-CF2J2K", nscan, 27)?;
    // stored block k of scan s is M_k^T (Fortran column-major): M_k[i][j] = flat[27 s + 9 k + 3 j + i]
    let mat =
        |s: usize, k: usize| Mat3(std::array::from_fn(|i| std::array::from_fn(|j| rot[27 * s + 9 * k + 3 * j + i])));
    let scans = Scans {
        epoch: scan_epoch,
        source: scan_source,
        rot: (0..nscan).map(|s| Rotation { m: mat(s, 0), dm: mat(s, 1) }).collect(),
        rot_ddm: (0..nscan).map(|s| mat(s, 2)).collect(),
        ut1_minus_tai,
        polar_motion,
        nut_xys: nut.chunks_exact(6).map(|c| [c[0], c[1], c[2]]).collect(),
        nut_xys_rate: nut.chunks_exact(6).map(|c| [c[3], c[4], c[5]]).collect(),
        earth_acc: earth.chunks_exact(9).map(|c| Vec3::new(c[6], c[7], c[8])).collect(),
        earth: states(earth, 9),
        sun,
        moon,
    };

    // ---- theoreticals ------------------------------------------------------------------------
    let f = need(&w, "ObsTheoretical", "DelayTheoretical", None)?;
    let theo_delay = cols(&f, "DelayTheoretical", nobs, 1)?;
    let text_of = |name: &str| f.get(name).and_then(|v| v.data.to_text()).unwrap_or_default();
    let producer = text_of("Program").split_whitespace().collect::<Vec<_>>().join(" ");
    // db2vgosDB tags the file ("Calc  11.00"); vgosDbCalc records the version in Solve/CalcInfo only
    let calc_version = match text_of("CalcVer").split_whitespace().last().and_then(|t| t.parse().ok()) {
        Some(v) => v,
        None => scalar(&need(&w, "Solve", "CalcInfo", None)?, "CalcVersion")?,
    };
    let theo_rate = cols(&need(&w, "ObsTheoretical", "RateTheoretical", None)?, "RateTheoretical", nobs, 1)?;
    let cal = |stem: &str, var: &str| -> Result<Option<WithRate>> {
        // a file may exist without the variable (e.g. Cal-HiFreqLibration of Calc 10 has no UT1 part)
        match open(&w, w.find("ObsCalTheo", stem, None)?)? {
            Some(f) if f.get(var).is_some() => with_rate(&f, var, nobs).map(Some),
            _ => Ok(None),
        }
    };
    let need_cal = |stem: &str| cal(stem, stem)?.ok_or_else(|| missing(&w, &format!("ObsCalTheo/{stem}")));
    let fract_c = cols(&need(&w, "Solve", "FractC", None)?, "FractC", nobs, 1)?;
    let coord_time = fract_c
        .iter()
        .zip(&epoch)
        .map(|(&frac, utc)| {
            // the day is that of the UTC tag unless TDB - UTC (~ +67 s) carried it over midnight
            let sec = frac * DAY;
            let shift = ((utc.sec() - sec) / DAY).round() as i32;
            Epoch::new(utc.day() + shift, sec)
        })
        .collect();
    let theo = Theoreticals {
        delay: theo_delay,
        rate: theo_rate,
        coord_time,
        bend: need_cal("Cal-Bend")?,
        earth_tide: need_cal("Cal-EarthTide")?,
        pole_tide: need_cal("Cal-PoleTide")?,
        bend_sun: cal("Cal-BendSun", "Cal-BendSun")?,
        bend_sun_higher: cal("Cal-BendSunHigher", "Cal-BendSunHigher")?,
        ocean_load: cal("Cal-OceanLoad", "Cal-OceanLoad")?,
        ocean_load_old: cal("Cal-OceanLoadOld", "Cal-OceanLoadOld")?,
        ocean_pole_tide_load: cal("Cal-OceanPoleTideLoad", "Cal-OceanPoleTideLoad")?,
        hf_wobble: cal("Cal-HiFreqERP", "Cal-WobOrtho")?,
        hf_ut1: cal("Cal-HiFreqERP", "Cal-UT1Ortho")?,
        libration_wobble: cal("Cal-HiFreqLibration", "Cal-HiFreqLibrationPM")?,
        libration_ut1: cal("Cal-HiFreqLibration", "Cal-HiFreqLibrationUT1")?,
        wobble_x: cal("Cal-Wobble", "Cal-Xwobble")?,
        wobble_y: cal("Cal-Wobble", "Cal-Ywobble")?,
        pole_tide_old_restore: cal("Cal-PoleTideOldRestore", "Cal-PoleTideOldRestore")?,
        tilt_remover: cal("Cal-TiltRemover", "Cal-TiltRemover")?,
    };

    // ---- partials: (obs, [delay, rate], component) ---------------------------------------------
    let p = cols(&need(&w, "ObsPart", "Part-XYZ", None)?, "Part-XYZ", nobs, 6)?;
    let q = cols(&need(&w, "ObsPart", "Part-RaDec", None)?, "Part-RaDec", nobs, 4)?;
    let partials = Partials {
        site_delay: p.chunks_exact(6).map(|c| Vec3::new(c[0], c[1], c[2])).collect(),
        site_rate: p.chunks_exact(6).map(|c| Vec3::new(c[3], c[4], c[5])).collect(),
        radec_delay: q.chunks_exact(4).map(|c| [c[0], c[1]]).collect(),
        radec_rate: q.chunks_exact(4).map(|c| [c[2], c[3]]).collect(),
    };

    // ---- stations ----------------------------------------------------------------------------
    let mut stations = Vec::with_capacity(nsta);
    for (i, sta) in sta_names.iter().enumerate() {
        let ant = index_of(&ant_names, sta, "antenna")?;
        let xr = index_of(&xref_sta, sta, "cross-reference station")?;
        let row: Vec<Option<usize>> =
            (0..nscan).map(|s| (scan2station[s * xref_sta.len() + xr] as usize).checked_sub(1)).collect();
        let nrow = row.iter().flatten().count();
        let mut scan = vec![usize::MAX; nrow];
        for (s, r) in row.iter().enumerate() {
            if let Some(&r) = r.as_ref() {
                *scan
                    .get_mut(r)
                    .ok_or_else(|| Error::parse("vgosDB", format!("Scan2Station out of range for {sta}")))? = s;
            }
        }
        if scan.contains(&usize::MAX) {
            return Err(Error::parse("vgosDB", format!("Scan2Station of {sta} is not a permutation of its scans")));
        }
        let sfile = |stem: &str| open(&w, w.find_station(sta, stem)?);
        let sneed = |stem: &str| sfile(stem)?.ok_or_else(|| missing(&w, &format!("{sta}/{stem}")));
        let azel = sneed("AzEl")?;
        // optional per-station files: NaN rows when the station has none
        let (cable, met) = (sfile("Cal-Cable")?, sfile("Met")?);
        let per_scan = |f: &Option<netcdf::File>, var: &str, k: f64, offset: f64| -> Result<Vec<f64>> {
            match f {
                Some(f) => Ok(cols(f, var, nrow, 1)?.iter().map(|&v| v * k + offset).collect()),
                None => Ok(vec![f64::NAN; nrow]),
            }
        };
        stations.push(Station {
            name: sta.clone(),
            xyz: xyz[i],
            axis_type: AxisType::from_calc(axis_type[ant])?,
            axis_offset: axis_offset[ant],
            axis_tilt: [axis_tilt[2 * ant], axis_tilt[2 * ant + 1]],
            row,
            scan,
            az: with_rate(&azel, "AzTheo", nrow)?,
            el: with_rate(&azel, "ElTheo", nrow)?,
            axis_delay: with_rate(&sneed("Cal-AxisOffset")?, "Cal-AxisOffset", nrow)?,
            trop_dry: with_rate(&sneed("Cal-SlantPathTropDry")?, "Cal-SlantPathTropDry", nrow)?,
            trop_wet: with_rate(&sneed("Cal-SlantPathTropWet")?, "Cal-SlantPathTropWet", nrow)?,
            nmf_dry: with_rate(&sneed("Part-ZenithPathTropDry")?, "Part-ZenithPathTropDry", nrow)?,
            nmf_wet: with_rate(&sneed("Part-ZenithPathTropWet")?, "Part-ZenithPathTropWet", nrow)?,
            cable: per_scan(&cable, "Cal-Cable", 1.0, 0.0)?,
            // stored: deg C, hPa, fraction
            temperature: per_scan(&met, "TempC", 1.0, 273.15)?,
            pressure: per_scan(&met, "AtmPres", 100.0, 0.0)?,
            humidity: per_scan(&met, "RelHum", 1.0, 0.0)?,
        });
    }
    let station_sign = normalise_station_terms(&mut stations)?;
    for i in 0..nobs {
        for sta in [sta1[i], sta2[i]] {
            if stations[sta].row[obs_scan[i]].is_none() {
                return Err(Error::parse(
                    "vgosDB",
                    format!("observation {i}: {} is not in scan {}", sta_names[sta], obs_scan[i]),
                ));
            }
        }
    }
    let per_obs = |get: fn(&Station) -> &Vec<f64>| -> [Vec<f64>; 2] {
        [&sta1, &sta2]
            .map(|sta| (0..nobs).map(|i| get(&stations[sta[i]])[stations[sta[i]].row[obs_scan[i]].unwrap()]).collect())
    };
    let obs = Observations {
        stations: sta_names,
        sources: src_names,
        cable: per_obs(|s| &s.cable),
        temperature: per_obs(|s| &s.temperature),
        pressure: per_obs(|s| &s.pressure),
        humidity: per_obs(|s| &s.humidity),
        epoch,
        sta1,
        sta2,
        src,
        delay,
        delay_sigma,
        rate,
        rate_sigma,
        ambiguity,
        delay_flag,
        iono_delay: iono.value,
        iono_rate: iono.rate,
        iono_delay_sigma: iono_sigma.value,
        iono_rate_sigma: iono_sigma.rate,
        iono_flag,
    };

    let tai_minus_utc = scalar(&need(&w, "Session", "LeapSecond", None)?, "LeapSecond")?;
    let erp_table = open(&w, w.find("Solve", "CalcERP", None)?)?.map(|f| erp_table(&f)).transpose()?;
    Ok(Session {
        name,
        producer,
        calc_version,
        ephemeris: eph_entry.kind.clone().unwrap_or_default(),
        nutation: nut_entry.kind.clone().unwrap_or_default(),
        tai_minus_utc,
        station_sign,
        stations,
        sources,
        obs,
        obs_scan,
        group_delay_raw,
        num_ambig,
        snr,
        quality_code,
        scans,
        theo,
        partials,
        erp_table,
        wrapper: w,
    })
}

/// Bring the station-based Calc terms to their physical sign and return the sign that the files
/// used (see [`Session::station_sign`]). The hydrostatic slant delay is positive by nature, so its
/// stored sign gives the convention; the axis-offset term (`-AO * positive / c`) must agree.
fn normalise_station_terms(stations: &mut [Station]) -> Result<f64> {
    let mut sign = 0.0;
    for s in stations.iter() {
        for &v in &s.trop_dry.value {
            if v == 0.0 || !v.is_finite() || (sign != 0.0 && v.signum() != sign) {
                return Err(Error::parse(
                    "vgosDB",
                    format!("{}: hydrostatic slant delay {v} (expected one sign throughout the session)", s.name),
                ));
            }
            sign = v.signum();
        }
    }
    if sign == 0.0 {
        return Err(Error::parse("vgosDB", "no station-scan data: cannot determine the station sign convention"));
    }
    for s in stations.iter_mut() {
        for v in [&mut s.axis_delay, &mut s.trop_dry, &mut s.trop_wet, &mut s.nmf_dry, &mut s.nmf_wet] {
            scale(v, sign);
        }
        if s.axis_delay.value.iter().any(|&a| a * s.axis_offset > 0.0) {
            return Err(Error::parse(
                "vgosDB",
                format!("{}: axis-offset term contradicts the sign convention of the troposphere terms", s.name),
            ));
        }
    }
    Ok(sign)
}

fn erp_table(f: &netcdf::File) -> Result<ErpTable> {
    let info = |name: &str| -> Result<(Epoch<Utc>, f64, usize)> {
        let v = f.var(name)?.f64s()?;
        match v.as_slice() {
            // (JD of the first point, spacing [d], number of points, ...)
            [jd, step, n, ..] => Ok((Epoch::from_mjd(jd - JD_MJD), step * DAY, *n as usize)),
            _ => Err(Error::parse("vgosDB", format!("{name}: {v:?}"))),
        }
    };
    let (ut1_start, ut1_step, n_ut1) = info("UT1ArrayInfo")?;
    let (wobble_start, wobble_step, n_wob) = info("WobArrayInfo")?;
    // stored: TAI - UT1 [s]; x, y [mas]
    let ut1_minus_tai = cols(f, "UT1Values", n_ut1, 1)?.iter().map(|v| -v).collect();
    let wobble = cols(f, "WobValues", n_wob, 2)?.chunks_exact(2).map(|c| [c[0] * MAS, c[1] * MAS]).collect();
    Ok(ErpTable { ut1_start, ut1_step, ut1_minus_tai, wobble_start, wobble_step, wobble })
}
