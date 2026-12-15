//! Experiment `calc_end_to_end`: the complete far-field chain of doppio against Calc/Solve
//! theoreticals in real geodetic VLBI sessions (IVS vgosDB).
//!
//!     DOPPIO_DATA=/path/to/data cargo run -p doppio-validate --example calc_end_to_end
//!
//! Sessions are read from `$DOPPIO_VALIDATION_DATA/vgosdb/<name>_x/<name>` (default
//! `<workspace>/.notes/downloads`). Run once online: the VMF3 site files of the session days (and
//! DE405 / DE421) are fetched into the store if they are missing; nothing is refreshed. Writes
//! `docs/verification/calc_end_to_end.json`, prints the tables of the report and fails if one of
//! its checks does not hold (they are listed under `checks` of every stage in the JSON).
//! `tools/oracle/validate_calc_end_to_end.py` holds three independent checks that need Python.
//!
//! Stage A (`doppio_validate::stage_a`) feeds Calc's own stored quantities into the consensus
//! formula. Here the stored inputs are replaced by doppio's own models, through the pipeline:
//!
//! * **Stage B**: Calc's a-priori station and source coordinates and its daily EOP table, everything
//!   else from doppio. A ladder of pipeline runs swaps in one piece at a time (rotation matrix,
//!   EOP interpolation, ephemeris), and every displacement / calibration term that Calc stores
//!   (`Cal-*`) is compared with what the pipeline does when that term is switched on.
//! * **Stage C**: fully independent (ITRF2020, ICRF3, 20 C04, VMF3): observed minus computed after
//!   a least-squares fit of the usual nuisance parameters, next to the same fit with Calc's
//!   theoreticals.
//! * **Near field**: every source of the session placed at a finite distance and sent through the
//!   light-time model; the difference to the far-field delay must vanish as 1/distance.
// ponytail: one file, sessions and parameterisations hard-wired; split it when a second
// experiment needs the fit or the ladder.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use doppio::config::{FarField, IonosphereModel, Nutation, OceanTides, TroposphereModel};
use doppio::doppio_data::eop::{C04Series, c04};
use doppio::doppio_data::media::{gpt3_grid, vmf3_site};
use doppio::doppio_data::{Store, kernels};
use doppio::doppio_earth::subdaily::ortho_tides;
use doppio::doppio_earth::{EarthModel, Eop, EopKind, EopRow, EopSeries, NutationModel};
use doppio::doppio_earth::{Orientation, cip, rotation_from};
use doppio::doppio_ephem::Kernels;
use doppio::doppio_media::{AzEl, Geodetic, Gpt3Grid, TropoModel, TropoResult, VmfSite, inflate_text, troposphere};
use doppio::doppio_station::geodesy::geodetic_from_itrs;
use doppio::doppio_station::ocean_loading::{Blq, OtlModel};
use doppio::doppio_station::pole_tide::{mean_pole_2010, pole_tide, secular_pole};
use doppio::doppio_station::{Mount, Solution, Station};
use doppio::{Config, Context, Delay, DelayModel, Observer, StationOverride, Target};
use doppio_core::constants::{ARCSEC, AU, C, DAY, MAS, TT_MINUS_TAI};
use doppio_core::time::tai_minus_utc;
use doppio_core::{
    Body, EarthOrientation, Ephemeris, Epoch, Error, Mat3, Result, Rotation, State, Tdb, Tt, Ut1, Utc, Vec3, Worldline,
};
use doppio_validate::stage_a::stage_a;
use doppio_validate::{AxisType, Session, lsq};
use serde_json::{Map, Value, json};

const PS: f64 = 1e-12;
const UAS: f64 = MAS * 1e-3;
const SESSIONS: [&str; 5] =
    ["20110325-i11084", "20131229-i13363", "20131230-r1618", "20261109-r11285", "20261120-i26324"];

// Solve's standard constraints of the 24-hour parameterisation (Solve/ClockSetup, AtmSetup of R1618).
/// Change of the clock rate between adjacent segments [s/s].
const CLOCK_RATE_SIGMA: f64 = 2e-14;
/// Zenith wet delay rate [s/s]: 40 ps per hour.
const ZWD_RATE_SIGMA: f64 = 40e-12 / 3600.0;
/// Gradient offsets [s]: 2 mm.
const GRADIENT_SIGMA: f64 = 2e-3 / C;
/// How the cable calibration enters: observed delay `- CABLE_SIGN * (cable 2 - cable 1)`, i.e. the
/// calibration is ADDED to the observed delay. Decided by the 24-hour session R1618 (WRMS 43.1 ps
/// with this sign, 50.3 ps without the calibration, 68.1 ps with the other sign; see
/// `cable_calibration` in the report) and applied to every fit.
const CABLE_SIGN: f64 = -1.0;

// ---------------------------------------------------------------------------------------------
// small helpers

/// n, mean, root mean square (about zero), standard deviation (about the mean) and largest
/// absolute value of a sample, in units of `unit`.
fn stat(x: &[f64], unit: f64) -> Value {
    let n = x.len() as f64;
    let mean = x.iter().sum::<f64>() / n;
    let rms = (x.iter().map(|v| v * v).sum::<f64>() / n).sqrt();
    let sd = (x.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / n).sqrt();
    let max = x.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    json!({ "n": x.len(), "mean": round(mean / unit), "rms": round(rms / unit), "sd": round(sd / unit), "max": round(max / unit) })
}

/// Six significant digits (keeps the JSON readable).
fn round(v: f64) -> f64 {
    if v == 0.0 || !v.is_finite() {
        return v;
    }
    let scale = 10f64.powi(5 - v.abs().log10().floor() as i32);
    (v * scale).round() / scale
}

/// Print one statistics line and hand the value on for the JSON report.
fn show(label: &str, x: &[f64], unit: f64, unit_name: &str) -> Value {
    let v = stat(x, unit);
    // three decimals, or two significant digits for what would print as zero
    let f = |key: &str| match v[key].as_f64().unwrap() {
        x if x != 0.0 && x.abs() < 0.01 => format!("{x:+10.1e}"),
        x => format!("{x:+10.3}"),
    };
    println!("    {label:62} mean {} rms {} max {} {unit_name} (n = {})", f("mean"), f("rms"), f("max"), v["n"]);
    v
}

fn sub(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(a, b)| a - b).collect()
}

fn add(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(a, b)| a + b).collect()
}

fn max_abs(x: &[f64]) -> f64 {
    x.iter().fold(0.0, |m, v| m.max(v.abs()))
}

/// Index of the epoch of the ascending list `tt` nearest to `t`.
fn nearest(tt: &[Epoch<Tt>], t: Epoch<Tt>) -> usize {
    let i = tt.partition_point(|&s| s < t).min(tt.len() - 1);
    if i > 0 && (t - tt[i - 1]).abs() < (tt[i] - t).abs() { i - 1 } else { i }
}

/// TT - UTC [s] at a TT epoch.
fn tt_minus_utc(tt: Epoch<Tt>) -> f64 {
    tai_minus_utc(tt.to_utc().day()) + TT_MINUS_TAI
}

/// Baseline delay [s] of ITRS displacements `d1`, `d2` of the two stations: `-k.(M (d2 - d1))/c`.
fn displacement_delay(k: Vec3, m: Mat3, d1: Vec3, d2: Vec3) -> f64 {
    -k.dot(m * (d2 - d1)) / C
}

// ---------------------------------------------------------------------------------------------
// injected Earth orientation

/// Calc's stored crust-fixed -> J2000 matrices (`Rot-CF2J2K`) as an Earth orientation: a Taylor
/// expansion with the stored first and second derivatives about the nearest scan epoch.
struct CalcRotation {
    tt: Vec<Epoch<Tt>>,
    rot: Vec<Rotation>,
    ddm: Vec<Mat3>,
    pm: Vec<[f64; 2]>,
}

impl EarthOrientation for CalcRotation {
    fn rotation(&self, tt: Epoch<Tt>) -> Result<Rotation> {
        let i = nearest(&self.tt, tt);
        let dt = tt - self.tt[i];
        let (r, ddm) = (self.rot[i], self.ddm[i]);
        Ok(Rotation { m: r.m + r.dm * dt + ddm * (0.5 * dt * dt), dm: r.dm + ddm * dt })
    }
    fn polar_motion(&self, tt: Epoch<Tt>) -> Result<(f64, f64)> {
        let [x, y] = self.pm[nearest(&self.tt, tt)];
        Ok((x, y))
    }
}

/// Calc's daily EOP table through doppio's interpolation, sub-daily models and rotation matrix.
///
/// `calc_time_tag`: Calc interpolates the table (USNO finals at 0h UTC, verified against
/// finals2000A) with TT as the time argument: its per-scan a priori is a cubic spline of the
/// table evaluated TT - UTC (66 .. 69 s) late, to 0.005 us (tools/oracle/validate_calc_end_to_end.py).
/// With the flag the table is looked up the same way, so that stage B compares interpolators and
/// not time tags. `shift` (per scan: UT1 [s], xp, yp [rad]) moves the interpolated values onto
/// the a priori Calc stored for the scan.
struct TableEarth {
    model: EarthModel,
    calc_time_tag: bool,
    tt: Vec<Epoch<Tt>>,
    shift: Vec<[f64; 3]>,
}

impl TableEarth {
    fn daily(&self, tt: Epoch<Tt>) -> Result<Eop> {
        let lookup = if self.calc_time_tag { tt + tt_minus_utc(tt) } else { tt };
        let mut e = self.model.eop_at(lookup)?;
        if !self.shift.is_empty() {
            let [dut1, dxp, dyp] = self.shift[nearest(&self.tt, tt)];
            (e.ut1_tai, e.xp, e.yp) = (e.ut1_tai + dut1, e.xp + dxp, e.yp + dyp);
        }
        Ok(e)
    }

    /// As `EarthModel::orientation`, on `daily`.
    fn orientation(&self, tt: Epoch<Tt>) -> Result<Orientation> {
        let e = self.daily(tt)?;
        let tai = tt.to_tai();
        let ut1 = Epoch::<Ut1>::new(tai.day(), tai.sec() + e.ut1_tai);
        let sd = self.model.sub_daily(tt, ut1);
        Ok(Orientation {
            tt,
            ut1: ut1 + sd.dut1,
            ut1_rate: e.ut1_rate + sd.dut1_rate,
            xp: e.xp + sd.dxp,
            yp: e.yp + sd.dyp,
            xp_rate: e.xp_rate + sd.dxp_rate,
            yp_rate: e.yp_rate + sd.dyp_rate,
            dx: e.dx,
            dy: e.dy,
            dx_rate: e.dx_rate,
            dy_rate: e.dy_rate,
        })
    }
}

impl EarthOrientation for TableEarth {
    fn rotation(&self, tt: Epoch<Tt>) -> Result<Rotation> {
        Ok(rotation_from(self.model.options.nutation, &self.orientation(tt)?))
    }
    fn polar_motion(&self, tt: Epoch<Tt>) -> Result<(f64, f64)> {
        let e = self.daily(tt)?;
        Ok((e.xp, e.yp))
    }
}

// ---------------------------------------------------------------------------------------------
// one session and what every stage needs of it

struct Lab {
    s: Session,
    store: Store,
    t0: Epoch<Utc>,
    t1: Epoch<Utc>,
    /// TT of every scan (ascending).
    scan_tt: Vec<Epoch<Tt>>,
    /// The nutation model that matches the session's X, Y, s.
    nutation: (Nutation, NutationModel),
    /// The planetary ephemeris whose vectors Calc stored (`de405` or `de421`, found by matching).
    de: &'static str,
    /// Calc's daily EOP table as a doppio series (dX = dY = 0: Calc's a priori has no pole offsets).
    eop: EopSeries,
    gpt3: Gpt3Grid,
    /// VMF3 site product of the session days, if the store has (or could fetch) it.
    vmf: Option<VmfSite>,
    geodetic: Vec<Geodetic>,
    /// Checks of the run: (what, value, bound); the run fails if a value exceeds its bound.
    checks: Vec<(String, f64, f64)>,
}

fn data_root() -> PathBuf {
    std::env::var_os("DOPPIO_VALIDATION_DATA")
        .map(PathBuf::from)
        .unwrap_or_else(|| Path::new(env!("CARGO_MANIFEST_DIR")).join("../../.notes/downloads"))
}

fn read_text(path: &Path) -> Result<String> {
    inflate_text(&std::fs::read(path)?)
}

/// Calc's daily EOP table (`Solve/CalcERP`: true UT1, `TidalUT1Control = 1`) as an [`EopSeries`].
fn calc_eop_series(s: &Session) -> Result<EopSeries> {
    let t = s.erp_table.as_ref().ok_or_else(|| Error::Missing(format!("Solve/CalcERP of {}", s.name)))?;
    let daily = t.ut1_step == DAY && t.wobble_step == DAY && t.ut1_start == t.wobble_start && t.ut1_start.sec() == 0.0;
    if !daily || t.ut1_minus_tai.len() != t.wobble.len() {
        return Err(Error::parse("Solve/CalcERP", "UT1 and wobble tables are not on one daily 0h grid"));
    }
    let rows: Vec<EopRow> = (0..t.wobble.len())
        .map(|i| EopRow {
            mjd: t.ut1_start.day() + i as i32,
            xp: t.wobble[i][0],
            yp: t.wobble[i][1],
            ut1_tai: t.ut1_minus_tai[i],
            lod: f64::NAN,
            dx: 0.0,
            dy: 0.0,
            kind: EopKind::Final,
        })
        .collect();
    EopSeries::from_rows(&rows)
}

fn kernel(store: &Store, name: &str) -> Result<Kernels> {
    let mut k = Kernels::new();
    k.load(store.fetch(&kernels::de(name)?)?)?;
    Ok(k)
}

impl Lab {
    fn open(name: &str) -> Result<Lab> {
        let s = Session::open(data_root().join("vgosdb").join(format!("{name}_x")).join(name))?;
        let store = Store::open()?;
        let (t0, t1) = (s.obs.epoch[0], s.obs.epoch[s.obs.len() - 1].shift(60.0));
        let scan_tt: Vec<Epoch<Tt>> = s.scans.epoch.iter().map(|e| e.to_tt()).collect();
        if scan_tt.windows(2).any(|w| w[1] < w[0]) {
            return Err(Error::parse("vgosDB", "scans are not in time order"));
        }
        let nutation = match s.nutation.as_str() {
            "IAU2006" => (Nutation::Iau2006A, NutationModel::Iau2006A),
            "IAU2000" => (Nutation::Iau2000A, NutationModel::Iau2000A),
            other => return Err(Error::parse("vgosDB", format!("nutation kind {other:?}"))),
        };
        // troposphere tables: GPT3 from the store; the VMF3 site files of the days are fetched if missing
        let gpt3 = Gpt3Grid::parse(&read_text(&store.fetch(&gpt3_grid(true))?)?)?;
        let days = t0.shift(-6.0 * 3600.0).day()..=t1.day() + 1;
        let vmf = days
            .map(|d| read_text(&store.fetch(&vmf3_site(Epoch::new(d, 0.0)))?))
            .collect::<Result<String>>()
            .and_then(|text| VmfSite::parse_vmf3(&text));
        if let Err(e) = &vmf {
            println!("  no VMF3 site product for {name} ({e}): troposphere from GPT3");
        }
        let geodetic = s
            .stations
            .iter()
            .map(|st| geodetic_from_itrs(st.xyz))
            .map(|g| Geodetic { lat: g.lat, lon: g.lon, height: g.height })
            .collect();
        let eop = calc_eop_series(&s)?;
        Ok(Lab { s, store, t0, t1, scan_tt, nutation, de: "", eop, gpt3, vmf: vmf.ok(), geodetic, checks: vec![] })
    }

    /// Stage-B configuration: Calc's choices where there is a choice, no displacement, no
    /// sub-daily EOP; the switches are turned on one at a time by the caller.
    fn config(&self) -> Config {
        let mut c = Config::default();
        c.data.offline = true;
        c.ephemeris.planets = self.de.into();
        c.eop.nutation = self.nutation.0;
        c.eop.ocean_tides = OceanTides::None;
        c.eop.libration = false;
        (c.stations.solid_tide, c.stations.pole_tide, c.stations.ocean_loading) = (false, false, false);
        c.media.ionosphere = IonosphereModel::Off;
        c.media.troposphere = self.troposphere();
        c.model.far_field = FarField::Consensus;
        c
    }

    fn troposphere(&self) -> TroposphereModel {
        if self.vmf.is_some() { TroposphereModel::Vmf3 } else { TroposphereModel::Gpt3 }
    }

    /// Calc's daily table with the `[eop]` options of `config`, read the way Calc reads it.
    fn table(&self, config: &Config, calc_time_tag: bool) -> TableEarth {
        let model = EarthModel::new(self.eop.clone(), config.eop.earth_options());
        TableEarth { model, calc_time_tag, tt: vec![], shift: vec![] }
    }

    /// The session's stations with Calc's a-priori coordinates, mounts and axis offsets.
    fn calc_stations(&self) -> Vec<Station> {
        let epoch = self.t0.to_tt();
        self.s
            .stations
            .iter()
            .map(|st| {
                let solution = Solution { pos: st.xyz, vel: Vec3::ZERO, epoch, valid_from: None, valid_until: None };
                let mut out = Station::new(st.name.clone(), solution, "Calc a priori (vgosDB)");
                out.mount = Some(match st.axis_type {
                    AxisType::AzEl => Mount::AzEl,
                    AxisType::Equatorial => Mount::Equatorial,
                    AxisType::XYNorth => Mount::XyNorth,
                    AxisType::XYEast => Mount::XyEast,
                    AxisType::Richmond => Mount::Richmond,
                });
                out.axis_offset = Some(st.axis_offset);
                out
            })
            .collect()
    }

    /// A pipeline context for the session span. `earth`: an injected Earth orientation, or `None`
    /// for whatever `config` says (the store's EOP series).
    fn context(
        &self,
        config: Config,
        earth: Option<Arc<dyn EarthOrientation>>,
        stations: &[Station],
    ) -> Result<Context> {
        let mut b = Context::builder(config).gpt3(self.gpt3.clone());
        if let Some(vmf) = &self.vmf {
            b = b.vmf(vmf.clone());
        }
        if let Some(e) = earth {
            b = b.earth_orientation(e);
        }
        stations.iter().fold(b, |b, st| b.station(st.clone())).build(self.t0, self.t1)
    }

    /// One pipeline delay per observation of the session; `target` gives the target of a source index.
    fn delays(&self, ctx: &Context, target: &dyn Fn(usize) -> Target) -> Result<Vec<Delay>> {
        let s = &self.s;
        let observers = s.obs.stations.iter().map(|n| ctx.observer(n)).collect::<Result<Vec<_>>>()?;
        (0..s.obs.len())
            .map(|i| {
                let (o1, o2) = (&observers[s.obs.sta1[i]], &observers[s.obs.sta2[i]]);
                ctx.delay(o1, o2, &target(s.obs.src[i]), s.obs.epoch[i], None)
            })
            .collect()
    }

    /// The source at Calc's a-priori coordinates.
    fn calc_source(&self, i: usize) -> Target {
        let src = &self.s.sources[i];
        Target::source(&src.name, src.ra, src.dec)
    }

    /// Stage-B pipeline run: Calc's sources, the given Earth orientation and stations.
    fn run(&self, config: Config, earth: Arc<dyn EarthOrientation>, stations: &[Station]) -> Result<Vec<Delay>> {
        self.delays(&self.context(config, Some(earth), stations)?, &|i| self.calc_source(i))
    }

    fn tropo(&self, sta: usize, utc: Epoch<Utc>, az: f64, el: f64) -> Result<TropoResult> {
        let model = match &self.vmf {
            Some(v) => TropoModel::SiteOrGpt3(v, &self.gpt3),
            None => TropoModel::Gpt3(&self.gpt3),
        };
        troposphere(&model, &self.s.stations[sta].name, &self.geodetic[sta], utc, &AzEl::new(az, el))
    }

    fn check(&mut self, what: &str, value: f64, bound: f64) {
        self.checks.push((format!("{}: {what}", self.s.name), value, bound));
    }
}

fn geometric(d: &[Delay]) -> Vec<f64> {
    d.iter().map(|d| d.geometric).collect()
}

fn far_field(d: &Delay) -> &doppio::doppio_model::FarFieldDelay {
    match &d.model {
        DelayModel::FarField(ff) => ff,
        DelayModel::NearField(_) => panic!("a natural source went through the near-field model"),
    }
}

/// The diurnal terms that the IERS routine STEP2DIU (and doppio's port of it) carries beyond the
/// 11 tabulated in the Conventions (2003 Table 7.5a, 2010 Table 7.3a): Doodson multipliers of
/// (s, h, p, N', ps) and the radial in-phase amplitude [mm]; their other amplitudes are zero.
const STEP2_BEYOND_TABLE: [([f64; 5], f64); 18] = [
    ([-3.0, 0.0, 2.0, 0.0, 0.0], -0.01),
    ([-3.0, 2.0, 0.0, 0.0, 0.0], -0.01),
    ([-2.0, 0.0, 1.0, -1.0, 0.0], -0.02),
    ([-2.0, 2.0, -1.0, 0.0, 0.0], -0.02),
    ([-1.0, 2.0, 0.0, 0.0, 0.0], 0.01),
    ([0.0, -2.0, 1.0, 0.0, 0.0], 0.01),
    ([0.0, 0.0, -1.0, 0.0, 0.0], 0.02),
    ([0.0, 0.0, 1.0, 1.0, 0.0], 0.01),
    ([0.0, 2.0, -1.0, 0.0, 0.0], 0.01),
    ([1.0, -2.0, 0.0, -1.0, 0.0], 0.01),
    ([1.0, -1.0, 0.0, 0.0, -1.0], 0.02),
    ([1.0, -1.0, 0.0, 0.0, 1.0], 0.04),
    ([1.0, 0.0, 0.0, 2.0, 0.0], -0.04),
    ([1.0, 1.0, 0.0, 0.0, 1.0], 0.01),
    ([0.0, 1.0, 0.0, 1.0, -1.0], -0.01),
    ([1.0, 2.0, -2.0, 0.0, 0.0], -0.01),
    ([2.0, -2.0, 1.0, 0.0, 0.0], -0.01),
    ([2.0, 0.0, -1.0, 0.0, 0.0], -0.02),
];

/// Displacement [m, ITRS] of a station at `xsta` by the terms of [`STEP2_BEYOND_TABLE`], with the
/// arguments and the formula of STEP2DIU (UTC hours, TT centuries).
fn step2_beyond_table(xsta: Vec3, tt: Epoch<Tt>) -> Vec3 {
    let (t, fhr) = (tt.centuries(), tt.to_utc().sec() / 3600.0);
    let poly = |c: [f64; 5]| c.iter().rev().fold(0.0, |acc, c| acc * t + c);
    let s0 = poly([218.31664563, 481267.88194, -0.0014663889, 0.00000185139, 0.0]);
    let tau = fhr * 15.0 + poly([280.4606184, 36000.7700536, 0.00038793, -0.0000000258, 0.0]) - s0;
    let args = [
        s0 + poly([0.0, 1.396971278, 0.000308889, 0.000000021, 0.000000007]),
        poly([280.46645, 36000.7697489, 0.00030322222, 0.000000020, -0.00000000654]),
        poly([83.35324312, 4069.01363525, -0.01032172222, -0.0000124991, 0.00000005263]),
        poly([234.95544499, 1934.13626197, -0.00207561111, -0.00000213944, 0.00000001650]),
        poly([282.93734098, 1.71945766667, 0.00045688889, -0.00000001778, -0.00000000334]),
    ];
    let (lon, lat) = xsta.to_lon_lat();
    let radial: f64 = STEP2_BEYOND_TABLE
        .iter()
        .map(|(n, amp)| {
            let theta = tau + n.iter().zip(&args).map(|(n, a)| n * a).sum::<f64>();
            amp * (2.0 * lat).sin() * (theta.to_radians() + lon).sin()
        })
        .sum();
    xsta.unit() * (radial * 1e-3)
}

// ---------------------------------------------------------------------------------------------
// stage B

/// Which ephemeris Calc used: its stored Earth, Sun and Moon vectors against doppio's reading of
/// DE405, DE421 and DE440 at the geocentric TDB of the scan tags.
fn ephemeris_check(lab: &mut Lab) -> Result<Value> {
    let mut out = Map::new();
    let mut best = ("", f64::INFINITY);
    for name in ["de405", "de421", "de440s"] {
        let eph = kernel(&lab.store, name)?;
        let (mut earth_p, mut earth_v, mut sun_p, mut moon_p) = (vec![], vec![], vec![], vec![]);
        for (i, &tt) in lab.scan_tt.iter().enumerate() {
            let tdb = eph.tdb(tt);
            let e = Ephemeris::state(&eph, Body::EARTH, tdb)?;
            let geo = |b: Body| -> Result<Vec3> { Ok(Ephemeris::state(&eph, b, tdb)?.pos - e.pos) };
            earth_p.push((lab.s.scans.earth[i].pos - e.pos).norm());
            earth_v.push((lab.s.scans.earth[i].vel - e.vel).norm());
            sun_p.push((lab.s.scans.sun[i].pos - geo(Body::SUN)?).norm());
            moon_p.push((lab.s.scans.moon[i].pos - geo(Body::MOON)?).norm());
        }
        println!(
            "    Calc vectors - doppio {name:6}: Earth {:12.3} m {:.2e} m/s, Sun (geocentric) {:10.3} m, Moon {:8.3} m (max)",
            max_abs(&earth_p),
            max_abs(&earth_v),
            max_abs(&sun_p),
            max_abs(&moon_p)
        );
        if name != "de440s" && max_abs(&earth_v) < best.1 {
            best = (name, max_abs(&earth_v));
        }
        out.insert(
            name.into(),
            json!({
                "earth_position_m": stat(&earth_p, 1.0), "earth_velocity_m_s": stat(&earth_v, 1.0),
                "sun_geocentric_m": stat(&sun_p, 1.0), "moon_geocentric_m": stat(&moon_p, 1.0),
            }),
        );
    }
    lab.de = best.0;
    lab.check("Calc's Earth velocity - doppio's reading of the matched DE [m/s]", best.1, 1e-6);
    out.insert("file_tag".into(), json!(lab.s.ephemeris));
    out.insert("matched".into(), json!(lab.de));
    println!("    -> Calc's vectors are {} (file tag {})", lab.de, lab.s.ephemeris);
    Ok(Value::Object(out))
}

/// The coefficient row of `Solve/CalcInfo` that belongs to a station: its index, the rms of
/// doppio - Calc in the vertical displacement [m] and the rms of that displacement itself [m].
#[derive(Clone, Copy)]
struct OtlMatch {
    row: usize,
    misfit: f64,
    size: f64,
}

/// Calc's ocean-loading coefficients (`Solve/CalcInfo`) as BLQ records, one per session station.
/// db2vgosDB sorted the station list but left these arrays in Calc's site order, so every station
/// is paired with the coefficient row that reproduces its stored vertical displacement
/// (`Dis-OceanLoad`, first component). Returns the coefficients and the match, per station.
fn calc_blq(lab: &Lab) -> Result<(Vec<Blq>, Vec<OtlMatch>)> {
    let s = &lab.s;
    let f = s.file("Solve", "CalcInfo", None)?.ok_or_else(|| Error::Missing("Solve/CalcInfo".into()))?;
    let n = s.stations.len();
    let get = |name: &str, len: usize| -> Result<Vec<f64>> {
        let v = f.var(name)?.f64s()?;
        if v.len() == len { Ok(v) } else { Err(Error::parse("Solve/CalcInfo", format!("{name}: {} values", v.len()))) }
    };
    let (ua, up) = (get("OceanUpAmp", n * 11)?, get("OceanUpPhase", n * 11)?);
    let (ha, hp) = (get("OceanHorizontalAmp", n * 22)?, get("OceanHorizontalPhase", n * 22)?);
    let row = |v: &[f64], at: usize| -> [f64; 11] { v[at..at + 11].try_into().unwrap() };
    // layout as in a BLQ file: up, then horizontal 0 = west, 1 = south; phases are lags [rad]
    let rows: Vec<Blq> = (0..n)
        .map(|r| Blq {
            amp: [row(&ua, 11 * r), row(&ha, 22 * r), row(&ha, 22 * r + 11)],
            phase: [row(&up, 11 * r), row(&hp, 22 * r), row(&hp, 22 * r + 11)],
        })
        .collect();
    let models: Vec<OtlModel> = rows.iter().map(OtlModel::new).collect();
    let mut matched = Vec::new();
    for (i, st) in s.stations.iter().enumerate() {
        let file = s.station_file(i, "Dis-OceanLoad")?.ok_or_else(|| Error::Missing("Dis-OceanLoad".into()))?;
        let calc = file.var("Dis-OceanLoad")?.f64s()?;
        if calc.len() != 6 * st.scan.len() {
            return Err(Error::parse("Dis-OceanLoad", format!("{}: {} values", st.name, calc.len())));
        }
        let rms = |x: &mut dyn Iterator<Item = f64>| (x.map(|v| v * v).sum::<f64>() / st.scan.len() as f64).sqrt();
        let misfit = |m: &OtlModel| {
            rms(&mut st.scan.iter().enumerate().map(|(k, &sc)| m.displacement(lab.scan_tt[sc]).0[0] - calc[6 * k]))
        };
        let (r, worst) =
            models.iter().map(misfit).enumerate().min_by(|a, b| a.1.total_cmp(&b.1)).expect("at least one station");
        matched.push(OtlMatch { row: r, misfit: worst, size: rms(&mut calc.iter().step_by(6).copied()) });
    }
    Ok((matched.iter().map(|m| rows[m.row].clone()).collect(), matched))
}

/// Print and record one term (Calc's contribution, doppio's, the difference); returns the largest
/// absolute difference [ps].
fn term(terms: &mut Map<String, Value>, key: &str, label: &str, doppio: &[f64], calc: &[f64]) -> f64 {
    println!("   {label}");
    let diff = sub(doppio, calc);
    let v = json!({
        "calc": show("Calc", calc, PS, "ps"),
        "doppio": show("doppio", doppio, PS, "ps"),
        "doppio_minus_calc": show("doppio - Calc", &diff, PS, "ps"),
    });
    terms.insert(key.into(), v);
    max_abs(&diff) / PS
}

fn stage_b(lab: &mut Lab) -> Result<Value> {
    let mut out = Map::new();
    println!("  stage B");
    out.insert("ephemeris_vectors".into(), ephemeris_check(lab)?);
    let mut checks = vec![];
    let lab_ref = &*lab;
    let (lab, s) = (lab_ref, &lab_ref.s);
    let a = stage_a(s, true);
    let theo = &s.theo;
    let n = s.obs.len();
    out.insert(
        "stage_a_residual_ps".into(),
        show("stage A: Calc theoretical - formula on stored quantities", &a.residual, PS, "ps"),
    );

    // ---- Earth orientation, quantity by quantity -------------------------------------------
    let base = lab.config();
    let table = lab.table(&base, true);
    let as_utc = lab.table(&base, false);
    let (mut dxys, mut shift, mut shift_utc, mut dm, mut ddm) = (vec![], vec![], vec![], vec![], vec![]);
    for (i, &tt) in lab.scan_tt.iter().enumerate() {
        let (xys, _) = cip(lab.nutation.1, tt);
        dxys.extend((0..3).map(|j| xys[j] - s.scans.nut_xys[i][j]));
        let calc = [s.scans.ut1_minus_tai[i], s.scans.polar_motion[i][0], s.scans.polar_motion[i][1]];
        let minus = |e: Eop| [calc[0] - e.ut1_tai, calc[1] - e.xp, calc[2] - e.yp];
        shift.push(minus(table.daily(tt)?));
        shift_utc.push(minus(as_utc.daily(tt)?));
        let r = table.rotation(tt)?;
        for (j, k) in (0..3).flat_map(|j| (0..3).map(move |k| (j, k))) {
            dm.push(r.m.0[j][k] - s.scans.rot[i].m.0[j][k]);
            ddm.push(r.dm.0[j][k] - s.scans.rot[i].dm.0[j][k]);
        }
    }
    let col = |v: &[[f64; 3]], j: usize| v.iter().map(|c| c[j]).collect::<Vec<f64>>();
    println!("   Calc's per-scan a-priori EOP - doppio's interpolation of Calc's daily table");
    out.insert(
        "earth_orientation".into(),
        json!({
            "nutation_model": format!("{:?}", lab.nutation.1),
            "cip_xys_minus_calc_uas": show("doppio X, Y, s - Calc's stored", &dxys, UAS, "uas"),
            "calc_apriori_minus_doppio_interpolation": {
                "table_read_at_tt_as_calc_does": {
                    "ut1_us": show("UT1, table read with TT as argument (Calc's way)", &col(&shift, 0), 1e-6, "us"),
                    "xp_uas": show("xp, same", &col(&shift, 1), UAS, "uas"),
                    "yp_uas": show("yp, same", &col(&shift, 2), UAS, "uas"),
                },
                "table_read_at_utc": {
                    "ut1_us": show("UT1, table read as 0h UTC (what the values are)", &col(&shift_utc, 0), 1e-6, "us"),
                    "xp_uas": show("xp, same", &col(&shift_utc, 1), UAS, "uas"),
                    "yp_uas": show("yp, same", &col(&shift_utc, 2), UAS, "uas"),
                },
            },
            "matrix_minus_calc_1e-12": show("doppio rotation matrix elements - Calc's", &dm, 1e-12, "1e-12"),
            "matrix_rate_minus_calc_1e-16_per_s": show("doppio rotation-rate elements - Calc's", &ddm, 1e-16, "1e-16/s"),
        }),
    );

    // ---- the ladder --------------------------------------------------------------------------
    let stations = lab.calc_stations();
    let calc_rot = Arc::new(CalcRotation {
        tt: lab.scan_tt.clone(),
        rot: s.scans.rot.clone(),
        ddm: s.scans.rot_ddm.clone(),
        pm: s.scans.polar_motion.clone(),
    });
    let scan_eop = Arc::new(TableEarth { tt: lab.scan_tt.clone(), shift, ..lab.table(&base, true) });
    // `f` applied to the stage-B configuration with DE440
    let with = |f: &dyn Fn(&mut Config)| {
        let mut c = base.clone();
        c.ephemeris.planets = "de440s".into();
        f(&mut c);
        c
    };
    let table_run = |c: Config, stations: &[Station]| -> Result<Vec<Delay>> {
        lab.run(c.clone(), Arc::new(lab.table(&c, true)), stations)
    };
    let r0 = lab.run(base.clone(), calc_rot, &stations)?;
    let r1 = lab.run(base.clone(), scan_eop, &stations)?;
    let r2 = table_run(base.clone(), &stations)?;
    let r3 = table_run(with(&|_| {}), &stations)?;
    let r3_utc = lab.run(with(&|_| {}), Arc::new(lab.table(&base, false)), &stations)?;
    // what Calc's theoretical contains besides eq. 11.9: its own eq. 11.10 term, tides, axis offsets
    let rest: Vec<f64> =
        (0..n).map(|i| a.atm1[i] + theo.earth_tide.value[i] + theo.pole_tide.value[i] + a.axis[i]).collect();
    let target = sub(&theo.delay, &rest);
    let (g0, g1, g2, g3) = (geometric(&r0), geometric(&r1), geometric(&r2), geometric(&r3));
    println!("   ladder: Calc theoretical - (pipeline eq. 11.9 + Calc's eq. 11.10 term, tides and axis offsets)");
    let rung0 = sub(&target, &g0);
    checks.push((
        "ladder rung 0, Calc's matrices and ephemeris through the pipeline: max [ps]",
        max_abs(&rung0) / PS,
        0.25,
    ));
    let ladder = json!({
        "0_calc_rotation_calc_ephemeris": show(&format!("0: Calc's rotation matrices, {}", lab.de), &rung0, PS, "ps"),
        "1_doppio_matrix_calc_scan_eop": show("1: + doppio rotation matrix from Calc's per-scan EOP", &sub(&target, &g1), PS, "ps"),
        "2_doppio_eop_interpolation": show("2: + doppio interpolation of Calc's daily EOP table", &sub(&target, &g2), PS, "ps"),
        "3_de440": show("3: + DE440", &sub(&target, &g3), PS, "ps"),
        "increments": {
            "rotation_matrix": show("   increment 0->1 (rotation matrix)", &sub(&g1, &g0), PS, "ps"),
            "eop_interpolation": show("   increment 1->2 (EOP interpolation)", &sub(&g2, &g1), PS, "ps"),
            "ephemeris": show(&format!("   increment 2->3 (DE440 - {})", lab.de), &sub(&g3, &g2), PS, "ps"),
        },
        "calc_time_tag_of_the_eop_table": show("   table read as 0h UTC - read the way Calc does", &sub(&geometric(&r3_utc), &g3), PS, "ps"),
    });
    out.insert("ladder_ps".into(), ladder);
    // the wrapper used above against the pipeline's own EOP path (the table as an injected series)
    let builder = Context::builder(with(&|c| c.media.troposphere = TroposphereModel::Off)).eop(lab.eop.clone());
    let own = stations.iter().fold(builder, |b, st| b.station(st.clone())).build(lab.t0, lab.t1)?;
    checks.push((
        "TableEarth wrapper - the pipeline's own EOP path: max [ps]",
        max_abs(&sub(&geometric(&lab.delays(&own, &|i| lab.calc_source(i))?), &geometric(&r3_utc))) / PS,
        1e-6,
    ));

    // ---- term by term ------------------------------------------------------------------------
    println!("   terms: doppio (pipeline, term switched on - off) and Calc's stored contribution");
    let mut terms = Map::new();
    let switched = |f: &dyn Fn(&mut Config), stations: &[Station]| -> Result<Vec<f64>> {
        Ok(sub(&geometric(&table_run(with(f), stations)?), &g3))
    };
    let grav =
        |r: &[Delay]| r.iter().map(|d| far_field(d).gravitational.iter().map(|g| g.1).sum()).collect::<Vec<f64>>();
    term(
        &mut terms,
        "gravitational_calc_ephemeris",
        &format!("gravitational delay ({})", lab.de),
        &grav(&r2),
        &theo.bend.value,
    );
    let worst = term(&mut terms, "gravitational_de440", "gravitational delay (DE440)", &grav(&r3), &theo.bend.value);
    checks.push(("gravitational delay, doppio (DE440) - Cal-Bend: max [ps]", worst, 0.01));
    let solid = switched(&|c| c.stations.solid_tide = true, &stations)?;
    let worst = term(&mut terms, "solid_tide", "solid Earth tide", &solid, &theo.earth_tide.value);
    checks.push(("solid tide, doppio - Cal-EarthTide: max [ps]", worst, 1.0));
    let pole = switched(&|c| c.stations.pole_tide = true, &stations)?;
    term(&mut terms, "pole_tide", "pole tide (doppio: IERS 2018 secular pole)", &pole, &theo.pole_tide.value);
    let axis: Vec<f64> = r3.iter().map(|d| d.axis_offset).collect();
    term(
        &mut terms,
        "axis_offset_calc_offsets",
        "axis offset (Calc's offsets, doppio's formula and directions)",
        &axis,
        &a.axis,
    );
    let atm: Vec<f64> = r3.iter().map(|d| d.atmosphere_coupling).collect();
    let worst = term(
        &mut terms,
        "atmosphere_coupling",
        "eq. 11.10 term (doppio: own troposphere; Calc: NMF slant delays)",
        &atm,
        &a.atm1,
    );
    checks.push(("eq. 11.10 term, doppio - Calc: max [ps]", worst, 0.02));

    // ocean loading: Calc's own coefficients (like for like), then doppio's bundled TPXO7.2
    let (blq, matched) = calc_blq(lab)?;
    let mut otl_stations = stations.clone();
    for (st, b) in otl_stations.iter_mut().zip(&blq) {
        st.ocean_loading = Some(b.clone());
    }
    if let Some(calc) = &theo.ocean_load {
        let d = switched(&|c| c.stations.ocean_loading = true, &otl_stations)?;
        let worst = term(
            &mut terms,
            "ocean_loading_calc_coefficients",
            "ocean loading (Calc's coefficients, doppio's HARDISP)",
            &d,
            &calc.value,
        );
        if s.calc_version >= 11.0 {
            checks.push(("ocean loading on Calc 11's coefficients, doppio - Cal-OceanLoad: max [ps]", worst, 0.05));
        }
        let catalogue = doppio::station_catalogue(&Config::default())?;
        let mut tpxo = stations.clone();
        let have = tpxo.iter_mut().all(|st| {
            st.ocean_loading = catalogue.get(&st.name).ok().and_then(|c| c.ocean_loading.clone());
            st.ocean_loading.is_some()
        });
        if have {
            let d = switched(&|c| c.stations.ocean_loading = true, &tpxo)?;
            term(
                &mut terms,
                "ocean_loading_tpxo72",
                "ocean loading (doppio's bundled TPXO7.2 coefficients)",
                &d,
                &calc.value,
            );
        } else {
            println!("   ocean loading (TPXO7.2): a station has no bundled coefficients, skipped");
        }
    }
    if let (Some(new), Some(old)) = (&theo.ocean_load, &theo.ocean_load_old) {
        // Calc 11 also stores the term in its Calc 10 form (the file calls it a correction to add,
        // but it has the size of the term itself): Calc's own measure of what HARDISP changed
        println!("   Calc 11's ocean loading (HARDISP) - its Calc 10 form (Cal-OceanLoadOld)");
        terms.insert(
            "calc11_ocean_loading_minus_its_calc10_form".into(),
            json!({ "calc10_form": show("Cal-OceanLoadOld", &old.value, PS, "ps"), "difference": show("Cal-OceanLoad - Cal-OceanLoadOld", &sub(&new.value, &old.value), PS, "ps") }),
        );
    }
    // sub-daily EOP
    if let (Some(w), Some(u)) = (&theo.hf_wobble, &theo.hf_ut1) {
        let calc = add(&w.value, &u.value);
        let d = switched(&|c| c.eop.ocean_tides = OceanTides::Iers2010, &stations)?;
        term(
            &mut terms,
            "subdaily_eop_iers2010",
            "sub-daily ocean-tide EOP (doppio: IERS 2010; Calc: Cal-HiFreqERP)",
            &d,
            &calc,
        );
        let ds = switched(&|c| c.eop.ocean_tides = OceanTides::DesaiSibois2016, &stations)?;
        term(
            &mut terms,
            "subdaily_eop_desai_sibois",
            "sub-daily ocean-tide EOP (doppio default: Desai & Sibois 2016)",
            &ds,
            &calc,
        );
    }
    if let Some(w) = &theo.libration_wobble {
        let both = theo.libration_ut1.as_ref().map(|u| add(&w.value, &u.value));
        let d = switched(&|c| c.eop.libration = true, &stations)?;
        match &both {
            Some(calc) => {
                let worst = term(&mut terms, "libration", "libration (polar motion + UT1)", &d, calc);
                checks.push(("libration, doppio - Calc 11: max [ps]", worst, 0.01));
            }
            None => {
                term(
                    &mut terms,
                    "libration",
                    "libration (doppio: polar motion + UT1; Calc 10: polar motion only)",
                    &d,
                    &w.value,
                );
                let d = switched(&|c| (c.eop.libration, c.eop.legacy_no_ut1_libration) = (true, true), &stations)?;
                let worst =
                    term(&mut terms, "libration_pm_only", "libration, polar motion only on both sides", &d, &w.value);
                checks.push(("libration in polar motion, doppio - Calc 10: max [ps]", worst, 0.05));
            }
        }
    }
    if let Some(optl) = &theo.ocean_pole_tide_load {
        println!("   ocean pole tide loading: not modelled by doppio");
        terms.insert(
            "ocean_pole_tide_loading_not_in_doppio".into(),
            json!({ "calc": show("Calc", &optl.value, PS, "ps") }),
        );
    }

    // ---- explanations ------------------------------------------------------------------------
    // per observation: scan, TT, source vector, Calc's matrix, the two stations
    let geometry = |i: usize| {
        let scan = s.obs_scan[i];
        (scan, lab.scan_tt[scan], s.sources[s.obs.src[i]].unit(), s.scans.rot[scan].m, [s.obs.sta1[i], s.obs.sta2[i]])
    };
    // pole tide: the same doppio formula with other reference poles, straight from the displacement
    println!("   pole tide with other reference poles (doppio's formula) - Cal-PoleTide");
    let years = |tt: Epoch<Tt>| tt.centuries() * 100.0;
    let iers2003 = |tt: Epoch<Tt>| ((54.0 + 0.83 * years(tt)) * MAS, (357.0 + 3.95 * years(tt)) * MAS);
    type Pole<'a> = &'a dyn Fn(Epoch<Tt>) -> (f64, f64);
    // (name, reference pole, radial coefficient [mm/arcsec]: 33 in IERS 2010, 32 in IERS 2003)
    let poles: [(&str, Pole, f64); 5] = [
        ("iers2018_secular_pole", &secular_pole, 33.0),
        ("iers2010_mean_pole", &mean_pole_2010, 33.0),
        ("iers2003_mean_pole", &iers2003, 33.0),
        ("iers2003_mean_pole_and_32mm_radial_coefficient", &iers2003, 32.0),
        ("no_reference_pole", &|_| (0.0, 0.0), 33.0),
    ];
    let mut pole_variants = Map::new();
    let mut best_pole = f64::INFINITY;
    for (name, reference, radial) in poles {
        let d: Vec<f64> = (0..n)
            .map(|i| {
                let (scan, tt, k, m, sta) = geometry(i);
                let ((xs, ys), (xr, yr)) = (secular_pole(tt), reference(tt));
                let [xp, yp] = s.scans.polar_motion[scan];
                // pole_tide() subtracts the secular pole: shift the pole so that it subtracts `reference`
                let at = |j: usize| {
                    let r = s.stations[j].xyz;
                    let d = pole_tide(r, xp - xr + xs, yp - yr + ys, tt);
                    d - r.unit() * (r.unit().dot(d) * (1.0 - radial / 33.0))
                };
                displacement_delay(k, m, at(sta[0]), at(sta[1]))
            })
            .collect();
        let diff = sub(&d, &theo.pole_tide.value);
        best_pole = best_pole.min(max_abs(&diff) / PS);
        pole_variants.insert(name.into(), show(name, &diff, PS, "ps"));
    }
    checks.push(("pole tide with Calc's reference pole, doppio's formula - Cal-PoleTide: max [ps]", best_pole, 0.1));
    terms.insert("pole_tide_reference_pole_minus_calc".into(), Value::Object(pole_variants));

    // solid tide: the IERS routine that doppio ports has 31 diurnal step-2 terms, the table of the
    // Conventions 11. doppio without the other terms, straight from their displacement
    println!("   solid tide without the step-2 diurnal terms beyond the table of the Conventions - Cal-EarthTide");
    let beyond: Vec<f64> = (0..n)
        .map(|i| {
            let (_, tt, k, m, sta) = geometry(i);
            let at = |j: usize| step2_beyond_table(s.stations[j].xyz, tt);
            displacement_delay(k, m, at(sta[0]), at(sta[1]))
        })
        .collect();
    terms.insert(
        "solid_tide_without_step2_terms_beyond_the_table".into(),
        json!({
            "the_terms": show("the 18 terms themselves", &beyond, PS, "ps"),
            "doppio_minus_calc": show("doppio without them - Calc", &sub(&sub(&solid, &beyond), &theo.earth_tide.value), PS, "ps"),
        }),
    );

    // sub-daily ocean tides: the time argument. doppio's orthoweight routine (first order, straight
    // from the rotation matrix) read on UT1, and read TT - UTC late, as Calc reads its EOP table
    if let (Some(w), Some(u)) = (&theo.hf_wobble, &theo.hf_ut1) {
        println!("   sub-daily ocean-tide EOP (IERS 2010 orthoweights) by its time argument - Cal-HiFreqERP");
        let calc = add(&w.value, &u.value);
        let at = |late: bool| -> Result<Vec<f64>> {
            (0..n)
                .map(|i| {
                    let (_, tt, k, _, sta) = geometry(i);
                    let o = table.orientation(tt)?;
                    let sd = ortho_tides(o.ut1.mjd() + if late { tt_minus_utc(tt) / DAY } else { 0.0 });
                    let mut p = o;
                    (p.ut1, p.xp, p.yp) = (p.ut1 + sd.dut1, p.xp + sd.dxp, p.yp + sd.dyp);
                    let b = s.stations[sta[1]].xyz - s.stations[sta[0]].xyz;
                    Ok(-k.dot((rotation_from(lab.nutation.1, &p).m - rotation_from(lab.nutation.1, &o).m) * b) / C)
                })
                .collect()
        };
        terms.insert(
            "subdaily_eop_iers2010_time_argument_minus_calc".into(),
            json!({
                "ut1": show("read on UT1 (doppio)", &sub(&at(false)?, &calc), PS, "ps"),
                "tt_minus_utc_late": show("read TT - UTC late", &sub(&at(true)?, &calc), PS, "ps"),
            }),
        );
    }
    out.insert("terms_ps".into(), Value::Object(terms));

    // ---- stations: directions, axis offsets, ocean-loading displacement, mapping functions ------
    println!("   per station");
    let mut per_station = Map::new();
    for (sta, st) in s.stations.iter().enumerate() {
        let mut seen = vec![false; st.scan.len()];
        let (mut daz, mut del, mut dax, mut ratio) = (vec![], vec![], vec![], vec![]);
        let (mut dmh, mut dmw, mut dzhd) = (vec![], vec![], vec![]);
        let mut low = (f64::INFINITY, 0.0, 0.0);
        for (i, d) in r3.iter().enumerate() {
            for which in 0..2 {
                let (j, row) = s.station_row(i, which);
                if j != sta || std::mem::replace(&mut seen[row], true) {
                    continue;
                }
                let t = if which == 0 { &d.station1 } else { &d.station2 };
                let (az, el) = (st.az.value[row], st.el.value[row]);
                daz.push((t.az - az).sin() * el.cos());
                del.push(t.el - el);
                let calc_axis = st.axis_delay.value[row];
                dax.push(t.axis_offset.unwrap_or(0.0) - calc_axis);
                if calc_axis != 0.0 {
                    ratio.push(t.axis_offset.unwrap_or(0.0) / calc_axis - 1.0);
                }
                // mapping functions at Calc's direction: VMF3 (or GPT3) against Calc's NMF
                let tr = lab.tropo(sta, s.obs.epoch[i], az, el)?;
                let (mh, mw) = (tr.delay.hydrostatic * C / tr.zenith.zhd, tr.delay.wet * C / tr.zenith.zwd);
                dmh.push((mh - st.nmf_dry.value[row]) * tr.zenith.zhd / C);
                dmw.push((mw - st.nmf_wet.value[row]) * tr.zenith.zwd / C);
                dzhd.push(tr.zenith.zhd - st.trop_dry.value[row] * C / st.nmf_dry.value[row]);
                if el < low.0 {
                    low = (el, dmh[dmh.len() - 1], dmw[dmw.len() - 1]);
                }
            }
        }
        println!("    {} ({} scans, lowest elevation {:.1} deg)", st.name, daz.len(), low.0.to_degrees());
        let OtlMatch { row, misfit: otl_rms, size: otl_size } = matched[sta];
        println!(
            "      ocean loading, vertical: doppio HARDISP on Calc's coefficients (row {row}) - Calc: rms {:.4} mm of {:.3} mm",
            otl_rms * 1e3,
            otl_size * 1e3
        );
        let mut v = json!({
            "scans": daz.len(),
            "azimuth_cos_el_minus_calc_arcsec": show("  azimuth * cos(el): doppio - Calc", &daz, ARCSEC, "arcsec"),
            "elevation_minus_calc_arcsec": show("  elevation: doppio - Calc", &del, ARCSEC, "arcsec"),
            "axis_offset_minus_calc_ps": show("  axis offset: doppio - Calc", &dax, PS, "ps"),
            "hydrostatic_mapping_minus_nmf_ps": show("  hydrostatic mapping (doppio - NMF) x zenith delay", &dmh, PS, "ps"),
            "wet_mapping_minus_nmf_ps": show("  wet mapping (doppio - NMF) x zenith delay", &dmw, PS, "ps"),
            "zenith_hydrostatic_minus_calc_mm": show("  zenith hydrostatic delay: doppio - Calc", &dzhd, 1e-3, "mm"),
            "lowest_elevation_deg": round(low.0.to_degrees()),
            "mapping_at_lowest_elevation_ps": { "hydrostatic": round(low.1 / PS), "wet": round(low.2 / PS) },
            "ocean_loading_vertical": {
                "calc_coefficient_row": row, "doppio_minus_calc_rms_mm": round(otl_rms * 1e3), "calc_rms_mm": round(otl_size * 1e3),
            },
            "troposphere_source": if lab.vmf.is_some() { "VMF3 site product (GPT3 for stations it lacks)" } else { "GPT3" },
        });
        if !ratio.is_empty() {
            v["axis_offset_doppio_over_calc_minus_1_ppm"] =
                show("  axis offset: doppio / Calc - 1", &ratio, 1e-6, "ppm");
        }
        checks.push(("elevation, doppio - Calc: max [arcsec]", max_abs(&del) / ARCSEC, 0.01));
        per_station.insert(st.name.clone(), v);
    }
    out.insert("stations".into(), Value::Object(per_station));

    // ---- total -------------------------------------------------------------------------------
    println!("   total");
    let full = table_run(with(&|c| (c.stations.solid_tide, c.stations.pole_tide) = (true, true)), &stations)?;
    let total: Vec<f64> = full.iter().map(|d| d.geometric + d.atmosphere_coupling + d.axis_offset).collect();
    let residual = sub(&theo.delay, &total);
    // the same number assembled from the ladder and the term differences
    let assembled: Vec<f64> = (0..n)
        .map(|i| {
            target[i]
                - g3[i]
                - (solid[i] - theo.earth_tide.value[i])
                - (pole[i] - theo.pole_tide.value[i])
                - (axis[i] - a.axis[i])
                - (atm[i] - a.atm1[i])
        })
        .collect();
    let closure = sub(&residual, &assembled);
    checks.push(("closure of the stage-B total against ladder and terms: max [ps]", max_abs(&closure) / PS, 0.01));
    out.insert(
        "total_ps".into(),
        json!({
            "calc_theoretical_minus_doppio": show("Calc theoretical - doppio (Calc coordinates and EOP table)", &residual, PS, "ps"),
            "closure_against_ladder_and_terms": show("  closure: that residual - (ladder 3 - term differences)", &closure, PS, "ps"),
        }),
    );
    for (what, value, bound) in checks {
        record_check(&mut out, what, value, bound);
    }
    for (what, value, bound) in &lab.checks {
        record_check(&mut out, what, *value, *bound);
    }
    Ok(Value::Object(out))
}

/// Checks are collected in the stage's JSON under `checks` and verified in `main`.
fn record_check(out: &mut Map<String, Value>, what: &str, value: f64, bound: f64) {
    let list = out.entry("checks").or_insert_with(|| json!([]));
    list.as_array_mut()
        .expect("an array")
        .push(json!({ "what": what, "value": round(value), "bound": bound, "ok": value <= bound }));
}

// ---------------------------------------------------------------------------------------------
// stage C

/// One observation of a fit: observed minus computed and the partials of the nuisance parameters.
#[derive(Clone, Copy)]
struct Row {
    /// Seconds since the session start.
    t: f64,
    sta: [usize; 2],
    /// Observed minus computed [s] and its formal error [s].
    y: f64,
    sigma: f64,
    /// Wet mapping function at station 1, 2.
    wet: [f64; 2],
    /// Gradient mapping function times (cos az, sin az) at station 1, 2.
    grad: [[f64; 2]; 2],
    /// d(delay)/d(UT1).
    ut1: f64,
    /// `M^T k / c` [s/m]: d(delay)/d(ITRS position) is `+pos` for station 1, `-pos` for station 2.
    pos: Vec3,
}

/// A parameterisation. `clock` / `zwd`: spacing [s] of piecewise-linear knots; `None` = a
/// quadratic polynomial (clock) or one constant (zenith wet delay) per station.
#[derive(Clone, Copy)]
struct Setup {
    label: &'static str,
    clock: Option<f64>,
    zwd: Option<f64>,
    gradients: bool,
    ut1: bool,
    positions: bool,
}

struct Fitted {
    n: usize,
    parameters: usize,
    /// Weighted rms of the post-fit residuals with the final weights [s], and the plain rms [s].
    wrms: f64,
    rms: f64,
    /// Reduced chi-square with the formal errors alone.
    chi2_formal: f64,
    /// Noise added in quadrature to every observation to make the reduced chi-square 1 [s].
    added_noise: f64,
    /// UT1 adjustment and its formal error [s].
    ut1: Option<(f64, f64)>,
    /// Mean zenith wet delay adjustment per station [s].
    zwd: Vec<Option<f64>>,
    /// Position adjustment per station [m, ITRS].
    pos: Vec<Option<Vec3>>,
}

/// Indices and weights of the basis functions at `t`: hat functions on knots every `dt`, or
/// (without `dt`) the first `poly` powers of `t / span`.
fn basis(t: f64, dt: Option<f64>, span: f64, poly: usize) -> [(usize, f64); 3] {
    match dt {
        Some(dt) => {
            let j = (t / dt).floor().min((span / dt).ceil() - 1.0).max(0.0);
            let f = t / dt - j;
            [(j as usize, 1.0 - f), (j as usize + 1, f), (0, 0.0)]
        }
        None => {
            let x = t / span;
            [(0, 1.0), (1, x), (2, x * x)].map(|(j, w)| if j < poly { (j, w) } else { (0, 0.0) })
        }
    }
}

/// Weighted least squares of the nuisance parameters, with Solve-like reweighting: one noise term
/// is added in quadrature to all formal errors until the reduced chi-square is 1.
// ponytail: dense normal equations through `lsq::solve`, re-accumulated for each of the trial
// noise levels (seconds for a 24-hour session); a sparse design would make it instant.
fn fit(rows: &[Row], nsta: usize, reference: usize, span: f64, setup: &Setup) -> Result<Fitted> {
    let used: Vec<bool> = (0..nsta).map(|s| rows.iter().any(|r| r.sta.contains(&s))).collect();
    let knots = |dt: Option<f64>, poly: usize| dt.map_or(poly, |dt| (span / dt).ceil() as usize + 1);
    let (nc, nz) = (knots(setup.clock, 3), knots(setup.zwd, 1));
    let mut n = 0;
    let mut block = |on: bool, len: usize| {
        on.then(|| {
            n += len;
            n - len
        })
    };
    let clock: Vec<Option<usize>> = (0..nsta).map(|s| block(used[s] && s != reference, nc)).collect();
    let zwd: Vec<Option<usize>> = (0..nsta).map(|s| block(used[s], nz)).collect();
    let grad: Vec<Option<usize>> = (0..nsta).map(|s| block(used[s] && setup.gradients, 2)).collect();
    let ut1 = block(setup.ut1, 1);
    let pos: Vec<Option<usize>> = (0..nsta).map(|s| block(used[s] && s != reference && setup.positions, 3)).collect();
    let m = rows.len();
    if m <= n {
        return Err(Error::Other(format!("{m} observations for {n} parameters")));
    }

    let (mut a, mut y, mut constraint_sigma) = (Vec::with_capacity((m + n) * n), Vec::new(), Vec::new());
    for r in rows {
        let mut row = vec![0.0; n];
        for (w, sign) in [(0, -1.0), (1, 1.0)] {
            let s = r.sta[w];
            if let Some(at) = clock[s] {
                basis(r.t, setup.clock, span, 3).iter().for_each(|&(j, b)| row[at + j] += sign * b);
            }
            if let Some(at) = zwd[s] {
                basis(r.t, setup.zwd, span, 1).iter().for_each(|&(j, b)| row[at + j] += sign * r.wet[w] * b);
            }
            if let Some(at) = grad[s] {
                (row[at], row[at + 1]) = (row[at] + sign * r.grad[w][0], row[at + 1] + sign * r.grad[w][1]);
            }
            if let Some(at) = pos[s] {
                r.pos.to_array().iter().enumerate().for_each(|(j, p)| row[at + j] -= sign * p);
            }
        }
        if let Some(at) = ut1 {
            row[at] = r.ut1;
        }
        a.extend(row);
        y.push(r.y);
    }
    // constraints as pseudo-observations of zero
    let mut constrain = |cols: &[(usize, f64)], sigma: f64| {
        let mut row = vec![0.0; n];
        cols.iter().for_each(|&(j, v)| row[j] = v);
        a.extend(row);
        y.push(0.0);
        constraint_sigma.push(sigma);
    };
    if let Some(dt) = setup.clock {
        for at in clock.iter().flatten() {
            (1..nc - 1).for_each(|j| {
                constrain(&[(at + j - 1, 1.0), (at + j, -2.0), (at + j + 1, 1.0)], CLOCK_RATE_SIGMA * dt)
            });
        }
    }
    if let Some(dt) = setup.zwd {
        for at in zwd.iter().flatten() {
            (0..nz - 1).for_each(|j| constrain(&[(at + j, -1.0), (at + j + 1, 1.0)], ZWD_RATE_SIGMA * dt));
        }
    }
    for &at in grad.iter().flatten() {
        constrain(&[(at, 1.0)], GRADIENT_SIGMA);
        constrain(&[(at + 1, 1.0)], GRADIENT_SIGMA);
    }

    let solve = |added: f64| -> Result<(lsq::Fit, Vec<f64>, f64)> {
        let sigma: Vec<f64> =
            rows.iter().map(|r| r.sigma.hypot(added)).chain(constraint_sigma.iter().copied()).collect();
        let f = lsq::solve(&a, &y, &sigma, n)?;
        let chi2: f64 = f.residuals[..m].iter().zip(&sigma).map(|(r, s)| (r / s) * (r / s)).sum();
        Ok((f, sigma, chi2 / (m - n) as f64))
    };
    let (mut f, mut sigma, chi2_formal) = solve(0.0)?;
    let mut added_noise = 0.0;
    if chi2_formal > 1.0 {
        let (mut lo, mut hi) = (0.0, 1.024e-9);
        for _ in 0..10 {
            let mid = 0.5 * (lo + hi);
            if solve(mid)?.2 > 1.0 { lo = mid } else { hi = mid }
        }
        added_noise = hi;
        (f, sigma, _) = solve(hi)?;
    }
    let res = &f.residuals[..m];
    let weight: f64 = sigma[..m].iter().map(|s| 1.0 / (s * s)).sum();
    let wrms = (res.iter().zip(&sigma).map(|(r, s)| (r / s) * (r / s)).sum::<f64>() / weight).sqrt();
    let rms = (res.iter().map(|r| r * r).sum::<f64>() / m as f64).sqrt();
    Ok(Fitted {
        n: m,
        parameters: n,
        wrms,
        rms,
        chi2_formal,
        added_noise,
        ut1: ut1.map(|at| (f.x[at], f.sigma(at))),
        zwd: zwd.iter().map(|at| at.map(|at| f.x[at..at + nz].iter().sum::<f64>() / nz as f64)).collect(),
        pos: pos.iter().map(|at| at.map(|at| Vec3::new(f.x[at], f.x[at + 1], f.x[at + 2]))).collect(),
    })
}

fn fitted_json(f: &Fitted, names: &[String]) -> Value {
    let zwd: Map<String, Value> =
        names.iter().zip(&f.zwd).filter_map(|(n, z)| z.map(|z| (n.clone(), json!(round(z * C * 1e3))))).collect();
    let mut v = json!({
        "observations": f.n, "parameters": f.parameters,
        "wrms_ps": round(f.wrms / PS), "rms_ps": round(f.rms / PS),
        "reduced_chi2_with_formal_errors": round(f.chi2_formal), "added_noise_ps": round(f.added_noise / PS),
        "mean_zenith_wet_adjustment_mm": zwd,
    });
    if let Some((x, sigma)) = f.ut1 {
        v["ut1_adjustment_us"] = json!({ "value": round(x / 1e-6), "sigma": round(sigma / 1e-6) });
    }
    let moved: Map<String, Value> =
        names.iter().zip(&f.pos).filter_map(|(n, p)| p.map(|p| (n.clone(), json!(round(p.norm() * 1e3))))).collect();
    if !moved.is_empty() {
        v["position_adjustment_mm"] = Value::Object(moved);
    }
    v
}

/// Chen & Herring gradient mapping function times (cos az, sin az).
fn gradient(az: f64, el: f64) -> [f64; 2] {
    let mg = 1.0 / (el.sin() * el.tan() + 0.0032);
    [mg * az.cos(), mg * az.sin()]
}

/// One set of pipeline delays with what the partials of a fit need of its context.
struct Pipeline {
    ctx: Context,
    observers: Vec<Observer>,
    /// Source unit vectors, per session source.
    k: Vec<Vec3>,
    delays: Vec<Delay>,
}

impl Pipeline {
    fn new(lab: &Lab, ctx: Context, k: Vec<Vec3>) -> Result<Pipeline> {
        let observers = lab.s.obs.stations.iter().map(|name| ctx.observer(name)).collect::<Result<Vec<_>>>()?;
        let delays = lab.delays(&ctx, &|i| Target::Source { name: lab.s.sources[i].name.clone(), k: k[i] })?;
        Ok(Pipeline { ctx, observers, k, delays })
    }

    /// Time tag and partials of observation `i` from doppio's own geometry (`y`, `sigma` unset).
    fn row(&self, lab: &Lab, i: usize) -> Result<Row> {
        let s = &lab.s;
        let (d, tt) = (&self.delays[i], s.obs.epoch[i].to_tt());
        let sta = [s.obs.sta1[i], s.obs.sta2[i]];
        let terms = [&d.station1, &d.station2];
        let mut wet = [0.0; 2];
        let mut vel = [Vec3::ZERO; 2];
        for w in 0..2 {
            let t = lab.tropo(sta[w], s.obs.epoch[i], terms[w].az, terms[w].el)?;
            wet[w] = t.delay.wet * C / t.zenith.zwd;
            vel[w] = self.observers[sta[w]].ground().gcrs_state(tt)?.vel;
        }
        let k = self.k[s.obs.src[i]];
        Ok(Row {
            t: s.obs.epoch[i].since(lab.t0),
            sta,
            y: 0.0,
            sigma: 0.0,
            wet,
            grad: [0, 1].map(|w| gradient(terms[w].az, terms[w].el)),
            ut1: -k.dot(vel[1] - vel[0]) / C,
            pos: self.ctx.earth_orientation().rotation(tt)?.m.transpose() * k / C,
        })
    }
}

/// Time tag and partials of observation `i` from Calc's stored geometry and NMF.
fn calc_row(lab: &Lab, i: usize) -> Row {
    let s = &lab.s;
    let sta = [s.obs.sta1[i], s.obs.sta2[i]];
    let (st, row) = (sta.map(|j| &s.stations[j]), [0, 1].map(|w| s.station_row(i, w).1));
    let (rot, k) = (s.scans.rot[s.obs_scan[i]], s.sources[s.obs.src[i]].unit());
    Row {
        t: s.obs.epoch[i].since(lab.t0),
        sta,
        y: 0.0,
        sigma: 0.0,
        wet: [0, 1].map(|w| st[w].nmf_wet.value[row[w]]),
        grad: [0, 1].map(|w| gradient(st[w].az.value[row[w]], st[w].el.value[row[w]])),
        ut1: -k.dot(rot.dm * (st[1].xyz - st[0].xyz)) / C,
        pos: rot.m.transpose() * k / C,
    }
}

/// One computed-delay model in the fits: its observed-minus-computed rows and its a priori.
struct Model<'a> {
    key: &'static str,
    label: &'static str,
    rows: Vec<Row>,
    /// A-priori UT1 - TAI at mid-session [s].
    ut1_tai: f64,
    /// A-priori ITRS positions of the session's stations [m].
    xyz: &'a [Vec3],
}

fn stage_c(lab: &Lab) -> Result<Value> {
    let s = &lab.s;
    let (theo, n, nsta, names) = (&s.theo, s.obs.len(), s.stations.len(), &s.obs.stations);
    let mut out = Map::new();

    // 1. fully independent: every default of doppio (ITRF2020, ICRF3, 20 C04, DE440, VMF3, TPXO7.2
    // ocean loading, Desai-Sibois sub-daily EOP, thermal and gravitational antenna deformation).
    // The ionosphere is off: the X-band delays carry their own dual-band calibration.
    let mut c = Config::default();
    c.data.offline = true;
    // The comparison below uses C04 directly. Extending its span with finals
    // would admit sessions that the reference series cannot evaluate.
    c.eop.series = doppio::config::EopSource::C04;
    c.media.ionosphere = IonosphereModel::Off;
    c.media.troposphere = lab.troposphere();
    let ctx = match lab.context(c.clone(), None, &[]) {
        Ok(ctx) => ctx,
        Err(e) => {
            println!("  stage C not run: {e}");
            // the report is committed: the store goes by its variable, not by a path of this machine
            let root = Store::open()?.root().display().to_string();
            return Ok(json!({ "not_run": e.to_string().replace(&root, "$DOPPIO_DATA") }));
        }
    };
    println!("  stage C");
    // ICRF3 by IVS name; a source it does not know by that name keeps Calc's coordinates
    let (mut unknown, mut shift_mas) = (vec![], vec![]);
    let k: Vec<Vec3> = s
        .sources
        .iter()
        .map(|src| match ctx.sources().get(&src.name) {
            Ok(c) => {
                shift_mas.push(c.direction().cross(src.unit()).norm() / MAS);
                c.direction()
            }
            Err(_) => {
                unknown.push(src.name.clone());
                src.unit()
            }
        })
        .collect();
    println!("    sources: {} of {} from ICRF3 (at Calc's coordinates: {unknown:?})", shift_mas.len(), k.len());
    let independent = Pipeline::new(lab, ctx, k)?;

    // 2. the same physics on Calc's a priori (coordinates, sources, daily EOP table without
    // celestial pole offsets, the session's nutation model): what differs from Calc is the model
    let (y, mo, d) = lab.t0.ymd();
    c.eop.nutation = lab.nutation.0;
    c.stations.overrides = s
        .stations
        .iter()
        .map(|st| StationOverride {
            name: st.name.clone(),
            position: st.xyz.into(),
            velocity: [0.0; 3],
            epoch: format!("{y:04}-{mo:02}-{d:02}"),
        })
        .collect();
    let on_calc = Pipeline::new(
        lab,
        lab.context(c.clone(), Some(Arc::new(lab.table(&c, true))), &[])?,
        s.sources.iter().map(|src| src.unit()).collect(),
    )?;

    // a priori: stations, EOP
    let mid = lab.t0.shift(0.5 * lab.t1.since(lab.t0));
    let apriori: Vec<Vec3> = independent
        .observers
        .iter()
        .map(|o| o.site().expect("a station").station().itrs_position(mid.to_tt()))
        .collect::<Result<_>>()?;
    let c04 = EopSeries::parse_c04(&read_text(&lab.store.cached(&c04(C04Series::C20))?)?)?.at(mid)?;
    let calc_eop = lab.table(&lab.config(), true).daily(mid.to_tt())?;
    let prov = independent.ctx.provenance();
    let offsets: Map<String, Value> =
        (0..nsta).map(|j| (names[j].clone(), json!(round((apriori[j] - s.stations[j].xyz).norm() * 1e3)))).collect();
    out.insert(
        "apriori".into(),
        json!({
            "station_position_itrf2020_minus_calc_mm": offsets,
            "source_position_icrf3_minus_calc_mas": stat(&shift_mas, 1.0),
            "sources_not_in_icrf3_by_name": unknown,
            "eop_c04_minus_calc_at_mid_session": {
                "ut1_us": round((c04.ut1_tai - calc_eop.ut1_tai) / 1e-6),
                "xp_uas": round((c04.xp - calc_eop.xp) / UAS), "yp_uas": round((c04.yp - calc_eop.yp) / UAS),
                "dx_uas": round(c04.dx / UAS), "dy_uas": round(c04.dy / UAS),
            },
            "stations_without_ocean_loading": prov.stations_without_ocean_loading,
            "stations_on_gpt3": prov.stations_on_gpt3,
        }),
    );

    // 3. Calc's computed delay as an analyst gets it: theoretical + the contributions Calc stores
    let mut calc: Vec<f64> = theo.delay.clone();
    let contributions = [
        &theo.ocean_load,
        &theo.hf_wobble,
        &theo.hf_ut1,
        &theo.libration_wobble,
        &theo.libration_ut1,
        &theo.ocean_pole_tide_load,
    ];
    for c in contributions.into_iter().flatten() {
        calc = add(&calc, &c.value);
    }
    let calc_dry = s.baseline(|st, row| st.trop_dry.value[row]);
    let total = |p: &Pipeline| p.delays.iter().map(|d| d.total).collect::<Vec<f64>>();
    let tropo = |p: &Pipeline| p.delays.iter().map(|d| d.troposphere).collect::<Vec<f64>>();
    println!("   computed delays before any fit");
    let no_tropo = |p: &Pipeline| sub(&sub(&total(p), &tropo(p)), &calc);
    out.insert(
        "computed_minus_calc_before_fit_ps".into(),
        json!({
            "independent_without_troposphere": show("doppio independent - Calc (theoretical + contributions), no troposphere", &no_tropo(&independent), PS, "ps"),
            "on_calc_apriori_without_troposphere": show("doppio on Calc's a priori - Calc, no troposphere", &no_tropo(&on_calc), PS, "ps"),
            "troposphere_apriori": show("doppio's a-priori troposphere - Calc's NMF hydrostatic", &sub(&tropo(&independent), &calc_dry), PS, "ps"),
        }),
    );

    // the models as rows of a fit
    let used: Vec<usize> = (0..n)
        .filter(|&i| s.obs.delay_flag[i] == 0 && s.obs.iono_flag[i] == 0 && s.obs.iono_delay[i].is_finite())
        .collect();
    if used.is_empty() {
        return Ok(json!({ "not_run": "no usable dual-band delay observations" }));
    }
    let cable: Vec<f64> = used
        .iter()
        .map(|&i| {
            let c = [0, 1].map(|w| Some(s.obs.cable[w][i]).filter(|c| c.is_finite()).unwrap_or(0.0));
            c[1] - c[0]
        })
        .collect();
    let partials = |p: Option<&Pipeline>| -> Result<Vec<Row>> {
        used.iter().map(|&i| p.map_or_else(|| Ok(calc_row(lab, i)), |p| p.row(lab, i))).collect()
    };
    let observed = |partials: Vec<Row>, computed: Vec<f64>| -> Vec<Row> {
        let fill = |(r, &i): (Row, &usize)| Row {
            y: s.obs.delay[i] - s.obs.iono_delay[i] - computed[i],
            sigma: s.obs.delay_sigma[i].hypot(s.obs.iono_delay_sigma[i]),
            ..r
        };
        partials.into_iter().zip(&used).map(fill).collect()
    };
    let with_cable = |rows: &[Row], sign: f64| -> Vec<Row> {
        rows.iter().zip(&cable).map(|(r, c)| Row { y: r.y - sign * c, ..*r }).collect()
    };
    let calc_xyz: Vec<Vec3> = s.stations.iter().map(|st| st.xyz).collect();
    let model = |key, label, rows, ut1_tai, xyz| Model { key, label, rows, ut1_tai, xyz };
    let models = [
        model(
            "doppio",
            "doppio, independent (ITRF2020, ICRF3, 20 C04, VMF3)",
            observed(partials(Some(&independent))?, total(&independent)),
            c04.ut1_tai,
            &apriori,
        ),
        model(
            "doppio_on_calc_apriori",
            "doppio on Calc's coordinates, sources and EOP table",
            observed(partials(Some(&on_calc))?, total(&on_calc)),
            calc_eop.ut1_tai,
            &calc_xyz,
        ),
        model(
            "calc",
            "Calc theoretical + contributions + NMF hydrostatic",
            observed(partials(None)?, add(&calc, &calc_dry)),
            calc_eop.ut1_tai,
            &calc_xyz,
        ),
        model(
            "calc_doppio_troposphere",
            "Calc theoretical + contributions + doppio's troposphere",
            observed(partials(Some(&on_calc))?, add(&calc, &tropo(&on_calc))),
            calc_eop.ut1_tai,
            &calc_xyz,
        ),
    ];

    let span = lab.t1.since(lab.t0);
    let count = |j: usize| used.iter().filter(|&&i| s.obs.sta1[i] == j || s.obs.sta2[i] == j).count();
    let reference = (0..nsta).max_by_key(|&j| (count(j), nsta - j)).expect("stations");
    let setup = |label, clock, zwd, gradients, ut1, positions| Setup { label, clock, zwd, gradients, ut1, positions };
    let hour = Some(3600.0);
    let setups: Vec<Setup> = if span < 3.0 * 3600.0 {
        vec![
            setup("quadratic clock, one zenith wet delay per station", None, None, false, false, false),
            setup("quadratic clock, one zenith wet delay per station, UT1", None, None, false, true, false),
        ]
    } else {
        vec![
            setup("quadratic clocks, one zenith wet delay per station", None, None, false, false, false),
            setup("hourly piecewise-linear clocks and zenith wet delays, gradients", hour, hour, true, false, false),
            setup("the same and station positions", hour, hour, true, false, true),
        ]
    };
    out.insert("reference_station".into(), json!(names[reference]));
    out.insert("observations_used".into(), json!(used.len()));

    // the fit on itself: delays simulated from known zenith delays (100 ps x station number) with
    // the session's own partials must be fitted exactly, by every parameterisation
    let truth = |j: usize| 1e-10 * (j + 1) as f64;
    let simulated: Vec<Row> = models[0]
        .rows
        .iter()
        .map(|r| Row { y: r.wet[1] * truth(r.sta[1]) - r.wet[0] * truth(r.sta[0]), sigma: PS, ..*r })
        .collect();
    for setup in &setups {
        let f = fit(&simulated, nsta, reference, span, setup)?;
        let worst = (0..nsta).filter_map(|j| Some((f.zwd[j]? - truth(j)).abs())).fold(f.rms, f64::max);
        record_check(&mut out, "fit of simulated zenith delays: rms and zenith delay errors [ps]", worst / PS, 1e-6);
    }

    // cable calibration: its sign is not documented in the files; the 24-hour session decides
    if span > 3.0 * 3600.0 {
        println!("   cable calibration (doppio independent; {})", setups[1].label);
        let mut v = Map::new();
        let signs = [
            ("not_applied", 0.0),
            ("observed_minus_cable2_minus_cable1", 1.0),
            ("observed_plus_cable2_minus_cable1", -1.0),
        ];
        for (name, sign) in signs {
            let f = fit(&with_cable(&models[0].rows, sign), nsta, reference, span, &setups[1])?;
            println!("    {name:40} WRMS {:7.2} ps, added noise {:6.2} ps", f.wrms / PS, f.added_noise / PS);
            v.insert(
                name.into(),
                json!({ "wrms_ps": round(f.wrms / PS), "added_noise_ps": round(f.added_noise / PS) }),
            );
        }
        out.insert("cable_calibration".into(), Value::Object(v));
    }

    let mut fits = Map::new();
    for setup in &setups {
        println!("   fit: {}", setup.label);
        let mut per_model = Map::new();
        let mut results = vec![];
        for Model { key, label, rows, .. } in &models {
            let f = fit(&with_cable(rows, CABLE_SIGN), nsta, reference, span, setup)?;
            println!(
                "    {label:56} WRMS {:7.2} ps  rms {:7.2} ps  added noise {:6.2} ps  chi2/dof (formal) {:8.2}  ({} obs, {} par){}",
                f.wrms / PS,
                f.rms / PS,
                f.added_noise / PS,
                f.chi2_formal,
                f.n,
                f.parameters,
                f.ut1.map_or(String::new(), |(x, e)| format!("  UT1 {:+.1} +- {:.1} us", x / 1e-6, e / 1e-6)),
            );
            per_model.insert((*key).into(), fitted_json(&f, names));
            results.push(f);
        }
        // UT1 and baseline lengths as each fit determines them (a priori + adjustment), against the Calc fit
        const CALC: usize = 2;
        if let Some((calc_ut1, _)) = results[CALC].ut1 {
            let mut v = Map::new();
            for (j, Model { key, ut1_tai, .. }) in models.iter().enumerate().filter(|(j, _)| *j != CALC) {
                let diff = (ut1_tai + results[j].ut1.expect("estimated").0) - (models[CALC].ut1_tai + calc_ut1);
                println!("    UT1 as estimated, {key} - Calc fit: {:+.2} us", diff / 1e-6);
                v.insert((*key).into(), json!(round(diff / 1e-6)));
            }
            per_model.insert("ut1_estimate_minus_calc_fit_us".into(), Value::Object(v));
        }
        if setup.positions {
            let length = |j: usize, sta: usize| -> Option<f64> {
                let xyz = models[j].xyz;
                Some((xyz[sta] + results[j].pos[sta]? - xyz[reference]).norm())
            };
            let mut v = Map::new();
            for (j, Model { key, xyz, .. }) in models.iter().enumerate().filter(|(j, _)| *j != CALC) {
                let mut lengths = Map::new();
                let mut diff = vec![];
                for sta in (0..nsta).filter(|&sta| sta != reference) {
                    let (Some(own), Some(calc)) = (length(j, sta), length(CALC, sta)) else { continue };
                    let before = (xyz[sta] - xyz[reference]).norm() - (calc_xyz[sta] - calc_xyz[reference]).norm();
                    diff.push(own - calc);
                    lengths.insert(
                        names[sta].clone(),
                        json!({ "estimated_mm": round((own - calc) * 1e3), "apriori_mm": round(before * 1e3) }),
                    );
                }
                println!(
                    "    baseline lengths from {}, {key} - Calc fit [mm]: {}",
                    names[reference],
                    lengths
                        .iter()
                        .map(|(n, v)| format!(
                            "{n} {:+.1} (a priori {:+.1})",
                            v["estimated_mm"].as_f64().unwrap(),
                            v["apriori_mm"].as_f64().unwrap()
                        ))
                        .collect::<Vec<_>>()
                        .join(", ")
                );
                lengths.insert("all".into(), stat(&diff, 1e-3));
                v.insert((*key).into(), Value::Object(lengths));
            }
            // same a priori, same troposphere: what is left is the difference of the two models
            let model_only: Vec<f64> = (0..nsta).filter_map(|sta| Some(length(1, sta)? - length(3, sta)?)).collect();
            v.insert(
                "doppio_on_calc_apriori_minus_calc_doppio_troposphere".into(),
                show(
                    "baseline lengths, doppio on Calc's a priori - Calc with doppio's troposphere",
                    &model_only,
                    1e-3,
                    "mm",
                ),
            );
            per_model.insert("baseline_length_minus_calc_fit".into(), Value::Object(v));
        }
        if std::ptr::eq(setup, setups.last().expect("setups")) {
            let gap = (results[1].wrms - results[3].wrms).abs() / PS;
            record_check(
                &mut out,
                "WRMS, doppio on Calc's a priori - Calc with doppio's troposphere, last fit [ps]",
                gap,
                1.0,
            );
        }
        fits.insert(setup.label.into(), Value::Object(per_model));
    }
    out.insert("fits".into(), Value::Object(fits));
    Ok(Value::Object(out))
}

// ---------------------------------------------------------------------------------------------
// near field

/// A point at rest in the BCRS.
struct Fixed(Vec3);

impl Worldline for Fixed {
    fn state(&self, _: Epoch<Tdb>) -> Result<State> {
        Ok(State { pos: self.0, vel: Vec3::ZERO })
    }
}

/// An ephemeris frozen outside `[lo, hi]`. The light-time model evaluates the gravitating bodies
/// at the emission epoch, which for a source at 1e8 au lies 1600 years before any DE file
/// starts; where the bodies were then changes a differential delay by far less than a femtosecond.
struct Frozen {
    inner: Kernels,
    lo: Epoch<Tdb>,
    hi: Epoch<Tdb>,
}

impl Ephemeris for Frozen {
    fn state(&self, body: Body, tdb: Epoch<Tdb>) -> Result<State> {
        let t = if tdb < self.lo {
            self.lo
        } else if tdb > self.hi {
            self.hi
        } else {
            tdb
        };
        Ephemeris::state(&self.inner, body, t)
    }
    fn gm(&self, body: Body) -> Result<f64> {
        self.inner.gm(body)
    }
    fn tdb_minus_tt(&self, tt: Epoch<Tt>) -> f64 {
        self.inner.tdb_minus_tt(tt)
    }
}

/// Every source of the session at a finite distance D through the light-time (near-field) model,
/// against the far-field delay of the same pipeline context (stage-B geometry with tides): for
/// the catalogue direction (the difference is the parallax of the source, proportional to 1/D)
/// and for the direction in which the geocentre sees the source at distance D.
fn near_field(lab: &Lab) -> Result<Value> {
    println!("  near field: light-time model for the session's sources at distance D - far-field model");
    let mut c = lab.config();
    (c.stations.solid_tide, c.stations.pole_tide) = (true, true);
    let inner = kernel(&lab.store, "de440s")?;
    let tdb = |utc: Epoch<Utc>| inner.tdb(utc.to_tt());
    let (lo, hi) = (tdb(lab.t0) - DAY, tdb(lab.t1) + DAY);
    let eph = Arc::new(Frozen { inner, lo, hi });
    let ctx = lab.calc_stations().iter().fold(
        Context::builder(c.clone())
            .gpt3(lab.gpt3.clone())
            .ephemeris(eph.clone())
            .earth_orientation(Arc::new(lab.table(&c, true))),
        |b, st| b.station(st.clone()),
    );
    let ctx = ctx.build(lab.t0, lab.t1)?;
    let s = &lab.s;
    let far = lab.delays(&ctx, &|i| lab.calc_source(i))?;
    let mut out = Map::new();
    let mut worst = (0, f64::NAN);
    for exponent in [6, 8, 10, 12, 14] {
        let distance = 10f64.powi(exponent) * AU;
        let place = |i: usize| s.sources[i].unit() * distance;
        let near = lab.delays(&ctx, &|i| Target::body(&s.sources[i].name, Arc::new(Fixed(place(i)))));
        let key = format!("1e{exponent}_au");
        match near {
            Ok(near) => {
                // far field towards where the geocentre sees the source
                let seen: Vec<f64> = (0..s.obs.len())
                    .map(|i| {
                        let earth = eph.state(Body::EARTH, eph.tdb(s.obs.epoch[i].to_tt()))?.pos;
                        let k = (place(s.obs.src[i]) - earth).unit();
                        let target = Target::Source { name: s.obs.source(i).to_string(), k };
                        let (o1, o2) = (ctx.observer(s.obs.station(i, 0))?, ctx.observer(s.obs.station(i, 1))?);
                        Ok(far_field(&ctx.delay(&o1, &o2, &target, s.obs.epoch[i], None)?).total)
                    })
                    .collect::<Result<_>>()?;
                let near = geometric(&near);
                let of = |f: &dyn Fn(&Delay) -> f64| far.iter().map(f).collect::<Vec<f64>>();
                // the observation that differs most from the far field (kept for the last distance)
                let total = sub(&near, &of(&|d| far_field(d).total));
                worst = total
                    .iter()
                    .copied()
                    .enumerate()
                    .max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()))
                    .expect("observations");
                println!("   D = 1e{exponent} au");
                out.insert(
                    key,
                    json!({
                        "minus_far_field_ps": show("near field - far field (consensus + higher-order terms)", &sub(&near, &of(&|d| far_field(d).total)), PS, "ps"),
                        "minus_consensus_ps": show("near field - IERS consensus (eq. 11.9)", &sub(&near, &of(&|d| far_field(d).consensus)), PS, "ps"),
                        "minus_far_field_towards_the_source_as_seen_ps": show("near field - far field towards the source as the geocentre sees it", &sub(&near, &seen), PS, "ps"),
                    }),
                );
            }
            Err(e) => {
                println!("   D = 1e{exponent} au: the light-time model fails ({e})");
                out.insert(key, json!({ "failed": e.to_string() }));
            }
        }
    }
    // 1/D: two decades in distance are a factor 100 in the difference. What is left at 1e14 au is
    // the gravitational delay, which the two models take with the body at different epochs
    // (light-time model: at reception; consensus: at the closest approach of the ray)
    let rms = |key: &str| out[key]["minus_far_field_ps"]["rms"].as_f64().unwrap_or(f64::NAN);
    let (ratio, floor) = (rms("1e8_au") / rms("1e10_au"), rms("1e14_au"));
    record_check(
        &mut out,
        "near field - far field, rms at 1e8 au over rms at 1e10 au, minus 100",
        (ratio - 100.0).abs(),
        1.0,
    );
    record_check(&mut out, "near field - far field at 1e14 au: rms [ps]", floor, 1e-3);
    record_check(&mut out, "near field - far field at 1e14 au: max [ps]", worst.1.abs() / PS, 0.02);
    let i = worst.0;
    let sun = s.scans.sun[s.obs_scan[i]].pos.unit();
    let elongation = sun.dot(s.sources[s.obs.src[i]].unit()).clamp(-1.0, 1.0).acos().to_degrees();
    let solar = far_field(&far[i]).gravitational.iter().find(|g| g.0 == Body::SUN).map_or(f64::NAN, |g| g.1);
    println!(
        "   largest difference at 1e14 au: {:+.4} ps ({}, {:.2} deg from the Sun, solar gravitational delay {:+.1} ps)",
        worst.1 / PS,
        s.obs.source(i),
        elongation,
        solar / PS
    );
    out.insert(
        "largest_difference_at_1e14_au".into(),
        json!({
            "ps": round(worst.1 / PS), "source": s.obs.source(i), "elongation_from_the_sun_deg": round(elongation),
            "solar_gravitational_delay_ps": round(solar / PS),
        }),
    );
    Ok(Value::Object(out))
}

fn main() -> Result<()> {
    let only: Vec<String> = std::env::args().skip(1).collect();
    let mut report = Map::new();
    report.insert(
        "about".into(),
        json!({
            "experiment": "calc_end_to_end: doppio's far-field chain against Calc/Solve theoreticals (vgosDB)",
            "command": "DOPPIO_DATA=<store> cargo run -p doppio-validate --example calc_end_to_end",
            "report": "docs/verification/calc_end_to_end.md",
            "statistics": "n, mean, rms (about zero), sd (about the mean), max (largest absolute value); the unit is in the key",
            "sign": "delays are station 2 minus station 1; differences are named in the key",
        }),
    );
    let mut failed = vec![];
    for name in SESSIONS.iter().filter(|n| only.is_empty() || only.iter().any(|o| n.contains(o.as_str()))) {
        let mut lab = Lab::open(name)?;
        println!(
            "{} {} (Calc {}, {} observations, {} stations, {} .. {})",
            name,
            lab.s.name,
            lab.s.calc_version,
            lab.s.obs.len(),
            lab.s.stations.len(),
            lab.t0,
            lab.t1
        );
        let mut session = Map::new();
        session.insert("calc_version".into(), json!(lab.s.calc_version));
        session.insert("producer".into(), json!(lab.s.producer));
        session.insert("observations".into(), json!(lab.s.obs.len()));
        session.insert("stations".into(), json!(lab.s.obs.stations));
        let mut b = stage_b(&mut lab)?;
        b["troposphere"] = json!(format!("{:?}", lab.troposphere()));
        session.insert("stage_b".into(), b);
        session.insert("stage_c".into(), stage_c(&lab)?);
        session.insert("near_field".into(), near_field(&lab)?);
        for c in session.values().filter_map(|stage| stage["checks"].as_array()).flatten() {
            if c["ok"] != json!(true) {
                failed.push(format!("{name}: {} = {} (bound {})", c["what"], c["value"], c["bound"]));
            }
        }
        report.insert((*name).into(), Value::Object(session));
    }
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../docs/verification/calc_end_to_end.json");
    std::fs::create_dir_all(path.parent().expect("has a parent"))?;
    let text = serde_json::to_string_pretty(&Value::Object(report)).map_err(|e| Error::Other(e.to_string()))?;
    std::fs::write(&path, text + "\n")?;
    println!("wrote {}", path.display());
    if failed.is_empty() { Ok(()) } else { Err(Error::Other(format!("checks failed:\n{}", failed.join("\n")))) }
}
