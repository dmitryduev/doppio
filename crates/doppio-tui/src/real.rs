//! A [`Scene`] from a VEX file through the pipeline crate `doppio`. Nothing here computes physics of its own:
//! positions come from the ephemerides of the [`Context`], every observable from its observation-level calls.
//!
//! The time grid covers the experiment from the first scan to the last stop. At every sample each receiving
//! station gets one near-field delay against the geocentre (the wavefront reaches the geocentre at the sample
//! time: the SFXC convention), one far-field delay toward the same direction (the plane wave the curvature is
//! measured against) and, with an uplink table, one three-way Doppler prediction. A baseline is the difference of
//! two stations for the same wavefront, which is exact.

use std::f64::consts::{PI, TAU};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use anyhow::{Context as _, anyhow, bail};
use doppio::doppio_core::constants::{ARCSEC, C};
use doppio::doppio_core::{Body as Naif, Epoch, Error, Ramp, Result, State, Tdb, Utc, Vec3};
use doppio::doppio_data::{Store, esa};
use doppio::doppio_io::experiment::{Sideband, Station as VexStation};
use doppio::doppio_io::{Experiment, UplinkTable};
use doppio::doppio_station::station::{Solution, Station as CatalogueStation};
use doppio::{Config, Context, DelayModel, Link, Observer, SpacecraftConfig, Target as Aim, legacy, library};

use crate::math::{V3, sample, utc_string};
use crate::scene::*;

/// What the command line gives (the option names of `doppio delay`).
#[derive(Clone, Debug, Default)]
pub struct Options {
    pub vex: PathBuf,
    /// ESA missions to load as near-field targets (`mex`, `vex`, ...).
    pub spacecraft: Vec<String>,
    /// `PATTERN[=TARGET]`: VEX sources that are the spacecraft.
    pub near_field: Vec<String>,
    /// Configuration file (TOML).
    pub config: Option<PathBuf>,
    /// Uplink table (`ramp.<sc>`): three-way Doppler.
    pub uplink: Option<PathBuf>,
    /// VEX codes or site names of the stations to include; empty = all.
    pub stations: Vec<String>,
    /// Seconds between samples.
    pub step: f64,
    pub data_dir: Option<PathBuf>,
    pub offline: bool,
    /// A planned observation: its spacecraft is this entry of the library (slug, name, alias or NAIF id), its
    /// orbit comes from there, and the context is a planning context (`doppio::library::planning_context`: IERS
    /// Earth orientation where it reaches, the planning-grade stand-in beyond, GPT3 troposphere, no ionosphere).
    pub craft: Option<String>,
    /// The orbit of that spacecraft where the planner has already resolved it (the Plan tab hands it over).
    pub orbit: Option<SpacecraftConfig>,
    /// With `craft` and no orbit for the span: an active mission goes on as the two-body orbit through its last
    /// real state (the `extrapolate` setting), and every frame says so.
    pub extrapolate: bool,
}

/// Samples the scene may have: 406 baselines times 14 series are 45 kB per sample.
const MAX_SAMPLES: usize = 4000;
/// The museum measures every defect on about this many samples.
const COARSE_SAMPLES: usize = 64;
/// Obliquity of the ecliptic at J2000 (IAU 2006) [rad]: the scene's space vectors are on ecliptic axes.
pub(crate) const OBLIQUITY: f64 = 84_381.406 * ARCSEC;
/// Sun, planets and moons of the scene: (name, NAIF id, fallback id, index of the parent, mean radius [m]).
/// Radii: IAU WGCCRE 2015.
const BODIES: [(&str, Naif, Naif, Option<usize>, f64); 8] = [
    ("Sun", Naif::SUN, Naif::SUN, None, 6.957e8),
    ("Mercury", Naif::MERCURY, Naif::MERCURY_BARYCENTER, Some(0), 2.4397e6),
    ("Venus", Naif::VENUS, Naif::VENUS_BARYCENTER, Some(0), 6.0518e6),
    ("Earth", Naif::EARTH, Naif::EARTH, Some(0), 6.371e6),
    ("Moon", Naif::MOON, Naif::MOON, Some(3), 1.7374e6),
    ("Mars", Naif::MARS, Naif::MARS_BARYCENTER, Some(0), 3.3895e6),
    ("Phobos", Naif::PHOBOS, Naif::PHOBOS, Some(5), 1.1267e4),
    ("Deimos", Naif::DEIMOS, Naif::DEIMOS, Some(5), 6.2e3),
];
/// A spacecraft within this distance of a planet orbits it [m] (the Hill spheres of Venus, the Earth and Mars
/// are 1.0 to 1.5e9 m).
const ORBITS_WITHIN: f64 = 2e9;

const DELAY_TERMS: usize = 9;
const DOPPLER_TERMS: [&str; 9] = [
    "vacuum",
    "troposphere ↓",
    "ionosphere ↓",
    "axis offset ↓",
    "troposphere ↑",
    "ionosphere ↑",
    "axis offset ↑",
    "plasma ↓",
    "plasma ↑",
];

pub(crate) fn eq2ecl(v: Vec3) -> V3 {
    let (s, c) = OBLIQUITY.sin_cos();
    [v.x, v.y * c + v.z * s, -v.y * s + v.z * c]
}

pub(crate) fn unix(t: Epoch<Utc>) -> f64 {
    f64::from(t.day() - 40_587) * 86_400.0 + t.sec()
}

fn file_name(path: &Path) -> String {
    path.file_name().map_or_else(|| path.display().to_string(), |n| n.to_string_lossy().into_owned())
}

fn usage(message: String) -> anyhow::Error {
    anyhow!(message)
}

/// `f(0..n)` on all cores, results in order; the first error wins.
pub(crate) fn par_map<T: Send>(n: usize, f: impl Fn(usize) -> Result<T> + Sync) -> Result<Vec<T>> {
    let threads = std::thread::available_parallelism().map_or(4, |t| t.get()).min(n.max(1));
    let next = AtomicUsize::new(0);
    let out: Mutex<Vec<Option<Result<T>>>> = Mutex::new((0..n).map(|_| None).collect());
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| {
                loop {
                    let j = next.fetch_add(1, Ordering::Relaxed);
                    if j >= n {
                        break;
                    }
                    let r = f(j);
                    out.lock().unwrap()[j] = Some(r);
                }
            });
        }
    });
    out.into_inner().unwrap().into_iter().map(|r| r.expect("every index was visited")).collect()
}

/// Minimum of `f` on `[a, b]` by golden-section search: (argument, value).
fn argmin(f: impl Fn(f64) -> f64, mut a: f64, mut b: f64) -> (f64, f64) {
    const G: f64 = 0.618_033_988_749_894_9;
    let (mut x1, mut x2) = (b - G * (b - a), a + G * (b - a));
    let (mut f1, mut f2) = (f(x1), f(x2));
    for _ in 0..40 {
        if f1 < f2 {
            (b, x2, f2) = (x2, x1, f1);
            x1 = b - G * (b - a);
            f1 = f(x1);
        } else {
            (a, x1, f1) = (x1, x2, f2);
            x2 = a + G * (b - a);
            f2 = f(x2);
        }
    }
    if f1 < f2 { (x1, f1) } else { (x2, f2) }
}

/// One revolution of the osculating orbit of state (`r`, `v`) about a mass `mu` [m^3/s^2], as a closed polyline
/// on ecliptic axes; empty for an open orbit.
pub(crate) fn osculating(r: Vec3, v: Vec3, mu: f64, n: usize) -> Vec<V3> {
    let h = r.cross(v);
    let ecc = v.cross(h) / mu - r.unit();
    let (e, a) = (ecc.norm(), 1.0 / (2.0 / r.norm() - v.norm2() / mu));
    if !(a > 0.0 && e < 1.0 && h.norm() > 0.0) {
        return vec![];
    }
    let p = if e > 1e-12 { ecc / e } else { r.unit() };
    let q = h.unit().cross(p);
    (0..=n)
        .map(|k| {
            let ea = TAU * k as f64 / n as f64;
            eq2ecl(p * (a * (ea.cos() - e)) + q * (a * (1.0 - e * e).sqrt() * ea.sin()))
        })
        .collect()
}

/// The two-body orbit through state (`r`, `v`) about a mass `mu` [m^3/s^2] as a polyline on ecliptic axes,
/// relative to the mass: an ellipse once around, or the part of an orbit within `reach` [m] of the mass.
pub(crate) fn conic(r: Vec3, v: Vec3, mu: f64, n: usize, reach: f64) -> Vec<V3> {
    let h = r.cross(v);
    let ecc = v.cross(h) / mu - r.unit();
    let (e, p) = (ecc.norm(), h.norm2() / mu);
    if !(p > 0.0 && e.is_finite()) {
        return vec![];
    }
    let x = if e > 1e-12 { ecc / e } else { r.unit() };
    let y = h.unit().cross(x);
    // r = p / (1 + e cos nu) stays within reach for cos nu >= (p / reach - 1) / e
    let edge = (p / reach - 1.0) / e.max(1e-12);
    let half = if edge <= -1.0 { PI } else { edge.min(1.0).acos() };
    (0..=n)
        .map(|k| {
            let (sin, cos) = (half * (2.0 * k as f64 / n as f64 - 1.0)).sin_cos();
            let radius = p / (1.0 + e * cos);
            eq2ecl(x * (radius * cos) + y * (radius * sin))
        })
        .collect()
}

/// IEEE letter of a radio band.
fn band(f: f64) -> String {
    let ghz = f / 1e9;
    let letter = match ghz {
        x if (1.0..2.0).contains(&x) => "L",
        x if (2.0..4.0).contains(&x) => "S",
        x if (4.0..8.0).contains(&x) => "C",
        x if (8.0..12.0).contains(&x) => "X",
        x if (12.0..18.0).contains(&x) => "Ku",
        x if (18.0..27.0).contains(&x) => "K",
        x if (27.0..40.0).contains(&x) => "Ka",
        _ => return format!("{ghz:.1} GHz"),
    };
    letter.into()
}

/// Transponder turnaround ratio for an uplink and a downlink band (the deep-space standard ratios).
fn turnaround(up: f64, down: f64) -> (u32, u32) {
    match (up < 4e9, down < 4e9) {
        (true, true) => (240, 221),
        (true, false) => (880, 221),
        _ => (880, 749),
    }
}

/// The configuration in force: defaults, then the file, then the command-line options (as `doppio` builds it).
pub fn config(opts: &Options) -> anyhow::Result<Config> {
    let mut c = match &opts.config {
        Some(path) => {
            let text = std::fs::read_to_string(path)
                .with_context(|| format!("cannot read the configuration file {}", path.display()))?;
            Config::from_toml(&text)?
        }
        None => Config::default(),
    };
    if let Some(dir) = &opts.data_dir {
        c.data.dir = dir.to_string_lossy().into_owned();
    }
    c.data.offline |= opts.offline;
    for name in &opts.spacecraft {
        if c.spacecraft.iter().any(|s| s.name.eq_ignore_ascii_case(name)) {
            continue;
        }
        esa::mission(name).map_err(|_| {
            let known: Vec<String> = esa::MISSIONS.iter().map(|m| m.name.to_lowercase()).collect();
            usage(format!(
                "--spacecraft {name}: not a mission of the ESA SPICE Service ({}); any other spacecraft is a \
                 [[spacecraft]] table in the configuration (--config)",
                known.join(", ")
            ))
        })?;
        let name = name.to_lowercase();
        c.spacecraft.push(SpacecraftConfig { mission: Some(name.clone()), name, ..Default::default() });
    }
    c.validate()?;
    Ok(c)
}

/// The data store of a configuration, as the pipeline opens it.
fn store(config: &Config) -> Result<Store> {
    Store::configured(&config.data.dir, config.data.offline)
}

/// The context of a run over `[t0, t1]`: that of the pipeline, or for a planned observation the planning context.
fn context(config: &Config, planned: bool, t0: Epoch<Utc>, t1: Epoch<Utc>) -> Result<Context> {
    match planned {
        true => Ok(library::planning_context(config.clone(), &store(config)?, t0, t1)?.0),
        false => Context::new(config.clone(), t0, t1),
    }
}

/// The defect ids of a `--legacy` list (`all` = the whole registry), checked against the registry.
pub fn legacy_ids(list: &[String]) -> anyhow::Result<Vec<String>> {
    let mut ids = Vec::new();
    for id in list {
        match id.as_str() {
            "all" => ids.extend(legacy::DEFECTS.iter().map(|d| d.id.to_string())),
            id => ids.push(legacy::defect(id)?.id.to_string()),
        }
    }
    Ok(ids)
}

/// What to do about a failure, where the error itself does not say.
pub fn hint(e: &anyhow::Error, opts: &Options) -> Option<String> {
    match e.chain().find_map(|c| c.downcast_ref::<Error>())? {
        Error::Missing(m) if m.contains("data store") => {
            let mut command = format!("doppio data fetch {}", opts.vex.display());
            if !opts.spacecraft.is_empty() {
                command += &format!(" --spacecraft {}", opts.spacecraft.join(","));
            }
            if let Some(config) = &opts.config {
                command += &format!(" --config {}", config.display());
            }
            Some(format!("run `{command}` once with the network: it fetches what this experiment needs"))
        }
        Error::Missing(m) if m.starts_with("station") => Some(
            "`doppio info station` lists the catalogue; [stations.aliases] in the configuration maps a name".into(),
        ),
        Error::Missing(m) if m.starts_with("legacy defect") => Some("`doppio museum` lists the defect ids".into()),
        _ => None,
    }
}

/// An observer for a VEX station, with the VEX clock in force at `t0`.
fn observer(ctx: &Context, st: &VexStation, t0: Epoch<Utc>) -> Result<Observer> {
    let obs = match ctx.stations().get(&st.site_name) {
        Ok(known) => ctx.observer_for(known.clone())?,
        // ponytail: a station the catalogue lacks runs on the VEX coordinates without mount and axis offset (the
        // provenance notes say so). doppio's products map the VEX axis type too: do the same here if it matters.
        Err(_) => {
            let solution = Solution {
                pos: st.position,
                vel: st.velocity.unwrap_or_default(),
                epoch: st.position_epoch.map_or(Epoch::from_ymd(2000, 1, 1, 0.0), |e| e.to_tt()),
                valid_from: None,
                valid_until: None,
            };
            let origin = "VEX $SITE coordinates (station not in the catalogue)";
            ctx.observer_for(CatalogueStation::new(&st.site_name, solution, origin))?
        }
    };
    Ok(match st.clock(t0) {
        Some(c) => obs.with_clock(c.offset, c.rate, c.epoch.unwrap_or(t0)),
        None => obs,
    })
}

/// Everything a recomputation needs: the experiment, the modern configuration and the modern totals.
pub struct Pipeline {
    exp: Experiment,
    config: Config,
    /// VEX codes of the receiving stations, in scene order.
    codes: Vec<String>,
    /// Name of the near-field target for `Context::target`.
    target: String,
    /// Uplink history and the transmitted frequency of every station in it.
    table: Option<UplinkTable>,
    ramps: Vec<(String, Ramp)>,
    turnaround: f64,
    epochs: Vec<Epoch<Utc>>,
    /// End of the experiment (the last sample is at most one step before it).
    stop: Epoch<Utc>,
    /// Frequency of the dispersive delay terms at every sample [Hz]: the downlink carrier.
    carrier: Vec<f64>,
    /// VEX mode whose first channel is the legacy `mode-frequency`.
    mode: String,
    /// Geocentric one-way light time at every sample [s]: decides who was transmitting.
    light_time: Vec<f64>,
    /// Totals of the modern configuration: delay [s] and received frequency [Hz], `[station][sample]`.
    modern: (Vec<Vec<f64>>, Vec<Vec<f64>>),
    /// A planned observation: every context is a planning context.
    planned: bool,
}

/// A pipeline bound to one context: observers and target resolved in it.
struct Run<'a> {
    ctx: &'a Context,
    geo: Observer,
    target: Aim,
    rx: Vec<Observer>,
    tx: Vec<(Observer, &'a Ramp)>,
}

/// One station over the grid.
struct Pass {
    /// Geocentre -> station delay [s] and received frequency [Hz] (NaN without an uplink).
    delay: Vec<f64>,
    frequency: Vec<f64>,
    detail: Option<Detail>,
}

/// What only the scene needs: every contribution on its own. NaN = not modelled at that sample.
#[derive(Default)]
struct Detail {
    terms: [Vec<f64>; DELAY_TERMS],
    clock: Vec<f64>,
    uvw: [Vec<f64>; 3],
    az: Vec<f64>,
    el: Vec<f64>,
    shift: Vec<f64>,
    doppler: [Vec<f64>; 9],
    tx: Vec<Option<usize>>,
}

impl Pipeline {
    fn bind<'a>(&'a self, ctx: &'a Context) -> Result<Run<'a>> {
        let t0 = self.epochs[0];
        let rx = self.codes.iter().map(|c| observer(ctx, self.exp.station(c)?, t0)).collect::<Result<_>>()?;
        let tx = self.ramps.iter().map(|(name, ramp)| Ok((ctx.observer(name)?, ramp))).collect::<Result<_>>()?;
        Ok(Run { ctx, geo: ctx.geocentre(), target: ctx.target(&self.target)?, rx, tx })
    }

    /// Index into `Run::tx` of the station whose signal is received at sample `i`. An epoch that no row covers,
    /// or that rows of two stations claim, has no transmitter (the legacy `ramp-first-match` takes the first).
    fn transmitter(&self, run: &Run, i: usize) -> Option<usize> {
        let sent = self.epochs[i].shift(-2.0 * self.light_time[i]);
        let row = self.table.as_ref()?.row_at(sent, run.ctx.config().legacy.ramp_first_match).ok()?;
        self.ramps.iter().position(|(name, _)| *name == row.station)
    }

    /// Station `j` on every `stride`-th sample. With `plane` (the far-field target of every sample) the pass
    /// also keeps every contribution.
    fn pass(&self, run: &Run, j: usize, stride: usize, plane: Option<&[Aim]>) -> Result<Pass> {
        let obs = &run.rx[j];
        let legacy_frequency = match run.ctx.config().legacy.mode_frequency {
            true => Some(self.exp.legacy_mode_frequency(&self.mode)?),
            false => None,
        };
        let mut pass = Pass { delay: vec![], frequency: vec![], detail: plane.map(|_| Detail::default()) };
        for i in (0..self.epochs.len()).step_by(stride) {
            let utc = self.epochs[i];
            let d =
                run.ctx.delay(&run.geo, obs, &run.target, utc, Some(legacy_frequency.unwrap_or(self.carrier[i])))?;
            let doppler = match self.transmitter(run, i) {
                Some(k) => {
                    let (tx, uplink) = (&run.tx[k].0, run.tx[k].1);
                    let link = match tx.name == obs.name {
                        true => Link::TwoWay { uplink, turnaround: self.turnaround },
                        false => Link::ThreeWay { tx, uplink, turnaround: self.turnaround },
                    };
                    match run.ctx.doppler(obs, &run.target, &link, utc, None) {
                        Ok(f) => Some((k, f)),
                        // the transmission epoch of this station falls just outside the uplink
                        Err(Error::OutOfRange { what, .. }) if what == "ramp table" => None,
                        Err(e) => return Err(e),
                    }
                }
                None => None,
            };
            pass.delay.push(d.total);
            pass.frequency.push(doppler.map_or(f64::NAN, |(_, f)| f.frequency));
            let (Some(detail), Some(plane)) = (&mut pass.detail, plane) else { continue };

            let far = run.ctx.delay(&run.geo, obs, &plane[i], utc, None)?;
            let (DelayModel::NearField(near), DelayModel::FarField(far)) = (&d.model, &far.model) else {
                return Err(Error::Other(format!("{} is not a near-field target", self.target)));
            };
            let gravitational = near.shapiro.iter().map(|s| s.1).sum::<f64>() + near.legacy_double_shapiro;
            let s = &d.station2;
            let nan = |x: Option<f64>| x.unwrap_or(f64::NAN);
            let terms = [
                far.geometric,
                near.total - gravitational - far.geometric,
                gravitational,
                nan(s.troposphere.map(|t| t.total)),
                nan(s.ionosphere),
                nan(s.axis_offset),
                nan(s.thermal),
                nan(s.antenna_gravity),
                nan(s.solar_plasma),
            ];
            detail.terms.iter_mut().zip(terms).for_each(|(v, x)| v.push(x));
            detail.clock.push(d.clock);
            detail.uvw.iter_mut().zip([d.uvw.x, d.uvw.y, d.uvw.z]).for_each(|(v, x)| v.push(x));
            detail.az.push(s.az);
            detail.el.push(s.el);
            detail.tx.push(doppler.map(|(k, _)| k));
            let values = match doppler {
                Some((_, f)) => {
                    let up = f.uplink.unwrap_or_default();
                    let nominal = if f.uplink.is_some() { up.carrier * self.turnaround } else { f.vacuum };
                    detail.shift.push(f.frequency - nominal);
                    [
                        f.vacuum - nominal,
                        nan(f.downlink.troposphere),
                        nan(f.downlink.ionosphere),
                        nan(f.downlink.axis_offset),
                        nan(up.troposphere),
                        nan(up.ionosphere),
                        nan(up.axis_offset),
                        nan(f.downlink.solar_plasma),
                        nan(up.solar_plasma),
                    ]
                }
                None => {
                    detail.shift.push(f64::NAN);
                    [f64::NAN; 9]
                }
            };
            detail.doppler.iter_mut().zip(values).for_each(|(v, x)| v.push(x));
        }
        Ok(pass)
    }

    /// Legacy minus modern with the defects `ids` switched on together, on every `stride`-th sample: a fresh
    /// context with that configuration, the same stations, target, uplink and epochs.
    pub fn change(&self, ids: &[String], stride: usize) -> Result<Change> {
        let mut config = self.config.clone();
        ids.iter().try_for_each(|id| config.enable_legacy(id))?;
        let ctx = context(&config, self.planned, self.epochs[0], self.stop)?;
        let run = self.bind(&ctx)?;
        let passes = par_map(self.codes.len(), |j| self.pass(&run, j, stride, None))?;
        let minus = |legacy: &[f64], modern: &[f64]| -> Vec<f64> {
            legacy.iter().zip(modern.iter().step_by(stride)).map(|(l, m)| l - m).collect()
        };
        let delay = passes.iter().zip(&self.modern.0).map(|(p, m)| minus(&p.delay, m)).collect();
        let doppler = match self.table {
            Some(_) => passes.iter().zip(&self.modern.1).map(|(p, m)| minus(&p.frequency, m)).collect(),
            None => vec![vec![]; self.codes.len()],
        };
        Ok(Change { delay, doppler })
    }

    /// The modern context of this pipeline, for direct facade calls (tests).
    pub fn context(&self) -> Result<Context> {
        context(&self.config, self.planned, self.epochs[0], self.stop)
    }
    pub fn epochs(&self) -> &[Epoch<Utc>] {
        &self.epochs
    }
    pub fn carrier(&self) -> &[f64] {
        &self.carrier
    }

    /// Parses the VEX file, loads what its time span needs and computes the scene. `progress` gets one line per
    /// step, from any thread.
    pub fn load(opts: &Options, progress: &(dyn Fn(String) + Sync)) -> anyhow::Result<(Pipeline, Scene)> {
        let name = file_name(&opts.vex);
        let text = std::fs::read_to_string(&opts.vex)
            .with_context(|| format!("cannot read the VEX file {}", opts.vex.display()))?;
        let exp = Experiment::parse(&text).with_context(|| format!("VEX file {name}"))?;
        let (t0, t1) = doppio::experiment_span(&exp)?;
        let (span, step) = (t1.since(t0), opts.step);
        let n = if step > 0.0 { (span / step).floor() as usize + 1 } else { 0 };
        if !(2..=MAX_SAMPLES).contains(&n) {
            bail!(
                "--step {step} s gives {n} samples over the {:.1} h of {}; crema takes 2 to {MAX_SAMPLES} (try --step {:.0})",
                span / 3600.0,
                exp.name,
                (span / 700.0).ceil().max(1.0)
            );
        }
        progress(format!(
            "{name}: {} · {} scans · {} stations · {} → {} UTC",
            exp.name,
            exp.scans.len(),
            exp.stations.len(),
            &utc_string(unix(t0))[..16],
            &utc_string(unix(t1))[..16]
        ));

        // --- which stations, which target ---------------------------------------------------------------------
        let mut config = config(opts)?;
        // a planned observation: the orbit of the library entry, found as the explore worker finds it
        let planned = opts.craft.is_some() || opts.orbit.is_some();
        let orbit = match (&opts.orbit, &opts.craft) {
            (Some(orbit), _) => Some(orbit.clone()),
            (None, Some(name)) => {
                let store = store(&config)?;
                let all = library::all_spacecraft(&store).or_else(|_| library::spacecraft())?;
                let sc = library::find_spacecraft(&all, name)
                    .ok_or_else(|| usage(format!("--craft {name}: not a spacecraft of the library")))?;
                progress(format!("orbit of {} from the library ({})", sc.name, sc.ephemeris.join(", ")));
                let found = crate::explore::worker::resolve(&store, sc, (t0, t1), opts.extrapolate, &mut |_| {});
                Some(found.map_err(|why| anyhow!("no orbit of {} for {t0} .. {t1}: {why}", sc.name))?.config)
            }
            (None, None) => None,
        };
        if let Some(orbit) = orbit {
            config.spacecraft.retain(|s| !s.name.eq_ignore_ascii_case(&orbit.name));
            config.spacecraft.insert(0, orbit);
        }
        let code = |name: &String| {
            let found = exp
                .stations
                .iter()
                .find(|s| s.code.eq_ignore_ascii_case(name) || s.site_name.eq_ignore_ascii_case(name));
            found.map(|s| s.code.clone()).ok_or_else(|| {
                let known: Vec<String> = exp.stations.iter().map(|s| format!("{} ({})", s.code, s.site_name)).collect();
                usage(format!("station {name:?} is not in the VEX file; it has {}", known.join(", ")))
            })
        };
        let codes: Vec<String> = match opts.stations.is_empty() {
            true => exp.stations.iter().map(|s| s.code.clone()).collect(),
            false => opts.stations.iter().map(code).collect::<anyhow::Result<_>>()?,
        };
        let mut sources: Vec<String> = exp.scans.iter().flat_map(|s| &s.sources).cloned().collect();
        sources.sort_unstable();
        sources.dedup();
        let near: Vec<(String, String)> = opts
            .near_field
            .iter()
            .map(|entry| match (entry.split_once('='), config.spacecraft.as_slice()) {
                (Some((pattern, target)), _) => Ok((pattern.to_string(), target.to_string())),
                (None, [only]) => Ok((entry.clone(), only.name.clone())),
                (None, all) => Err(usage(format!(
                    "--near-field {entry}: say which target (PATTERN=TARGET); the configuration has {} spacecraft",
                    all.len()
                ))),
            })
            .collect::<anyhow::Result<_>>()?;
        // ponytail: one target per scene, the first one named. A second spacecraft needs a second scene.
        let Some(target) =
            near.first().map(|n| n.1.clone()).or_else(|| config.spacecraft.first().map(|s| s.name.clone()))
        else {
            bail!(
                "crema shows a spacecraft experiment: say which with --spacecraft MISSION ({}) and map its VEX \
                 sources with --near-field 'PATTERN'. The sources of {name} are {}",
                esa::MISSIONS.iter().map(|m| m.name.to_lowercase()).collect::<Vec<_>>().join(", "),
                sources.join(", ")
            );
        };
        // as in doppio's products: without a pattern, the one spacecraft is what the schedule marks
        // `source_type = target`
        let no_pattern = near.is_empty() && config.spacecraft.len() == 1;
        let marked: Vec<String> =
            exp.sources.iter().filter(|s| no_pattern && s.is_target()).map(|s| s.name.clone()).collect();
        let is_target = |source: &str| {
            let matches = |pattern: &str| match pattern.strip_suffix('*') {
                Some(prefix) => source.get(..prefix.len()).is_some_and(|start| start.eq_ignore_ascii_case(prefix)),
                None => source.eq_ignore_ascii_case(pattern),
            };
            if let Some((_, mapped)) = near.iter().find(|(p, _)| matches(p)) {
                return mapped.eq_ignore_ascii_case(&target);
            }
            source.eq_ignore_ascii_case(&target) || marked.iter().any(|name| name == source)
        };

        // --- uplink table and observing band ------------------------------------------------------------------
        let table = match &opts.uplink {
            Some(path) => {
                let text = std::fs::read_to_string(path)
                    .with_context(|| format!("cannot read the uplink table {}", path.display()))?;
                Some(UplinkTable::parse(&text).with_context(|| format!("uplink table {}", file_name(path)))?)
            }
            None => None,
        };
        let ramps: Vec<(String, Ramp)> = match &table {
            Some(t) => t.stations().into_iter().map(|s| Ok((s.to_string(), t.ramp(s)?))).collect::<Result<_>>()?,
            None => vec![],
        };
        // The channels of the first spacecraft scan (else of the first scan) at the first station: (low, high) [Hz].
        let scan = exp.scans.iter().find(|s| s.sources.iter().any(|x| is_target(x))).or(exp.scans.first());
        let mode = scan.ok_or_else(|| anyhow!("{name} has no scans"))?.mode.clone();
        let channels: Vec<(f64, f64)> = exp
            .setup(&mode, &codes[0])?
            .channels
            .iter()
            .map(|c| match c.sideband {
                Sideband::Upper => (c.sky_freq, c.sky_freq + c.bandwidth),
                Sideband::Lower => (c.sky_freq - c.bandwidth, c.sky_freq),
            })
            .collect();
        if channels.is_empty() {
            bail!("mode {mode} of {name} has no channels for station {}", codes[0]);
        }
        let band_centre = channels.iter().map(|c| (c.0 + c.1) / 2.0).sum::<f64>() / channels.len() as f64;

        // --- data ---------------------------------------------------------------------------------------------
        progress(format!(
            "configuration {}: planets {}, target {target}",
            &config.sha256()[..8],
            config.ephemeris.planets
        ));
        let ctx = context(&config, planned, t0, t1)?;
        let p = ctx.provenance();
        progress(format!(
            "data store: {} files · ephemeris {} · EOP rows final {} / rapid {} / predicted {}",
            p.files.len(),
            p.ephemeris,
            p.eop_kinds.r#final,
            p.eop_kinds.rapid,
            p.eop_kinds.predicted
        ));
        let (geo, aim) = (ctx.geocentre(), ctx.target(&target)?);
        let Aim::Body { worldline, .. } = aim.clone() else {
            bail!("{target} is a radio source, not a body: crema needs a near-field target");
        };
        let (eph, earth) = (ctx.ephemeris(), ctx.earth_orientation());
        let tdb = |utc: Epoch<Utc>| eph.tdb(utc.to_tt());
        let epochs: Vec<Epoch<Utc>> = (0..n).map(|i| t0.shift(i as f64 * step)).collect();

        // --- the geocentre: pointing, light time, where everything is ------------------------------------------
        progress(format!("geocentre: pointing, range and light time of {target} at {n} epochs"));
        let mid = tdb(epochs[n / 2]);
        let body = |k: usize, t: Epoch<Tdb>| eph.state(BODIES[k].1, t).or_else(|_| eph.state(BODIES[k].2, t));
        let known: Vec<usize> = (0..BODIES.len()).filter(|&k| body(k, mid).is_ok()).collect();
        let craft_mid = worldline.state(mid)?;
        // the planet the spacecraft orbits (index into `known`), else the Sun
        let center = known
            .iter()
            .enumerate()
            .filter(|(_, k)| BODIES[**k].3 == Some(0))
            .filter_map(|(at, &k)| Some((at, (body(k, mid).ok()?.pos - craft_mid.pos).norm())))
            .filter(|(_, d)| *d < ORBITS_WITHIN)
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .map_or(0, |(at, _)| at);
        let center_at = |t: Epoch<Tdb>| body(known[center], t);
        let radius = BODIES[known[center]].4;

        let mut tg = Target {
            name: esa::mission(&target).map_or(target.clone(), |m| {
                let words = m.dir.split('-').map(|w| w[..1].to_string() + &w[1..].to_lowercase());
                words.collect::<Vec<_>>().join(" ")
            }),
            code: target.to_uppercase(),
            center,
            pos: vec![],
            pos_centric: vec![],
            orbit: vec![],
            range: vec![],
            range_rate: vec![],
            light_time: vec![],
            ra: vec![],
            dec: vec![],
            sub_lon: vec![],
            sub_lat: vec![],
            occulted: vec![],
        };
        let mut sun = EarthSeries { sun_lon: vec![], sun_lat: vec![] };
        let mut positions: Vec<Vec<V3>> = vec![vec![]; known.len()];
        let mut plane = Vec::with_capacity(n);
        // Is the line of sight from the geocentre blocked by the central body, for reception at `utc`?
        let occulted = |utc: Epoch<Utc>, light_time: f64| -> Result<bool> {
            if center == 0 {
                return Ok(false);
            }
            let (t, sent) = (tdb(utc), tdb(utc) - light_time);
            let planet = center_at(sent)?.pos;
            let q = worldline.state(sent)?.pos - planet;
            let los = (planet - eph.state(Naif::EARTH, t)?.pos).unit();
            Ok(q.dot(los) > 0.0 && (q - los * q.dot(los)).norm() < radius)
        };
        for &utc in &epochs {
            let point = ctx.pointing(&geo, &aim, utc, false)?;
            let light_time = point.light_time.unwrap_or(0.0);
            let t = tdb(utc);
            let (here, sol) = (eph.state(Naif::EARTH, t)?, eph.state(Naif::SUN, t)?);
            let (now, sent) = (worldline.state(t)?, worldline.state(t - light_time)?);
            let r = sent.pos - here.pos;
            let k = r.unit();
            tg.range.push(r.norm());
            // d(range)/dt for a retarded emitter: k.(v_s (1 - range_rate/c) - v_e)
            tg.range_rate.push(k.dot(sent.vel - here.vel) / (1.0 + k.dot(sent.vel) / C));
            tg.light_time.push(light_time);
            tg.ra.push(point.ra);
            tg.dec.push(point.dec);
            let to_ground = earth.rotation(utc.to_tt())?.m.transpose();
            let wrap = |a: f64| (a + PI).rem_euclid(TAU) - PI;
            let (lon, lat) = (to_ground * k).to_lon_lat();
            tg.sub_lon.push(wrap(lon));
            tg.sub_lat.push(lat);
            let (lon, lat) = (to_ground * (sol.pos - here.pos).unit()).to_lon_lat();
            sun.sun_lon.push(wrap(lon));
            sun.sun_lat.push(lat);
            tg.pos.push(eq2ecl(now.pos - sol.pos));
            tg.pos_centric.push(eq2ecl(now.pos - center_at(t)?.pos));
            tg.occulted.push(occulted(utc, light_time)?);
            for (series, &k) in positions.iter_mut().zip(&known) {
                series.push(eq2ecl(body(k, t)?.pos - sol.pos));
            }
            plane.push(Aim::source("plane wave", point.ra, point.dec));
        }
        let gm = |k: usize| eph.gm(BODIES[k].1).or_else(|_| eph.gm(BODIES[k].2));
        if center > 0 {
            let s = craft_mid - center_at(mid)?;
            tg.orbit = osculating(s.pos, s.vel, gm(known[center])?, 240);
        }
        let bodies: Vec<Body> = known
            .iter()
            .zip(positions)
            .map(|(&k, pos)| {
                let (name, _, _, parent, radius) = BODIES[k];
                let parent = parent.and_then(|p| known.iter().position(|x| *x == p));
                let orbit = match parent {
                    Some(p) => {
                        let s = body(k, mid)? - body(known[p], mid)?;
                        // the Moon is 1.2 % of the mass it orbits
                        osculating(s.pos, s.vel, gm(known[p])? + gm(k).unwrap_or(0.0), if p == 0 { 180 } else { 120 })
                    }
                    None => vec![],
                };
                let kind = match parent {
                    None => BodyKind::Star,
                    Some(0) => BodyKind::Planet,
                    Some(_) => BodyKind::Moon,
                };
                Ok(Body { name: name.into(), kind, parent, radius, pos, orbit })
            })
            .collect::<Result<_>>()?;

        // --- carrier: what was transmitted, and the frequency of the dispersive terms ---------------------------
        let uplink_at = |i: usize| {
            let sent = epochs[i].shift(-2.0 * tg.light_time[i]);
            table.as_ref().and_then(|t| t.row_at(sent, false).ok())
        };
        let uplink_freq = uplink_at(n / 2).map_or(0.0, |r| r.segment.f0);
        let ratio = turnaround(uplink_freq, band_centre);
        let turnaround = f64::from(ratio.0) / f64::from(ratio.1);
        let carrier: Vec<f64> = match table {
            Some(_) => (0..n).map(|i| uplink_at(i).map_or(band_centre, |r| r.segment.f0 * turnaround)).collect(),
            None => vec![band_centre; n],
        };
        let downlink_freq = carrier[n / 2];
        let holds = |c: &&(f64, f64)| (c.0..c.1).contains(&downlink_freq);
        let subband =
            channels.iter().find(holds).map_or((channels[0].0, channels[0].1 - channels[0].0), |c| (c.0, c.1 - c.0));

        let mut pipeline = Pipeline {
            exp,
            config,
            codes,
            target: target.clone(),
            table,
            ramps,
            turnaround,
            epochs,
            stop: t1,
            carrier,
            mode,
            light_time: tg.light_time.clone(),
            modern: (vec![], vec![]),
            planned,
        };
        let (n_rx, has_uplink) = (pipeline.codes.len(), pipeline.table.is_some());

        // --- stations: delays against the geocentre, Doppler, az/el --------------------------------------------
        progress(format!(
            "{n_rx} stations × {n} epochs: near-field and plane-wave delays{}",
            if has_uplink { ", three-way Doppler" } else { "" }
        ));
        let (mut totals, mut frequencies, mut details) = (vec![], vec![], vec![]);
        let mut stations: Vec<Station>;
        // index into `stations` of every uplink station; az/el of the target at those outside the array
        let mut tx_index = Vec::new();
        let mut tx_sky: Vec<(Vec<f64>, Vec<f64>)> = Vec::new();
        {
            let run = pipeline.bind(&ctx)?;
            let done = AtomicUsize::new(0);
            let passes = par_map(n_rx, |j| {
                let pass = pipeline.pass(&run, j, 1, Some(&plane));
                let k = done.fetch_add(1, Ordering::Relaxed) + 1;
                progress(format!("  {k:>2}/{n_rx} {}", run.rx[j].name));
                pass
            })?;
            for pass in passes {
                totals.push(pass.delay);
                frequencies.push(pass.frequency);
                details.push(pass.detail.unwrap_or_default());
            }
            stations = pipeline
                .codes
                .iter()
                .zip(&run.rx)
                .map(|(code, obs)| station(obs, code.clone(), t0, false))
                .collect::<Result<_>>()?;
            for (tx, _) in &run.tx {
                if let Some(j) = stations.iter().position(|s| s.name == tx.name) {
                    tx_index.push(j);
                    continue;
                }
                tx_index.push(stations.len());
                let code = tx.site().and_then(|s| s.station().code.clone());
                stations.push(station(tx, code.unwrap_or_else(|| tx.name.chars().take(2).collect()), t0, true)?);
                let (mut az, mut el) = (Vec::with_capacity(n), Vec::with_capacity(n));
                for &utc in &pipeline.epochs {
                    let point = ctx.pointing(tx, &run.target, utc, false)?;
                    az.push(point.az);
                    el.push(point.el);
                }
                tx_sky.push((az, el));
            }
        }

        // --- schedule and uplink history ------------------------------------------------------------------------
        let scans: Vec<Scan> = pipeline
            .exp
            .scans
            .iter()
            .map(|s| {
                let start = s.start.since(t0);
                Scan {
                    name: s.name.clone(),
                    t_start: start,
                    t_stop: start + s.stations.iter().map(|x| x.data_stop).fold(0.0, f64::max),
                    source: s.sources.first().cloned().unwrap_or_default(),
                    near_field: s.sources.iter().any(|x| is_target(x)),
                    stations: s
                        .stations
                        .iter()
                        .filter_map(|x| pipeline.codes.iter().position(|c| *c == x.code))
                        .collect(),
                }
            })
            .collect();
        let rows = pipeline.table.iter().flat_map(|t| &t.rows);
        let uplink: Vec<UplinkSegment> = rows
            .filter_map(|row| {
                let (start, stop) = (row.segment.start.since(t0), row.segment.end.since(t0));
                let station = tx_index[pipeline.ramps.iter().position(|(name, _)| *name == row.station)?];
                // what is received during the window left the ground up to two light times before it
                (stop > -2.0 * tg.light_time[0] - 600.0 && start < span).then_some(UplinkSegment {
                    station,
                    t_start: start,
                    t_stop: stop,
                    freq: row.segment.f0,
                    rate: row.segment.rate,
                })
            })
            .collect();
        let mut series: Vec<StationSeries> = Vec::new();
        for (j, d) in details.iter().enumerate() {
            // a sample is scheduled if a scan with the station overlaps the step around it, and on the target if
            // such a scan is on the target
            // ponytail: one flag per step: a step in which the array goes to the calibrator and back is on the
            // target throughout, with the uv point of its sample. Per-station data intervals if the uv tracks or
            // the beam are ever read to better than a step.
            let scheduled = |i: usize, on_target: bool| {
                let (lo, hi) = ((i as f64 - 0.5) * step, (i as f64 + 0.5) * step);
                let mine = |s: &&Scan| s.stations.contains(&j) && (s.near_field || !on_target);
                scans.iter().filter(mine).any(|s| s.t_start < hi && s.t_stop > lo)
            };
            let moves = |y: &&Vec<f64>| y.iter().any(|x| x.is_finite() && *x != 0.0);
            let terms = DOPPLER_TERMS.iter().zip(&d.doppler).filter(|(_, y)| moves(y));
            series.push(StationSeries {
                az: d.az.clone(),
                el: d.el.clone(),
                visible: (0..n).map(|i| d.el[i] > 0.0 && !tg.occulted[i]).collect(),
                scheduled: (0..n).map(|i| scheduled(i, false)).collect(),
                on_target: (0..n).map(|i| scheduled(i, true)).collect(),
                doppler: if has_uplink { d.shift.clone() } else { vec![] },
                terms: terms.map(|(name, y)| Term { name, y: y.clone() }).collect(),
                tx: d.tx.iter().map(|k| k.map(|k| tx_index[k])).collect(),
            });
        }
        for (az, el) in tx_sky {
            let j = series.len();
            let on_air = |i: usize| {
                let t = i as f64 * step;
                uplink.iter().any(|u| u.station == j && u.t_start <= t && t < u.t_stop)
            };
            series.push(StationSeries {
                visible: (0..n).map(|i| el[i] > 0.0 && !tg.occulted[i]).collect(),
                scheduled: (0..n).map(on_air).collect(),
                on_target: vec![false; n],
                az,
                el,
                doppler: vec![],
                terms: vec![],
                tx: vec![None; n],
            });
        }

        // --- baselines: differences of two stations for the same wavefront -------------------------------------
        progress(format!("{} baselines", n_rx * n_rx.saturating_sub(1) / 2));
        // b - a where NaN means "not modelled": zero against a modelled value, NaN against another NaN
        let minus = |a: &[f64], b: &[f64]| -> Vec<f64> {
            let zero = |x: f64| if x.is_nan() { 0.0 } else { x };
            a.iter()
                .zip(b)
                .map(|(a, b)| if a.is_nan() && b.is_nan() { f64::NAN } else { zero(*b) - zero(*a) })
                .collect()
        };
        let modelled = |pick: &dyn Fn(&Detail) -> &Vec<f64>| {
            details.iter().any(|d| pick(d).iter().any(|x| x.is_finite() && *x != 0.0))
        };
        let kept: Vec<bool> = (0..DELAY_TERMS).map(|k| modelled(&|d| &d.terms[k])).collect();
        let clocks = modelled(&|d| &d.clock);
        let mut baselines = Vec::with_capacity(n_rx * n_rx.saturating_sub(1) / 2);
        for a in 0..n_rx {
            for b in a + 1..n_rx {
                let (da, db) = (&details[a], &details[b]);
                let term = |k: usize| if kept[k] { minus(&da.terms[k], &db.terms[k]) } else { vec![] };
                baselines.push(Baseline {
                    a,
                    b,
                    delay: minus(&totals[a], &totals[b]),
                    terms: DelayTerms {
                        geometric: term(0),
                        curvature: term(1),
                        gravitational: term(2),
                        troposphere: term(3),
                        ionosphere: term(4),
                        axis_offset: term(5),
                        thermal: term(6),
                        antenna_gravity: term(7),
                        solar_plasma: term(8),
                        clock: if clocks { minus(&da.clock, &db.clock) } else { vec![] },
                    },
                    u: minus(&da.uvw[0], &db.uvw[0]),
                    v: minus(&da.uvw[1], &db.uvw[1]),
                    w: minus(&da.uvw[2], &db.uvw[2]),
                });
            }
        }

        // --- events -----------------------------------------------------------------------------------------------
        let at = |t: f64| t0.shift(t);
        let mut events = vec![];
        let mut push = |t: f64, kind: EventKind, text: String| {
            if (0.0..=span).contains(&t) {
                events.push(Event { t, kind, text });
            }
        };
        let codes_of = |js: &[usize]| {
            let mut names: Vec<&str> = js.iter().take(8).map(|&j| stations[j].code.as_str()).collect();
            if js.len() > 8 {
                names.push("…");
            }
            names.join(" ")
        };
        let exper = &pipeline.exp.name;
        if let Some(s) = scans.first() {
            let text = format!("{exper} starts: scan {} on {}, {} telescopes", s.name, s.source, s.stations.len());
            push(s.t_start, EventKind::Info, text);
        }
        // Who joins and who leaves the array: a station is in from its first scan to its last, breaks of up to
        // a quarter of an hour included. Changes at the same instant are one event.
        let mut changes: Vec<(f64, bool, usize)> = vec![];
        for j in 0..n_rx {
            let mut block: Option<(f64, f64)> = None;
            for s in scans.iter().filter(|s| s.stations.contains(&j)) {
                match &mut block {
                    Some((_, stop)) if s.t_start - *stop <= 900.0 => *stop = s.t_stop,
                    _ => {
                        changes.extend(block.map(|(_, stop)| (stop, false, j)));
                        changes.push((s.t_start, true, j));
                        block = Some((s.t_start, s.t_stop));
                    }
                }
            }
            changes.extend(block.map(|(_, stop)| (stop, false, j)));
        }
        changes.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut observing = 0;
        for group in changes.chunk_by(|a, b| a.0 == b.0) {
            let pick = |joins: bool| group.iter().filter(|c| c.1 == joins).map(|c| c.2).collect::<Vec<_>>();
            let (joined, left) = (pick(true), pick(false));
            observing = observing + joined.len() - left.len();
            let mut text = format!("array of {observing}");
            if !joined.is_empty() {
                text += &format!(" · in {}", codes_of(&joined));
            }
            if !left.is_empty() {
                text += &format!(" · out {}", codes_of(&left));
            }
            // the first and the last change are the start and the end of the experiment
            if group[0].0 > scans[0].t_start && group[0].0 < span {
                push(group[0].0, EventKind::Schedule, text);
            }
        }
        if let Some(first) = scans.iter().find(|s| s.near_field) {
            push(first.t_start, EventKind::Schedule, format!("first scan on {} ({})", tg.code, first.source));
        }
        for (j, st) in stations.iter().enumerate().take(n_rx) {
            let el = &series[j].el;
            for i in 1..n {
                if (el[i] > 0.0) != (el[i - 1] > 0.0) {
                    let (kind, what) = if el[i] > 0.0 { (EventKind::Aos, "rises") } else { (EventKind::Los, "sets") };
                    let az = series[j].az[i].to_degrees();
                    push(
                        i as f64 * step,
                        kind,
                        format!("{} {what} at {} ({}), az {az:.0}°", tg.code, st.code, st.name),
                    );
                }
            }
        }
        for w in uplink.windows(2) {
            let (a, b) = (&w[0], &w[1]);
            if a.station != b.station {
                let (from, to) = (&stations[a.station].name, &stations[b.station].name);
                push(b.t_start, EventKind::Uplink, format!("uplink {from} → {to}, {:.4} MHz", b.freq / 1e6));
            } else if b.rate != 0.0 && a.rate == 0.0 {
                let text = format!("{} sweeps the uplink, {:+.0} Hz/s", stations[b.station].name, b.rate);
                push(b.t_start, EventKind::Uplink, text);
            }
        }
        if center > 0 {
            let center_name = &bodies[center].name;
            // distance [m] of the spacecraft from a body at `t` seconds into the window
            let gap = |other: &dyn Fn(Epoch<Tdb>) -> Result<State>, t: f64| -> f64 {
                let e = tdb(at(t));
                match (worldline.state(e), other(e)) {
                    (Ok(a), Ok(b)) => (a.pos - b.pos).norm(),
                    _ => f64::INFINITY,
                }
            };
            // local minima of a distance, refined between the neighbouring samples: (time, distance)
            let minima = |d: &dyn Fn(f64) -> f64| -> Vec<(f64, f64)> {
                let coarse: Vec<f64> = (0..n).map(|i| d(i as f64 * step)).collect();
                (1..n - 1)
                    .filter(|&i| coarse[i] < coarse[i - 1] && coarse[i] <= coarse[i + 1])
                    .map(|i| argmin(d, (i - 1) as f64 * step, (i + 1) as f64 * step))
                    .collect()
            };
            for (t, d) in minima(&|t| gap(&center_at, t)) {
                push(t, EventKind::Geometry, format!("pericentre, {:.0} km above {center_name}", (d - radius) / 1e3));
            }
            let moons = known.iter().zip(&bodies).filter(|(_, b)| b.kind == BodyKind::Moon && b.parent == Some(center));
            for (&k, moon) in moons {
                for (t, d) in minima(&|t| gap(&|e| body(k, e), t)) {
                    if d < 5e5 {
                        let name = moon.name.to_uppercase();
                        push(t, EventKind::Key, format!("{name} FLY-BY, {:.1} km from its centre", d / 1e3));
                    } else if d < 3e6 {
                        push(t, EventKind::Geometry, format!("{} passes {} at {:.0} km", tg.code, moon.name, d / 1e3));
                    }
                }
            }
            for i in 1..n {
                if tg.occulted[i] != tg.occulted[i - 1] {
                    // bisect the change to a second
                    let (mut lo, mut hi) = ((i - 1) as f64 * step, i as f64 * step);
                    while hi - lo > 1.0 {
                        let t = (lo + hi) / 2.0;
                        if occulted(at(t), sample(&tg.light_time, t / step))? == tg.occulted[i] {
                            hi = t
                        } else {
                            lo = t
                        }
                    }
                    let text = match tg.occulted[i] {
                        true => format!("{} goes behind {center_name}", tg.code),
                        false => format!("{} out of occultation", tg.code),
                    };
                    push(hi, EventKind::Geometry, text);
                }
            }
        }
        push(span, EventKind::Info, format!("{exper} ends"));
        events.sort_by(|a, b| a.t.total_cmp(&b.t));

        // --- where the numbers come from --------------------------------------------------------------------------
        let p = ctx.provenance();
        let store = store(&pipeline.config)?;
        let listed = store.list().unwrap_or_default();
        let short = |sha: &str| sha[..12.min(sha.len())].to_string();
        let mut data: Vec<DataRow> = p
            .files
            .iter()
            .map(|f| {
                let managed = |c: &&doppio::doppio_data::Cached| {
                    c.entry.path == f.path || c.entry.inflated.as_deref() == Some(&f.path)
                };
                let entry = listed.iter().find(managed);
                let host = f.url.as_deref().and_then(|u| u.split('/').nth(2)).unwrap_or("placed by hand");
                let host = if f.url.as_deref().is_some_and(|u| u.starts_with("bundled")) { "bundled" } else { host };
                let fetched = entry.map_or(String::new(), |c| format!(" · fetched {}", c.entry.fetched_utc));
                DataRow {
                    kind: f.role.clone(),
                    name: f.path.clone(),
                    detail: format!("{} · {host}", &short(&f.sha256)[..8]),
                    more: format!("sha256 {} · {}{fetched}", f.sha256, f.url.as_deref().unwrap_or("placed by hand")),
                    bytes: std::fs::metadata(store.root().join(&f.path)).map_or(0, |m| m.len()),
                    status: if entry.is_some() { DataStatus::Ok } else { DataStatus::Local },
                }
            })
            .collect();
        let input = |kind: &str, path: &Path, detail: String| DataRow {
            kind: kind.into(),
            name: file_name(path),
            detail,
            more: "given on the command line".into(),
            bytes: std::fs::metadata(path).map_or(0, |m| m.len()),
            status: DataStatus::Local,
        };
        let schedule =
            format!("{} scans, {} stations, {} sources", scans.len(), pipeline.exp.stations.len(), sources.len());
        data.push(input("schedule (VEX)", &opts.vex, schedule));
        if let (Some(path), Some(table)) = (&opts.uplink, &pipeline.table) {
            let detail = format!("{} rows in the window, stations {}", uplink.len(), table.stations().join(" "));
            data.push(input("uplink table", path, detail));
        }
        if let Some(path) = &opts.config {
            data.push(input("configuration", path, format!("sha256 {}…", short(&p.config_sha256))));
        }
        let mut notes = vec![
            format!("data store {} · configuration sha256 {}", store.root().display(), short(&p.config_sha256)),
            format!(
                "delays: wavefront at the geocentre at the sample time, group sign, dispersive terms at {:.3} MHz",
                downlink_freq / 1e6
            ),
        ];
        for (what, list) in [
            ("without ocean loading (no coefficients)", &p.stations_without_ocean_loading),
            ("on the GPT3 climatology (not in the troposphere site product)", &p.stations_on_gpt3),
            ("without axis offset and thermal deformation (mount unknown)", &p.stations_without_axis_offset),
        ] {
            if !list.is_empty() {
                notes.push(format!("stations {what}: {}", list.join(", ")));
            }
        }
        let from_vex = p.station_coordinates.iter().filter(|(_, origin)| origin.starts_with("VEX"));
        notes.extend(from_vex.map(|(station, origin)| format!("{station}: {origin}")));
        notes.extend(p.notes.iter().cloned());
        if !scans.iter().any(|s| s.near_field) {
            notes.push(format!(
                "no scan source was taken as {target}: map the pointings with --near-field 'PATTERN'; the sources are {}",
                sources.join(", ")
            ));
        }
        if !has_uplink {
            notes.push("no uplink table (--uplink FILE): no Doppler".into());
        }

        let defects = legacy::DEFECTS.iter().map(|d| LegacyDefect {
            id: d.id.into(),
            name: d.title.into(),
            location: d.location.into(),
            description: d.effect.into(),
            affects: match d.affects {
                legacy::Affects::Delay => "delay",
                legacy::Affects::Doppler => "Doppler",
                legacy::Affects::Both => "delay, Doppler",
            }
            .into(),
            measured: Measured::Pending,
        });
        progress(format!(
            "scene ready: {} baselines, {} events, {} data files",
            baselines.len(),
            events.len(),
            data.len()
        ));
        let scene = Scene {
            meta: Meta {
                experiment: exper.clone(),
                description: pipeline.exp.description.clone().unwrap_or_default(),
                source: format!("doppio {} · {}", p.doppio_version, p.ephemeris),
                synthetic: false,
                doppler_mode: if has_uplink { "3-way".into() } else { "no uplink table".into() },
                band: band(downlink_freq),
                uplink_freq,
                downlink_freq,
                turnaround: ratio,
                subband,
                notes,
            },
            time: TimeGrid { epoch_unix: unix(t0), step, n },
            bodies,
            target: tg,
            earth: sun,
            stations,
            station_series: series,
            baselines,
            uplink,
            scans,
            events,
            defects: defects.collect(),
            coarse: n.div_ceil(COARSE_SAMPLES),
            data,
        };
        pipeline.modern = (totals, frequencies);
        Ok((pipeline, scene))
    }
}

/// A scene station from an observer.
fn station(obs: &Observer, code: String, t0: Epoch<Utc>, uplink_only: bool) -> Result<Station> {
    let site = obs.site().ok_or_else(|| Error::Other(format!("{} is not a ground station", obs.name)))?;
    let (g, xyz) = (site.geodetic(), site.station().itrs_position(t0.to_tt())?);
    Ok(Station {
        name: obs.name.clone(),
        code,
        origin: site.station().provenance.clone(),
        xyz: [xyz.x, xyz.y, xyz.z],
        lat: g.lat,
        lon: g.lon,
        height: g.height,
        min_el: 0.0,
        uplink_only,
    })
}
