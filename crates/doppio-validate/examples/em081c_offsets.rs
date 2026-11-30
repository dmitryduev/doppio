//! EM081c (Venus Express, EVN, 2011-03-28): which model errors can have produced the position
//! offset of Duev et al. 2012 (A&A 541, A43, Fig. 10: X ~ +0.05 km, Y ~ +1.2 km on the sky)?
//!
//! The experiment is rebuilt from its VEX file. For every candidate cause the phase delays
//! (geocentre -> station) of the spacecraft and of the phase-reference calibrator J2211-1328 are
//! computed with the reference model (DE440, ITRF2020, 20 C04, VMF3, CODE maps, final ESOC orbit,
//! ICRF3 calibrator position) and with the candidate model. The change of the differential delay,
//! `D = d(tau_sc) - d(tau_cal)`, is fitted per epoch over the stations of the array with the
//! near-field Jacobian (eq. 33 of the paper, unweighted, all baselines). The fit `s` is where the
//! candidate model puts the spacecraft relative to the reference model. An analysis made with the
//! candidate model then reports `o = measured - a priori = -s` if the reference model is the
//! truth: `o` is what the tables give, as (dRA cos Dec, dDec) [mas] and (X, Y) [km] at the
//! spacecraft. "target only" is the same with `D = d(tau_sc)`: the cause sits in the spacecraft
//! chain alone. The "two chains" rows pair the spacecraft delays of one model with the calibrator
//! delays of another (a calibrator correlated with a different delay model).
//!
//! usage: DOPPIO_DATA=<store> cargo run -p doppio-validate --example em081c_offsets
//! Writes docs/verification/em081c_offsets.json and prints the tables of em081c_offsets.md.
//! The store needs the EM081c files of `cargo run -p doppio --example fetch`.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use doppio::config::{IonosphereModel, StationCatalogue, TroposphereModel};
use doppio::doppio_ephem::{KernelBody, Kernels, TableOptions, TabulatedOrbit, compare};
use doppio::doppio_io::Experiment;
use doppio::doppio_model::uvw::sky_basis;
use doppio::legacy::{Affects, DEFECTS};
use doppio::{Config, Context, DelayModel, SpacecraftConfig, Target};
use doppio_core::constants::{ARCSEC, AU, C, DEG, L_G, MAS};
use doppio_core::{Body, Ephemeris, Epoch, Error, Result, State, Tdb, Utc, Vec3, Worldline};
use doppio_validate::lsq;
use serde_json::{Value, json};

const PS: f64 = 1e-12;
/// Stations whose phases entered the positions of Fig. 10. Not used there: Hh (clock-rate
/// anomaly), Sc (2-pi ambiguities); Ft is in the schedule but not in the paper.
const CODES: [&str; 8] = ["On", "Wz", "Ma", "Mc", "Ys", "Mh", "Sv", "Zc"];
const N: usize = CODES.len();
/// VEX X-band carrier [Hz] (7 MHz into the 8411.99 MHz band, Fig. 7 of the paper).
const CARRIER: f64 = 8.419e9;
const ORBIT: &str = "esa/VENUS-EXPRESS/spk/ORVV_T19_110301000000_00357.BSP";
/// Fig. 10, centre of the 3-sigma ellipse of the full time range, read by eye
/// (.notes/paper-2012.md sec. 3): (X, Y) [km], taken as measured minus a priori, +Y north.
const PUBLISHED_KM: [f64; 2] = [0.05, 1.2];
/// "Best-calibrated" time range of Fig. 10 [UTC hours], read by eye.
const BEST: (f64, f64) = (9.45, 10.65);

/// (RA, Dec) [rad] of a southern source from h m s, d ' ".
fn south(h: f64, m: f64, s: f64, d: f64, am: f64, asec: f64) -> (f64, f64) {
    ((h + m / 60.0 + s / 3600.0) * 15.0 * DEG, -(d + am / 60.0 + asec / 3600.0) * DEG)
}

/// One epoch of a spacecraft scan.
struct Obs {
    utc: Epoch<Utc>,
    /// UTC hour of 2011-03-28.
    hour: f64,
    scan: usize,
    /// Which of `CODES` the schedule has in this scan.
    scheduled: [bool; N],
}

/// The array as scheduled.
fn scheduled(o: &Obs, i: usize) -> bool {
    o.scheduled[i]
}

/// The array of Fig. 9 of the paper (20-minute images centred on 09:05, 09:30, 09:55, 10:20,
/// 10:45): Ys joined with the 15th scan, Sv is gone in the 09:55 image, Mh in the 10:20 one, Zc in
/// the 10:45 one. A station counts until the start of the first image without it.
fn fig9(o: &Obs, i: usize) -> bool {
    o.scheduled[i]
        && match CODES[i] {
            "Ys" => o.hour >= 9.0 + 16.0 / 60.0,
            "Sv" => o.hour < 9.75,
            "Mh" => o.hour < 10.0 + 10.0 / 60.0,
            "Zc" => o.hour < 10.0 + 35.0 / 60.0,
            _ => true,
        }
}

/// Phase delays geocentre -> station [s] of one model, per epoch and station.
struct Run {
    sc: Vec<[f64; N]>,
    cal: Vec<[f64; N]>,
    /// Stations whose troposphere is the GPT3 climatology (the site product lacks them).
    gpt3: Vec<String>,
}

/// What the reference model provides besides delays.
struct Geometry {
    /// d(tau)/d(RA cos Dec), d(tau)/d(Dec) of the spacecraft [s/rad].
    jac: Vec<[[f64; 2]; N]>,
    /// Geocentric distance of the spacecraft [m].
    rho: Vec<f64>,
    /// Elevation [rad] and slant tropospheric delay [s] of spacecraft and calibrator.
    el: Vec<[[f64; 2]; N]>,
    tropo: Vec<[[f64; 2]; N]>,
}

/// Where the spacecraft worldline comes from.
enum Sc {
    /// The `[[spacecraft]]` of the configuration: ESOC orbit about Venus on the run's ephemeris.
    Mission,
    /// The ESOC orbit on another planetary ephemeris: a barycentric state as ESOC's TASC service
    /// delivered it, used with the Earth of the run's ephemeris.
    Pool(&'static str),
    /// A raw ESOC orbit file version (excerpt), about Venus on the run's ephemeris.
    Esoc(&'static str),
    /// The mission orbit displaced by a constant BCRS vector [m]: the estimator check.
    Shifted(Vec3),
}

struct Shifted {
    inner: Arc<dyn Worldline>,
    by: Vec3,
}

impl Worldline for Shifted {
    fn state(&self, tdb: Epoch<Tdb>) -> Result<State> {
        let s = self.inner.state(tdb)?;
        Ok(State { pos: s.pos + self.by, vel: s.vel })
    }
}

struct Job {
    obs: Vec<Obs>,
    /// Catalogue names of `CODES`.
    sites: Vec<String>,
    span: (Epoch<Utc>, Epoch<Utc>),
    store: PathBuf,
}

/// The default configuration with Venus Express from the ESA SPICE Service, offline.
fn base() -> Config {
    let mut c = Config::default();
    c.data.offline = true;
    c.spacecraft.push(SpacecraftConfig { name: "vex".into(), mission: Some("vex".into()), ..Default::default() });
    c
}

/// A kernel pool of one planetary ephemeris plus the ESOC orbit.
fn pool(store: &Path, planets: &str) -> Result<Kernels> {
    let mut k = Kernels::new();
    k.load(store.join(format!("kernels/{planets}.bsp")))?;
    k.load(store.join(ORBIT))?;
    Ok(k)
}

/// One block of a raw ESOC Flight Dynamics orbit file (excerpt written by
/// tools/oracle/em081c_esoc_orbits.py) as a Venus-centred table. Records are
/// `epoch(TDB) x y z vx vy vz` [km, km/s]; the indented lines between them are derivative
/// records and are skipped, as pypride did.
fn esoc_orbit(version: &str, eph: Arc<dyn Ephemeris>) -> Result<TabulatedOrbit> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("tests/data/em081c/ORVV_{version}.excerpt"));
    let text = std::fs::read_to_string(&path)?;
    let (mut epochs, mut states) = (Vec::new(), Vec::new());
    for line in text.lines().filter(|l| l.starts_with("20")) {
        let mut fields = line.split_whitespace();
        epochs.push(Epoch::<Tdb>::parse(fields.next().unwrap_or_default())?);
        let v: Vec<f64> = fields.filter_map(|x| x.replace('D', "E").parse::<f64>().ok()).map(|x| x * 1e3).collect();
        if v.len() != 6 {
            return Err(Error::Other(format!("{}: not an orbit record: {line}", path.display())));
        }
        states.push(State { pos: Vec3::new(v[0], v[1], v[2]), vel: Vec3::new(v[3], v[4], v[5]) });
    }
    TabulatedOrbit::from_states(Body::VENUS, &epochs, &states, eph, TableOptions::default())
}

impl Job {
    fn target(&self, ctx: &Context, sc: &Sc) -> Result<Target> {
        let mission = || match ctx.target("vex")? {
            Target::Body { worldline, .. } => Ok(worldline),
            Target::Source { .. } => Err(Error::Other("vex is not a body".into())),
        };
        let line: Arc<dyn Worldline> = match sc {
            Sc::Mission => mission()?,
            Sc::Pool(planets) => Arc::new(KernelBody::new(Arc::new(pool(&self.store, planets)?), Body::VEX)),
            Sc::Esoc(version) => Arc::new(esoc_orbit(version, ctx.ephemeris().clone())?),
            Sc::Shifted(by) => Arc::new(Shifted { inner: mission()?, by: *by }),
        };
        Ok(Target::body("vex", line))
    }

    /// Delays of spacecraft and calibrator at every epoch for every station of `CODES`.
    // ponytail: the calibrator model is evaluated at the spacecraft epochs, not at its own scans
    // 2 minutes away and interpolated: exact for the smooth model differences fitted here.
    fn delays(&self, ctx: &Context, sc: &Target, cal: &Target, f: f64, group: bool) -> Result<(Run, Geometry)> {
        let gc = ctx.geocentre();
        let stations = self.sites.iter().map(|s| ctx.observer(s)).collect::<Result<Vec<_>>>()?;
        let mut run = Run { sc: Vec::new(), cal: Vec::new(), gpt3: Vec::new() };
        let mut g = Geometry { jac: Vec::new(), rho: Vec::new(), el: Vec::new(), tropo: Vec::new() };
        for o in &self.obs {
            let (mut s, mut c, mut jac, mut rho) = ([0.0; N], [0.0; N], [[0.0; 2]; N], 0.0);
            let (mut el, mut tropo) = ([[0.0; 2]; N], [[0.0; 2]; N]);
            for (i, station) in stations.iter().enumerate() {
                let d = ctx.delay(&gc, station, sc, o.utc, Some(f))?;
                let q = ctx.delay(&gc, station, cal, o.utc, Some(f))?;
                // carrier phases follow the phase delay; `group` is the legacy sign error
                (s[i], c[i]) = if group { (d.total, q.total) } else { (d.phase_delay(), q.phase_delay()) };
                let p = d.partials.ok_or_else(|| Error::Other("no near-field partials".into()))?;
                jac[i] = [p.d_ra_cosdec / C, p.d_dec / C];
                el[i] = [d.station2.el, q.station2.el];
                tropo[i] = [d.troposphere, q.troposphere];
                if let DelayModel::NearField(nf) = &d.model {
                    rho = C * nf.leg1.geometric;
                }
            }
            run.sc.push(s);
            run.cal.push(c);
            g.jac.push(jac);
            g.el.push(el);
            g.tropo.push(tropo);
            g.rho.push(rho);
        }
        run.gpt3 = ctx.provenance().stations_on_gpt3;
        Ok((run, g))
    }

    /// The delays of a model variant. `cal`: calibrator position (RA, Dec) [rad], else ICRF3.
    fn run(&self, config: Config, sc: Sc, cal: Option<(f64, f64)>, f: f64, group: bool) -> Result<Run> {
        let ctx = Context::new(config, self.span.0, self.span.1)?;
        let cal = match cal {
            Some((ra, dec)) => Target::source("J2211-1328", ra, dec),
            None => ctx.target("2208-137")?,
        };
        Ok(self.delays(&ctx, &self.target(&ctx, &sc)?, &cal, f, group)?.0)
    }
}

/// The offset an analysis would report, from station delay changes.
struct Offset {
    /// Mean of the per-epoch solutions (dRA cos Dec, dDec) [mas]: all epochs, the best-calibrated
    /// range, and the epochs after 10:51 UTC (five-station array).
    mean: [f64; 2],
    best: [f64; 2],
    late: [f64; 2],
    /// Extremes of the per-scan means [mas].
    lo: [f64; 2],
    hi: [f64; 2],
    /// Mean over epochs of (X, Y) [km] at the spacecraft.
    km: [f64; 2],
    /// RMS of the delay changes about the per-epoch station mean, before and after the fit [ps].
    rms: [f64; 2],
    /// Per-scan means [mas].
    scans: Vec<[f64; 2]>,
}

/// Fit `d` [s] (per epoch and station, geocentre -> station) with the Jacobian, per epoch over
/// the stations `array` admits, and return the offset `o = -s` (see the module doc). The mean
/// over the stations is removed from delays and partials: that is the unweighted fit of all
/// baselines of eq. 33 (sum over i<j of (x_j - x_i)^2 = n * sum over i of (x_i - mean)^2).
fn offset(d: &[[f64; N]], g: &Geometry, obs: &[Obs], array: fn(&Obs, usize) -> bool) -> Result<Offset> {
    let (mut all, mut km, mut ss) = (Vec::new(), [0.0; 2], [0.0; 2]);
    let mut rows = 0.0;
    for (e, o) in obs.iter().enumerate() {
        let on: Vec<usize> = (0..N).filter(|&i| array(o, i)).collect();
        let n = on.len() as f64;
        let mean = |f: &dyn Fn(usize) -> f64| on.iter().map(|&i| f(i)).sum::<f64>() / n;
        let (md, mj) = (mean(&|i| d[e][i]), [mean(&|i| g.jac[e][i][0]), mean(&|i| g.jac[e][i][1])]);
        let y: Vec<f64> = on.iter().map(|&i| d[e][i] - md).collect();
        let a: Vec<f64> = on.iter().flat_map(|&i| [g.jac[e][i][0] - mj[0], g.jac[e][i][1] - mj[1]]).collect();
        let fit = lsq::solve(&a, &y, &vec![PS; y.len()], 2)?;
        let x = [-fit.x[0] / MAS, -fit.x[1] / MAS];
        for k in 0..2 {
            km[k] += x[k] * MAS * g.rho[e] / 1e3 / obs.len() as f64;
        }
        ss[0] += y.iter().map(|v| v * v).sum::<f64>();
        ss[1] += fit.residuals.iter().map(|v| v * v).sum::<f64>();
        rows += n;
        all.push(x);
    }
    let mean = |keep: &dyn Fn(&Obs) -> bool| {
        let sel: Vec<&[f64; 2]> = obs.iter().zip(&all).filter(|(o, _)| keep(o)).map(|(_, x)| x).collect();
        [0, 1].map(|k| sel.iter().map(|x| x[k]).sum::<f64>() / sel.len() as f64)
    };
    let n_scans = obs.last().map_or(0, |o| o.scan + 1);
    let scans: Vec<[f64; 2]> = (0..n_scans).map(|s| mean(&|o| o.scan == s)).collect();
    let fold = |f: fn(f64, f64) -> f64, init: f64| [0, 1].map(|k| scans.iter().fold(init, |m, x| f(m, x[k])));
    Ok(Offset {
        mean: mean(&|_| true),
        best: mean(&|o| (BEST.0..=BEST.1).contains(&o.hour)),
        late: mean(&|o| o.hour > 10.85),
        lo: fold(f64::min, f64::INFINITY),
        hi: fold(f64::max, f64::NEG_INFINITY),
        km,
        rms: [(ss[0] / rows).sqrt() / PS, (ss[1] / rows).sqrt() / PS],
        scans,
    })
}

/// Can the cause have been in the 2012 processing (Matlab VINT)? Judged from the equations and
/// the text of the paper; the reasoning is in docs/verification/em081c_offsets.md.
fn in_2012(id: &str) -> &'static str {
    match id {
        "double-shapiro" => "no: eqs. 13-20 add no gravitational term to T2-T1, and the size excludes it",
        "no-simultaneity" => "yes: eqs. 4-6 and 20 have no simultaneity shift of station 2",
        "earth-shapiro" => {
            "possible: eqs. 12 and 14 are singular for a geocentric station, the special case is not described"
        }
        "ocean-tides-iers2010" => "yes if sub-daily EOP were applied: IERS 2010 was the model of the time",
        "eop-c04-05" | "eop-c04-08" => "possible: both series existed in 2011",
        "eop-c04-14" => "no: released in 2017 (pypride only)",
        "single-f64-jd" => "unknown: a detail of the ephemeris reader",
        "planet-centre-barycentre" => "yes, and exact for Venus",
        "site-epoch-2000" => "catalogue possible; the epoch defect unlikely (eq. 2 names 1997.0 and 2000.0)",
        "ionex-igs" => "yes: the paper names IGS maps",
        "tropo-vmf1" => "no for EM081c (ECMWF ray tracing was used); VMF1 is the paper's other option",
        _ => "possible: not described in the paper",
    }
}

fn round(x: [f64; 2]) -> [f64; 2] {
    x.map(|v| (v * 1e4).round() / 1e4)
}

fn two(x: [f64; 2]) -> String {
    format!("{:+.3}, {:+.3}", x[0], x[1])
}

fn main() -> Result<()> {
    let store = std::env::var_os("DOPPIO_DATA").map(PathBuf::from);
    let store = store.ok_or_else(|| Error::Missing("DOPPIO_DATA: the data store with the EM081c files".into()))?;
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).ancestors().nth(2).expect("workspace root");
    let exp = Experiment::parse(&std::fs::read_to_string(root.join("crates/doppio-io/tests/data/em081c.vex"))?)?;

    // the 38 spacecraft scans (pointings V0853 .. V1121), four epochs 30 s apart in each
    let mut obs = Vec::new();
    for (k, scan) in exp.scans.iter().filter(|s| s.sources.iter().any(|n| n.starts_with('V'))).enumerate() {
        let scheduled = CODES.map(|c| scan.stations.iter().any(|s| s.code == c));
        for i in 0..4 {
            let utc = scan.start.shift(15.0 + 30.0 * i as f64);
            obs.push(Obs { utc, hour: utc.sec() / 3600.0, scan: k, scheduled });
        }
    }
    let sites = CODES.iter().map(|c| Ok(exp.station(c)?.site_name.clone())).collect::<Result<Vec<_>>>()?;
    let job = Job { obs, sites, span: doppio::experiment_span(&exp)?, store };
    let (obs, n_obs) = (&job.obs, job.obs.len());

    // ---- reference model and geometry
    let ctx = Context::new(base(), job.span.0, job.span.1)?;
    let (vex, cal) = (job.target(&ctx, &Sc::Mission)?, ctx.target("2208-137")?);
    let (reference, g) = job.delays(&ctx, &vex, &cal, CARRIER, false)?;
    let mid = obs[n_obs / 2].utc;
    let p = ctx.pointing(&ctx.geocentre(), &vex, mid, false)?;
    let Target::Source { k: k_cal, .. } = &cal else { return Err(Error::Other("calibrator is not a source".into())) };
    let angle = |a: Vec3, b: Vec3| a.cross(b).norm().atan2(a.dot(b));
    let separation = angle(Vec3::from_lon_lat(p.ra, p.dec), *k_cal);
    // the schedule's pointings (J2000) against the model: largest distance from Venus and from VEX
    let venus = ctx.target("venus")?;
    let mut pointing = [0.0f64; 2];
    for scan in exp.scans.iter().filter(|s| s.sources[0].starts_with('V')) {
        let (source, at) = (exp.source(&scan.sources[0])?, scan.start.shift(60.0));
        for (k, body) in [&venus, &vex].into_iter().enumerate() {
            let q = ctx.pointing(&ctx.geocentre(), body, at, false)?;
            let d = angle(Vec3::from_lon_lat(source.ra, source.dec), Vec3::from_lon_lat(q.ra, q.dec));
            pointing[k] = pointing[k].max(d / ARCSEC);
        }
    }
    let rho = g.rho.iter().sum::<f64>() / n_obs as f64;
    let km_per_mas = MAS * rho / 1e3;
    let published = [PUBLISHED_KM[0] / km_per_mas, PUBLISHED_KM[1] / km_per_mas];
    let prov = ctx.provenance();
    println!(
        "EM081c: {} epochs in {} spacecraft scans, {} .. {}",
        n_obs,
        obs[n_obs - 1].scan + 1,
        obs[0].utc,
        obs[n_obs - 1].utc
    );
    println!(
        "VEX at {mid}: RA {:.5} h, Dec {:.5} deg (astrometric, geocentre), {:.4} au, 1 mas = {:.1} m; calibrator \
         {:.3} deg away",
        p.ra / DEG / 15.0,
        p.dec / DEG,
        rho / AU,
        km_per_mas * 1e3,
        separation / DEG
    );
    println!(
        "schedule pointings: within {:.1} arcsec of Venus, {:.1} arcsec of VEX; published (X, Y) = ({:+.2}, {:+.2}) km = ({:+.2}, \
         {:+.2}) mas; reference troposphere on GPT3 for {:?}, no ocean loading for {:?}, no axis offset for {:?}",
        pointing[0],
        pointing[1],
        PUBLISHED_KM[0],
        PUBLISHED_KM[1],
        published[0],
        published[1],
        prov.stations_on_gpt3,
        prov.stations_without_ocean_loading,
        prov.stations_without_axis_offset
    );
    println!(
        "\n| station | elevation VEX, first / last [deg] | calibrator, first / last [deg] | in the Fig. 9 array [UTC h] |\n|---|---|---|---|"
    );
    let mut stations = Vec::new();
    for (i, code) in CODES.iter().enumerate() {
        let on: Vec<usize> = (0..n_obs).filter(|&e| fig9(&obs[e], i)).collect();
        let (a, b) = (on[0], on[on.len() - 1]);
        let deg = |e: usize, k: usize| g.el[e][i][k] / DEG;
        println!(
            "| {code} ({}) | {:.1} / {:.1} | {:.1} / {:.1} | {:.2} - {:.2} |",
            job.sites[i],
            deg(a, 0),
            deg(b, 0),
            deg(a, 1),
            deg(b, 1),
            obs[a].hour,
            obs[b].hour
        );
        stations.push(json!({"code": code, "name": job.sites[i], "from_h": obs[a].hour, "until_h": obs[b].hour,
            "el_vex_deg": [deg(a, 0), deg(b, 0)], "el_cal_deg": [deg(a, 1), deg(b, 1)],
            "coordinates": prov.station_coordinates.get(&job.sites[i])}));
    }

    // ---- the table. A row is the change (candidate - reference) of the spacecraft and of the
    // calibrator delays; `add` returns the differential offset for the scenario arithmetic.
    type Change = (Vec<[f64; N]>, Vec<[f64; N]>, Vec<String>);
    let change = |config: Config, sc: Sc, cal: Option<(f64, f64)>, f: f64, group: bool| -> Result<Change> {
        let r = job.run(config, sc, cal, f, group)?;
        let minus =
            |a: &[[f64; N]], b: &[[f64; N]]| (0..n_obs).map(|e| std::array::from_fn(|i| a[e][i] - b[e][i])).collect();
        Ok((minus(&r.sc, &reference.sc), minus(&r.cal, &reference.cal), r.gpt3))
    };
    let vary = |edit: &dyn Fn(&mut Config), sc: Sc| {
        let mut c = base();
        edit(&mut c);
        change(c, sc, None, CARRIER, false)
    };
    let mut table: Vec<Value> = Vec::new();
    println!(
        "\n| group | cause | offset dRA*, dDec [mas] | X, Y [km] | best range [mas] | after 10:51 [mas] | per-scan range [mas] | target only [mas] | rms before / after [ps] |\n|---|---|---|---|---|---|---|---|---|"
    );
    let mut add = |group: &str, cause: &str, in_2012: &str, change: Result<Change>| -> Option<[f64; 2]> {
        let fits = change.and_then(|(sc, cal, gpt3)| {
            let diff: Vec<[f64; N]> = (0..n_obs).map(|e| std::array::from_fn(|i| sc[e][i] - cal[e][i])).collect();
            // mean change of the differential delay per station, about the mean over the stations [ps]
            let per: Vec<f64> = (0..N).map(|i| diff.iter().map(|r| r[i]).sum::<f64>() / n_obs as f64 / PS).collect();
            let all = per.iter().sum::<f64>() / N as f64;
            let per: Vec<f64> = per.iter().map(|x| ((x - all) * 100.0).round() / 100.0).collect();
            let fit = |d: &[[f64; N]], array| offset(d, &g, obs, array);
            Ok((fit(&diff, fig9)?, fit(&sc, fig9)?, fit(&diff, scheduled)?, gpt3, per))
        });
        match fits {
            Ok((d, t, s, gpt3, per)) => {
                println!(
                    "| {group} | {cause} | {} | {} | {} | {} | {:+.3}..{:+.3}, {:+.3}..{:+.3} | {} | {:.2} / {:.2} |",
                    two(d.mean),
                    two(d.km),
                    two(d.best),
                    two(d.late),
                    d.lo[0],
                    d.hi[0],
                    d.lo[1],
                    d.hi[1],
                    two(t.mean),
                    d.rms[0],
                    d.rms[1]
                );
                table.push(json!({"group": group, "cause": cause, "in_2012": in_2012,
                    "offset_mas": round(d.mean), "offset_km": round(d.km), "best_range_mas": round(d.best),
                    "after_1051_mas": round(d.late), "scan_min_mas": round(d.lo), "scan_max_mas": round(d.hi),
                    "target_only_mas": round(t.mean), "scheduled_array_mas": round(s.mean), "rms_ps": round(d.rms),
                    "station_mean_ps": per, "stations_on_gpt3": gpt3, "per_scan_mas": d.scans.iter().map(|&x| round(x)).collect::<Vec<_>>()}));
                Some(d.mean)
            }
            Err(e) => {
                println!("| {group} | {cause} | failed: {e} | | | | | | |");
                table.push(json!({"group": group, "cause": cause, "in_2012": in_2012, "error": e.to_string()}));
                None
            }
        }
    };

    // estimator check: a spacecraft displaced by +1 mas east, then +1 mas north, must come back as
    // an a priori error of exactly that, i.e. as o = (-1, 0) and (0, -1) mas
    let tdb = ctx.ephemeris().tdb(mid.to_tt());
    let Target::Body { worldline, .. } = &vex else { unreachable!() };
    let from_gc = worldline.state(tdb)?.pos - ctx.ephemeris().state(Body::EARTH, tdb)?.pos;
    let (east, north, _) = sky_basis(from_gc);
    let mut check = Vec::new();
    for (name, dir, want) in [("east", east, [-1.0, 0.0]), ("north", north, [0.0, -1.0])] {
        let by = dir * (from_gc.norm() * MAS);
        let got = add("check", &format!("spacecraft displaced 1 mas {name}"), "-", vary(&|_| (), Sc::Shifted(by)));
        let got = got.ok_or_else(|| Error::Other("estimator check failed to run".into()))?;
        assert!((got[0] - want[0]).abs() < 2e-3 && (got[1] - want[1]).abs() < 2e-3, "estimator: {got:?} for {want:?}");
        check.push(json!({"displaced": name, "recovered_offset_mas": round(got)}));
    }

    // planetary ephemerides
    let planets = |de: &'static str, sc: Sc| vary(&|c| c.ephemeris.planets = de.into(), sc);
    let eph = "possible: the DE version is not stated";
    let de405 = add("ephemeris", "DE405 for planets, Earth and spacecraft", eph, planets("de405", Sc::Mission));
    let de421 = add("ephemeris", "DE421 for planets, Earth and spacecraft", eph, planets("de421", Sc::Mission));
    let tasc = "possible: barycentric spacecraft state from ESOC (footnote 4), Earth from a local DE file";
    let mixed =
        add("ephemeris", "spacecraft on DE405 (ESOC), Earth on DE421", tasc, planets("de421", Sc::Pool("de405")));
    // regression: the direction of Venus alone gives (+0.1455, -0.8171) mas (doppio-ephem `compare`)
    assert!(mixed.is_some_and(|o| (o[0] - 0.1455).abs() < 0.005 && (o[1] + 0.8171).abs() < 0.005), "{mixed:?}");
    add(
        "ephemeris",
        "spacecraft on DE421, Earth on DE405",
        "no: no such code path",
        planets("de405", Sc::Pool("de421")),
    );

    // every delay-relevant defect of the legacy registry, one at a time
    let skip = [
        ("lagrange-tables", "tabulated orbits only; 4.5e-5 m on the ESOC nodes of this day (doppio-ephem)"),
        ("dec-sign", "no source of EM081c lies in -1 deg < Dec < 0"),
        ("del-negate-phase", "the .del phase column is zero"),
        ("ephemeris-de405", "see the ephemeris rows"),
        ("ephemeris-de421", "see the ephemeris rows"),
    ];
    let legacy_f = exp.legacy_mode_frequency(&exp.scans[2].mode)?;
    let (mut single, mut not_run) = (std::collections::BTreeMap::new(), Vec::new());
    for d in DEFECTS.iter().filter(|d| d.affects != Affects::Doppler) {
        if let Some((_, why)) = skip.iter().find(|(id, _)| *id == d.id) {
            not_run.push(json!({"cause": d.id, "why": why}));
            continue;
        }
        let mut c = base();
        c.enable_legacy(d.id)?;
        let f = if d.id == "mode-frequency" { legacy_f } else { CARRIER };
        if let Some(o) = add("legacy defect", d.id, in_2012(d.id), change(c, Sc::Mission, None, f, false)) {
            single.insert(d.id, o);
        }
    }

    let glo = |c: &mut Config| c.stations.catalogue = StationCatalogue::LegacyGlo;
    let catalogue = "possible: the catalogue is not named";
    add(
        "stations",
        "pypride glo.sit coordinates (2005-2008 solutions) at their own epochs",
        catalogue,
        vary(&glo, Sc::Mission),
    );

    // propagation media beyond the registry
    let media = "possible: neither the sign nor the use of the ionosphere on phases is stated";
    add(
        "media",
        "ionosphere applied to carrier phases with the group sign",
        media,
        change(base(), Sc::Mission, None, CARRIER, true),
    );
    add("media", "no ionosphere applied", media, vary(&|c| c.media.ionosphere = IonosphereModel::Off, Sc::Mission));
    let sens = "sensitivity: the paper used ECMWF ray tracing, which is not reproduced here";
    add(
        "media",
        "troposphere from the GPT3 climatology instead of VMF3",
        sens,
        vary(&|c| c.media.troposphere = TroposphereModel::Gpt3, Sc::Mission),
    );
    // a model with too little troposphere: candidate - reference = -(fraction) * slant delay
    let scaled = |f: &dyn Fn(usize, usize, usize) -> f64| -> Result<Change> {
        let of = |k: usize| (0..n_obs).map(|e| std::array::from_fn(|i| -f(e, i, k))).collect();
        Ok((of(0), of(1), Vec::new()))
    };
    add("media", "slant troposphere 1 % too small at every station", sens, scaled(&|e, i, k| 0.01 * g.tropo[e][i][k]));
    add(
        "media",
        "zenith delay 1 cm too small at every station (1/sin el)",
        sens,
        scaled(&|e, i, k| 0.01 / C / g.el[e][i][k].sin()),
    );
    let low = |e: usize, i: usize| g.el[e][i][0] < 21.0 * DEG;
    add(
        "media",
        "zenith delay 1 cm too small where VEX is below 21 deg",
        sens,
        scaled(&|e, i, k| if low(e, i) { 0.01 / C / g.el[e][i][k].sin() } else { 0.0 }),
    );

    // calibrator position (the reference is ICRF3 S/X: 22 11 24.09945309, -13 28 09.7239152)
    for (cause, position, when) in [
        ("calibrator at rfc_2011d (the paper)", south(22.0, 11.0, 24.0994590, 13.0, 28.0, 9.723950), "yes: stated"),
        (
            "calibrator at the VEX-file position",
            south(22.0, 11.0, 24.0994725, 13.0, 28.0, 9.723984),
            "possible: what a correlator model takes",
        ),
        ("calibrator at ICRF3 K", south(22.0, 11.0, 24.09945317, 13.0, 28.0, 9.7237947), "no: catalogue scatter"),
        ("calibrator at ICRF3 X/Ka", south(22.0, 11.0, 24.09943653, 13.0, 28.0, 9.7240441), "no: catalogue scatter"),
    ] {
        add("calibrator", cause, when, change(base(), Sc::Mission, Some(position), CARRIER, false));
    }

    // orbit solution: the ESOC deliveries of the March 2011 file
    for (version, what, when) in [
        ("00353", "prediction of 2011-03-22", "possible: the latest delivery on the observing day"),
        ("00355", "delivery of 2011-03-29", "possible: the first delivery after the experiment"),
        ("00357", "final, raw file (must equal the SPK)", "possible"),
    ] {
        let o = add("orbit", &format!("ESOC orbit _{version}: {what}"), when, vary(&|_| (), Sc::Esoc(version)));
        // the raw-file route must reproduce the SPK made from the same file
        assert!(version != "00357" || o.is_some_and(|o| o[0].abs() < 1e-3 && o[1].abs() < 1e-3), "raw orbit {o:?}");
    }

    // two model chains: the calibrator correlated with its own delay model (a correlator model on
    // the station coordinates of the VEX file), the spacecraft modelled with another catalogue.
    // The calibrator delays of one run are paired with the spacecraft delays of another.
    let chain = "speculative: the paper does not say which model the calibrator was correlated with";
    let pair = |sc: Result<Change>, cal: Result<Change>| Ok((sc?.0, cal?.1, Vec::new()));
    let same = || Ok((vec![[0.0; N]; n_obs], vec![[0.0; N]; n_obs], Vec::new()));
    let vex_sites = |c: &mut Config| {
        for code in CODES {
            let s = exp.station(code).expect("station of the schedule");
            let v = s.velocity.unwrap_or_default();
            c.stations.overrides.push(doppio::StationOverride {
                name: s.site_name.clone(),
                position: [s.position.x, s.position.y, s.position.z],
                velocity: [v.x, v.y, v.z],
                epoch: "2000-01-01".into(),
            });
        }
    };
    let legacy = |id: &'static str| vary(&|c| c.enable_legacy(id).expect("registry id"), Sc::Mission);
    let on_vex = || vary(&vex_sites, Sc::Mission);
    add(
        "two chains",
        "calibrator on the VEX-file station coordinates, spacecraft on ITRF2020",
        chain,
        pair(same(), on_vex()),
    );
    add(
        "two chains",
        "calibrator on the VEX-file coordinates, spacecraft on glo.sit",
        chain,
        pair(vary(&glo, Sc::Mission), on_vex()),
    );
    add(
        "two chains",
        "the same with site-epoch-2000 in the spacecraft chain",
        chain,
        pair(legacy("site-epoch-2000"), on_vex()),
    );
    for id in ["eop-c04-08", "eop-c04-05", "ionex-igs", "tropo-vmf1"] {
        add("two chains", &format!("{id} in the calibrator chain only"), chain, pair(same(), legacy(id)));
    }
    // a relative scale between the chains, e.g. TCG-compatible lengths in one and TT in the other
    let tcg = (0..n_obs).map(|e| reference.sc[e].map(|tau| L_G * tau)).collect();
    add(
        "two chains",
        "spacecraft delays longer by L_G = 6.97e-10 (TCG against TT)",
        chain,
        Ok((tcg, same()?.1, Vec::new())),
    );

    // scenarios: several causes at once
    let geometry = [
        "no-simultaneity",
        "earth-shapiro",
        "ut1-utc-interpolation",
        "nutation-iau2000a",
        "no-ut1-libration",
        "ocean-tides-iers2010",
        "eop-c04-08",
        "planet-centre-barycentre",
        "site-epoch-2000",
        "pole-tide",
        "otl-en-swap",
        "thermal-sign",
    ];
    let pypride_media = ["iono-pierce-point", "iono-no-map-rotation", "ionex-igs", "tropo-vmf1"];
    let scenario = |ids: &[&str], planets: &'static str, sc: Sc| {
        vary(
            &|c| {
                ids.iter().for_each(|id| c.enable_legacy(id).expect("registry id"));
                c.ephemeris.planets = planets.into();
            },
            sc,
        )
    };
    let both: Vec<&str> = geometry.iter().chain(&pypride_media).copied().collect();
    let spec = "speculative composition";
    let g405 = add(
        "scenario",
        "G405: 12 relativity/EOP/station defects, DE405 throughout",
        spec,
        scenario(&geometry, "de405", Sc::Mission),
    );
    let gmix = add(
        "scenario",
        "Gmix: the same, spacecraft on DE405, Earth on DE421",
        spec,
        scenario(&geometry, "de421", Sc::Pool("de405")),
    );
    let g421 = add("scenario", "G421: the same, DE421 throughout", spec, scenario(&geometry, "de421", Sc::Mission));
    let a405 = add(
        "scenario",
        "A405: G405 + pypride media (IGS maps, pierce point, no map rotation, VMF1)",
        spec,
        scenario(&both, "de405", Sc::Mission),
    );
    let mut shipped = Config::legacy();
    shipped.data.offline = true;
    shipped.spacecraft = base().spacecraft;
    let all = add(
        "scenario",
        "pypride as shipped: Config::legacy(), 33 defects, DE405, 14 C04",
        "no (2015 code)",
        change(shipped, Sc::Mission, None, legacy_f, false),
    );

    // additivity: scenario G405 against the sum of its members run one at a time
    let sum = geometry
        .iter()
        .filter_map(|id| single.get(id))
        .fold(de405.unwrap_or_default(), |s, o| [s[0] + o[0], s[1] + o[1]]);
    if let Some(a) = g405 {
        println!("\nadditivity: scenario G405 {} mas; sum of its members run one at a time {} mas", two(a), two(sum));
        assert!((a[0] - sum[0]).abs() < 0.02 && (a[1] - sum[1]).abs() < 0.02, "the geometric terms must add up");
    }

    // what a re-analysis with doppio would give: measured - a priori(doppio) = published - o, for
    // the plain reading of Fig. 10 and for the reversed one (published = a priori - measured)
    println!(
        "\n| if the 2012 model was | its contribution o [mas] | re-analysis: published - o [mas] | [km] | reversed sign of Fig. 10: -published - o [mas] |\n|---|---|---|---|---|"
    );
    let mut reanalysis = Vec::new();
    let none = Some([0.0; 2]);
    for (name, o) in [
        ("the doppio model (no model error)", none),
        ("DE405 throughout, nothing else", de405),
        ("DE421 throughout, nothing else", de421),
        ("spacecraft on DE405, Earth on DE421, nothing else", mixed),
        ("scenario G405", g405),
        ("scenario Gmix", gmix),
        ("scenario G421", g421),
        ("scenario A405", a405),
        ("pypride as shipped", all),
    ] {
        let Some(o) = o else { continue };
        let (r, v) = ([published[0] - o[0], published[1] - o[1]], [-published[0] - o[0], -published[1] - o[1]]);
        let km = [r[0] * km_per_mas, r[1] * km_per_mas];
        println!("| {name} | {} | {} | {} | {} |", two(o), two(r), two(km), two(v));
        reanalysis.push(json!({"model_2012": name, "contribution_mas": round(o), "reanalysis_mas": round(r),
            "reanalysis_km": round(km), "reanalysis_if_fig10_sign_reversed_mas": round(v)}));
    }

    // planetary-ephemeris term alone at the three EM081 epochs (Venus centre, geometric)
    let [k405, k421, k440] = ["de405", "de421", "de440s"].map(|de| pool(&job.store, de));
    let (k405, k421, k440) = (k405?, k421?, k440?);
    println!(
        "\n| epoch (TDB) | Venus distance [au] | all DE405 | all DE421 | Venus DE405, Earth DE421 | Venus DE421, Earth DE405 |\n|---|---|---|---|---|---|"
    );
    let mut directions = Vec::new();
    for (run, epoch) in
        [("EM081a", "2010-08-23T12:50:00"), ("EM081b", "2010-09-20T12:00:00"), ("EM081c", "2011-03-28T10:00:00")]
    {
        let t = Epoch::<Tdb>::parse(epoch)?;
        let truth = compare::geocentric_direction(Body::VENUS, &k440, &k440, t)?;
        let au = (k440.state(Body::VENUS, Body::EARTH, t)?.pos).norm() / AU;
        let mut cells = Vec::new();
        for (venus, earth) in [(&k405, &k405), (&k421, &k421), (&k405, &k421), (&k421, &k405)] {
            let (x, y) = compare::sky_offset(compare::geocentric_direction(Body::VENUS, venus, earth, t)?, truth);
            cells.push([-x / MAS, -y / MAS]);
        }
        println!(
            "| {run} {epoch} | {au:.4} |{}",
            cells.iter().map(|c| format!(" {:+.3}, {:+.3} |", c[0], c[1])).collect::<String>()
        );
        directions.push(json!({"run": run, "tdb": epoch, "distance_au": au, "all_de405": round(cells[0]), "all_de421": round(cells[1]),
            "venus_de405_earth_de421": round(cells[2]), "venus_de421_earth_de405": round(cells[3])}));
    }

    let out = json!({
        "experiment": "EM081c, Venus Express, EVN, 2011-03-28 (Duev et al. 2012, A&A 541, A43)",
        "convention": "offset o = measured - a priori [(dRA cos Dec, dDec) mas; (X, Y) km] that an analysis made with \
            the candidate model reports if the doppio reference model is the truth; o = -(a priori error on the sky). \
            target_only: the cause in the spacecraft chain alone. Mean of per-epoch fits over the Fig. 9 array.",
        "reference": {"ephemeris": prov.ephemeris, "config_sha256": prov.config_sha256,
            "files": prov.files.iter().map(|f| f.path.clone()).collect::<Vec<_>>(),
            "calibrator": "ICRF3 S/X 2208-137", "carrier_hz": CARRIER, "observable": "phase delay, geocentre -> station",
            "stations_on_gpt3": prov.stations_on_gpt3, "stations_without_ocean_loading": prov.stations_without_ocean_loading,
            "stations_without_axis_offset": prov.stations_without_axis_offset},
        "geometry": {"epochs": n_obs, "scans": obs[n_obs - 1].scan + 1, "mid_utc": mid.to_string(),
            "vex_ra_h": p.ra / DEG / 15.0, "vex_dec_deg": p.dec / DEG, "distance_au": rho / AU,
            "km_per_mas": km_per_mas, "calibrator_separation_deg": separation / DEG,
            "schedule_pointing_max_arcsec": {"from_venus": pointing[0], "from_vex": pointing[1]}, "stations": stations},
        "published": {"offset_km": PUBLISHED_KM, "offset_mas": round(published), "best_range_h": [BEST.0, BEST.1],
            "source": "Fig. 10, read by eye. Sign: the caption calls them offsets with respect to the a priori trajectory \
                and Fig. 9 plots the same displacement as a positive deviation from the nominal declination",
            "fig9_peak_dec_mas_by_eye": {"09:05": 1.8, "09:30": 1.4, "09:55": 1.1, "10:20": 1.5, "10:45": 0.6}},
        "estimator_check": check,
        "causes": table,
        "legacy_defects_not_run": not_run,
        "scenario_members": {"geometry": geometry, "pypride_media": pypride_media},
        "additivity": {"scenario_g405_mas": g405.map(round), "sum_of_members_mas": round(sum)},
        "reanalysis": reanalysis,
        "ephemeris_term_venus_centre_mas": directions,
    });
    let path = root.join("docs/verification/em081c_offsets.json");
    std::fs::create_dir_all(path.parent().unwrap())?;
    let text = serde_json::to_string_pretty(&out).map_err(|e| Error::Other(e.to_string()))?;
    std::fs::write(&path, text + "\n")?;
    println!("\nwrote {}", path.display());
    Ok(())
}
