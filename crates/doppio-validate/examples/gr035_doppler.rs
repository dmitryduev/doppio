//! gr035_doppler: observed minus computed Doppler of Mars Express during the Phobos fly-by
//! experiment GR035 (2013-12-28/29; Duev et al. 2016, A&A 593, A34), through the whole pipeline.
//!
//! Observed: PRIDE frequency detections at Hartebeesthoek 15 m and Urumqi (three-way, 1 s), the
//! ESA IFMS closed-loop Doppler at New Norcia (two-way, 1 s, MaRS level 2) and the DSN Doppler at
//! DSS-63 (two-way and, while New Norcia held the uplink, three-way; raw ODF and the MaRS level-2
//! product derived from it).
//!
//! usage: DOPPIO_DATA=<store> cargo run -p doppio-validate --example gr035_doppler [-- STRIDE]
//!   STRIDE (default 5): the variants (legacy defects, model switches) use the observations of
//!   every STRIDE-th second; the reference, the orbit and barycentre runs, the instantaneous and
//!   count-mean runs, single-f64-jd and the all-defects run use every observation.
//! Inputs outside the data store: $DOPPIO_VALIDATION_DATA (default <workspace>/.notes/downloads).
//! Output: docs/verification/gr035_doppler.json; the tables of the report on stdout.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use doppio::config::{SolarPlasma, StationCatalogue, StationClock, TroposphereModel};
use doppio::doppio_core::{Epoch, Error, Ramp, Result, Utc};
use doppio::doppio_io::{Fdets, MarsL2, Odf, UplinkTable, odf};
use doppio::legacy::{Affects, DEFECTS};
use doppio::{Config, Context, Link, Observer, SpacecraftConfig, StationOverride, Target};
use serde_json::{Value, json};

const MHZ: f64 = 1e-3;
const TURNAROUND: f64 = 880.0 / 749.0;
const SPAN: (&str, &str) = ("2013-12-28T17:40:00", "2013-12-29T12:00:00");

/// Coherent uplink arcs by TRANSMIT time (station UTC): name, transmitter, start, end. From
/// `ramp.mex`, corrected against the data:
/// * New Norcia's second pass is in the table from 00:45:32, but the transponder locked at about
///   00:57:35 (first two-way IFMS sample received at 01:20:45.5).
/// * `ramp.mex` lists DSS63 for 00:33:05-00:45:32: idle-exciter records, nobody was uplinking.
/// * The two DSS-63 acquisition sweeps (03:21:27-03:25:03, 07:52:30-07:56:18) are left out: the
///   downlink was not coherent with them (see `SWEEPS`).
/// * DSS-63 dropped the uplink at about 07:01:50, before the retune recorded at 07:04:00 (its
///   two-way Doppler and the Ht detections stop being coherent at 07:25:00 reception).
const ARCS: [(&str, &str, &str, &str); 4] = [
    ("NNO pass 1", "NWNORCIA", "2013-12-28T17:56:28", "2013-12-29T00:33:05"),
    ("NNO pass 2", "NWNORCIA", "2013-12-29T00:57:36", "2013-12-29T03:21:27"),
    ("DSS-63 pass 1", "DSS63", "2013-12-29T03:25:03", "2013-12-29T07:01:50"),
    ("DSS-63 pass 2", "DSS63", "2013-12-29T07:56:18", "2013-12-29T11:02:25"),
];
/// The acquisition sweeps of DSS-63 (transmit time): predicted with the tabulated ramps, to show
/// what the detections do there.
const SWEEPS: [(&str, &str, &str, &str); 2] = [
    ("DSS-63 sweep 1", "DSS63", "2013-12-29T03:21:27", "2013-12-29T03:25:03"),
    ("DSS-63 sweep 2", "DSS63", "2013-12-29T07:52:30", "2013-12-29T07:56:18"),
];

/// Agency coordinates of the uplink stations in ITRF2020 at 2013-12-29 [m] and [m/yr], from
/// `tools/oracle/gr035_uplink_stations.py` (DSN 810-005 module 301 Rev. P tied locally to the
/// ITRF2020 antennas of the same complex; New Norcia from JPL IOM 343R-05-013 via NAIF's
/// nondsn_itrf93_070218.bsp). See docs/verification/gr035_uplink_stations.json.
const AGENCY: [(&str, [f64; 3], [f64; 3]); 3] = [
    ("DSS63", [4849092.4280, -360180.1637, 4115109.3650], [-0.00877, 0.01940, 0.01343]),
    ("DSS14", [-2353621.5736, -4641341.4296, 3677052.2636], [-0.01535, 0.00638, -0.00275]),
    ("NWNORCIA", [-2414067.5942, 4907869.4874, -3270604.7245], [-0.04535, 0.00856, 0.04684]),
];

/// Clock rates of the GR035 VEX file ($CLOCK, usec/s as JIVE writes them -> s/s). Ht is not in
/// the file; HH is the 26 m at the same observatory (same maser: an assumption, not a record).
const VEX_CLOCK_RATES: [(&str, f64); 2] = [("URUMQI", 3.97e-14), ("HART15M", 4.58e-13)];

fn utc(text: &str) -> Epoch<Utc> {
    Epoch::parse(text).expect("literal epoch")
}
fn hours(t: Epoch<Utc>) -> f64 {
    t.since(utc(SPAN.0)) / 3600.0
}
fn workspace() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}
fn downloads() -> PathBuf {
    std::env::var_os("DOPPIO_VALIDATION_DATA")
        .map(PathBuf::from)
        .unwrap_or_else(|| workspace().join(".notes/downloads"))
}
fn read(path: &Path) -> String {
    std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}
fn hms(t: Epoch<Utc>) -> String {
    format!("{t}")[11..19].to_string()
}

/// One observed frequency: reception UTC at mid-count, sky frequency [Hz], count interval [s].
#[derive(Clone, Copy)]
struct Obs {
    t: Epoch<Utc>,
    f: f64,
    count: f64,
}

/// One data set: a receiving station and its observations.
struct Set {
    name: &'static str,
    /// Catalogue name of the receiver.
    station: &'static str,
    two_way: bool,
    /// PRIDE detections come in scans, each with its own phase polynomial: a scan that contains a
    /// change of the downlink (uplink hand-over, transponder lock) is unusable as a whole.
    scans: bool,
    /// What the frequency is: the instantaneous value at the time tag (PRIDE: a phase polynomial
    /// evaluated at mid-window; shown by the data, see the report) or the mean over the count.
    instantaneous: bool,
    obs: Vec<Obs>,
}

const HT: usize = 0;
const UR: usize = 1;
const NNO2: usize = 2;
const D63_2: usize = 3;
const D63_3: usize = 4;
const L2_TAGGED: usize = 5;
const L2_SHIFTED: usize = 6;

fn load_sets() -> Result<(Vec<Set>, Odf)> {
    let dl = downloads();
    let mut sets = Vec::new();
    for (name, station, code) in [("Ht 3-way (PRIDE)", "HART15M", "Ht"), ("Ur 3-way (PRIDE)", "URUMQI", "Ur")] {
        let f = Fdets::parse(&read(&dl.join(format!("gr035_fdets/Fdets.mex2013.12.28.{code}.complete.r2i.txt"))))?;
        let obs = (0..f.len()).map(|i| Obs { t: f.time[i], f: f.sky_frequency(i), count: 1.0 }).collect();
        sets.push(Set { name, station, two_way: false, scans: true, instantaneous: true, obs });
    }
    let mars = dl.join("mex_mars_phobos_2013_363");
    let l2 = |file: &str, shift: f64| -> Result<Vec<Obs>> {
        let l2 = MarsL2::parse(&read(&mars.join(file)))?;
        Ok((0..l2.len())
            .filter(|&i| l2.observed[i].is_finite())
            .map(|i| Obs { t: l2.utc[i].shift(shift), f: l2.observed[i], count: 1.0 })
            .collect())
    };
    let mut obs = l2("m32icl1l02_d1x_133630120_00.tab", 0.0)?;
    obs.extend(l2("m32icl1l02_d1x_133630203_00.tab", 0.0)?);
    let set = |name, station, two_way, obs| Set { name, station, two_way, scans: false, instantaneous: false, obs };
    sets.push(set("NNO 2-way (IFMS L2)", "NWNORCIA", true, obs));

    let odf = Odf::parse(&std::fs::read(mars.join("dsn63/m00odf0l1a_odf_133630350_00.dat"))?)?;
    let d = &odf.doppler;
    for (name, kind) in [("DSS-63 2-way (ODF)", odf::TWO_WAY), ("DSS-63 3-way (ODF)", odf::THREE_WAY)] {
        let mut obs = Vec::new();
        for i in (0..d.len()).filter(|&i| d.data_type[i] == kind && d.valid[i] && d.rx_station[i] == 63) {
            obs.push(Obs { t: d.time[i], f: d.sky_frequency(i)?, count: d.count_time[i] });
        }
        sets.push(set(name, "DSS63", kind == odf::TWO_WAY, obs));
    }
    // the DSN-derived MaRS level-2 product: time tags as written, and moved 1 s earlier
    for (name, shift) in
        [("DSS-63 2-way (MaRS L2, tags as written)", 0.0), ("DSS-63 2-way (MaRS L2, tags - 1 s)", -1.0)]
    {
        let obs = l2("dsn63/m63odfxl02_dpx_133630348_00.tab", shift)?;
        sets.push(set(name, "DSS63", true, obs));
    }
    Ok((sets, odf))
}

/// Who transmitted when: `ramp.mex` without its idle-exciter rows.
struct Uplinks {
    table: UplinkTable,
    ramps: BTreeMap<String, Ramp>,
}

impl Uplinks {
    fn load() -> Result<Uplinks> {
        let mut table = UplinkTable::parse(&read(&workspace().join("crates/doppio-io/tests/data/ramp.mex")))?;
        let (idle0, idle1) = (utc("2013-12-29T00:33:05"), utc("2013-12-29T00:45:32"));
        table.rows.retain(|r| !(r.station == "DSS63" && r.segment.start >= idle0 && r.segment.end <= idle1));
        let ramps = table.stations().iter().map(|s| Ok((s.to_string(), table.ramp(s)?))).collect::<Result<_>>()?;
        Ok(Uplinks { table, ramps })
    }
}

/// The reference configuration: doppio defaults, ESOC orbit, agency coordinates for the uplink stations.
fn base_config() -> Config {
    let mut c = Config::default();
    c.data.offline = true;
    c.spacecraft.push(SpacecraftConfig { name: "mex".into(), mission: Some("mex".into()), ..Default::default() });
    for (name, position, velocity) in AGENCY {
        c.stations.overrides.push(StationOverride {
            name: name.into(),
            position,
            velocity: velocity.map(|v| v / (365.25 * 86400.0)),
            epoch: "2013-12-29".into(),
        });
    }
    c
}

/// The precise orbit of the Royal Observatory of Belgium instead of the ESOC operational one.
fn rob_orbit(c: &mut Config) {
    c.spacecraft[0] = SpacecraftConfig {
        name: "mex".into(),
        id: Some(-41),
        kernels: vec!["esa/MARS-EXPRESS/spk/MEX_ROB_130101_131231_001.BSP".into()],
        ..Default::default()
    };
}

/// A context plus the observers and the target every prediction needs.
struct Run {
    ctx: Context,
    mex: Target,
    observers: BTreeMap<&'static str, Observer>,
}

impl Run {
    fn new(mut config: Config, clock_rates: &[(&str, f64)]) -> Result<Run> {
        if config.stations.catalogue == StationCatalogue::LegacyGlo {
            // pypride had only its own glo.sit rows for the uplink stations
            config.stations.overrides.clear();
        }
        let ctx = Context::new(config, utc(SPAN.0), utc(SPAN.1))?;
        let mex = ctx.target("mex")?;
        let mut observers = BTreeMap::new();
        for name in ["HART15M", "URUMQI", "NWNORCIA", "DSS63"] {
            let mut obs = ctx.observer(name)?;
            if let Some(&(_, rate)) = clock_rates.iter().find(|(n, _)| *n == name) {
                // the time tags of the detections are UTC already: only the rate is applied
                obs = obs.with_clock(0.0, rate, utc(SPAN.0));
            }
            observers.insert(name, obs);
        }
        Ok(Run { ctx, mex, observers })
    }
}

/// One prediction for one observation.
#[derive(Clone, Copy, Debug)]
struct Pred {
    /// Index into `ARCS`, or `ARCS.len() + i` for `SWEEPS[i]`.
    arc: usize,
    /// Predicted frequency [Hz] with everything, and the relativistic part alone.
    f: f64,
    vacuum: f64,
    /// Terms [Hz], both legs summed: troposphere, ionosphere, antenna axis offset.
    tropo: f64,
    iono: f64,
    axis: f64,
    /// Elevation at the receiver and at the transmitter [rad].
    el_rx: f64,
    el_tx: f64,
}

/// Arc (or sweep) of a transmit epoch, `margin` seconds inside its boundaries.
fn arc_of(t_tx: Epoch<Utc>, station: &str, margin: f64) -> Option<usize> {
    ARCS.iter()
        .chain(&SWEEPS)
        .position(|&(_, tx, a, b)| tx == station && t_tx.since(utc(a)) >= margin && utc(b).since(t_tx) >= margin)
}

/// How the prediction is formed.
#[derive(Clone, Copy, PartialEq)]
enum Count {
    /// What the data set is: the mean over the count interval for closed-loop receivers, the
    /// instantaneous frequency for PRIDE detections.
    Native,
    /// Instantaneous frequency at the time tag (what pypride predicted).
    Instantaneous,
    /// Mean over this many seconds centred on the time tag.
    Fixed(f64),
}

fn predict(run: &Run, up: &Uplinks, set: &Set, o: &Obs, count: Count) -> Result<Option<Pred>> {
    let rx = &run.observers[set.station];
    // who was transmitting one round-trip light time earlier (the two legs differ by < 0.1 s)
    let down = run.ctx.pointing(rx, &run.mex, o.t, false)?.light_time.expect("a body has a light time");
    let first_match = run.ctx.config().legacy.ramp_first_match;
    let Ok(row) = up.table.row_at(o.t.shift(-2.0 * down), first_match) else { return Ok(None) };
    if set.two_way && row.station != set.station {
        return Ok(None);
    }
    let Some(tx) = run.observers.get(row.station.as_str()) else { return Ok(None) };
    let ramp = &up.ramps[&row.station];
    let link = if set.two_way {
        Link::TwoWay { uplink: ramp, turnaround: TURNAROUND }
    } else {
        Link::ThreeWay { tx, uplink: ramp, turnaround: TURNAROUND }
    };
    let count = match count {
        Count::Native => (!set.instantaneous).then_some(o.count),
        Count::Instantaneous => None,
        Count::Fixed(t) => Some(t),
    };
    let d = match run.ctx.doppler(rx, &run.mex, &link, o.t, count) {
        Ok(d) => d,
        // a count interval that reaches over the end of the uplink table has no prediction
        Err(Error::OutOfRange { what, .. }) if what == "ramp table" => return Ok(None),
        Err(e) => return Err(e),
    };
    let upleg = d.uplink.expect("2/3-way");
    let margin = 0.5 * count.unwrap_or(0.0) + 1.0;
    let Some(arc) = arc_of(d.utc_tx.expect("2/3-way"), &row.station, margin) else { return Ok(None) };
    let both = |f: fn(&doppio::LegTerms) -> Option<f64>| f(&d.downlink).unwrap_or(0.0) + f(&upleg).unwrap_or(0.0);
    Ok(Some(Pred {
        arc,
        f: d.frequency,
        vacuum: d.vacuum,
        tropo: both(|l| l.troposphere),
        iono: both(|l| l.ionosphere),
        axis: both(|l| l.axis_offset),
        el_rx: d.downlink.el,
        el_tx: upleg.el,
    }))
}

/// Predictions for the observations of a set whose whole second of reception is a multiple of
/// `stride` (the same epochs in every set), on all cores; `None` where there is none (no coherent
/// uplink, not requested). Returns also how many predictions failed.
fn predict_set(run: &Run, up: &Uplinks, set: &Set, count: Count, stride: usize) -> (Vec<Option<Pred>>, usize) {
    let second = |i: usize| set.obs[i].t.since(utc(SPAN.0)).floor() as usize;
    let idx: Vec<usize> = (0..set.obs.len()).filter(|&i| second(i).is_multiple_of(stride)).collect();
    let threads = std::thread::available_parallelism().map_or(4, |n| n.get());
    let chunk = idx.len().div_ceil(threads).max(1);
    let parts: Vec<Vec<(usize, Result<Option<Pred>>)>> = std::thread::scope(|s| {
        let handles: Vec<_> = idx
            .chunks(chunk)
            .map(|part| s.spawn(move || part.iter().map(|&i| (i, predict(run, up, set, &set.obs[i], count))).collect()))
            .collect();
        handles.into_iter().map(|h| h.join().expect("prediction thread")).collect()
    });
    let (mut out, mut failed) = (vec![None; set.obs.len()], 0);
    for (i, p) in parts.into_iter().flatten() {
        match p {
            Ok(p) => out[i] = p,
            Err(e) => {
                if failed == 0 {
                    eprintln!("    {}: prediction failed at {}: {e}", set.name, set.obs[i].t);
                }
                failed += 1;
            }
        }
    }
    (out, failed)
}

fn mean(x: &[f64]) -> f64 {
    x.iter().sum::<f64>() / x.len() as f64
}
fn sd(x: &[f64]) -> f64 {
    let m = mean(x);
    (x.iter().map(|v| (v - m).powi(2)).sum::<f64>() / x.len() as f64).sqrt()
}
fn median(x: &[f64]) -> f64 {
    let mut v = x.to_vec();
    v.sort_by(f64::total_cmp);
    if v.is_empty() { f64::NAN } else { 0.5 * (v[(v.len() - 1) / 2] + v[v.len() / 2]) }
}
fn range(x: &[f64]) -> (f64, f64) {
    x.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| (lo.min(*v), hi.max(*v)))
}
/// Median and 1.4826 x median absolute deviation.
fn robust(x: &[f64]) -> (f64, f64) {
    let m = median(x);
    (m, 1.4826 * median(&x.iter().map(|v| (v - m).abs()).collect::<Vec<_>>()))
}
/// Least-squares line `y = a + b x`: slope `b` and its formal error from the scatter about the line.
fn slope(x: &[f64], y: &[f64]) -> (f64, f64) {
    lsq(&[x], y)[0]
}

/// Which observations of a set enter the statistics, from the reference predictions: inside a
/// coherent arc; for PRIDE the whole scan inside one arc; within 5 robust sigma of the 2-minute
/// median of the residuals. Returns the flags and (not coherent, in a broken scan, outliers).
fn select(set: &Set, preds: &[Option<Pred>]) -> (Vec<bool>, [usize; 3]) {
    let n = set.obs.len();
    let arc = |i: usize| preds[i].map(|p| p.arc).filter(|&a| a < ARCS.len());
    let mut used: Vec<bool> = (0..n).map(|i| arc(i).is_some()).collect();
    let incoherent = used.iter().filter(|u| !**u).count();
    let mut broken = 0;
    if set.scans {
        let mut start = 0;
        for i in 1..=n {
            if i == n || set.obs[i].t.since(set.obs[i - 1].t) > 1.5 {
                if (start..i).any(|j| arc(j) != arc(start)) {
                    broken += (start..i).filter(|&j| used[j]).count();
                    used[start..i].fill(false);
                }
                start = i;
            }
        }
    }
    // outliers per arc: gross ones (0.5 Hz from the median of the arc: detections that lost the
    // carrier), then against the 2-minute medians
    let res = |i: usize| set.obs[i].f - preds[i].unwrap().f;
    let mut outliers = 0;
    for a in 0..ARCS.len() {
        let all: Vec<usize> = (0..n).filter(|&i| used[i] && arc(i) == Some(a)).collect();
        let centre = median(&all.iter().map(|&i| res(i)).collect::<Vec<_>>());
        let mut bins: BTreeMap<i64, Vec<usize>> = BTreeMap::new();
        for i in all {
            if (res(i) - centre).abs() > 0.5 {
                used[i] = false;
                outliers += 1;
                continue;
            }
            bins.entry((hours(set.obs[i].t) * 30.0).floor() as i64).or_default().push(i);
        }
        let mut dev: Vec<(usize, f64)> = Vec::new();
        for members in bins.values() {
            let m = median(&members.iter().map(|&i| res(i)).collect::<Vec<_>>());
            dev.extend(members.iter().map(|&i| (i, res(i) - m)));
        }
        let (_, sigma) = robust(&dev.iter().map(|d| d.1).collect::<Vec<_>>());
        for (i, d) in dev {
            if d.abs() > 5.0 * sigma {
                used[i] = false;
                outliers += 1;
            }
        }
    }
    (used, [incoherent, broken, outliers])
}

/// Statistics of a residual series against time [h]: all in mHz (slope in mHz/h).
fn stats(h: &[f64], r: &[f64]) -> Value {
    if r.is_empty() {
        return Value::Null;
    }
    let (med, rsd) = robust(r);
    let (b, b_err) = slope(h, r);
    json!({"n": r.len(), "mean": mean(r) / MHZ, "sd": sd(r) / MHZ, "median": med / MHZ, "robust_sd": rsd / MHZ,
           "slope_per_h": b / MHZ, "slope_err": b_err / MHZ})
}

/// The statistic of the 2016 paper (its Fig. 6): standard deviation of 10-s averages of the
/// residuals within 2-minute scans. Returns the per-scan values [Hz].
fn scan_noise(set: &Set, used: &[bool], res: &[f64]) -> Vec<f64> {
    // 2-minute blocks -> 10-s cells -> residuals
    let mut blocks: BTreeMap<i64, BTreeMap<i64, Vec<f64>>> = BTreeMap::new();
    for i in (0..set.obs.len()).filter(|&i| used[i] && res[i].is_finite()) {
        let s = set.obs[i].t.since(utc(SPAN.0));
        blocks
            .entry((s / 120.0).floor() as i64)
            .or_default()
            .entry((s / 10.0).floor() as i64)
            .or_default()
            .push(res[i]);
    }
    let mut out = Vec::new();
    for cells in blocks.values() {
        let means: Vec<f64> = cells.values().filter(|c| c.len() >= 8).map(|c| mean(c)).collect();
        if means.len() >= 8 {
            out.push(sd(&means) * (means.len() as f64 / (means.len() - 1) as f64).sqrt());
        }
    }
    out
}

/// Everything known about the observations after the reference run.
struct Reference<'a> {
    sets: &'a [Set],
    preds: Vec<Vec<Option<Pred>>>,
    /// Observed minus computed [Hz]; NaN without a prediction.
    res: Vec<Vec<f64>>,
    /// Rate of the predicted frequency [Hz/s] from the neighbouring observations; NaN at the
    /// ends of a run of consecutive seconds.
    rate: Vec<Vec<f64>>,
    used: Vec<Vec<bool>>,
}

/// Rate of the predicted frequency at each observation: central difference over its neighbours.
fn rates(set: &Set, preds: &[Option<Pred>]) -> Vec<f64> {
    let mut out = vec![f64::NAN; set.obs.len()];
    for i in 1..set.obs.len().saturating_sub(1) {
        let dt = set.obs[i + 1].t.since(set.obs[i - 1].t);
        if let (Some(a), Some(b), true) = (preds[i - 1], preds[i + 1], dt < 2.5) {
            out[i] = (b.f - a.f) / dt;
        }
    }
    out
}

/// Least squares for `y = p0 + sum_j p_j x_j`: the coefficients `p_j` (without the intercept) and
/// their formal errors from the scatter about the fit.
fn lsq(columns: &[&[f64]], y: &[f64]) -> Vec<(f64, f64)> {
    let (k, n) = (columns.len(), y.len());
    let nan = vec![(f64::NAN, f64::NAN); k];
    if n < k + 2 {
        return nan;
    }
    let means: Vec<f64> = columns.iter().map(|c| mean(c)).collect();
    let my = mean(y);
    // normal equations of the centred problem, augmented with the right-hand side and the identity
    let mut m = vec![vec![0.0; 2 * k + 1]; k];
    for i in 0..n {
        for a in 0..k {
            let xa = columns[a][i] - means[a];
            for b in 0..k {
                m[a][b] += xa * (columns[b][i] - means[b]);
            }
            m[a][k] += xa * (y[i] - my);
        }
    }
    for (a, row) in m.iter_mut().enumerate() {
        row[k + 1 + a] = 1.0;
    }
    // Gauss-Jordan with the columns scaled by their own diagonal (k <= 3: no pivoting needed for
    // regressors that are not collinear; a singular system returns NaN)
    for a in 0..k {
        let pivot = m[a][a];
        if pivot.abs() < 1e-300 {
            return nan;
        }
        m[a].iter_mut().for_each(|v| *v /= pivot);
        for b in (0..k).filter(|&b| b != a) {
            let f = m[b][a];
            let row = m[a].clone();
            m[b].iter_mut().zip(&row).for_each(|(v, r)| *v -= f * r);
        }
    }
    let p: Vec<f64> = m.iter().map(|row| row[k]).collect();
    let rss: f64 =
        (0..n).map(|i| (y[i] - my - (0..k).map(|a| p[a] * (columns[a][i] - means[a])).sum::<f64>()).powi(2)).sum();
    let var = rss / (n - k - 1) as f64;
    (0..k).map(|a| (p[a], (var * m[a][k + 1 + a]).sqrt())).collect()
}

impl Reference<'_> {
    /// Indices of set `s` used in arc `k`.
    fn members(&self, s: usize, k: usize) -> Vec<usize> {
        (0..self.sets[s].obs.len())
            .filter(|&i| self.used[s][i] && self.preds[s][i].is_some_and(|p| p.arc == k))
            .collect()
    }
    /// Statistics over the members of an arc for which `value` is finite.
    fn arc_stats(&self, s: usize, k: usize, value: &dyn Fn(usize) -> f64) -> Value {
        let (mut h, mut v) = (Vec::new(), Vec::new());
        for i in self.members(s, k) {
            let x = value(i);
            if x.is_finite() {
                h.push(hours(self.sets[s].obs[i].t));
                v.push(x);
            }
        }
        stats(&h, &v)
    }
    /// Residuals `res` of two sets at common reception epochs (to 1 ms), per arc: `a - b`, with a
    /// joint fit of a linear trend and a time-tag offset of `a` against `b`. With `curvature`
    /// (per observation of `a`: instantaneous minus count-averaged prediction [Hz]) the fit also
    /// tells what `a` is when `b` is a count mean and both were predicted as means: the
    /// difference then holds 1.0 x the curvature term if `a` is an instantaneous frequency.
    fn difference(&self, a: usize, b: usize, res: &[Vec<f64>], curvature: Option<&[f64]>) -> Value {
        let key = |t: Epoch<Utc>| (t.since(utc(SPAN.0)) * 1e3).round() as i64;
        let (sa, sb) = (&self.sets[a], &self.sets[b]);
        let other: BTreeMap<i64, usize> =
            (0..sb.obs.len()).filter(|&j| self.used[b][j]).map(|j| (key(sb.obs[j].t), j)).collect();
        let mut out = serde_json::Map::new();
        for (k, arc) in ARCS.iter().enumerate() {
            let (mut h, mut d, mut rate, mut curv) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
            for i in self.members(a, k) {
                if let (Some(&j), true) = (other.get(&key(sa.obs[i].t)), self.rate[a][i].is_finite()) {
                    let diff = res[a][i] - res[b][j];
                    if diff.is_finite() {
                        h.push(hours(sa.obs[i].t));
                        d.push(diff);
                        rate.push(self.rate[a][i]);
                        curv.push(curvature.map_or(0.0, |c| c[i]));
                    }
                }
            }
            if d.len() < 60 {
                continue;
            }
            let mut s = stats(&h, &d);
            // time tags of `a` late against those of `b` by dt: difference = -dt * df/dt
            let mut columns: Vec<&[f64]> = vec![&h, &rate];
            if curvature.is_some() {
                columns.push(&curv);
            }
            let fit = lsq(&columns, &d);
            s["tags_late_ms"] = json!(-fit[1].0 * 1e3);
            s["tags_late_ms_err"] = json!(fit[1].1 * 1e3);
            s["frequency_rate_hz_per_s"] = json!(range(&rate));
            if let Some(&(c, c_err)) = fit.get(2) {
                s["instantaneous_fraction"] = json!(c);
                s["instantaneous_fraction_err"] = json!(c_err);
                s["curvature_sd_mhz"] = json!(sd(&curv) / MHZ);
            }
            // scatter of 5-minute means: how steady the offset is
            let mut bins: BTreeMap<i64, Vec<f64>> = BTreeMap::new();
            for (x, y) in h.iter().zip(&d) {
                bins.entry((x * 12.0).floor() as i64).or_default().push(*y);
            }
            let means: Vec<f64> = bins.values().filter(|v| v.len() >= 30).map(|v| mean(v)).collect();
            s["sd_of_5min_means"] = json!(sd(&means) / MHZ);
            s["from"] = json!(hms(utc(SPAN.0).shift(h[0] * 3600.0)));
            s["to"] = json!(hms(utc(SPAN.0).shift(h[h.len() - 1] * 3600.0)));
            out.insert(arc.0.into(), s);
        }
        Value::Object(out)
    }
}

fn num(v: &Value, key: &str) -> f64 {
    v[key].as_f64().unwrap_or(f64::NAN)
}

/// A model variant: what changes with respect to the reference.
struct Variant {
    label: String,
    group: &'static str,
    config: Config,
    clocks: &'static [(&'static str, f64)],
    count: Count,
    /// Use every observation (else every STRIDE-th).
    full: bool,
}

const INSTANTANEOUS: &str = "instantaneous prediction for every data set";
const MEANS: &str = "1-s count means for every data set";

/// Differences of residuals shown for every variant: (set, minus set, index into `ARCS`).
const PAIRS: [(usize, usize, usize); 7] =
    [(D63_3, NNO2, 1), (HT, NNO2, 1), (UR, NNO2, 1), (HT, D63_2, 2), (UR, D63_2, 2), (HT, D63_2, 3), (HT, UR, 0)];

fn variants() -> Vec<Variant> {
    let v = |label: &str, group: &'static str, edit: &dyn Fn(&mut Config)| {
        let mut config = base_config();
        edit(&mut config);
        Variant { label: label.into(), group, config, clocks: &[], count: Count::Native, full: false }
    };
    let legacy = |c: &mut Config, id: &str| c.enable_legacy(id).expect("id of the registry");
    let mut out = vec![
        // --- item 3: orbit, Mars centre, averaging
        Variant { full: true, ..v("ROB orbit", "orbit", &rob_orbit) },
        Variant {
            full: true,
            ..v("ESOC orbit on the Mars-system barycentre", "orbit", &|c| legacy(c, "planet-centre-barycentre"))
        },
        Variant {
            full: true,
            ..v("ROB orbit on the Mars-system barycentre", "orbit", &|c| {
                rob_orbit(c);
                legacy(c, "planet-centre-barycentre");
            })
        },
        Variant { count: Count::Instantaneous, full: true, ..v(INSTANTANEOUS, "averaging", &|_| {}) },
        Variant { count: Count::Fixed(1.0), full: true, ..v(MEANS, "averaging", &|_| {}) },
        // --- what the reference leaves out or assumes
        v("uplink stations at the doppio catalogue coordinates", "model", &|c| c.stations.overrides.clear()),
        Variant { clocks: &VEX_CLOCK_RATES, ..v("VEX clock rates (Ur; Hh's for Ht)", "model", &|_| {}) },
        v("station clocks as proper time (J2 geopotential)", "model", &|c| c.model.clock = StationClock::ProperJ2),
        v("solar plasma (Leblanc)", "model", &|c| c.media.solar_plasma = SolarPlasma::Leblanc),
        v("troposphere from GPT3 only", "model", &|c| c.media.troposphere = TroposphereModel::Gpt3),
        v("no solid tide, pole tide, ocean loading", "model", &|c| {
            (c.stations.solid_tide, c.stations.pole_tide, c.stations.ocean_loading) = (false, false, false)
        }),
    ];
    // --- item 2: every legacy defect that can change Doppler, one at a time, then all together
    for d in DEFECTS.iter().filter(|d| d.affects != Affects::Delay) {
        // the one defect that adds noise from second to second runs on every observation
        out.push(Variant { full: d.id == "single-f64-jd", ..v(d.id, "legacy", &|c| legacy(c, d.id)) });
    }
    let mut all = Config::legacy();
    all.data.offline = true;
    all.spacecraft = base_config().spacecraft;
    out.push(Variant {
        label: "all legacy defects, instantaneous".into(),
        group: "legacy",
        config: all,
        clocks: &[],
        count: Count::Instantaneous,
        full: true,
    });
    out
}

/// The fitting helpers recover a known model (runs at every start).
fn self_check() {
    let x1: Vec<f64> = (0..200).map(|i| i as f64 * 0.01).collect();
    let x2: Vec<f64> = x1.iter().map(|v| (7.0 * v).sin()).collect();
    let y: Vec<f64> = x1.iter().zip(&x2).map(|(a, b)| 3.0 - 2.0 * a + 0.5 * b).collect();
    let fit = lsq(&[&x1, &x2], &y);
    assert!((fit[0].0 + 2.0).abs() < 1e-9 && (fit[1].0 - 0.5).abs() < 1e-9 && fit[1].1 < 1e-9, "{fit:?}");
    let line: Vec<f64> = x1.iter().map(|a| 1.0 + 4.0 * a).collect();
    assert!((slope(&x1, &line).0 - 4.0).abs() < 1e-12);
    assert_eq!(robust(&[1.0, 2.0, 3.0, 4.0, 100.0]), (3.0, 1.4826));
    assert_eq!(arc_of(utc("2013-12-29T03:25:04"), "DSS63", 1.0), Some(2));
    assert_eq!(arc_of(utc("2013-12-29T03:25:00"), "DSS63", 1.0), Some(ARCS.len()), "still inside the sweep");
    assert_eq!(arc_of(utc("2013-12-29T03:25:03.5"), "DSS63", 1.0), None, "within the margin of a boundary");
    assert_eq!(arc_of(utc("2013-12-29T00:40:00"), "DSS63", 1.0), None, "idle exciter, nobody transmits");
}

fn main() -> Result<()> {
    self_check();
    let stride: usize = std::env::args().nth(1).map_or(5, |s| s.parse().expect("STRIDE is an integer"));
    let (sets, odf) = load_sets()?;
    let up = Uplinks::load()?;
    let mut report = serde_json::Map::new();

    // ---------------------------------------------------------------- inputs
    println!("## data sets");
    let mut data = Vec::new();
    for s in &sets {
        let (a, b) = (s.obs.first().unwrap().t, s.obs.last().unwrap().t);
        let count = median(&s.obs.iter().map(|o| o.count).collect::<Vec<_>>());
        println!("  {:40} {:6} obs  {a} .. {b}  count {count:.1} s", s.name, s.obs.len());
        data.push(json!({"set": s.name, "receiver": s.station, "n": s.obs.len(), "first": format!("{a}"),
                         "last": format!("{b}"), "count_s": count}));
    }
    report.insert("data_sets".into(), Value::Array(data));
    // the legacy table against the ODF ramp group of DSS-63, and the transmitter of the 3-way records
    let ramp63 = odf.ramp(63)?;
    let sweep_start = utc("2013-12-29T03:21:27");
    let mut worst = 0.0f64;
    for r in up.table.rows.iter().filter(|r| r.station == "DSS63" && r.segment.start >= sweep_start) {
        let mid = r.segment.start.shift(0.5);
        worst = worst.max((ramp63.freq(mid)? - (r.segment.f0 + 0.5 * r.segment.rate)).abs());
    }
    let tx3: std::collections::BTreeSet<u8> = (0..odf.doppler.len())
        .filter(|&i| odf.doppler.data_type[i] == odf::THREE_WAY)
        .map(|i| odf.doppler.tx_station[i])
        .collect();
    println!(
        "  ramp.mex DSS63 rows vs ODF ramp group: max |df| = {worst:.2e} Hz; ODF 3-way transmitter id(s): {tx3:?}"
    );
    report.insert("uplink_table_check".into(), json!({"ramp_mex_vs_odf_max_hz": worst, "odf_three_way_tx_ids": tx3}));

    // ---------------------------------------------------------------- reference run
    let t0 = std::time::Instant::now();
    let reference = Run::new(base_config(), &[])?;
    let prov = reference.ctx.provenance();
    // how far the catalogue is from the agency coordinates (the third-tier rows of doppio-station)
    let catalogue = doppio::station_catalogue(&Config::default())?;
    let mut coords = serde_json::Map::new();
    for (name, pos, _) in AGENCY {
        let station = catalogue.get(name)?;
        let cat = station.itrs_state(utc("2013-12-29T12:00:00").to_tt())?.pos;
        let d = [cat.x - pos[0], cat.y - pos[1], cat.z - pos[2]];
        let norm = d.iter().map(|v| v * v).sum::<f64>().sqrt();
        println!(
            "  {name}: doppio catalogue - agency = ({:+.3}, {:+.3}, {:+.3}) m, |d| = {norm:.3} m  [{}]",
            d[0], d[1], d[2], station.provenance
        );
        coords.insert(
            name.into(),
            json!({"catalogue_minus_agency_m": d, "norm_m": norm, "catalogue_provenance": station.provenance}),
        );
    }
    report.insert("uplink_station_coordinates".into(), Value::Object(coords));
    report.insert(
        "provenance".into(),
        json!({"stations": prov.station_coordinates, "ephemeris": prov.ephemeris,
            "files": prov.files.iter().map(|f| f.path.clone()).collect::<Vec<_>>(),
            "stations_on_gpt3": prov.stations_on_gpt3,
            "stations_without_ocean_loading": prov.stations_without_ocean_loading}),
    );

    let mut r = Reference { sets: &sets, preds: Vec::new(), res: Vec::new(), rate: Vec::new(), used: Vec::new() };
    let mut selection = serde_json::Map::new();
    for set in &sets {
        let (p, failed) = predict_set(&reference, &up, set, Count::Native, 1);
        assert_eq!(failed, 0, "reference predictions must not fail");
        let (u, [incoherent, broken, outliers]) = select(set, &p);
        let n_used = u.iter().filter(|x| **x).count();
        selection.insert(
            set.name.into(),
            json!({"n": set.obs.len(), "no_coherent_uplink": incoherent, "broken_scans": broken,
                   "outliers": outliers, "used": n_used}),
        );
        r.res.push((0..set.obs.len()).map(|i| p[i].map_or(f64::NAN, |p| set.obs[i].f - p.f)).collect());
        r.rate.push(rates(set, &p));
        r.used.push(u);
        r.preds.push(p);
    }
    // the level-2 file with its tags as written is 1 s off (Hz-level residuals): it takes the
    // selection of the same rows with corrected tags instead of an outlier test of its own
    r.used[L2_TAGGED] = (0..sets[L2_TAGGED].obs.len())
        .map(|i| r.used[L2_SHIFTED][i] && r.preds[L2_TAGGED][i].is_some_and(|p| p.arc < ARCS.len()))
        .collect();
    selection[sets[L2_TAGGED].name]["used"] = json!(r.used[L2_TAGGED].iter().filter(|u| **u).count());
    selection[sets[L2_TAGGED].name]["outliers"] = selection[sets[L2_SHIFTED].name]["outliers"].clone();
    println!("\n## selection (reference predictions in {:.1} s)", t0.elapsed().as_secs_f64());
    for (name, s) in &selection {
        println!(
            "  {name:40} {:6} obs: {:5} without coherent uplink, {:5} in scans broken by an uplink change, {:4} outliers \
             (5 sigma), {:6} used",
            s["n"], s["no_coherent_uplink"], s["broken_scans"], s["outliers"], s["used"]
        );
    }
    report.insert("selection".into(), Value::Object(selection));

    // ---------------------------------------------------------------- table 1: reference O-C
    println!("\n## reference: observed - computed [mHz] (ESOC orbit)");
    println!(
        "| data set | uplink arc | reception UTC | n | mean | sd | median | robust sd | trend mHz/h | no media | \
         troposphere | ionosphere | axis offset | el rx | el tx | apparent tag lateness ms |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|");
    let mut table = Vec::new();
    for (s, set) in sets.iter().enumerate() {
        for (k, arc) in ARCS.iter().enumerate() {
            let m = r.members(s, k);
            if m.is_empty() {
                continue;
            }
            let st = r.arc_stats(s, k, &|i| r.res[s][i]);
            let p = |f: &dyn Fn(&Pred) -> f64| -> Vec<f64> { m.iter().map(|&i| f(&r.preds[s][i].unwrap())).collect() };
            let (el_rx, el_tx) = (range(&p(&|p| p.el_rx.to_degrees())), range(&p(&|p| p.el_tx.to_degrees())));
            let vacuum = mean(&m.iter().map(|&i| set.obs[i].f - r.preds[s][i].unwrap().vacuum).collect::<Vec<_>>());
            // time-tag offset: O-C against the frequency rate (tags late by d give O-C = -d * df/dt)
            let (rate, oc): (Vec<f64>, Vec<f64>) =
                m.iter().filter(|&&i| r.rate[s][i].is_finite()).map(|&i| (r.rate[s][i], r.res[s][i])).unzip();
            let (b, b_err) = slope(&rate, &oc);
            let (from, to) = (set.obs[m[0]].t, set.obs[m[m.len() - 1]].t);
            let terms = [mean(&p(&|p| p.tropo)) / MHZ, mean(&p(&|p| p.iono)) / MHZ, mean(&p(&|p| p.axis)) / MHZ];
            println!(
                "| {} | {} | {}-{} | {} | {:+.2} | {:.2} | {:+.2} | {:.2} | {:+.2} ± {:.2} | {:+.2} | {:+.2} | {:+.2} | \
                 {:+.2} | {:.0}-{:.0} | {:.0}-{:.0} | {:+.3} ± {:.3} |",
                set.name,
                arc.0,
                hms(from),
                hms(to),
                m.len(),
                num(&st, "mean"),
                num(&st, "sd"),
                num(&st, "median"),
                num(&st, "robust_sd"),
                num(&st, "slope_per_h"),
                num(&st, "slope_err"),
                vacuum / MHZ,
                terms[0],
                terms[1],
                terms[2],
                el_rx.0,
                el_rx.1,
                el_tx.0,
                el_tx.1,
                -b * 1e3,
                b_err * 1e3
            );
            let mut row = st;
            row["set"] = json!(set.name);
            row["arc"] = json!(arc.0);
            row["from"] = json!(format!("{from}"));
            row["to"] = json!(format!("{to}"));
            row["mean_without_media_and_antenna"] = json!(vacuum / MHZ);
            row["mean_troposphere_term"] = json!(terms[0]);
            let (lo, hi) = range(&p(&|p| p.tropo));
            row["troposphere_term_range"] = json!([lo / MHZ, hi / MHZ]);
            row["mean_ionosphere_term"] = json!(terms[1]);
            row["mean_axis_offset_term"] = json!(terms[2]);
            row["el_rx_deg"] = json!([el_rx.0, el_rx.1]);
            row["el_tx_deg"] = json!([el_tx.0, el_tx.1]);
            row["time_tag_late_ms"] = json!(-b * 1e3);
            row["time_tag_late_ms_err"] = json!(b_err * 1e3);
            row["frequency_rate_hz_per_s"] = json!(range(&rate));
            table.push(row);
        }
    }
    report.insert("reference".into(), Value::Array(table));

    // what the detections do during the DSS-63 acquisition sweeps
    println!("\n## detections during the DSS-63 acquisition sweeps, predicted with the tabulated ramps");
    let mut sweeps = Vec::new();
    for (s, set) in sets.iter().enumerate().take(D63_3 + 1) {
        for (k, sweep) in SWEEPS.iter().enumerate() {
            let oc: Vec<f64> = (0..set.obs.len())
                .filter(|&i| r.preds[s][i].is_some_and(|p| p.arc == ARCS.len() + k))
                .map(|i| r.res[s][i])
                .collect();
            if oc.len() < 10 {
                continue;
            }
            let (lo, hi) = range(&oc);
            println!("  {} in {}: {} obs, O-C from {lo:+.0} to {hi:+.0} Hz", set.name, sweep.0, oc.len());
            sweeps.push(json!({"set": set.name, "sweep": sweep.0, "n": oc.len(), "o_minus_c_hz": [lo, hi]}));
        }
    }
    report.insert("acquisition_sweeps".into(), Value::Array(sweeps));

    // ---------------------------------------------------------------- variants
    let cols: Vec<(usize, usize)> = (0..=D63_3)
        .flat_map(|s| (0..ARCS.len()).map(move |k| (s, k)))
        .filter(|&(s, k)| !r.members(s, k).is_empty())
        .collect();
    let header = |what: &str| {
        println!("\n## {what}");
        let names: Vec<String> = cols
            .iter()
            .map(|&(s, k)| {
                let code = sets[s].name.split(" (").next().unwrap();
                format!("{code}, {}", ARCS[k].0)
            })
            .collect();
        println!("| variant | {} |", names.join(" | "));
        println!("|---|{}", "---|".repeat(cols.len()));
    };
    let scan_summary = |res: &[Vec<f64>]| -> Value {
        let mut entry = serde_json::Map::new();
        for s in [HT, UR, NNO2, D63_2] {
            let v = scan_noise(&sets[s], &r.used[s], &res[s]);
            let (m, md) = (mean(&v) / MHZ, median(&v) / MHZ);
            entry.insert(sets[s].name.into(), json!({"scans": v.len(), "mean_mhz": m, "median_mhz": md}));
        }
        Value::Object(entry)
    };
    let mut var_report = Vec::new();
    let (mut lines, mut pair_lines): (BTreeMap<&str, Vec<String>>, Vec<String>) = Default::default();
    // station differences under a set of residuals: mean per pair of `PAIRS` [mHz]
    let pair_means = |res: &[Vec<f64>]| -> Vec<f64> {
        PAIRS.iter().map(|&(a, b, k)| num(&r.difference(a, b, res, None)[ARCS[k].0], "mean")).collect()
    };
    let pair_cells = |m: &[f64]| m.iter().map(|v| format!("{v:+.2}")).collect::<Vec<_>>().join(" | ");
    pair_lines.push(format!("| reference (ESOC orbit) | {} |", pair_cells(&pair_means(&r.res))));
    // the reference at the epochs the thinned variants use, for like-for-like comparison
    let thinned: Vec<Vec<f64>> = sets
        .iter()
        .zip(&r.res)
        .map(|(set, res)| {
            let keep = |i: usize| (set.obs[i].t.since(utc(SPAN.0)).floor() as usize).is_multiple_of(stride);
            (0..res.len()).map(|i| if keep(i) { res[i] } else { f64::NAN }).collect()
        })
        .collect();
    pair_lines.push(format!("| reference, every {stride} s | {} |", pair_cells(&pair_means(&thinned))));
    let mut noise = serde_json::Map::new();
    noise.insert("reference (ESOC orbit)".into(), scan_summary(&r.res));
    let mut series: Vec<(String, Vec<Vec<f64>>)> = vec![("reference (ESOC orbit)".into(), r.res.clone())];
    // doppio before this experiment had no axis-offset term in Doppler: O-C without it
    let no_axis: Vec<Vec<f64>> = r
        .res
        .iter()
        .zip(&r.preds)
        .map(|(res, p)| res.iter().zip(p).map(|(v, p)| v + p.map_or(0.0, |p| p.axis)).collect())
        .collect();
    pair_lines.push(format!("| without the axis-offset term | {} |", pair_cells(&pair_means(&no_axis))));
    let trend = |res: &[Vec<f64>]| {
        let d = &r.difference(HT, D63_2, res, None)[ARCS[2].0];
        (num(d, "slope_per_h"), num(d, "slope_err"))
    };
    let (with, without) = (trend(&r.res), trend(&no_axis));
    println!(
        "\n## axis offset: trend of Ht - DSS-63 2-way over DSS-63 pass 1 (Ht through transit): {:+.2} ± {:.2} mHz/h with \
         the term, {:+.2} ± {:.2} without",
        with.0, with.1, without.0, without.1
    );
    report.insert(
        "axis_offset_check".into(),
        json!({"pair": "Ht 3-way (PRIDE) - DSS-63 2-way (ODF)", "arc": ARCS[2].0,
               "trend_with_term_mhz_per_h": with, "trend_without_term_mhz_per_h": without,
               "pair_means_without_term_mhz": pair_means(&no_axis)}),
    );
    for var in variants() {
        let t0 = std::time::Instant::now();
        let run = match Run::new(var.config.clone(), var.clocks) {
            Ok(run) => run,
            Err(e) => {
                eprintln!("  {}: not run ({e})", var.label);
                var_report.push(json!({"variant": var.label, "group": var.group, "not_run": format!("{e}")}));
                continue;
            }
        };
        let step = if var.full { 1 } else { stride };
        let (mut cells, mut rows, mut failed_total) = (Vec::new(), Vec::new(), 0);
        let mut var_res: Vec<Vec<f64>> = Vec::new();
        for (s, set) in sets.iter().enumerate().take(D63_3 + 1) {
            let (p, failed) = predict_set(&run, &up, set, var.count, step);
            failed_total += failed;
            let f = |i: usize| p[i].map_or(f64::NAN, |p| p.f);
            var_res.push((0..set.obs.len()).map(|i| set.obs[i].f - f(i)).collect());
            for k in (0..ARCS.len()).filter(|&k| !r.members(s, k).is_empty()) {
                // change of O-C = -(change of the prediction), and the residuals under the variant
                let change = r.arc_stats(s, k, &|i| r.preds[s][i].unwrap().f - f(i));
                let under = r.arc_stats(s, k, &|i| set.obs[i].f - f(i));
                cells.push(format!("{:+.2} ({:.2})", num(&change, "mean"), num(&change, "sd")));
                rows.push(json!({"set": set.name, "arc": ARCS[k].0, "n": change["n"],
                    "change_of_o_minus_c_mean": change["mean"], "change_sd": change["sd"],
                    "change_trend_per_h": change["slope_per_h"],
                    "o_minus_c_mean": under["mean"], "o_minus_c_sd": under["sd"], "o_minus_c_median": under["median"],
                    "o_minus_c_robust_sd": under["robust_sd"], "o_minus_c_trend_per_h": under["slope_per_h"]}));
            }
        }
        lines.entry(var.group).or_default().push(format!("| {} | {} |", var.label, cells.join(" | ")));
        let pairs = pair_means(&var_res);
        pair_lines.push(format!("| {} | {} |", var.label, pair_cells(&pairs)));
        let failures = if failed_total > 0 { format!(" ({failed_total} predictions failed)") } else { String::new() };
        eprintln!("  {} in {:.1} s{failures}", var.label, t0.elapsed().as_secs_f64());
        let pair_rows: Vec<Value> = PAIRS
            .iter()
            .zip(&pairs)
            .map(|(&(a, b, k), m)| json!({"pair": format!("{} - {}", sets[a].name, sets[b].name), "arc": ARCS[k].0, "mean": m}))
            .collect();
        var_report.push(json!({"variant": var.label, "group": var.group, "stride": step,
                               "failed_predictions": failed_total, "arcs": rows, "differences": pair_rows}));
        if var.full {
            noise.insert(var.label.clone(), scan_summary(&var_res));
            series.push((var.label.clone(), var_res));
        }
    }
    for (group, title) in [
        ("orbit", "orbit and Mars centre: change of O-C, mean (sd) [mHz]"),
        ("averaging", "instantaneous or count-averaged prediction: change of O-C, mean (sd) [mHz]"),
        ("model", "model choices: change of O-C, mean (sd) [mHz]"),
        ("legacy", "legacy defects: change of O-C, mean (sd) [mHz]"),
    ] {
        header(title);
        for l in &lines[group] {
            println!("{l}");
        }
    }
    report.insert("variants".into(), Value::Array(var_report));

    header("O-C under the runs that use every observation: mean (sd) [mHz]");
    for (name, res) in &series {
        let cells: Vec<String> = cols
            .iter()
            .map(|&(s, k)| {
                let st = r.arc_stats(s, k, &|i| res[s][i]);
                format!("{:+.2} ({:.2})", num(&st, "mean"), num(&st, "sd"))
            })
            .collect();
        println!("| {name} | {} |", cells.join(" | "));
    }

    // apparent time-tag offsets: O-C against the frequency rate; an along-track orbit error looks the same
    header("apparent lateness of the time tags [ms] (slope of O-C against -df/dt; absorbs along-track orbit error)");
    let mut lateness = serde_json::Map::new();
    for (name, res) in series.iter().take(2) {
        let (mut cells, mut rows) = (Vec::new(), Vec::new());
        for &(s, k) in &cols {
            let m: Vec<usize> = r.members(s, k).into_iter().filter(|&i| r.rate[s][i].is_finite()).collect();
            let rate: Vec<f64> = m.iter().map(|&i| r.rate[s][i]).collect();
            let (b, err) = slope(&rate, &m.iter().map(|&i| res[s][i]).collect::<Vec<_>>());
            cells.push(format!("{:+.3} ± {:.3}", -b * 1e3, err * 1e3));
            rows.push(json!({"set": sets[s].name, "arc": ARCS[k].0, "late_ms": -b * 1e3, "err_ms": err * 1e3}));
        }
        println!("| {name} | {} |", cells.join(" | "));
        lateness.insert(name.clone(), Value::Array(rows));
    }
    report.insert("apparent_tag_lateness".into(), Value::Object(lateness));

    println!("\n## station differences under each variant: mean [mHz]");
    let names: Vec<String> = PAIRS
        .iter()
        .map(|&(a, b, k)| {
            let code = |s: usize| sets[s].name.split(" (").next().unwrap();
            format!("{} - {}, {}", code(a), code(b), ARCS[k].0)
        })
        .collect();
    println!("| variant | {} |", names.join(" | "));
    println!("|---|{}", "---|".repeat(PAIRS.len()));
    for l in &pair_lines {
        println!("{l}");
    }

    // ---------------------------------------------------------------- station differences
    let pairs = [(D63_3, NNO2), (HT, NNO2), (UR, NNO2), (HT, D63_3), (UR, D63_3), (HT, D63_2), (UR, D63_2), (HT, UR)];
    println!("\n## differences of residuals at common reception epochs [mHz] (orbit and uplink cancel)");
    println!(
        "| pair | uplink arc | reception UTC | n | mean | sd (1 s) | sd of 5-min means | trend mHz/h | \
         tags of the first late by ms | df/dt Hz/s |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|");
    let mut diffs = serde_json::Map::new();
    for (a, b) in pairs {
        let d = r.difference(a, b, &r.res, None);
        let name = format!("{} - {}", sets[a].name, sets[b].name);
        for (arc, s) in d.as_object().unwrap() {
            let rate = &s["frequency_rate_hz_per_s"];
            println!(
                "| {name} | {arc} | {}-{} | {} | {:+.2} | {:.2} | {:.2} | {:+.2} ± {:.2} | {:+.3} ± {:.3} | {:.1} .. {:.1} |",
                s["from"].as_str().unwrap(),
                s["to"].as_str().unwrap(),
                s["n"],
                num(s, "mean"),
                num(s, "sd"),
                num(s, "sd_of_5min_means"),
                num(s, "slope_per_h"),
                num(s, "slope_err"),
                num(s, "tags_late_ms"),
                num(s, "tags_late_ms_err"),
                rate[0].as_f64().unwrap(),
                rate[1].as_f64().unwrap()
            );
        }
        diffs.insert(name, d);
    }
    report.insert("differences".into(), Value::Object(diffs));

    // what the PRIDE detections are: with every set predicted as a 1-s mean, the difference to a
    // closed-loop count holds the curvature term (instantaneous - mean) if they are instantaneous
    println!("\n## what the 1-s frequencies are: fraction of the curvature term in differences of residuals");
    println!(
        "| pair | uplink arc | n | instantaneous fraction | sd of the curvature term mHz | tags of the first late by ms |"
    );
    println!("|---|---|---|---|---|---|");
    let find = |label: &str| &series.iter().find(|(name, _)| name == label).expect("full-rate variant").1;
    let (inst, means) = (find(INSTANTANEOUS), find(MEANS));
    let mut kinds = serde_json::Map::new();
    let mut fractions: Vec<(f64, f64)> = Vec::new();
    for (a, b) in [(D63_3, NNO2), (NNO2, D63_3), (HT, NNO2), (HT, D63_3), (HT, D63_2), (UR, NNO2), (UR, D63_3)] {
        let curvature: Vec<f64> = (0..sets[a].obs.len()).map(|i| means[a][i] - inst[a][i]).collect();
        let d = r.difference(a, b, means, Some(&curvature));
        let name = format!("{} - {}", sets[a].name, sets[b].name);
        for (arc, s) in d.as_object().unwrap().iter().filter(|(_, s)| num(s, "curvature_sd_mhz") > 0.5) {
            if sets[a].scans {
                fractions.push((num(s, "instantaneous_fraction"), num(s, "instantaneous_fraction_err")));
            }
            println!(
                "| {name} | {arc} | {} | {:+.2} ± {:.2} | {:.2} | {:+.3} ± {:.3} |",
                s["n"],
                num(s, "instantaneous_fraction"),
                num(s, "instantaneous_fraction_err"),
                num(s, "curvature_sd_mhz"),
                num(s, "tags_late_ms"),
                num(s, "tags_late_ms_err")
            );
        }
        kinds.insert(name, d);
    }
    // weighted mean over the PRIDE pairs; error scaled by the scatter of the pairs about it
    let w: f64 = fractions.iter().map(|(_, e)| 1.0 / (e * e)).sum();
    let m = fractions.iter().map(|(c, e)| c / (e * e)).sum::<f64>() / w;
    let chi2: f64 = fractions.iter().map(|(c, e)| ((c - m) / e).powi(2)).sum();
    let err = (chi2 / (fractions.len() - 1) as f64).max(1.0).sqrt() / w.sqrt();
    println!(
        "  PRIDE detections: instantaneous fraction {m:.2} ± {err:.2} (weighted mean of {} pairs, chi2 {chi2:.1})",
        fractions.len()
    );
    kinds.insert(
        "pride_weighted_mean".into(),
        json!({"fraction": m, "err": err, "pairs": fractions.len(), "chi2": chi2}),
    );
    report.insert("observable_kind".into(), Value::Object(kinds));

    // ---------------------------------------------------------------- the statistic of the paper
    println!(
        "\n## Doppler noise as in the 2016 paper: sd of 10-s averages within 2-minute scans [mHz] \
         (paper: mean 2.5, median 2.2, mode 1.7)"
    );
    println!("| run | {} |", [HT, UR, NNO2, D63_2].map(|s| sets[s].name).join(" | "));
    println!("|---|---|---|---|---|");
    for (name, v) in &noise {
        let cell = |s: usize| {
            let e = &v[sets[s].name];
            format!("{} scans, mean {:.2}, median {:.2}", e["scans"], num(e, "mean_mhz"), num(e, "median_mhz"))
        };
        println!("| {name} | {} |", [HT, UR, NNO2, D63_2].map(cell).join(" | "));
    }
    report.insert("scan_noise_10s_in_2min".into(), Value::Object(noise));

    // ---------------------------------------------------------------- averaging: 10-s and 60-s counts
    println!("\n## instantaneous minus count-averaged prediction at the same epoch [mHz]");
    println!("| data set | uplink arc | count s | n | mean | sd | max abs |");
    println!("|---|---|---|---|---|---|---|");
    let mut averaging = Vec::new();
    for s in [HT, D63_2] {
        let obs = (0..sets[s].obs.len()).step_by(20).filter(|&i| r.used[s][i]).map(|i| sets[s].obs[i]).collect();
        let (name, station, two_way) = (sets[s].name, sets[s].station, sets[s].two_way);
        let sub = Set { name, station, two_way, scans: false, instantaneous: false, obs };
        let (inst, _) = predict_set(&reference, &up, &sub, Count::Instantaneous, 1);
        for t in [1.0, 10.0, 60.0] {
            let (avg, _) = predict_set(&reference, &up, &sub, Count::Fixed(t), 1);
            for (k, arc) in ARCS.iter().enumerate() {
                let d: Vec<f64> = (0..sub.obs.len())
                    .filter_map(|i| Some((inst[i]?, avg[i]?)))
                    .filter(|(a, _)| a.arc == k)
                    .map(|(a, b)| a.vacuum - b.vacuum)
                    .collect();
                if d.is_empty() {
                    continue;
                }
                let worst = d.iter().fold(0.0f64, |w, v| w.max(v.abs()));
                let (m, sdev) = (mean(&d) / MHZ, sd(&d) / MHZ);
                println!(
                    "| {} | {} | {t:.0} | {} | {m:+.3} | {sdev:.3} | {:.3} |",
                    sub.name,
                    arc.0,
                    d.len(),
                    worst / MHZ
                );
                averaging.push(json!({"set": sub.name, "arc": arc.0, "count_s": t, "n": d.len(), "mean": m,
                                      "sd": sdev, "max_abs": worst / MHZ}));
            }
        }
    }
    report.insert("instantaneous_minus_averaged".into(), Value::Array(averaging));

    // ---------------------------------------------------------------- series for plots
    let mut out_series = serde_json::Map::new();
    for (s, set) in sets.iter().enumerate().take(D63_3 + 1) {
        let mut bins: BTreeMap<i64, Vec<usize>> = BTreeMap::new();
        for i in (0..set.obs.len()).filter(|&i| r.used[s][i]) {
            bins.entry((hours(set.obs[i].t) * 12.0).floor() as i64).or_default().push(i);
        }
        let mut rows = Vec::new();
        for (b, m) in &bins {
            let mid = utc(SPAN.0).shift((*b as f64 + 0.5) * 300.0);
            let mut row = json!({"utc": format!("{mid}"), "n": m.len(), "arc": ARCS[r.preds[s][m[0]].unwrap().arc].0});
            for (name, res) in &series {
                let v: Vec<f64> = m.iter().map(|&i| res[s][i]).filter(|v| v.is_finite()).collect();
                row[name.as_str()] = json!(median(&v) / MHZ);
            }
            rows.push(row);
        }
        out_series.insert(set.name.into(), Value::Array(rows));
    }
    report.insert("series_5min_median_o_minus_c_mhz".into(), Value::Object(out_series));

    let out = workspace().join("docs/verification/gr035_doppler.json");
    std::fs::create_dir_all(out.parent().unwrap())?;
    std::fs::write(&out, serde_json::to_string_pretty(&Value::Object(report)).unwrap())?;
    println!("\nwrote {}", out.display());
    Ok(())
}
