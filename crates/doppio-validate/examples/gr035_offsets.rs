//! GR035 sky-offset budget: which differences between the delay model pypride could have given
//! the correlator for Duev et al. 2016 (A&A 593, A34, Fig. 14) and doppio's model move the
//! phase-referenced position of Mars Express, and by how much.
//!
//!     DOPPIO_DATA=/path/to/data DOPPIO_OFFLINE=1 cargo run -p doppio-validate --example gr035_offsets
//!
//! Writes `docs/verification/gr035_offsets.json` and prints the tables of the report.
//!
//! Method. For every MEX scan of the VEX file (mid-scan epoch) and every station of the paper's
//! sub-array above 20 deg elevation, the geocentre-station delay of MEX (near field) and of the
//! phase-reference calibrator J1232-0224 (far field, same epoch) is computed with the reference
//! configuration ("truth as far as doppio knows") and with a candidate. Phase referencing
//! subtracts the calibrator's residual from the spacecraft's, station by station, so what is left
//! of a model error is `D = (applied - truth)_MEX - (applied - truth)_calibrator`. An image then
//! shows the spacecraft displaced from the phase centre by the `x` that solves, over all baselines
//! of the scan with equal weights, `u x_ra + v x_dec = c D` (`u, v` = minus the partials of `c tau`):
//! `x` is "measured minus a priori", the quantity of Fig. 14.
// ponytail: the calibrator is evaluated at the MEX scan epoch instead of interpolating its two
// adjacent scans (exact for model differences linear in time over 5 min; they are diurnal).
// ponytail: equal baseline weights; the paper's Tsys-based weights are not recoverable.

use std::collections::BTreeMap;
use std::path::Path;
use std::sync::Arc;

use doppio::doppio_ephem::{KernelBody, Kernels};
use doppio::doppio_io::Experiment;
use doppio::doppio_station::source::{parse_dec, parse_ra};
use doppio::legacy::{Affects, DEFECTS};
use doppio::{Config, Context, DelayModel, SpacecraftConfig, Target};
use doppio_core::constants::{AU, C, DEG, MAS};
use doppio_core::{Body, Ephemeris, Epoch, Error, Result, State, Tdb, Utc, Vec3, Worldline};
use doppio_validate::lsq;
use serde_json::{Value, json};

/// The paper's three sub-arrays (Fig. 3 colours; reference stations Bd, Ys, Pt): end of the
/// window [h since 2013-12-28T00 UTC] and stations. T6 was dropped in the paper. The VEX file
/// also schedules Ke, Ym, Ku and La, which the paper does not use.
const SUBARRAYS: [(f64, &[&str]); 3] = [
    (24.75, &["Cd", "Yg", "Ww", "Km", "Hb", "Bd", "Ur"]),
    (31.75, &["Zc", "Hh", "Wz", "Sv", "Mc", "Wb", "On", "Ys"]),
    (f64::INFINITY, &["Sc", "Hn", "Nl", "Pt", "Kp", "Fd", "Br", "Ov", "Mk"]),
];
/// Windows of the tables [h since 2013-12-28T00 UTC]; the last is the paper's best-calibrated range.
const WINDOWS: [(&str, f64, f64); 5] = [
    ("12-28 18:15..00:30 (Bd)", 18.0, 24.75),
    ("12-29 01:00..07:30 (Ys)", 24.75, 31.75),
    ("12-29 08:00..14:30 (Pt)", 31.75, 38.5),
    ("12-29 14:30..18:30 (Pt)", 38.5, 43.0),
    ("12-29 01:00..14:30 (best)", 24.75, 38.5),
];
const BEST: usize = 4;
/// Elevation cut-off of the paper.
const EL_MIN: f64 = 20.0 * DEG;
/// MEX carrier [Hz]: the frequency of the dispersive terms.
const CARRIER: f64 = 8420.77e6;
const ESOC: &str = "esa/MARS-EXPRESS/spk/ORMM_T19_131201000000_01033.BSP";
const ROB: &str = "esa/MARS-EXPRESS/spk/MEX_ROB_130101_131231_001.BSP";
/// J1232-0224 = 1229-021 as correlated: pypride `cats/glo.src` (rfc_2013c), and two alternatives.
const CAL_GLO: (&str, &str) = ("12 32 00.016013", "-02 24 04.79493");
const CAL_RFC2014B: (&str, &str) = ("12 32 00.016010", "-02 24 04.79506");

/// One station in one MEX scan: delays [s] of the spacecraft and of the calibrator.
#[derive(Clone, Copy)]
struct Tau {
    sc: f64,
    sc_phase: f64,
    /// The Earth's own relativistic light-time term inside `sc` (pypride's Fukushima path has none).
    sc_earth: f64,
    cal: f64,
    cal_phase: f64,
    el: f64,
    u: f64,
    v: f64,
}
/// `[scan][station]`, `None` = station not in the scan (or, legacy only, no converged delay).
type Run = Vec<Vec<Option<Tau>>>;
/// Which (spacecraft, calibrator) delays of a [`Tau`] to compare.
type Pick = fn(&Tau) -> (f64, f64);
const GROUP: Pick = |t| (t.sc, t.cal);
const PHASE: Pick = |t| (t.sc_phase, t.cal_phase);
const FUKUSHIMA: Pick = |t| (t.sc - t.sc_earth, t.cal);

struct Scan {
    utc: Epoch<Utc>,
    hours: f64,
    mode: String,
    present: Vec<bool>,
}

/// A worldline displaced on the sky as seen from the geocentre and/or read at a shifted epoch.
struct Shifted {
    inner: Arc<dyn Worldline>,
    eph: Arc<dyn Ephemeris>,
    dt: f64,
    east: f64,
    north: f64,
}

impl Worldline for Shifted {
    fn state(&self, tdb: Epoch<Tdb>) -> Result<State> {
        let mut s = self.inner.state(tdb + self.dt)?;
        let g = s.pos - self.eph.state(Body::EARTH, tdb)?.pos;
        let (ra, dec) = g.to_lon_lat();
        let east = Vec3::new(-ra.sin(), ra.cos(), 0.0);
        let north = Vec3::new(-dec.sin() * ra.cos(), -dec.sin() * ra.sin(), dec.cos());
        s.pos += (east * self.east + north * self.north) * g.norm();
        Ok(s)
    }
}

/// A body at rest in the BCRS.
struct Fixed(Vec3);

impl Worldline for Fixed {
    fn state(&self, _: Epoch<Tdb>) -> Result<State> {
        Ok(State { pos: self.0, vel: Vec3::default() })
    }
}

fn stations() -> Vec<&'static str> {
    SUBARRAYS.iter().flat_map(|s| s.1.iter().copied()).chain(["T6"]).collect()
}

fn config(ids: &[&str], orbit: Option<&str>) -> Result<Config> {
    let mut c = Config::default();
    c.spacecraft.push(match orbit {
        Some(k) => {
            SpacecraftConfig { name: "mex".into(), id: Some(-41), kernels: vec![k.into()], ..Default::default() }
        }
        None => SpacecraftConfig { name: "mex".into(), mission: Some("mex".into()), ..Default::default() },
    });
    ids.iter().try_for_each(|id| c.enable_legacy(id))?;
    Ok(c)
}

fn compute(ctx: &Context, exp: &Experiment, scans: &[Scan], sc: &Target, cal: &Target) -> Result<Run> {
    let geo = ctx.geocentre();
    let observers =
        stations().iter().map(|code| ctx.observer(&exp.station(code)?.site_name)).collect::<Result<Vec<_>>>()?;
    let one = |scan: &Scan, i: usize| -> Result<Option<Tau>> {
        // LEGACY mode-frequency: the first channel of the mode for everything
        let f = if ctx.config().legacy.mode_frequency { exp.legacy_mode_frequency(&scan.mode)? } else { CARRIER };
        let delay = |target| ctx.delay(&geo, &observers[i], target, scan.utc, Some(f));
        let (a, b) = match (delay(sc), delay(cal)) {
            (Ok(a), Ok(b)) => (a, b),
            // LEGACY single-f64-jd: the staircase ephemeris can stall an iteration
            (Err(Error::Convergence(_)), _) | (_, Err(Error::Convergence(_))) => return Ok(None),
            (Err(e), _) | (_, Err(e)) => return Err(e),
        };
        let DelayModel::NearField(nf) = &a.model else {
            return Err(Error::Other("the spacecraft target is not a near-field body".into()));
        };
        let sc_earth = nf.shapiro.iter().filter(|(body, _)| *body == Body::EARTH).map(|&(_, x)| x).sum();
        let (sc, cal) = (a.total, b.total);
        Ok(Some(Tau {
            sc,
            sc_phase: a.phase_delay(),
            sc_earth,
            cal,
            cal_phase: b.phase_delay(),
            el: a.station2.el,
            u: a.uvw.x,
            v: a.uvw.y,
        }))
    };
    scans
        .iter()
        .map(|scan| (0..observers.len()).map(|i| if scan.present[i] { one(scan, i) } else { Ok(None) }).collect())
        .collect()
}

/// Apparent displacement of the spacecraft in one scan [mas], and the rms of the baseline
/// delay errors before and after removing it [ps].
#[derive(Clone, Copy)]
struct Offset {
    hours: f64,
    ra: f64,
    dec: f64,
    before: f64,
    after: f64,
    stations: usize,
}

/// Per scan: `D` per station, then the least-squares sky offset over all baselines.
fn offsets(scans: &[Scan], base: &Run, applied: (&Run, Pick), truth: (&Run, Pick), subarrays: bool) -> Vec<Offset> {
    let names = stations();
    let mut out = Vec::new();
    for (k, scan) in scans.iter().enumerate() {
        let array = SUBARRAYS.iter().find(|s| scan.hours < s.0).map_or(&[][..], |s| s.1);
        let sta: Vec<(f64, f64, f64)> = (0..names.len())
            .filter(|&i| !subarrays || array.contains(&names[i]))
            .filter_map(|i| {
                let (b, a, t) = (base[k][i]?, applied.0[k][i]?, truth.0[k][i]?);
                let ((a_sc, a_cal), (t_sc, t_cal)) = (applied.1(&a), truth.1(&t));
                let d = (a_sc - t_sc) - (a_cal - t_cal);
                // LEGACY iono-pierce-point leaves NaN where pypride's formula has no solution
                (b.el >= EL_MIN && d.is_finite()).then_some((b.u, b.v, d))
            })
            .collect();
        if sta.len() < 3 {
            continue;
        }
        // rows in ps per mas, right-hand sides in ps: the unknowns come out in mas
        let (mut a, mut y) = (Vec::new(), Vec::new());
        for (i, p) in sta.iter().enumerate() {
            for q in &sta[i + 1..] {
                a.extend([(q.0 - p.0) / C * MAS * 1e12, (q.1 - p.1) / C * MAS * 1e12]);
                y.push((q.2 - p.2) * 1e12);
            }
        }
        let rms = |sum: f64| (sum / y.len() as f64).sqrt();
        if let Ok(fit) = lsq::solve(&a, &y, &vec![1.0; y.len()], 2) {
            let before = rms(y.iter().map(|v| v * v).sum());
            let (ra, dec) = (fit.x[0], fit.x[1]);
            out.push(Offset { hours: scan.hours, ra, dec, before, after: rms(fit.chi2), stations: sta.len() });
        }
    }
    out
}

fn mean_sd(v: &[f64]) -> (f64, f64) {
    let n = v.len() as f64;
    let m = v.iter().sum::<f64>() / n;
    (m, (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (n - 1.0).max(1.0)).sqrt())
}

/// Mean and scatter of (hours, ra, dec) points in a window: `[ra, dec, sd_ra, sd_dec, n]`.
fn window(points: &[(f64, f64, f64)], w: usize) -> [f64; 5] {
    let sel: Vec<_> = points.iter().filter(|p| p.0 >= WINDOWS[w].1 && p.0 < WINDOWS[w].2).collect();
    if sel.is_empty() {
        return [f64::NAN, f64::NAN, f64::NAN, f64::NAN, 0.0];
    }
    let (ra, dec) =
        (mean_sd(&sel.iter().map(|p| p.1).collect::<Vec<_>>()), mean_sd(&sel.iter().map(|p| p.2).collect::<Vec<_>>()));
    [ra.0, dec.0, ra.1, dec.1, sel.len() as f64]
}

/// Observed minus predicted in the best window, `[mean, sd, n]`: the prediction (hours, mas) is
/// interpolated linearly to the observed epochs; points further than 15 min from a scan are left out.
fn residual(observed: &[(f64, f64, f64)], predicted: &[(f64, f64)]) -> [f64; 3] {
    let r: Vec<f64> = observed
        .iter()
        .filter(|o| o.0 >= WINDOWS[BEST].1 && o.0 < WINDOWS[BEST].2)
        .filter_map(|o| {
            let i = predicted.partition_point(|p| p.0 < o.0);
            let (a, b) = (predicted.get(i.wrapping_sub(1)), predicted.get(i));
            let near = |p: &&(f64, f64)| (p.0 - o.0).abs() < 0.25;
            match (a.filter(near), b.filter(near)) {
                (Some(a), Some(b)) => Some(o.1 - (a.1 + (b.1 - a.1) * (o.0 - a.0) / (b.0 - a.0))),
                (Some(p), None) | (None, Some(p)) => Some(o.1 - p.1),
                (None, None) => None,
            }
        })
        .collect();
    let (mean, sd) = mean_sd(&r);
    [mean, sd, r.len() as f64]
}

fn round(x: f64, digits: i32) -> Value {
    let s = 10f64.powi(digits);
    if x.is_finite() { json!((x * s).round() / s) } else { Value::Null }
}

/// One row of the report: the table line on stdout and the JSON record.
fn report(id: &str, what: &str, fits: &[Offset], all: &[Offset]) -> Value {
    let pts: Vec<(f64, f64, f64)> = fits.iter().map(|o| (o.hours, o.ra, o.dec)).collect();
    let w: Vec<[f64; 5]> = (0..WINDOWS.len()).map(|i| window(&pts, i)).collect();
    let best: Vec<&Offset> = fits.iter().filter(|o| o.hours >= WINDOWS[BEST].1 && o.hours < WINDOWS[BEST].2).collect();
    let rms = |f: fn(&Offset) -> f64| mean_sd(&best.iter().map(|o| f(o)).collect::<Vec<_>>()).0;
    let (before, after) = (rms(|o| o.before), rms(|o| o.after));
    let all_best = window(&all.iter().map(|o| (o.hours, o.ra, o.dec)).collect::<Vec<_>>(), BEST);
    let hourly: Vec<Value> = (18..43)
        .filter_map(|h| {
            let sel: Vec<_> = pts.iter().filter(|p| p.0.floor() as i32 == h).collect();
            let n = sel.len() as f64;
            (n > 0.0).then(|| {
                json!([
                    h % 24,
                    round(sel.iter().map(|p| p.1).sum::<f64>() / n, 4),
                    round(sel.iter().map(|p| p.2).sum::<f64>() / n, 4)
                ])
            })
        })
        .collect();
    println!(
        "| {id} | {:+.3}, {:+.3} | {:.3}, {:.3} | {:+.2}, {:+.2} | {:+.2}, {:+.2} | {:+.2}, {:+.2} | {:+.2}, {:+.2} | {:.1} -> {:.1} | {:+.3}, {:+.3} |",
        w[BEST][0],
        w[BEST][1],
        w[BEST][2],
        w[BEST][3],
        w[0][0],
        w[0][1],
        w[1][0],
        w[1][1],
        w[2][0],
        w[2][1],
        w[3][0],
        w[3][1],
        before,
        after,
        all_best[0],
        all_best[1]
    );
    json!({
        "id": id, "what": what,
        "windows": WINDOWS.iter().zip(&w).map(|(win, s)| json!({
            "window": win.0, "ra_mas": round(s[0], 4), "dec_mas": round(s[1], 4),
            "sd_ra_mas": round(s[2], 4), "sd_dec_mas": round(s[3], 4), "scans": s[4] as u32 })).collect::<Vec<_>>(),
        "best_window_baseline_rms_ps": { "before_fit": round(before, 2), "after_fit": round(after, 2) },
        "best_window_all_stations_in_scan": [round(all_best[0], 4), round(all_best[1], 4)],
        "hourly_utc_ra_dec_mas": hourly,
    })
}

fn main() -> Result<()> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let exp = Experiment::parse(&std::fs::read_to_string(root.join("../doppio-io/tests/data/GR035.vix"))?)?;
    let (t0, t1) = doppio::experiment_span(&exp)?;
    let day0: Epoch<Utc> = Epoch::from_ymd(2013, 12, 28, 0.0);
    let names = stations();
    let scans: Vec<Scan> = exp
        .scans
        .iter()
        .filter(|s| s.sources.iter().any(|n| n.starts_with("M36") || n == "MEXFLYBY"))
        .map(|s| {
            let utc = s.start.shift(0.5 * s.stations.iter().map(|x| x.data_stop).fold(0.0, f64::max));
            let present = names.iter().map(|n| s.stations.iter().any(|x| x.code == *n)).collect();
            Scan { utc, hours: utc.since(day0) / 3600.0, mode: s.mode.clone(), present }
        })
        .collect();

    // ---- reference: DE440, ITRF2020, 20 C04, ESOC orbit, VMF3, CODE maps, ICRF3 calibrator
    let ctx = Context::new(config(&[], None)?, t0, t1)?;
    let (mex, cal) = (ctx.target("mex")?, ctx.target("1229-021")?);
    let base = compute(&ctx, &exp, &scans, &mex, &cal)?;
    let fit = |applied: (&Run, Pick), truth: (&Run, Pick), subarrays| offsets(&scans, &base, applied, truth, subarrays);
    let mut records: Vec<Value> = Vec::new();
    let mut series: BTreeMap<String, Vec<Offset>> = BTreeMap::new();
    let mut row = |id: &str, what: &str, applied: (&Run, Pick), truth: (&Run, Pick)| {
        let fits = fit(applied, truth, true);
        records.push(report(id, what, &fits, &fit(applied, truth, false)));
        series.insert(id.to_string(), fits.clone());
        fits
    };
    let Target::Body { worldline, .. } = &mex else { unreachable!("mex is a body") };
    let shifted = |dt: f64, east: f64, north: f64| {
        let line = Shifted { inner: worldline.clone(), eph: ctx.ephemeris().clone(), dt, east, north };
        compute(&ctx, &exp, &scans, &Target::body("mex", Arc::new(line)), &cal)
    };

    // ---- self-check of partials, signs and the fit: an a priori 1 mas east / north of the truth
    // must be measured 1 mas west / south of the a priori, in every scan
    let mut check = Vec::new();
    for (east, north) in [(1.0, 0.0), (0.0, 1.0)] {
        let fits = fit((&shifted(0.0, east * MAS, north * MAS)?, GROUP), (&base, GROUP), true);
        let worst = fits.iter().map(|o| (o.ra + east).abs().max((o.dec + north).abs())).fold(0.0, f64::max);
        assert!(worst < 2e-3 && fits.len() > 150, "known 1 mas shift recovered to {worst} mas in {} scans", fits.len());
        check.push(json!({ "a_priori_shift_mas": [east, north], "scans": fits.len(), "worst_error_mas": worst }));
    }

    // ---- the two paths must close: a body at rest 3e6 au away in the calibrator's direction,
    // through the near-field path, against a source in the same geocentric direction through the
    // far-field path (wavefront curvature left: b^2/2R = 0.15 ps)
    let Target::Source { k: k_cal, .. } = &cal else { unreachable!("calibrator is a source") };
    let far = *k_cal * (3e6 * AU);
    let body = Target::body("far", Arc::new(Fixed(far)));
    let mut closure: f64 = 0.0;
    for scan in scans.iter().step_by(10) {
        let earth = ctx.ephemeris().state(Body::EARTH, ctx.ephemeris().tdb(scan.utc.to_tt()))?.pos;
        let source = Target::Source { name: "far".into(), k: (far - earth).unit() };
        for (code, _) in names.iter().zip(&scan.present).filter(|(_, present)| **present) {
            let obs = ctx.observer(&exp.station(code)?.site_name)?;
            let delay = |t| ctx.delay(&ctx.geocentre(), &obs, t, scan.utc, Some(CARRIER));
            let (near, flat) = (delay(&body)?, delay(&source)?);
            if near.station2.el >= EL_MIN {
                closure = closure.max((near.total - flat.total).abs());
            }
        }
    }
    assert!(closure < 1e-12, "near-field and far-field paths differ by {closure} s for one direction");

    // ---- geometry
    let (ra, dec) = {
        let p = ctx.pointing(&ctx.geocentre(), &mex, scans[scans.len() / 2].utc, false)?;
        (p.ra, p.dec)
    };
    let separation = Vec3::from_lon_lat(ra, dec).dot(*k_cal).acos() / DEG;
    // scans fitted per window, and the smallest and mean number of stations in a fit
    let used: Vec<Value> = WINDOWS
        .iter()
        .map(|w| {
            let n: Vec<f64> = fit((&base, GROUP), (&base, PHASE), true)
                .iter()
                .filter(|o| o.hours >= w.1 && o.hours < w.2)
                .map(|o| o.stations as f64)
                .collect();
            json!({ "window": w.0, "scans": n.len(), "stations_min": n.iter().copied().fold(f64::NAN, f64::min),
                    "stations_mean": round(mean_sd(&n).0, 1) })
        })
        .collect();

    println!(
        "| candidate | best window: dRA*, dDec [mas] | sd over scans | sub-array 1 | sub-array 2 | sub-array 3 a | sub-array 3 b | baseline rms before -> after fit [ps] | all stations in scan |"
    );
    println!("|---|---|---|---|---|---|---|---|---|");

    // ---- every delay-relevant defect of the registry, one at a time
    let mut skipped = Vec::new();
    for d in DEFECTS.iter().filter(|d| d.affects != Affects::Doppler) {
        let reason = match d.id {
            "eop-c04-05" => Some("05 C04 ends 2012-01-03"),
            "lagrange-tables" => Some("applies to tabulated (Horizons/OEM) orbits; the orbit here is an SPK"),
            "dec-sign" => Some("no source of the experiment has -1 deg < Dec < 0"),
            "del-negate-phase" => Some("the .del phase column is zero"),
            _ => None,
        };
        if let Some(reason) = reason {
            skipped.push(json!({ "id": d.id, "reason": reason }));
            continue;
        }
        let c = Context::new(config(&[d.id], None)?, t0, t1)?;
        let run = compute(&c, &exp, &scans, &c.target("mex")?, &cal)?;
        row(d.id, d.title, (&run, GROUP), (&base, GROUP));
        if d.id == "earth-shapiro" {
            row(
                "earth-shapiro/fukushima",
                "pypride delay_nf_fukushima: no Earth term in the near field, none in the far field (geocentric phase centre)",
                (&run, FUKUSHIMA),
                (&base, GROUP),
            );
        }
    }

    // ---- candidates outside the registry
    row(
        "iono-group-sign",
        "ionospheric delay applied to fringe phases with the group sign (audit B7)",
        (&base, GROUP),
        (&base, PHASE),
    );
    for (id, what, (ra, dec)) in [
        ("calibrator-glo.src", "J1232-0224 at the pypride glo.src position (rfc_2013c) instead of ICRF3", CAL_GLO),
        ("calibrator-rfc2014b", "J1232-0224 at the rfc_2014b position instead of ICRF3", CAL_RFC2014B),
    ] {
        let assumed = Target::source("cal", parse_ra(ra)?, parse_dec(dec)?);
        let run = compute(&ctx, &exp, &scans, &mex, &assumed)?;
        let fits = row(id, what, (&run, GROUP), (&base, GROUP));
        // the spacecraft must move by "assumed minus true" of the calibrator
        let Target::Source { k, .. } = &assumed else { unreachable!() };
        let (east, north) = doppio::doppio_ephem::compare::sky_offset(*k, *k_cal);
        let got = window(&fits.iter().map(|o| (o.hours, o.ra, o.dec)).collect::<Vec<_>>(), BEST);
        assert!((got[0] - east / MAS).abs() < 5e-3 && (got[1] - north / MAS).abs() < 5e-3, "{id}: {got:?}");
    }
    let vex_cal = exp.source("J1232-0224")?;
    let cal_vex = compute(&ctx, &exp, &scans, &mex, &Target::source("cal", vex_cal.ra, vex_cal.dec))?;
    row(
        "calibrator-vex",
        "J1232-0224 at the VEX position (rfc_2012b) instead of ICRF3",
        (&cal_vex, GROUP),
        (&base, GROUP),
    );
    {
        let c = Context::new(config(&[], Some(ROB))?, t0, t1)?;
        let run = compute(&c, &exp, &scans, &c.target("mex")?, &cal)?;
        row(
            "orbit-rob-is-truth",
            "ESOC orbit as a priori if the ROB orbit (MEX_ROB_130101_131231_001) were the truth",
            (&base, GROUP),
            (&run, GROUP),
        );
    }
    {
        // the old TASC route: spacecraft barycentric state built by ESOC on DE405, Earth from DE421
        let store = std::env::var("DOPPIO_DATA").map_err(|_| Error::Missing("DOPPIO_DATA".into()))?;
        let mut pool = Kernels::new();
        pool.load(Path::new(&store).join("kernels/de405.bsp"))?;
        pool.load(Path::new(&store).join(ESOC))?;
        let c = Context::new(config(&["ephemeris-de421"], None)?, t0, t1)?;
        let run = compute(
            &c,
            &exp,
            &scans,
            &Target::body("mex", Arc::new(KernelBody::new(Arc::new(pool), Body::MEX))),
            &cal,
        )?;
        row(
            "ephemeris-mixed-405-421",
            "spacecraft barycentric state from DE405 (ESOC TASC route), Earth and planets from DE421",
            (&run, GROUP),
            (&base, GROUP),
        );
    }
    row(
        "orbit-time-tag-10ms",
        "spacecraft ephemeris read 10 ms late (sensitivity, not a known defect)",
        (&shifted(0.010, 0.0, 0.0)?, GROUP),
        (&base, GROUP),
    );
    for (id, what, change, truth) in [
        (
            "gauge-troposphere-off",
            "no troposphere in the model at all (size of the whole differential term)",
            "troposphere",
            GROUP,
        ),
        ("gauge-troposphere-gpt3", "GPT3 climatology instead of the VMF3 site product", "gpt3", GROUP),
        ("gauge-ionosphere-off", "no ionosphere in the model at all, phase observable", "ionosphere", PHASE),
        ("gauge-solar-plasma", "solar plasma (Leblanc 1998) in the model, group sign, against none", "plasma", GROUP),
    ] {
        let mut cfg = config(&[], None)?;
        match change {
            "troposphere" => cfg.media.troposphere = doppio::config::TroposphereModel::Off,
            "gpt3" => cfg.media.troposphere = doppio::config::TroposphereModel::Gpt3,
            "plasma" => cfg.media.solar_plasma = doppio::config::SolarPlasma::Leblanc,
            _ => cfg.media.ionosphere = doppio::config::IonosphereModel::Off,
        }
        let c = Context::new(cfg, t0, t1)?;
        let run = compute(&c, &exp, &scans, &c.target("mex")?, &cal)?;
        row(id, what, (&run, GROUP), (&base, truth));
    }

    // ---- what the correlator model of the paper could have been, all at once, against the
    // phase delay of the reference. 08 C04 was the IERS series of 2014-2015 (14 C04: 2017).
    let common = [
        "earth-shapiro",
        "ut1-utc-interpolation",
        "nutation-iau2000a",
        "no-ut1-libration",
        "ocean-tides-iers2010",
        "eop-c04-08",
        "site-epoch-2000",
        "pole-tide",
        "otl-en-swap",
        "thermal-sign",
        "iono-no-map-rotation",
        "ionex-igs",
        "tropo-vmf1",
        "mode-frequency",
    ];
    let glo = Target::source("cal", parse_ra(CAL_GLO.0)?, parse_dec(CAL_GLO.1)?);
    for (id, what, extra, pick) in [
        (
            "scenario-fukushima-de405",
            "inp.cfg of 2015-09-07: nf_model = Fukushima, DE405",
            &["ephemeris-de405"][..],
            FUKUSHIMA,
        ),
        ("scenario-fukushima-de421", "Fukushima with DE421", &["ephemeris-de421"][..], FUKUSHIMA),
        (
            "scenario-moyer-de405",
            "nf_model = Moyer (double Shapiro, no simultaneity), DE405",
            &["ephemeris-de405", "double-shapiro", "no-simultaneity"][..],
            GROUP,
        ),
        (
            "scenario-moyer-de421",
            "ipy/inp.py of 2015-09-07: Moyer, DE421",
            &["ephemeris-de421", "double-shapiro", "no-simultaneity"][..],
            GROUP,
        ),
    ] {
        let ids: Vec<&str> = common.iter().chain(extra).copied().collect();
        let c = Context::new(config(&ids, None)?, t0, t1)?;
        let run = compute(&c, &exp, &scans, &c.target("mex")?, &glo)?;
        let what = format!("{what}; glo.sit, 08 C04, VMF1, IGS maps, glo.src calibrator, legacy tides");
        row(id, &format!("{what}; ionosphere at the group sign"), (&run, pick), (&base, PHASE));
        row(
            &format!("{id}/no-iono-sign"),
            &format!("{what}; ionosphere at the phase sign"),
            (&run, pick),
            (&base, GROUP),
        );
    }

    // ---- the published figure, digitized (blue = RA, red = Dec; measured minus a priori)
    let csv = std::fs::read_to_string(root.join("tests/data/gr035/fig14_digitized.csv"))?;
    let digitized = |coord: &str| -> Vec<(f64, f64, f64)> {
        let rows = csv.lines().filter(|l| !l.starts_with('#')).map(|l| l.split(',').collect::<Vec<_>>());
        rows.filter(|f| f.len() == 3 && f[2] == coord)
            .map(|f| (f[0].parse().unwrap(), f[1].parse().unwrap(), 0.0))
            .collect()
    };
    let (obs_ra, obs_dec) = (digitized("RA"), digitized("Dec"));
    let observed: Vec<Value> = (0..WINDOWS.len())
        .map(|i| {
            let (r, d) = (window(&obs_ra, i), window(&obs_dec, i));
            println!(
                "observed {}: RA {:+.2} (sd {:.2}, n {}), Dec {:+.2} (sd {:.2}, n {})",
                WINDOWS[i].0, r[0], r[2], r[4], d[0], d[2], d[4]
            );
            json!({ "window": WINDOWS[i].0, "ra_mas": round(r[0], 3), "sd_ra_mas": round(r[2], 3), "n_ra": r[4] as u32,
                    "dec_mas": round(d[0], 3), "sd_dec_mas": round(d[2], 3), "n_dec": d[4] as u32 })
        })
        .collect();

    // ---- which combination does the figure support? Observed minus predicted, point by point
    println!(
        "| correlator model minus doppio | predicted, best window [mas] | observed - predicted: mean | sd | sd of the observed alone |"
    );
    println!("|---|---|---|---|---|");
    let fuk = "scenario-fukushima-de405/no-iono-sign";
    let mut combinations = Vec::new();
    for (label, parts) in [
        ("nothing (the published offsets themselves)", &[][..]),
        ("ephemeris-de405", &["ephemeris-de405"][..]),
        ("ephemeris-de405 + calibrator-glo.src", &["ephemeris-de405", "calibrator-glo.src"][..]),
        ("scenario-fukushima-de405, ionosphere harmless (phase sign)", &[fuk][..]),
        ("the same, no ionosphere in the correlator model", &[fuk, "gauge-ionosphere-off"][..]),
        ("the same, ionosphere at the group sign", &["scenario-fukushima-de405"][..]),
        ("the same, group sign and legacy pierce point", &["scenario-fukushima-de405", "iono-pierce-point"][..]),
        ("scenario-fukushima-de405 (phase sign) + ROB orbit as truth", &[fuk, "orbit-rob-is-truth"][..]),
        ("scenario-fukushima-de421 (phase sign)", &["scenario-fukushima-de421/no-iono-sign"][..]),
        ("ephemeris-mixed-405-421 + calibrator-glo.src", &["ephemeris-mixed-405-421", "calibrator-glo.src"][..]),
        ("scenario-moyer-de405 (phase sign)", &["scenario-moyer-de405/no-iono-sign"][..]),
        ("scenario-moyer-de421 (phase sign)", &["scenario-moyer-de421/no-iono-sign"][..]),
    ] {
        // sum of the parts, scan by scan (the fits are linear in the delay differences)
        let mut sum: Vec<(f64, f64, f64)> = series["ephemeris-de405"].iter().map(|o| (o.hours, 0.0, 0.0)).collect();
        for part in parts {
            let by_scan: BTreeMap<u64, &Offset> = series[*part].iter().map(|o| (o.hours.to_bits(), o)).collect();
            sum = sum
                .iter()
                .filter_map(|p| by_scan.get(&p.0.to_bits()).map(|o| (p.0, p.1 + o.ra, p.2 + o.dec)))
                .collect();
        }
        let predicted = window(&sum, BEST);
        let ra = residual(&obs_ra, &sum.iter().map(|p| (p.0, p.1)).collect::<Vec<_>>());
        let dec = residual(&obs_dec, &sum.iter().map(|p| (p.0, p.2)).collect::<Vec<_>>());
        let (alone_ra, alone_dec) = (window(&obs_ra, BEST)[2], window(&obs_dec, BEST)[2]);
        println!(
            "| {label} | {:+.2}, {:+.2} | {:+.2}, {:+.2} | {:.2}, {:.2} | {alone_ra:.2}, {alone_dec:.2} |",
            predicted[0], predicted[1], ra[0], dec[0], ra[1], dec[1]
        );
        combinations.push(json!({ "model": label, "parts": parts,
            "predicted_best_window_mas": [round(predicted[0], 3), round(predicted[1], 3)],
            "observed_minus_predicted_mean_mas": [round(ra[0], 3), round(dec[0], 3)],
            "observed_minus_predicted_sd_mas": [round(ra[1], 3), round(dec[1], 3)],
            "points": [ra[2] as u32, dec[2] as u32] }));
    }

    let out = json!({
        "experiment": "GR035, 2013-12-28/29, Mars Express; Duev et al. 2016, A&A 593, A34, Fig. 14",
        "sign": "offsets are 'measured minus a priori' in (RA cos Dec, Dec) [mas], as in Fig. 14: the displacement an image would show if the correlator model were the candidate and the reference were the truth",
        "reference": { "config_sha256": ctx.provenance().config_sha256, "ephemeris": "de440s + mar099s", "orbit": ESOC,
            "calibrator": "J1232-0224 at ICRF3 S/X", "frequency_hz": CARRIER, "elevation_cutoff_deg": 20,
            "weights": "all baselines of the paper's sub-array in the scan, equal weights" },
        "geometry": { "mex_scans": scans.len(), "fits": used,
            "mex_ra_deg": ra / DEG, "mex_dec_deg": dec / DEG, "calibrator_separation_deg": separation },
        "self_check": check,
        "near_far_closure_max_ps": round(closure * 1e12, 3),
        "observed_fig14_digitized": observed,
        "candidates": records,
        "combinations_against_fig14_best_window": combinations,
        "not_applicable": skipped,
    });
    let path = root.join("../../docs/verification/gr035_offsets.json");
    std::fs::create_dir_all(path.parent().unwrap())?;
    std::fs::write(&path, serde_json::to_string_pretty(&out).map_err(|e| Error::Other(e.to_string()))? + "\n")?;
    println!(
        "{} MEX scans; MEX at RA {:.3} deg, Dec {:.3} deg, {separation:.2} deg from the calibrator; wrote {}",
        scans.len(),
        ra / DEG,
        dec / DEG,
        path.display()
    );
    Ok(())
}
