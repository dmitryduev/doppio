//! The observation planner. Offline: a Mars-Express-like orbiter in the analytic solar system of
//! `doppio_model::mock`, the builtin station catalogue and three made-up calibrators; the plan
//! must keep its promises and its VEX file must run through the pipeline. With `DOPPIO_DATA`:
//! the case with known truth, Mars Express on 2013-12-28/29 (GR035), against numbers obtained
//! independently with astropy (`.notes/planner/astropy_check.py`).

use std::path::{Path, PathBuf};
use std::sync::Arc;

use arrow_array::{Array, BooleanArray, StringArray};
use doppio::library::{self, Calibrator, Flux, Spacecraft, StationInfo};
use doppio::plan::{Kind, ObservingPlan, Request, plan, plan_observation, select_stations};
use doppio::{Config, Context, Target};
use doppio_core::constants::{AU, DEG};
use doppio_core::{Epoch, Utc};
use doppio_io::Experiment;
use doppio_model::mock::MockEphemeris;
use doppio_station::station::Mount;

fn text(rel: &str) -> String {
    let path: PathBuf = Path::new(env!("CARGO_MANIFEST_DIR")).join("..").join(rel);
    String::from_utf8(std::fs::read(&path).unwrap_or_else(|e| panic!("{rel}: {e}"))).unwrap()
}

/// As in `tests/offline.rs`: every provider injected from files of the repository.
fn context(t0: Epoch<Utc>, t1: Epoch<Utc>) -> Context {
    let eph = MockEphemeris::solar_system(Epoch::from_ymd(2013, 12, 29, 0.0), 0.983 * AU, 56.7 * DEG, 200.0 * DEG);
    let mut config = Config::default();
    config.model.bodies = eph.gravitating().iter().map(|b| b.0).collect();
    config.media.troposphere = doppio::config::TroposphereModel::Off;
    config.media.ionosphere = doppio::config::IonosphereModel::Off;
    let mut store = doppio_data::Store::at(Path::new(env!("CARGO_TARGET_TMPDIR")).join("no-store"));
    store.offline = true;
    Context::builder(config)
        .store(store)
        .leap_seconds(doppio_data::parse_leap_seconds(&text("doppio-data/tests/data/leap-seconds.list")).unwrap())
        .ephemeris(Arc::new(eph))
        .eop(doppio_earth::EopSeries::parse_c04(&text("doppio-earth/tests/data/eop/eopc04_14.2013-12.cat")).unwrap())
        .build(t0, t1)
        .unwrap()
}

fn source(name: &str, ra: f64, dec: f64, unresolved: f64) -> Calibrator {
    let flux = Flux { total: Some(1.2 * unresolved), unresolved: Some(unresolved) };
    Calibrator {
        name: name.into(),
        ivs: name.into(),
        ra,
        dec,
        ra_err: 0.0,
        dec_err: 0.0,
        nobs: 1,
        fluxes: [flux; 5],
        icrf3: false,
    }
}

/// Every scan of `plan`: after the one before with a gap, and no station below its limit at
/// the start or the end, for the position the schedule gives the source.
fn check_scans(ctx: &Context, plan: &ObservingPlan) {
    for pair in plan.scans.windows(2) {
        assert!(
            pair[1].start.since(pair[0].start) >= pair[0].length + 10.0,
            "{} overlaps {}",
            pair[1].name,
            pair[0].name
        );
    }
    let window = plan.window.unwrap();
    let last = plan.scans.last().unwrap();
    assert!(plan.scans[0].start >= window.start && last.start.shift(last.length) <= window.stop);
    for scan in &plan.scans {
        let s = plan.sources.iter().find(|s| s.name == scan.source).unwrap_or_else(|| panic!("{}", scan.source));
        assert_eq!(s.kind, scan.kind);
        let target = Target::source(&s.name, s.ra, s.dec);
        for st in &scan.stations {
            let station = plan.stations.iter().find(|x| x.code == st.code).unwrap();
            let obs = ctx.observer(&station.name).unwrap();
            for t in [scan.start, scan.start.shift(scan.length)] {
                let el = ctx.pointing(&obs, &target, t, false).unwrap().el;
                // the scheduled position of the target is the geocentric one at mid-scan: arcseconds off
                assert!(el >= station.min_elevation - 0.01 * DEG, "{} {} at {:.2} deg", scan.name, st.code, el / DEG);
            }
        }
    }
}

#[test]
fn schedule_keeps_its_promises() {
    let (t0, t1) =
        (Epoch::<Utc>::from_ymd_hms(2013, 12, 28, 18, 0, 0.0), Epoch::<Utc>::from_ymd_hms(2013, 12, 28, 23, 30, 0.0));
    let ctx = context(t0, t1);
    let craft = Spacecraft { slug: "-41".into(), name: "mock orbiter".into(), ..Default::default() };
    // planner metadata for one antenna only, made up for the test: a high elevation limit and slew rates
    let tianma = ctx.stations().get("TIANMA65").unwrap().solutions.last().unwrap().pos;
    let t6 = StationInfo {
        name: "Tianma".into(),
        full_name: String::new(),
        sched_name: "TIANMA65".into(),
        code: "T6".into(),
        networks: vec!["TEST".into()],
        country: String::new(),
        diameter_text: "65 m".into(),
        diameter: Some(65.0),
        position: tianma,
        mount: Some(Mount::AzEl),
        axis1_limits: None,
        axis2_limits: Some((20.0 * DEG, 88.0 * DEG)),
        axis1_rate: Some(0.5 * DEG),
        axis2_rate: Some(0.25 * DEG),
        horizon: Vec::new(),
        decommissioned: false,
        sefds: vec![(0.036, 50.0)],
    };
    // an equatorial mount whose only low limit is its horizon mask (as Hartebeesthoek's is)
    let hh = StationInfo {
        name: "Hart".into(),
        sched_name: "HARTRAO".into(),
        code: "Hh".into(),
        networks: Vec::new(),
        diameter: Some(26.0),
        position: ctx.stations().get("HARTRAO").unwrap().solutions.last().unwrap().pos,
        mount: Some(Mount::Equatorial),
        axis2_limits: None,
        axis1_rate: None,
        axis2_rate: None,
        horizon: vec![(0.0, 12.0 * DEG), (360.0 * DEG, 12.0 * DEG)],
        sefds: Vec::new(),
        ..t6.clone()
    };
    let infos = [t6, hh];
    let all = library::plan_stations(ctx.stations(), &infos);
    let mut request = Request::new("-41", t0, t1);
    request.stations = ["HOBART12", "YARRA12M", "KATH12M", "URUMQI", "HARTRAO"].map(String::from).to_vec();
    request.network = Some("test".into());
    let (stations, _) = select_stations(&all, &request, 8.4e9).unwrap();
    assert_eq!(stations.len(), 6);
    // one antenna under two catalogue names is planned once, under the first of them
    let twice =
        Request { stations: ["ATCA-104", "ATCAPN5"].map(String::from).to_vec(), network: None, ..request.clone() };
    let (once, notes) = select_stations(&all, &twice, 8.4e9).unwrap();
    assert!(once.len() == 1 && once[0].station.name == "ATCA-104" && notes.len() == 1, "{notes:?}");

    // calibrators around where the orbiter is: a faint close one, a bright one further out (also a
    // fringe finder), and a bright one far away
    let p = ctx.pointing(&ctx.geocentre(), &ctx.target("-41").unwrap(), t0, false).unwrap();
    let calibrators = [
        source("J-NEAR", p.ra + 1.5 * DEG, p.dec, 0.3),
        source("J-BRIGHT", p.ra - 3.0 * DEG, p.dec + 1.0 * DEG, 2.0),
        source("J-FAR", p.ra + 20.0 * DEG, p.dec + 10.0 * DEG, 5.0),
    ];
    let out = plan(&ctx, &craft, &stations, &calibrators, &request).unwrap();

    // visibility: the station's own limit where it has one, the requested one elsewhere
    let t6 = out.stations.iter().find(|s| s.code == "T6").unwrap();
    assert_eq!(
        (t6.min_elevation, t6.max_elevation, t6.sefd, t6.sefd_estimated),
        (20.0 * DEG, Some(88.0 * DEG), Some(50.0), false)
    );
    let hb = out.stations.iter().find(|s| s.name == "HOBART12").unwrap();
    assert!(hb.min_elevation == 10.0 * DEG && hb.sefd_estimated && hb.slew.is_none() && !hb.up.is_empty());
    let hh = out.stations.iter().find(|s| s.code == "Hh").unwrap();
    assert!(hh.min_elevation == 10.0 * DEG && hh.own_limits && !hh.up.is_empty());
    for st in &out.stations {
        for (k, point) in out.track.iter().enumerate() {
            let inside = st.up.iter().any(|i| i.contains(point.utc));
            let limit = if st.code == "Hh" { 12.0 * DEG } else { st.min_elevation };
            assert_eq!(inside, st.elevation[k] >= limit, "{} at {}", st.name, point.utc);
        }
    }
    let window = &out.windows[0];
    assert!(window.fewest >= 2 && window.baseline_hours > 10.0 && window.max_baseline > 3e6);
    assert!((85.0..90.0).contains(&(window.min_sun_separation / DEG)) && out.track[0].rate > 0.0);

    // calibrators: both within reach, the close one first, with the numbers behind it
    let names: Vec<&str> = out.calibrators.iter().map(|c| c.name.as_str()).collect();
    assert_eq!(names, ["J-NEAR", "J-BRIGHT"]);
    let near = &out.calibrators[0];
    assert!((near.separation[0] / DEG - 1.5 * p.dec.cos()).abs() < 0.01 && near.detectable && !near.in_beam);
    let snr = near.snr.as_ref().unwrap();
    // 0.7 x 0.3 Jy x sqrt(2 x 128 MHz x 120 s) / SEFD of the most sensitive station (50 Jy, both ends)
    assert!(snr.best.snr < 0.7 * 0.3 * (2.0 * 128e6 * 120.0f64).sqrt() / 50.0 && snr.weakest.snr < snr.best.snr);
    assert_eq!((snr.scan, snr.bandwidth, snr.weakest.estimated), (120.0, 128e6, true));
    assert_eq!(out.fringe_finders[0].name, "J-BRIGHT");

    // the schedule
    assert_eq!(out.calibrator.as_deref(), Some("J-NEAR"));
    check_scans(&ctx, &out);
    assert_eq!(out.scans[0].kind, Kind::FringeFinder);
    let finders: Vec<_> = out.scans.iter().filter(|s| s.kind == Kind::FringeFinder).map(|s| s.start).collect();
    assert!(finders.len() >= 3 && finders.windows(2).all(|w| (5000.0..6000.0).contains(&w[1].since(w[0]))));
    for (i, scan) in out.scans.iter().enumerate().filter(|(_, s)| s.kind == Kind::Target) {
        assert!(
            out.scans[i - 1].kind == Kind::Calibrator && out.scans[i + 1].kind == Kind::Calibrator,
            "{}",
            scan.name
        );
        assert!(scan.source.starts_with("SC41") && scan.length == 120.0);
        // stations without slew rates are in both scans: the fixed allowance is the gap
        assert_eq!(scan.start.since(out.scans[i - 1].start), 150.0);
    }
    assert!(out.scans.iter().all(|s| s.stations.iter().all(|st| st.code != "T6" || st.el >= 20.0 * DEG)));
    let precision = out.precision.unwrap();
    let mean = near.separation.iter().sum::<f64>() / 3.0;
    assert!(
        (precision.systematic - mean * 0.02 / precision.max_baseline).abs() < 1e-15
            && precision.thermal.unwrap() < precision.systematic
    );
    assert!(!out.uv.is_empty() && out.baselines_uv().iter().any(|b| b.3.hypot(b.4) > 0.99 * precision.max_baseline));

    // the VEX file: read back by doppio's own reader and run through the pipeline
    let exp = Experiment::parse(&out.vex()).unwrap();
    assert_eq!((exp.scans.len(), exp.stations.len(), exp.sources.len()), (out.scans.len(), 6, out.sources.len()));
    let products = doppio::Plan { step: 60.0, near_field: vec![out.near_field.clone()], ..Default::default() };
    let table = doppio::delays(&ctx, &exp, &products).unwrap();
    let near_field = table.column_by_name("near_field").unwrap().as_any().downcast_ref::<BooleanArray>().unwrap();
    let sources = table.column_by_name("source").unwrap().as_any().downcast_ref::<StringArray>().unwrap();
    assert!(table.num_rows() > 1000 && near_field.true_count() > 300);
    assert!((0..table.num_rows()).all(|i| near_field.value(i) == sources.value(i).starts_with("SC41")));
    let json = serde_json::to_value(&out).unwrap();
    assert_eq!(json["scans"][0]["start"], "2013-12-28T18:00:00.000Z");

    // a station that never rises in the window changes nothing: Effelsberg, 100 m, would
    // otherwise be the strong end of the baseline that has to detect each calibrator
    let mut wider = request.clone();
    wider.stations.push("EFLSBERG".into());
    let (more, _) = select_stations(&all, &wider, 8.4e9).unwrap();
    let with = plan(&ctx, &craft, &more, &calibrators, &wider).unwrap();
    assert!(with.stations.iter().any(|s| s.name == "EFLSBERG" && s.up.is_empty()));
    assert_eq!(
        (&with.calibrators, &with.fringe_finders, &with.calibrator),
        (&out.calibrators, &out.fringe_finders, &out.calibrator)
    );

    // phase referencing without a scan on the calibrator is no schedule: two northern stations
    // never reach a source at the south celestial pole
    let north = Request { stations: vec!["URUMQI".into()], calibrator: Some("J-POLE".into()), ..request.clone() };
    let (two, _) = select_stations(&all, &north, 8.4e9).unwrap();
    let none = plan(&ctx, &craft, &two, &[source("J-POLE", 0.0, -89.0 * DEG, 1.0)], &north).unwrap();
    assert!(none.scans.is_empty() && none.calibrator.is_none() && none.precision.is_none());
    assert!(none.notes.last().unwrap().starts_with("no schedule: no scan on J-POLE"), "{:?}", none.notes);
    // nor is one without a scan on the target: three minutes hold a fringe finder and no more.
    // The ten minutes asked for are not there, which a note says
    let short = Request { to: t0.shift(180.0), duration: Some(600.0), ..request.clone() };
    let none = plan(&ctx, &craft, &stations, &calibrators, &short).unwrap();
    assert!(none.scans.is_empty() && none.notes.last().unwrap().starts_with("no schedule: no scan on the target"));
    assert!(none.notes.iter().any(|n| n.contains("not the 0.2 h asked for")), "{:?}", none.notes);
    // and a duration that is no length is refused, not planned as a window of two minutes
    for duration in [0.0, f64::NAN] {
        let request = Request { duration: Some(duration), ..request.clone() };
        assert!(plan(&ctx, &craft, &stations, &calibrators, &request).is_err());
    }

    // Doppler only: the target alone, one station is enough
    request.doppler_only = true;
    let doppler = plan(&ctx, &craft, &stations, &[], &request).unwrap();
    check_scans(&ctx, &doppler);
    assert!(doppler.scans.len() > 10 && doppler.scans.iter().all(|s| s.kind == Kind::Target && !s.stations.is_empty()));
    assert!(doppler.calibrator.is_none() && doppler.precision.is_none());
    let mut names: Vec<&str> = doppler.sources.iter().map(|s| s.name.as_str()).collect();
    names.dedup();
    assert_eq!(names.len(), doppler.scans.len());
}

/// GR035: does the planner find what the real experiment used, and do its rise and set times and
/// calibrator separations agree with astropy (which was given the JPL Horizons orbit, not the ESA
/// kernels)? Skipped without `DOPPIO_DATA`.
#[test]
fn mars_express_on_2013_12_28() {
    if std::env::var_os("DOPPIO_DATA").is_none() {
        eprintln!("SKIP: DOPPIO_DATA is not set");
        return;
    }
    let utc = |text: &str| Epoch::<Utc>::parse(text).unwrap();
    let mut request = Request::new("mex", utc("2013-12-28T17:40:00"), utc("2013-12-29T18:30:00"));
    request.stations = ["HARTRAO", "ONSALA60", "URUMQI", "HOBART12", "TIANMA65"].map(String::from).to_vec();
    let store = doppio_data::Store::open().unwrap();
    let (_, out) = plan_observation(Config::default(), &store, &request).unwrap_or_else(|e| panic!("{e}"));
    let near = |a: Epoch<Utc>, text: &str| a.since(utc(text)).abs() < 2.5;
    let station = |name: &str| out.stations.iter().find(|s| s.name == name).unwrap();
    // astropy: Onsala rises through 10 deg at 00:52:21.8 and sets at 09:52:18.5, Hartebeesthoek 23:00:30.9 and 09:38:50.7
    let (on, hh) = (&station("ONSALA60").up[0], &station("HARTRAO").up[0]);
    assert!(near(on.start, "2013-12-29T00:52:21.8") && near(on.stop, "2013-12-29T09:52:18.5"), "{on:?}");
    assert!(near(hh.start, "2013-12-28T23:00:30.9") && near(hh.stop, "2013-12-29T09:38:50.7"), "{hh:?}");
    // the calibrator of the real experiment is among the first three
    let rank = out.calibrators.iter().position(|c| c.name == "J1232-0224").expect("J1232-0224 found");
    assert!(rank < 3, "J1232-0224 ranks {}", rank + 1);
    // astropy: 2.04889 deg from Mars Express at 17:40 on the 28th, where the window starts
    let cal = &out.calibrators[rank];
    assert_eq!(out.window.map(|w| w.start), Some(request.from));
    assert!((cal.separation[0] / DEG - 2.04889).abs() < 2e-5, "{:?}", cal.separation);
    // a fringe finder of the real schedule is among the planner's five
    assert!(out.fringe_finders.iter().any(|f| f.name == "J1222+0413"));
    assert!(out.scans.len() > 300 && Experiment::parse(&out.vex()).is_ok());
}
