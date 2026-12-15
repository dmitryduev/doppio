//! The real pipeline behind the scene: GR035 (Mars Express, 2013-12-28/29) from its VEX file and uplink table,
//! checked against direct calls of the facade crate `doppio`.
//!
//! Needs the data store: run with `DOPPIO_DATA=<store>`; without it the test prints SKIP and passes.

use std::path::PathBuf;

use doppio::doppio_core::constants::C;
use doppio::doppio_core::{Epoch, Utc};
use doppio::doppio_io::{Experiment, UplinkTable};
use doppio::{Context, Link, Observer};
use doppio_tui::app::{App, Msg, Screen};
use doppio_tui::export;
use doppio_tui::math::sample;
use doppio_tui::real::{Options, Pipeline};
use doppio_tui::scene::{EventKind, Measured, Scene};
use doppio_tui::screens::wavefront;

fn inputs(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../doppio-io/tests/data").join(name)
}

/// The GR035 scene on a 10-minute grid, or `None` (with a SKIP line) without a data store.
fn gr035() -> Option<(Pipeline, Scene, Options)> {
    let Some(dir) = std::env::var_os("DOPPIO_DATA") else {
        eprintln!("SKIP: DOPPIO_DATA is not set, the real GR035 scene is not built");
        return None;
    };
    let opts = Options {
        vex: inputs("GR035.vix"),
        spacecraft: vec!["mex".into()],
        near_field: vec!["M36*".into(), "MEXFLYBY".into()],
        uplink: Some(inputs("ramp.mex")),
        step: 600.0,
        data_dir: Some(dir.into()),
        offline: true,
        ..Options::default()
    };
    let (pipeline, scene) =
        Pipeline::load(&opts, &|_| {}).expect("the GR035 scene (is the store filled? `doppio data fetch`)");
    Some((pipeline, scene, opts))
}

/// A VEX station as the facade resolves it, with its VEX clock: what `real.rs` must have used.
fn observer(ctx: &Context, exp: &Experiment, code: &str, t0: Epoch<Utc>) -> Observer {
    let vex = exp.station(code).unwrap();
    let obs = ctx.observer(&vex.site_name).unwrap();
    match vex.clock(t0) {
        Some(c) => obs.with_clock(c.offset, c.rate, c.epoch.unwrap_or(t0)),
        None => obs,
    }
}

#[test]
fn gr035_scene_equals_direct_facade_calls() {
    let Some((pipeline, scene, opts)) = gr035() else { return };
    let (s, n) = (&scene, scene.time.n);
    assert_eq!((s.meta.experiment.as_str(), n, s.n_rx(), s.baselines.len()), ("GR035", 150, 29, 406));
    assert!(!s.meta.synthetic && s.meta.source.contains("de440s") && s.scans.len() == 579);
    assert_eq!(s.scans.iter().filter(|x| x.near_field).count(), 220);
    // without patterns the `source_type = target` of the schedule says the same, as in doppio's products
    let (_, marked) = Pipeline::load(&Options { near_field: Vec::new(), ..opts.clone() }, &|_| {}).unwrap();
    assert_eq!(marked.scans.iter().filter(|x| x.near_field).count(), 220);

    let exp = Experiment::parse(&std::fs::read_to_string(&opts.vex).unwrap()).unwrap();
    let table = UplinkTable::parse(&std::fs::read_to_string(opts.uplink.as_ref().unwrap()).unwrap()).unwrap();
    let ctx = pipeline.context().unwrap();
    let (geo, mex) = (ctx.geocentre(), ctx.target("mex").unwrap());
    let t0 = pipeline.epochs()[0];
    let code = |c: &str| s.stations.iter().position(|x| x.code == c).unwrap();
    let (hh, ys) = (code("Hh"), code("Ys"));
    let (b, flip) = s.baseline(hh, ys).unwrap();
    assert!(!flip, "Hh comes before Ys in the VEX file: the stored baseline is Hh -> Ys");
    let bl = &s.baselines[b];
    let (o_hh, o_ys) = (observer(&ctx, &exp, "Hh", t0), observer(&ctx, &exp, "Ys", t0));

    // 2013-12-29 02:00, 06:00 and 07:10 UTC (the fly-by): Mars Express up over Europe and South Africa
    for i in [50, 74, 81] {
        let (utc, f) = (pipeline.epochs()[i], pipeline.carrier()[i]);
        // delays: the baseline is the difference of two geocentric delays for the same wavefront
        let (d_hh, d_ys) =
            (ctx.delay(&geo, &o_hh, &mex, utc, Some(f)).unwrap(), ctx.delay(&geo, &o_ys, &mex, utc, Some(f)).unwrap());
        let direct = d_ys.total - d_hh.total;
        assert!((bl.delay[i] - direct).abs() < 1e-15, "delay {} against {direct}", bl.delay[i]);
        assert!(bl.delay[i].abs() > 1e-4 && bl.delay[i].abs() < 0.03);
        // every contribution the facade separates, and their sum
        let tropo = d_ys.station2.troposphere.unwrap().total - d_hh.station2.troposphere.unwrap().total;
        assert!((bl.terms.troposphere[i] - tropo).abs() < 1e-18);
        assert!((bl.terms.ionosphere[i] - (d_ys.ionosphere - d_hh.ionosphere)).abs() < 1e-18);
        assert!((bl.terms.axis_offset[i] - (d_ys.axis_offset - d_hh.axis_offset)).abs() < 1e-18);
        assert!((bl.terms.clock[i] - (d_ys.clock - d_hh.clock)).abs() < 1e-15 && bl.terms.clock[i] != 0.0);
        let sum: f64 = bl.terms.additive().iter().map(|t| t.1[i]).sum();
        assert!((sum - bl.delay[i]).abs() < 1e-14, "terms add up to {sum}, total {}", bl.delay[i]);
        // curvature of a wavefront from 1.4 au on a 7500 km baseline: tens of ns, as the wavefront screen says
        assert!((1e-9..3.3e-7).contains(&bl.terms.curvature[i].abs()), "curvature {}", bl.terms.curvature[i]);
        // uvw and the direction of the target at the station
        assert!(
            (bl.u[i] - (d_ys.uvw.x - d_hh.uvw.x)).abs() < 1e-6 && (bl.w[i] - (d_ys.uvw.z - d_hh.uvw.z)).abs() < 1e-6
        );
        assert_eq!((s.station_series[hh].az[i], s.station_series[hh].el[i]), (d_hh.station2.az, d_hh.station2.el));
        assert!(s.station_series[hh].visible[i] && s.station_series[hh].el[i] > 0.3);

        // Doppler: three-way from the station the uplink table names for the transmission epoch
        let sent = utc.shift(-2.0 * s.target.light_time[i]);
        let row = table.row_at(sent, false).unwrap();
        let (tx, ramp) = (ctx.observer(&row.station).unwrap(), table.ramp(&row.station).unwrap());
        let link = Link::ThreeWay { tx: &tx, uplink: &ramp, turnaround: 880.0 / 749.0 };
        let f = ctx.doppler(&o_hh, &mex, &link, utc, None).unwrap();
        let shift = f.frequency - f.uplink.unwrap().carrier * 880.0 / 749.0;
        let st = &s.station_series[hh];
        assert!((st.doppler[i] - shift).abs() < 1e-6, "Doppler {} against {shift}", st.doppler[i]);
        assert_eq!(s.stations[st.tx[i].unwrap()].name, row.station);
        let terms: f64 = st.terms.iter().map(|t| t.y[i]).sum();
        assert!((terms - st.doppler[i]).abs() < 1e-5, "Doppler terms add up to {terms}");
        assert!((5e5..1.3e6).contains(&st.doppler[i]), "Mars was closing in at 16 km/s: {} Hz", st.doppler[i]);

        // the geocentre: pointing and light time
        let p = ctx.pointing(&geo, &mex, utc, false).unwrap();
        assert_eq!((s.target.ra[i], s.target.dec[i], s.target.light_time[i]), (p.ra, p.dec, p.light_time.unwrap()));
        // the light time is range / c plus the gravitational delay of the Sun (some 1e-5 s)
        let excess = s.target.light_time[i] - s.target.range[i] / C;
        assert!((0.0..1e-4).contains(&excess), "light time exceeds range / c by {excess} s");
    }
    // range rate is the derivative of the range
    let rate = (s.target.range[75] - s.target.range[73]) / (2.0 * s.time.step);
    assert!((s.target.range_rate[74] - rate).abs() < 2.0, "{} against {rate} m/s", s.target.range_rate[74]);

    // where everything is: Mars Express orbits Mars, 1.39 au away; Phobos is flown by at 07:09 UTC
    assert_eq!((s.bodies[s.target.center].name.as_str(), s.target.code.as_str()), ("Mars", "MEX"));
    assert!((1.38..1.41).contains(&(s.target.range[74] / 1.495_978_707e11)));
    let flyby = s.events.iter().find(|e| e.kind == EventKind::Key).expect("the fly-by");
    let utc = (s.time.epoch_unix + flyby.t).rem_euclid(86_400.0) / 3600.0;
    assert!(flyby.text.starts_with("PHOBOS FLY-BY, 58.") && (7.1..7.2).contains(&utc), "{} at {utc} h", flyby.text);
    // the uplink: New Norcia, then Madrid and Goldstone
    let names: Vec<&str> = s.uplink.iter().map(|u| s.stations[u.station].name.as_str()).collect();
    assert!(names.starts_with(&["NWNORCIA"]) && names.contains(&"DSS63") && names.contains(&"DSS14"));
    assert!(s.stations.iter().filter(|x| x.uplink_only).count() >= 3);
    // every series has the length of the grid, and the wavefront reaches the higher station first
    assert!(s.bodies.iter().all(|b| b.pos.len() == n) && s.station_series.iter().all(|x| x.el.len() == n));
    for i in (0..n).step_by(7) {
        for b in &s.baselines {
            let (ha, hb) = (wavefront::site(s, i as f64, b.a).1, wavefront::site(s, i as f64, b.b).1);
            if (hb - ha).abs() > 0.02 {
                assert!(b.terms.geometric[i] * (hb - ha) < 0.0, "baseline {}-{} at sample {i}", b.a, b.b);
            }
        }
    }
    // observing is being scheduled on the target, not on a calibrator: a scan on Mars Express with the station
    // overlaps the step around every such sample (the uv coverage and the beam are summed over these)
    let on_target = |j: usize, i: usize| {
        let (lo, hi) = ((i as f64 - 0.5) * s.time.step, (i as f64 + 0.5) * s.time.step);
        s.scans.iter().any(|x| x.near_field && x.stations.contains(&j) && x.t_start < hi && x.t_stop > lo)
    };
    let observing = (0..s.n_rx()).flat_map(|j| (0..n).map(move |i| (j, i))).filter(|&(j, i)| s.observing(j, i));
    let off: Vec<(usize, usize)> = observing.clone().filter(|&(j, i)| !on_target(j, i)).collect();
    assert!(observing.count() > 100 && off.is_empty(), "observing during scans on other sources only: {off:?}");
    // the store listing behind the scene: every file with its size
    assert!(s.data.iter().any(|d| d.name.ends_with("de440s.bsp") && d.bytes > 30_000_000));
    assert!(s.data.iter().any(|d| d.name == "GR035.vix") && s.data.iter().all(|d| d.bytes > 0));

    // --- the museum: one defect measured live, and the same defect switched on in the interface
    assert_eq!(s.defects.len(), 33);
    assert!(s.defects.iter().all(|d| matches!(d.measured, Measured::Pending)));
    let nothing = pipeline.change(&[], scene.coarse).unwrap();
    assert!(nothing.delay.iter().flatten().all(|x| *x == 0.0), "no defect: legacy equals modern exactly");
    let change = pipeline.change(&["double-shapiro".into()], scene.coarse).unwrap();
    let peak = change.delay.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
    assert!((4.0e-10..5.5e-10).contains(&peak), "double Shapiro peak {peak} s (the registry says +-479 ps)");
    assert!(
        change.doppler.iter().flatten().all(|x| x.abs() < 1e-9 || x.is_nan()),
        "a delay defect leaves Doppler alone"
    );
    let unavailable =
        pipeline.change(&["eop-c04-05".into()], scene.coarse).err().expect("no 05 C04 in 2013").to_string();
    assert!(unavailable.contains("C04") || unavailable.contains("eop"), "05 C04 ends in 2012: {unavailable}");

    let mut app = App::loading();
    app.apply(Msg::Loaded(Box::new(scene), true));
    app.apply(Msg::Defect(0, Measured::Done(change)));
    app.toggle(0);
    let (generation, ids) = app.request.take().expect("the toggle asks the pipeline");
    let full = pipeline.change(&ids, 1).unwrap();
    app.apply(Msg::Legacy(generation, Ok(full)));
    let overlay = app.overlay().expect("legacy against modern");
    let now = sample(&overlay.baseline(app.reference, app.sel), 74.0);
    assert!(now.abs() > 1e-11 && now.abs() < 1e-9, "double Shapiro on Ys -> Hh at 06:00: {now} s");

    // every screen draws the real scene, and says what it is made of
    for screen in Screen::ALL {
        app.still(screen.slug(), 0.5).unwrap();
        for (w, h) in [(80, 24), (160, 48)] {
            let text = export::text(&export::frame(&app, w, h));
            assert!(!text.contains("DEMO") && text.contains("LEGACY 1") == (w >= 100), "{} at {w}x{h}", screen.slug());
        }
    }
    app.still("museum", 0.5).unwrap();
    let text = export::text(&export::frame(&app, 160, 48));
    assert!(text.contains("■ double-shapiro") && text.contains("479") && text.contains("together"), "{text}");
    app.still("mission", 0.5).unwrap();
    let text = export::text(&export::frame(&app, 160, 48));
    assert!(text.contains("legacy Δ") && text.contains("Mars Express (MEX)") && text.contains("579 scans, 220 on MEX"));
    // the counts at the cursor follow the scan that runs there: 06:05 UTC is on the calibrator, 06:07 on the target
    // with nine telescopes, 36 baselines
    for (utc, source, on, pairs) in [(1_388_297_100.0, "J1232-0224", 0, 0), (1_388_297_220.0, "M363-0600", 9, 36)] {
        let at = (utc - app.scene.time.epoch_unix) / app.scene.time.span();
        app.still("mission", at).unwrap();
        let text = export::text(&export::frame(&app, 160, 48));
        assert!(text.contains(source) && text.contains(&format!("on target  {on} of 29 telescopes")), "{text}");
        app.still("uv", at).unwrap();
        let text = export::text(&export::frame(&app, 160, 48));
        assert!(text.contains(&format!("on target {pairs} of 406 baselines")), "{text}");
    }
}

/// Missing data is the facade's error, with the file, the store and the URL, and a hint at `doppio data fetch`.
#[test]
fn missing_data_is_an_error_with_a_hint() {
    let store = std::env::temp_dir().join("crema-empty-store");
    std::fs::create_dir_all(&store).unwrap();
    let opts = Options {
        vex: inputs("GR035.vix"),
        spacecraft: vec!["mex".into()],
        near_field: vec!["M36*".into()],
        step: 600.0,
        data_dir: Some(store.clone()),
        offline: true,
        ..Options::default()
    };
    let Err(e) = Pipeline::load(&opts, &|_| {}) else { panic!("an empty offline store cannot give a scene") };
    let text = format!("{e:#}");
    assert!(text.contains("missing") && text.contains("data store") && text.contains("https://"), "{text}");
    assert!(text.contains(store.to_str().unwrap()), "{text}");
    let hint = doppio_tui::real::hint(&e, &opts).expect("a hint");
    assert!(
        hint.contains("doppio data fetch") && hint.contains("GR035.vix") && hint.contains("--spacecraft mex"),
        "{hint}"
    );

    // what is not a spacecraft experiment says so, with the sources there are
    let no_target = Options { spacecraft: vec![], near_field: vec![], ..opts.clone() };
    let text = format!("{:#}", Pipeline::load(&no_target, &|_| {}).err().unwrap());
    assert!(text.contains("--spacecraft") && text.contains("J1232-0224"), "{text}");
    let fine = Options { step: 1.0, ..opts };
    assert!(format!("{:#}", Pipeline::load(&fine, &|_| {}).err().unwrap()).contains("--step"));
}
