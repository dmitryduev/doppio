//! End to end from data committed in the repository only: the real GR035 schedule (first evening),
//! real EOP, troposphere and ionosphere tables of 2013-12-28, the builtin station catalog and
//! an analytic solar system (`doppio_model::mock`) with a Mars-Express-like orbiter, all injected
//! through `Context::builder`. No network, no data store.

use std::f64::consts::{PI, TAU};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use arrow_array::{Array, BooleanArray, Float64Array, Int32Array, RecordBatch, StringArray};
use doppio::{Config, Context, Dispersive, DopplerLink, Link, Plan, Target};
use doppio_core::constants::{AU, C, DEG, K_ION};
use doppio_core::{Body, Epoch, Error, Ramp, RampSegment, Utc, Vec3};
use doppio_io::{DelFormat, DelTable, Experiment};
use doppio_model::mock::{MockEphemeris, MockFixed};
use doppio_model::{near_field_delay, three_way};

const PS: f64 = 1e-12;

fn repo(rel: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("..").join(rel)
}
fn bytes(rel: &str) -> Vec<u8> {
    std::fs::read(repo(rel)).unwrap_or_else(|e| panic!("{rel}: {e}"))
}
fn text(rel: &str) -> String {
    String::from_utf8(bytes(rel)).unwrap()
}

/// The first evening of GR035 (2013-12-28, 17:40 to midnight UTC): the part the committed
/// ionosphere maps cover. Ceduna is renamed to something no catalog knows, so that one station
/// runs on the coordinates of the VEX file.
fn gr035_evening() -> Experiment {
    let mut exp = Experiment::parse(&text("doppio-io/tests/data/GR035.vix")).unwrap();
    let midnight = Epoch::<Utc>::from_ymd(2013, 12, 29, 0.0);
    exp.scans.retain(|s| s.stations.iter().all(|st| s.start.shift(st.data_stop) < midnight));
    exp.stations.iter_mut().find(|s| s.code == "Cd").unwrap().site_name = "CEDUNA-X".into();
    exp
}

fn span(exp: &Experiment) -> (Epoch<Utc>, Epoch<Utc>) {
    doppio::experiment_span(exp).unwrap()
}

/// A context with every provider injected from files of the repository.
fn context(config: Config, t0: Epoch<Utc>, t1: Epoch<Utc>) -> Context {
    builder(config).build(t0, t1).unwrap()
}

fn builder(mut config: Config) -> doppio::ContextBuilder {
    let eph = MockEphemeris::solar_system(Epoch::from_ymd(2013, 12, 29, 0.0), 0.983 * AU, 56.7 * DEG, 200.0 * DEG);
    config.model.bodies = eph.gravitating().iter().map(|b| b.0).collect();
    let vmf = text("doppio-media/tests/data/2013362.vmf3_r") + &text("doppio-media/tests/data/2013363.vmf3_r.00h");
    // offline: with a network the SCHED locations catalog would be fetched into it
    let mut store = doppio_data::Store::at(Path::new(env!("CARGO_TARGET_TMPDIR")).join("no-store"));
    store.offline = true;
    Context::builder(config)
        .store(store)
        .leap_seconds(doppio_data::parse_leap_seconds(&text("doppio-data/tests/data/leap-seconds.list")).unwrap())
        .ephemeris(Arc::new(eph))
        .eop(doppio_earth::EopSeries::parse_c04(&text("doppio-earth/tests/data/eop/eopc04_14.2013-12.cat")).unwrap())
        .vmf(doppio_media::VmfSite::parse_vmf3(&vmf).unwrap())
        .gpt3(
            doppio_media::Gpt3Grid::parse(
                &doppio_media::inflate_text(&bytes("doppio-media/tests/data/gpt3_5.grd.gz")).unwrap(),
            )
            .unwrap(),
        )
        .ionex(doppio_media::Ionex::from_bytes(&bytes("doppio-media/tests/data/CODG3620.13I.Z")).unwrap())
}

fn f64s<'a>(t: &'a RecordBatch, name: &str) -> &'a Float64Array {
    t.column_by_name(name).unwrap_or_else(|| panic!("no column {name}")).as_any().downcast_ref().unwrap()
}
fn strs<'a>(t: &'a RecordBatch, name: &str) -> &'a StringArray {
    t.column_by_name(name).unwrap().as_any().downcast_ref().unwrap()
}
fn epoch(t: &RecordBatch, i: usize) -> Epoch<Utc> {
    let mjd: &Int32Array = t.column_by_name("mjd").unwrap().as_any().downcast_ref().unwrap();
    Epoch::new(mjd.value(i), f64s(t, "sec").value(i))
}

/// The plan of the tests: Hobart, Yamaguchi (the YAMAGU32 of the schedule is the YAMAGUCH of the
/// RFC axis offsets and of the VMF3 list) and the renamed Ceduna, 20 s steps, the spacecraft
/// pointings of the schedule mapped to the mock orbiter (NAIF -41), X-band carrier.
fn plan() -> Plan {
    Plan {
        step: 20.0,
        stations: vec!["Hb".into(), "Ym".into(), "Cd".into()],
        frequency: Some(8.42e9),
        near_field: vec![("M36*".into(), "-41".into()), ("MEXFLYBY".into(), "-41".into())],
        ..Plan::default()
    }
}

#[test]
fn experiment_to_products() {
    let exp = gr035_evening();
    let (t0, t1) = span(&exp);
    let ctx = context(Config::default(), t0, t1);
    let plan = plan();

    // --- delays
    let delays = doppio::delays(&ctx, &exp, &plan).unwrap();
    let n = delays.num_rows();
    let expected: usize = exp
        .scans
        .iter()
        .map(|s| {
            let per_source: usize = s
                .stations
                .iter()
                .filter(|x| plan.stations.contains(&x.code))
                .map(|x| (x.data_stop / plan.step).floor() as usize + 1)
                .sum();
            per_source * s.sources.len()
        })
        .sum();
    assert_eq!(n, expected);
    let near: &BooleanArray = delays.column_by_name("near_field").unwrap().as_any().downcast_ref().unwrap();
    let (n_near, n_far) = (near.true_count(), near.false_count());
    assert!(n_near > 100 && n_far > 100, "{n_near} near-field and {n_far} far-field rows");

    // every row: the total is the sum of its parts, the delay is a light time within the Earth
    let col = |name: &'static str| f64s(&delays, name);
    let or0 = |name: &'static str, i: usize| if col(name).is_null(i) { 0.0 } else { col(name).value(i) };
    for i in 0..n {
        let sum = col("geometric").value(i)
            + or0("troposphere", i)
            + col("atmosphere_coupling").value(i)
            + or0("ionosphere", i)
            + or0("solar_plasma", i)
            + or0("axis_offset", i)
            + or0("thermal", i)
            + or0("antenna_gravity", i);
        assert!((col("delay").value(i) - sum).abs() < 1e-18, "row {i}");
        assert!(col("delay").value(i).abs() < 0.0215 && col("el").value(i).is_finite());
        assert_eq!(col("phase_delay").value(i), col("delay").value(i) - 2.0 * or0("ionosphere", i));
        // w is minus the geometric path, and the media only matter above the horizon
        assert!((col("w").value(i) + C * col("geometric").value(i)).abs() < 1000.0, "row {i}");
        assert_eq!(col("troposphere").is_null(i), col("el").value(i) <= 0.0);
    }
    // sizes of the terms where the source is up (a sanity check of units and signs)
    let up: Vec<usize> = (0..n).filter(|&i| col("el").value(i) > 10.0 * DEG).collect();
    assert!(up.len() > 100);
    for &i in &up {
        let (tropo, iono) = (col("troposphere").value(i), col("ionosphere").value(i));
        assert!((6e-9..5e-8).contains(&tropo), "troposphere {tropo}");
        assert!((0.0..2e-9).contains(&iono), "ionosphere {iono}");
        assert!(col("axis_offset").is_null(i) || col("axis_offset").value(i).abs() < 3e-8);
    }

    // one near-field and one far-field row against direct calls into the physics crates
    let geocenter = ctx.geocenter();
    let orbiter = ctx.target("-41").unwrap();
    for want_near in [true, false] {
        let i = up
            .iter()
            .copied()
            .find(|&i| near.value(i) == want_near && strs(&delays, "station").value(i) == "Hb")
            .expect("a Hobart row of each kind above 10 deg");
        let utc = epoch(&delays, i);
        let station = exp.station(strs(&delays, "station").value(i)).unwrap();
        let obs = ctx.observer(&station.site_name).unwrap();
        let target = if want_near {
            orbiter.clone()
        } else {
            let s = exp.source(strs(&delays, "source").value(i)).unwrap();
            Target::source(&s.name, s.ra, s.dec)
        };
        let d = ctx.delay(&geocenter, &obs, &target, utc, plan.frequency).unwrap();
        assert_eq!(d.total, col("delay").value(i));
        assert_eq!((d.uvw.x, d.uvw.y), (col("u").value(i), col("v").value(i)));
        let (a, b) = (ctx.terrestrial(&geocenter), ctx.terrestrial(&obs));
        let direct = match &target {
            Target::Body { worldline, .. } => near_field_delay(worldline.as_ref(), &a, &b, utc.to_tt()).unwrap().total,
            Target::Source { k, .. } => doppio_model::far_field_delay(*k, &a, &b, utc.to_tt()).unwrap().total,
        };
        // far field: the pipeline takes station 2's acceleration analytically (1e-16 s)
        assert!((d.geometric - direct).abs() <= if want_near { 0.0 } else { 1e-15 }, "{} vs {direct}", d.geometric);
    }

    // --- uvw and pointings share the grid of the delays
    let uvw = doppio::uvw(&ctx, &exp, &plan).unwrap();
    assert_eq!(uvw.num_rows(), n);
    for i in (0..n).step_by(97) {
        assert_eq!(f64s(&uvw, "u").value(i), col("u").value(i));
        assert_eq!(f64s(&uvw, "w").value(i), col("w").value(i));
    }
    let pointings = doppio::pointings(&ctx, &exp, &plan, true).unwrap();
    assert_eq!(pointings.num_rows(), n);
    for &i in up.iter().step_by(53) {
        // the same direction as in the delay table (there: for the arrival at the geocenter)
        assert!((f64s(&pointings, "el").value(i) - col("el").value(i)).abs() < 2e-4);
        let bend = f64s(&pointings, "refraction").value(i);
        assert!(bend > 0.0 && bend < 0.1 * DEG, "bending {bend}");
        // the schedule's own source position is within a degree of where the target is
        let s = exp.source(strs(&pointings, "source").value(i)).unwrap();
        let k = Vec3::from_lon_lat(f64s(&pointings, "ra").value(i), f64s(&pointings, "dec").value(i));
        if !near.value(i) {
            assert!(k.dot(Vec3::from_lon_lat(s.ra, s.dec)) > 1.0 - 1e-12);
        }
    }

    // --- Doppler: the schedule has no uplink, so make one: Hobart transmits a ramped carrier for
    // the first hour and a constant one afterward (two-way at Hobart, three-way elsewhere)
    let seg = |a: f64, b: f64, f0, rate| RampSegment { start: t0.shift(a), end: t0.shift(b), f0, rate };
    let ramp =
        Ramp::new(vec![seg(-7200.0, 3600.0, 7.166e9, 0.5), seg(3600.0, 90_000.0, 7.166e9 + 5400.0, 0.0)]).unwrap();
    let link = DopplerLink::Uplink { stations: vec![("HOBART12".into(), ramp.clone())], turnaround: 880.0 / 749.0 };
    let doppler = doppio::doppler(&ctx, &exp, &plan, &link, Some(10.0)).unwrap();
    assert_eq!(doppler.num_rows(), n_near);
    let hobart = ctx.observer("HOBART12").unwrap();
    let mut media = 0.0f64;
    for i in (0..n_near).filter(|&i| strs(&doppler, "station").value(i) != "Cd").step_by(41) {
        let (utc, rx) = (epoch(&doppler, i), exp.station(strs(&doppler, "station").value(i)).unwrap());
        assert_eq!(strs(&doppler, "tx_station").value(i), "HOBART12");
        let rx = ctx.observer(&rx.site_name).unwrap();
        let link = Link::ThreeWay { tx: &hobart, uplink: &ramp, turnaround: 880.0 / 749.0 };
        let d = ctx.doppler(&rx, &orbiter, &link, utc, Some(10.0)).unwrap();
        assert_eq!(d.frequency, f64s(&doppler, "frequency").value(i));
        // the count-averaged vacuum prediction is the instantaneous one to within the curvature
        let now =
            three_way(&ctx.terrestrial(&hobart), ctx_worldline(&orbiter), &ctx.terrestrial(&rx), utc.to_tt()).unwrap();
        let instantaneous = 880.0 / 749.0 * ramp.freq(now.utc_tx()).unwrap() * now.ratio;
        assert!((d.vacuum - instantaneous).abs() < 0.5, "{} vs {instantaneous}", d.vacuum);
        assert_eq!(d.frequency, d.vacuum + d.downlink.total() + d.uplink.unwrap().total());
        // the uplink direction is that of the outgoing ray in the transmitter's own frame: the
        // up-leg photon (1, n) Lorentz-boosted into it, without `aberrate`. The receive sign of
        // the aberration would put it up to 2 v/c = 2e-4 rad off.
        let (n, beta) = ((now.up.receiver.pos - now.up.emitter.pos).unit(), now.up.emitter.vel / C);
        let gamma = 1.0 / (1.0 - beta.norm2()).sqrt();
        let boosted = (n + beta * ((gamma - 1.0) * n.dot(beta) / beta.norm2() - gamma)).unit();
        let rot = ctx.earth_orientation().rotation(now.tx.tt).unwrap();
        let (_, el) = doppio_station::geodesy::az_el_gcrs(hobart.site().unwrap().enu(), rot.m, boosted);
        assert!((d.uplink.unwrap().el - el).abs() < 1e-9, "uplink elevation {} vs {el}", d.uplink.unwrap().el);
        media = media.max((d.frequency - d.vacuum).abs());
    }
    assert!(media > 1e-5 && media < 1.0, "largest media Doppler {media} Hz");
    // one-way: every near-field row, no transmitter
    let one_way = doppio::doppler(&ctx, &exp, &plan, &DopplerLink::OneWay { frequency: 8.42e9 }, None).unwrap();
    assert_eq!((one_way.num_rows(), strs(&one_way, "tx_station").null_count()), (n_near, n_near));
    assert!((f64s(&one_way, "frequency").value(0) / 8.42e9 - 1.0).abs() < 2e-4);

    // --- Parquet keeps the table and its provenance
    let provenance = ctx.provenance();
    assert_eq!(provenance.config_toml, ctx.config().recorded_toml());
    assert_eq!(provenance.config_sha256, ctx.config().sha256());
    assert_eq!(Config::from_toml(&provenance.config_toml).unwrap().sha256(), provenance.config_sha256);
    assert_eq!(provenance.ephemeris, "injected");
    assert_eq!(provenance.eop_kinds.r#final + provenance.eop_kinds.rapid + provenance.eop_kinds.predicted, 4);
    for what in ["leap seconds", "ephemeris", "EOP series", "ionosphere maps"] {
        assert!(provenance.injected.iter().any(|x| x == what), "{what} not recorded as injected");
    }
    // the station no catalog knows ran on VEX coordinates, without loading coefficients and on
    // the troposphere climatology: all of it is on record. Yamaguchi has its mount and its site
    // troposphere through its alias
    assert!(provenance.station_coordinates["CEDUNA-X"].contains("VEX"));
    assert!(provenance.station_coordinates["HOBART12"].contains("ITRF2020"));
    assert!(provenance.station_coordinates["YAMAGU32"].contains("RFC 2026c axof"));
    assert_eq!(provenance.stations_without_ocean_loading, ["CEDUNA-X"]);
    assert_eq!(provenance.stations_on_gpt3, ["CEDUNA-X"]);
    assert!(provenance.stations_without_axis_offset.is_empty());
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("gr035_delays.parquet");
    doppio::write_parquet(&path, &delays, &provenance).unwrap();
    let (back, back_provenance) = doppio::read_parquet(&path).unwrap();
    assert_eq!(back, delays);
    assert_eq!(back_provenance, provenance);
    assert_eq!(Config::from_toml(&back_provenance.config_toml).unwrap(), *ctx.config());

    // --- SFXC delay tables: geocentric tags, one block per scan and source, bytes round trip
    // (here with the dispersive terms at the group sign: the `delay` column itself)
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("gr035_del");
    let paths = doppio::write_del(&dir, &exp.name, &delays, DelFormat::V0, Dispersive::Group, false).unwrap();
    assert_eq!(paths.len(), 3);
    let on = DelTable::parse(&std::fs::read(dir.join("GR035_Hb.del")).unwrap()).unwrap();
    let mine: Vec<usize> = (0..n).filter(|&i| strs(&delays, "station").value(i) == "Hb").collect();
    assert_eq!(on.scans.iter().map(|s| s.len()).sum::<usize>(), mine.len());
    let blocks: usize =
        exp.scans.iter().filter(|s| s.stations.iter().any(|x| x.code == "Hb")).map(|s| s.sources.len()).sum();
    assert_eq!(on.scans.len(), blocks);
    let (mut k, first) = (0, &on.scans[0]);
    assert_eq!((first.scan.as_str(), first.epoch(0)), (strs(&delays, "scan").value(mine[0]), epoch(&delays, mine[0])));
    for block in &on.scans {
        for j in 0..block.len() {
            let i = mine[k];
            assert_eq!(block.epoch(j), epoch(&delays, i));
            // u, v, w as SFXC's generator writes them: from the station to the geocenter, the
            // opposite of the table's baseline, so that w is c times the geometric delay (to the
            // aberration, 1e-4 of an Earth radius, for a far-field source)
            assert_eq!(
                (block.delay[j], block.u[j], block.v[j], block.amplitude[j]),
                (col("delay").value(i), -col("u").value(i), -col("v").value(i), 1.0)
            );
            let (w, geometric) = (block.w[j], C * col("geometric").value(i));
            assert!((w - geometric).abs() < 700.0 && w.abs() > 1e5, "row {i}: w {w} m, c tau {geometric} m");
            k += 1;
        }
    }
    // the layout legacy pypride wrote: no scan names, same blocks
    let legacy = doppio::del_tables(&delays, DelFormat::Legacy, Dispersive::Off).unwrap();
    let hb = legacy.iter().find(|t| t.station == "Hb").unwrap();
    assert_eq!(DelTable::parse(&hb.to_bytes(false).unwrap()).unwrap().scans.len(), blocks);
}

fn ctx_worldline(target: &Target) -> &dyn doppio_core::Worldline {
    match target {
        Target::Body { worldline, .. } => worldline.as_ref(),
        Target::Source { .. } => panic!("not a body"),
    }
}

/// The delay column of Hobart's SFXC table under one choice for the dispersive terms, and the
/// delay table (four scans, 8.42 GHz) it was written from.
fn del_delays(dispersive: Dispersive) -> (Vec<f64>, RecordBatch) {
    let mut exp = gr035_evening();
    exp.scans.retain(|s| s.stations.iter().any(|x| x.code == "Hb"));
    exp.scans.truncate(4);
    let (t0, t1) = span(&exp);
    let plan = Plan { stations: vec!["Hb".into()], ..plan() };
    let delays = doppio::delays(&context(Config::default(), t0, t1), &exp, &plan).unwrap();
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("del_{dispersive:?}"));
    let paths = doppio::write_del(&dir, &exp.name, &delays, DelFormat::V0, dispersive, false).unwrap();
    let table = DelTable::parse(&std::fs::read(&paths[0]).unwrap()).unwrap();
    let del: Vec<f64> = table.scans.iter().flat_map(|s| s.delay.clone()).collect();
    assert_eq!(del.len(), delays.num_rows());
    // the choice matters here: the source is up and the ionosphere is tens of picoseconds
    let iono = f64s(&delays, "ionosphere");
    assert!((0..del.len()).all(|i| iono.value(i) > 10.0 * PS && f64s(&delays, "solar_plasma").is_null(i)));
    (del, delays)
}

/// SFXC tables, dispersive terms off (the default): geometry, troposphere and antenna terms only.
#[test]
fn del_without_dispersive_terms() {
    assert_eq!((Dispersive::default(), Dispersive::of(&Config::default())), (Dispersive::Off, Dispersive::Off));
    let (del, t) = del_delays(Dispersive::Off);
    let col = |name: &str, i: usize| if f64s(&t, name).is_null(i) { 0.0 } else { f64s(&t, name).value(i) };
    for (i, &d) in del.iter().enumerate() {
        assert_eq!(d, col("delay", i) - col("ionosphere", i), "row {i}");
        let rest = ["geometric", "troposphere", "atmosphere_coupling", "axis_offset", "thermal", "antenna_gravity"];
        assert!((d - rest.iter().map(|name| col(name, i)).sum::<f64>()).abs() < 1e-17, "row {i}");
    }
}

/// SFXC tables with the dispersive terms at the group sign: the `delay` column, pypride's default.
#[test]
fn del_with_group_sign() {
    assert_eq!(Dispersive::of(&Config::legacy()), Dispersive::Group);
    let mut one = Config::default();
    one.enable_legacy("iono-group-sign-for-phase").unwrap();
    assert_eq!(Dispersive::of(&one), Dispersive::Group);
    let (del, t) = del_delays(Dispersive::Group);
    for (i, &d) in del.iter().enumerate() {
        assert_eq!(d, f64s(&t, "delay").value(i), "row {i}");
    }
}

/// SFXC tables with the dispersive terms at the phase sign: the `phase_delay` column.
#[test]
fn del_with_phase_sign() {
    let (del, t) = del_delays(Dispersive::Phase);
    for (i, &d) in del.iter().enumerate() {
        assert_eq!(d, f64s(&t, "phase_delay").value(i), "row {i}");
        assert_eq!(d, f64s(&t, "delay").value(i) - 2.0 * f64s(&t, "ionosphere").value(i), "row {i}");
    }
}

/// Two spacecraft scans in which Hobart takes part, and a constant uplink from Hobart.
fn hobart_uplink() -> (Experiment, DopplerLink) {
    let mut exp = gr035_evening();
    exp.scans.retain(|s| s.sources[0].starts_with('M') && s.stations.iter().any(|x| x.code == "Hb"));
    exp.scans.truncate(2);
    let link =
        DopplerLink::Uplink { stations: vec![("HOBART12".into(), Ramp::constant(7.166e9))], turnaround: 880.0 / 749.0 };
    (exp, link)
}

#[test]
fn tone_checks_self_uplink_clock_at_transmission() {
    use doppio_io::experiment::ClockEntry;

    let (mut exp, link) = hobart_uplink();
    exp.scans.truncate(1);
    let (start, end) = span(&exp);
    let ctx = context(Config::default(), start.shift(-5.), end.shift(5.));
    let body = ctx.target("-41").unwrap();
    let mut st = exp.station("Hb").unwrap().clone();
    let site = doppio::observer_of(&ctx, &st).unwrap();
    let two = Link::TwoWay { uplink: &Ramp::constant(7.166e9), turnaround: 880. / 749. };
    let first = ctx.doppler(&site, &body, &two, start.shift(0.125), Some(0.25)).unwrap();
    let sent = first.utc_tx.unwrap();
    let run = |st: &doppio_io::experiment::Station, zero: bool| {
        let clock = if zero { None } else { st.clock(start) };
        doppio::correlate::carrier(&ctx, &body, st, &link, clock, start, 1.)
    };

    // The frequency standard changed before the scan but after the uplink.
    let at = start.shift(-10.);
    assert!(sent < at);
    let rate = ClockEntry { valid_from: Some(at), offset: 0., rate: 1e-11, epoch: Some(at) };
    st.clocks = vec![rate];
    let nominal = run(&st, true).unwrap();
    assert_eq!(nominal[0], first.frequency);
    // A constant uplink scales by the ratio of the two frequency standards.
    for (i, hz) in run(&st, false).unwrap().iter().enumerate() {
        let expected = nominal[i] / (1. + rate.rate);
        assert!((hz - expected).abs() < 1e-5, "count {i}: {hz} versus {expected}");
    }

    // An unrelated future entry must not change an explicit clock override.
    st.clocks = vec![ClockEntry { valid_from: Some(end.shift(1.)), ..rate }];
    let explicit = doppio::correlate::carrier(&ctx, &body, &st, &link, Some(&rate), start, 1.).unwrap();
    assert!((explicit[0] - first.frequency).abs() < 1e-5);

    // A jump inside the transmitted count matters even with equal rates.
    st.clocks = vec![ClockEntry { valid_from: Some(sent), offset: 25e-9, rate: 0., epoch: Some(sent) }];
    let error = run(&st, false).unwrap_err();
    assert!(error.to_string().contains("clock change during transmission"), "{error}");

    // An unchanged frequency standard cancels on a two-way link. Repeating
    // its VEX entry during transmission must not cause a spurious failure.
    st.clocks = vec![ClockEntry { valid_from: None, ..rate }, ClockEntry { valid_from: Some(sent), ..rate }];
    assert!((run(&st, false).unwrap()[0] - first.frequency).abs() < 1e-5);
}

/// The Doppler phase of SFXC tables: 2 pi times the integral from the scan start of (reference -
/// frequency received at the geocenter). Its rate, by central differences over the 1-s rows, is
/// that against the instantaneous prediction at the geocenter; it is zero at the scan start, after
/// the padding rows, and the same for every station. A calibrator scan, and a spacecraft scan
/// that the uplink does not reach to its end, keep phase 0, and the second is named.
#[test]
fn doppler_phase_of_del_tables() {
    let mut exp = gr035_evening();
    exp.scans.retain(|s| ["Hb", "Ym"].iter().all(|code| s.stations.iter().any(|x| &x.code == code)));
    let craft: Vec<usize> = (0..exp.scans.len()).filter(|&i| exp.scans[i].sources[0].starts_with('M')).collect();
    let calibrator = (0..exp.scans.len()).find(|&i| !exp.scans[i].sources[0].starts_with('M')).unwrap();
    exp.scans = [craft[0], craft[1], calibrator].map(|i| exp.scans[i].clone()).to_vec();
    // One station stops before the uplink cuts out. It must receive the same zero phase as
    // the longer recording, even when its own rows are all within the uplink.
    exp.scans[1].stations.iter_mut().find(|s| s.code == "Hb").unwrap().data_stop = 15.0;
    let (t0, t1) = span(&exp);
    let ctx = context(Config::default(), t0.shift(-5.0), t1.shift(5.0));
    let plan = Plan { step: 1.0, padding: 2.0, stations: vec!["Hb".into(), "Ym".into()], ..plan() };
    let (gc, hobart, orbiter) = (ctx.geocenter(), ctx.observer("HOBART12").unwrap(), ctx.target("-41").unwrap());
    // Hobart transmits a ramped carrier whose last cycle reaches the geocenter 30 s into the
    // second spacecraft scan
    let down = ctx.pointing(&gc, &orbiter, exp.scans[1].start, false).unwrap().light_time.unwrap();
    let (start, end) = (exp.scans[0].start.shift(-7200.0), exp.scans[1].start.shift(30.0 - 2.0 * down));
    let ramp = Ramp::new(vec![RampSegment { start, end, f0: 7.166e9, rate: 0.5 }]).unwrap();
    let turnaround = 880.0 / 749.0;
    let link = DopplerLink::Uplink { stations: vec![("HOBART12".into(), ramp.clone())], turnaround };
    let received = |utc: Epoch<Utc>| {
        let three_way = Link::ThreeWay { tx: &hobart, uplink: &ramp, turnaround };
        ctx.doppler(&gc, &orbiter, &three_way, utc, None).unwrap().vacuum
    };
    // the carrier is to stand 100 Hz above where it is at the start of the first scan
    let reference = received(exp.scans[0].start).round() + 100.0;
    let delays = doppio::delays(&ctx, &exp, &plan).unwrap();
    let mut tables = doppio::del_tables(&delays, DelFormat::V1 { n_padding: 2 }, Dispersive::Off).unwrap();
    let without = doppio::del_doppler_phase(&ctx, &exp, &plan, &link, reference, &mut tables).unwrap();
    assert_eq!(without, [format!("{} ({})", exp.scans[1].name, exp.scans[1].sources[0])]);
    let (hb, ym) = (&tables[0].scans, &tables[1].scans);
    assert_eq!((tables.len(), hb.len(), &hb[0].phase), (2, 3, &ym[0].phase));
    assert_ne!(hb[1].len(), ym[1].len());
    assert!(hb[1].phase.iter().chain(&ym[1].phase).chain(&hb[2].phase).all(|p| *p == 0.0));
    let phase = &hb[0].phase;
    assert_eq!((phase[2], hb[0].epoch(2)), (0.0, exp.scans[0].start));
    // the rate over two rows against the instantaneous frequency at the three of them (Simpson's
    // rule for its mean: the frequency of this orbiter curves by 7 mHz/s^2)
    let f: Vec<f64> = (0..phase.len()).map(|k| received(hb[0].epoch(k))).collect();
    let mut worst = 0.0f64;
    for k in 1..phase.len() - 1 {
        let rate = (phase[k + 1] - phase[k - 1]) / 2.0;
        worst = worst.max((rate / TAU - (reference - (f[k - 1] + 4.0 * f[k] + f[k + 1]) / 6.0)).abs());
    }
    let drift = (f[f.len() - 1] - f[0]).abs();
    println!(
        "Doppler phase rate / 2 pi - (reference - geocentric frequency): up to {worst:.1e} Hz; drift {drift:.0} Hz"
    );
    assert!(worst < 1e-4 && drift > 100.0, "{worst} Hz, drift {drift} Hz");
    // so the two padding rows before the start hold minus the turns of those 2 s
    let before = 2.0 * reference - (f[0] + 4.0 * f[1] + f[2]) / 3.0;
    assert!((phase[0] / TAU + before).abs() < 1e-4 && before > 200.0, "{} against -{before} turns", phase[0] / TAU);
    // one-way: the same integral of the transmitted frequency as the geocenter receives it
    let one_way = DopplerLink::OneWay { frequency: 8.42e9 };
    doppio::del_doppler_phase(&ctx, &exp, &plan, &one_way, 8.42e9, &mut tables).unwrap();
    let (phase, at) = (&tables[1].scans[1].phase, tables[1].scans[1].epoch(10));
    let f = ctx.doppler(&gc, &orbiter, &Link::OneWay { frequency: 8.42e9 }, at, None).unwrap().vacuum;
    assert!(((phase[11] - phase[9]) / 2.0 / TAU - (8.42e9 - f)).abs() < 2e-3 && (8.42e9 - f).abs() > 1e3);
    let (a, b) = (&tables[0].scans[1].phase, &tables[1].scans[1].phase);
    assert!(a.starts_with(b) || b.starts_with(a));
    // Replacing a one-way link with the limited uplink must clear the previous phases too.
    doppio::del_doppler_phase(&ctx, &exp, &plan, &link, reference, &mut tables).unwrap();
    assert!(tables.iter().all(|t| t.scans[1].phase.iter().all(|p| *p == 0.0)));
    assert!(doppio::del_doppler_phase(&ctx, &exp, &plan, &link, f64::NAN, &mut tables).is_err());

    // A correction on a secondary center would be ignored. Exercise both named and
    // legacy tables, and the supported order with the spacecraft first.
    let calibrator = exp.scans[2].sources[0].clone();
    exp.scans.truncate(1);
    exp.scans[0].sources.insert(0, calibrator);
    for format in [DelFormat::V1 { n_padding: 2 }, DelFormat::V0, DelFormat::Legacy] {
        let mut plan = plan.clone();
        if !matches!(format, DelFormat::V1 { .. }) {
            // Without a padding count the first row must be the nominal scan start.
            let padded = doppio::delays(&ctx, &exp, &plan).unwrap();
            let mut tables = doppio::del_tables(&padded, format, Dispersive::Off).unwrap();
            let err = doppio::del_doppler_phase(&ctx, &exp, &plan, &one_way, 8.42e9, &mut tables).unwrap_err();
            assert!(err.to_string().contains("without padding"));
            plan.padding = 0.0;
        }
        let check = |exp: &doppio_io::Experiment| {
            let delays = doppio::delays(&ctx, exp, &plan).unwrap();
            let mut tables = doppio::del_tables(&delays, format, Dispersive::Off).unwrap();
            doppio::del_doppler_phase(&ctx, exp, &plan, &one_way, 8.42e9, &mut tables)
        };
        assert!(check(&exp).unwrap_err().to_string().contains("first phase center"));
        exp.scans[0].sources.swap(0, 1);
        assert!(check(&exp).unwrap().is_empty());
        exp.scans[0].sources.swap(0, 1);
    }
}

/// A table says what it was computed for (`doppio.product`), and the provenance lists only the
/// stations that produced rows. Regression: a 60-s count table and an instantaneous one, a near-
/// and a far-field run were indistinguishable, and every station of the VEX file was listed.
#[test]
fn tables_say_what_they_are() {
    let (exp, link) = hobart_uplink();
    let (t0, t1) = span(&exp);
    let ctx = context(Config::default(), t0, t1);
    let plan = Plan { stations: Vec::new(), ..plan() };
    let product = |t: &RecordBatch| t.schema().metadata().get(doppio::PRODUCT_KEY).expect("doppio.product").clone();
    let now = doppio::doppler(&ctx, &exp, &plan, &link, None).unwrap();
    let counted = doppio::doppler(&ctx, &exp, &plan, &link, Some(60.0)).unwrap();
    assert_eq!(now.num_rows(), counted.num_rows());
    assert_ne!(product(&now), product(&counted));
    for word in ["Doppler", "count Some(60.0)", "experiment GR035", "HOBART12", "turnaround", "step: 20.0"] {
        assert!(product(&counted).contains(word), "{word} not in {}", product(&counted));
    }
    let near = doppio::delays(&ctx, &exp, &plan).unwrap();
    let far = doppio::delays(&ctx, &exp, &Plan { near_field: Vec::new(), ..plan.clone() }).unwrap();
    assert!(product(&near).starts_with("delays against the geocenter") && product(&near) != product(&far));
    assert!(product(&doppio::delays_against(&ctx, &exp, &plan, "Hb").unwrap()).starts_with("delays against Hb"));
    // Parquet keeps it: in the file metadata and on the table read back
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("gr035_counted.parquet");
    doppio::write_parquet(&path, &counted, &ctx.provenance()).unwrap();
    assert_eq!(doppio::read_parquet(&path).unwrap().0, counted);
    // 29 stations in the VEX file; the provenance has the ones of these two scans
    let scheduled: std::collections::BTreeSet<&str> =
        exp.scans.iter().flat_map(|s| &s.stations).map(|s| s.code.as_str()).collect();
    assert!(scheduled.len() < exp.stations.len());
    assert_eq!(ctx.provenance().station_coordinates.len(), scheduled.len());
}

/// Where the receiving station is the transmitter the link is two-way: one frequency standard at
/// both ends, so its VEX `$CLOCK` rate cancels. Regression: the transmitter was built without
/// the clock and the row was biased by -y f (3.9 mHz for Hartebeesthoek's rate in GR035).
#[test]
fn own_uplink_is_two_way() {
    let (exp, link) = hobart_uplink();
    let (t0, t1) = span(&exp);
    let ctx = context(Config::default(), t0, t1);
    let plan = Plan { stations: vec!["Hb".into(), "Ym".into()], ..plan() };
    let table = |rate: f64| {
        let mut exp = exp.clone();
        for st in exp.stations.iter_mut().filter(|s| plan.stations.contains(&s.code)) {
            st.clocks =
                vec![doppio_io::experiment::ClockEntry { valid_from: None, offset: 1e-6, rate, epoch: Some(t0) }];
        }
        doppio::doppler(&ctx, &exp, &plan, &link, None).unwrap()
    };
    let (steady, fast) = (table(0.0), table(1e-12));
    let (mut two_way, mut three_way) = (0, 0);
    for i in 0..steady.num_rows() {
        let shift = f64s(&fast, "frequency").value(i) - f64s(&steady, "frequency").value(i);
        match strs(&steady, "station").value(i) {
            // 1e-12 of 8.4 GHz is 8.4 mHz
            "Hb" => {
                assert!(shift.abs() < 1e-5, "two-way row {i} moved by {shift} Hz");
                two_way += 1;
            }
            _ => {
                assert!((shift + 8.42e-3).abs() < 1e-4, "three-way row {i} moved by {shift} Hz");
                three_way += 1;
            }
        }
    }
    assert!(two_way > 5 && three_way > 5, "{two_way} {three_way}");
}

/// A body far enough away is a far-field source: the light-time model through the pipeline must
/// equal the consensus model (plus the terms the consensus formula omits).
#[test]
fn far_body_converges_to_far_field() {
    let t0 = Epoch::<Utc>::from_ymd_hms(2013, 12, 28, 20, 0, 0.0);
    let mut config = Config::default();
    config.media.troposphere = doppio::config::TroposphereModel::Off;
    config.media.ionosphere = doppio::config::IonosphereModel::Off;
    let ctx = context(config, t0, t0.shift(7200.0));
    let (a, b, gc) = (ctx.observer("ONSALA60").unwrap(), ctx.observer("HARTRAO").unwrap(), ctx.geocenter());
    let mut worst = 0.0f64;
    for (ra, dec) in [(0.3, 0.9), (3.3, -0.04), (5.5, 0.4)] {
        let k = Vec3::from_lon_lat(ra, dec);
        let far = Target::source("far", ra, dec);
        for minutes in [0.0, 45.0, 110.0] {
            let utc = t0.shift(minutes * 60.0);
            // parallax-free: the body sits along k from the geocenter, 1e10 au away
            let tdb = ctx.ephemeris().tdb(utc.to_tt());
            let earth = ctx.ephemeris().state(Body::EARTH, tdb).unwrap().pos;
            let body = Target::body("body", Arc::new(MockFixed(earth + k * (1e10 * AU))));
            for (s1, s2) in [(&gc, &a), (&a, &b)] {
                let near = ctx.delay(s1, s2, &body, utc, None).unwrap();
                let source = ctx.delay(s1, s2, &far, utc, None).unwrap();
                assert!(near.partials.is_some() && source.partials.is_none());
                worst = worst.max((near.total - source.total).abs());
                // the near-field "uvw" (Jacobian of the delay) tends to the far-field uvw
                assert!((near.uvw - source.uvw).norm() < 1e-3 * source.uvw.norm(), "{:?} {:?}", near.uvw, source.uvw);
            }
        }
    }
    println!("far body vs far-field model through the pipeline: max difference {worst:.2e} s");
    assert!(worst < 1e-14, "{worst}");
}

/// The legacy switches of the product layer, and one model switch, do what the registry says.
#[test]
fn legacy_switches_reach_the_products() {
    let mut exp = gr035_evening();
    exp.scans.truncate(6);
    let (t0, t1) = span(&exp);
    let plan = Plan { step: 60.0, stations: vec!["Hb".into()], frequency: None, ..plan() };
    let table = |config: Config, exp: &Experiment| doppio::delays(&context(config, t0, t1), exp, &plan).unwrap();
    let base = table(Config::default(), &exp);
    // default frequency: the center of the station's channels; legacy: the first channel of the mode
    let mut legacy = Config::default();
    legacy.enable_legacy("mode-frequency").unwrap();
    let old = table(legacy, &exp);
    let (f_new, f_old) = (f64s(&base, "frequency").value(0), f64s(&old, "frequency").value(0));
    assert_eq!(f_old, exp.legacy_mode_frequency(&exp.scans[0].mode).unwrap());
    assert!(f_new > f_old && f_new < f_old + 1e9, "{f_new} {f_old}");
    let (i_new, i_old) = (f64s(&base, "ionosphere").value(0), f64s(&old, "ionosphere").value(0));
    assert!(((i_old / i_new) / (f_new / f_old).powi(2) - 1.0).abs() < 1e-12);
    // dec-sign: a source just south of the equator flips to the north
    let name = exp.scans[0].sources[0].clone();
    exp.sources.iter_mut().find(|s| s.name == name).unwrap().dec = -0.5 * DEG;
    let mut legacy = Config::default();
    legacy.enable_legacy("dec-sign").unwrap();
    let (south, north) = (table(Config::default(), &exp), table(legacy, &exp));
    assert!((f64s(&south, "delay").value(0) - f64s(&north, "delay").value(0)).abs() > 1e-6);
    // double-shapiro: only near-field rows move, by less than a nanosecond
    let mut legacy = Config::default();
    legacy.enable_legacy("double-shapiro").unwrap();
    let exp = gr035_evening();
    let plan = Plan { step: 300.0, ..self::plan() };
    let (t0, t1) = span(&exp);
    let base = doppio::delays(&context(Config::default(), t0, t1), &exp, &plan).unwrap();
    let old = doppio::delays(&context(legacy, t0, t1), &exp, &plan).unwrap();
    let near: &BooleanArray = base.column_by_name("near_field").unwrap().as_any().downcast_ref().unwrap();
    let mut largest = 0.0f64;
    for i in 0..base.num_rows() {
        let d = f64s(&old, "delay").value(i) - f64s(&base, "delay").value(i);
        assert!(near.value(i) || d == 0.0);
        largest = largest.max(d.abs());
    }
    println!("double-shapiro through the pipeline (mock solar system): up to {:.1} ps", largest / PS);
    assert!(largest > 10.0 * PS && largest < 1000.0 * PS);
}

/// Padding rows before and after each scan, as SFXC version-1 tables carry them.
#[test]
fn padded_delay_tables() {
    let mut exp = gr035_evening();
    exp.scans.truncate(2);
    let (t0, t1) = span(&exp);
    assert_eq!((t0, t1), (exp.scans[0].start, exp.scans[1].start.shift(exp.scans[1].stations[0].data_stop)));
    let ctx = context(Config::default(), t0.shift(-5.0), t1.shift(5.0));
    let plan = Plan { step: 1.0, padding: 2.0, stations: vec!["Hb".into()], ..plan() };
    let delays = doppio::delays(&ctx, &exp, &plan).unwrap();
    let tables = doppio::del_tables(&delays, DelFormat::V1 { n_padding: 2 }, Dispersive::Off).unwrap();
    let back = DelTable::parse(&tables[0].to_bytes(false).unwrap()).unwrap();
    assert_eq!((back.format, back.scans.len()), (DelFormat::V1 { n_padding: 2 }, 2));
    for (block, scan) in back.scans.iter().zip(&exp.scans) {
        let stop = scan.stations.iter().find(|s| s.code == "Hb").unwrap().data_stop;
        assert_eq!(block.len(), stop as usize + 5);
        assert_eq!(
            (block.epoch(0), block.epoch(block.len() - 1)),
            (scan.start.shift(-2.0), scan.start.shift(stop + 2.0))
        );
        // whole seconds stay whole
        assert!(block.time.iter().all(|t| t.fract() == 0.0));
    }
    // A table that is not what the file would claim is refused: other padding, another step,
    // delays against a station. Regression: all three were written, the header saying otherwise.
    let refused = |table: &RecordBatch, format| doppio::del_tables(table, format, Dispersive::Off).unwrap_err();
    assert!(refused(&delays, DelFormat::V1 { n_padding: 1 }).to_string().contains("doppio.padding = 2"));
    let coarse = doppio::delays(&ctx, &exp, &Plan { step: 30.0, ..plan.clone() }).unwrap();
    assert!(refused(&coarse, DelFormat::V1 { n_padding: 2 }).to_string().contains("doppio.step = 30"));
    let against = doppio::delays_against(&ctx, &exp, &Plan { stations: Vec::new(), ..plan.clone() }, "Hb").unwrap();
    assert!(refused(&against, DelFormat::V0).to_string().contains("doppio.reference = Hb"));
    // The reference of geocentric delays is recorded as files have always had it, and the American
    // spelling of the same value is read too.
    assert_eq!(delays.schema().metadata()[doppio::REFERENCE_KEY], "geocentre");
    let mut american = delays.clone();
    american.schema_metadata_mut().insert(doppio::REFERENCE_KEY, "geocenter");
    assert_eq!(doppio::del_tables(&american, DelFormat::V1 { n_padding: 2 }, Dispersive::Off).unwrap(), tables);
    // ... and so is one that does not say what it is, or has a row inside a leap second (its tag,
    // 86400 s, is also 0 h of the next day)
    let mut bare = delays.clone();
    bare.schema_metadata_mut().clear();
    assert!(refused(&bare, DelFormat::V0).to_string().contains("doppio.reference = (absent)"));
    let mut columns = delays.columns().to_vec();
    columns[1] = Arc::new(Float64Array::from_iter_values((0..delays.num_rows()).map(|i| 86_399.0 + i as f64)));
    let leap = RecordBatch::try_new(delays.schema(), columns).unwrap();
    let said = refused(&leap, DelFormat::V1 { n_padding: 2 }).to_string();
    assert!(said.contains("leap second") && said.contains(&exp.scans[0].name) && said.contains("Hb"), "{said}");
    // an unknown station code is an error, not an empty table
    let plan = Plan { stations: vec!["Xx".into()], ..plan };
    assert!(doppio::delays(&ctx, &exp, &plan).is_err());
}

/// `[stations]`: a BLQ file of one's own, aliases and coordinate overrides.
#[test]
fn station_options() {
    let t0 = Epoch::<Utc>::from_ymd_hms(2013, 12, 28, 20, 0, 0.0);
    let mut config = Config::default();
    config.stations.blq = repo("doppio-station/tests/data/tpxo72_sample.blq").to_string_lossy().into_owned();
    config.stations.aliases.insert("HOBART-NEW".into(), "HOBART12".into());
    let moved = [-3_949_990.0, 2_522_421.0, -4_311_708.0];
    config.stations.overrides.push(doppio::StationOverride {
        name: "HOBART12".into(),
        position: moved,
        velocity: [0.0; 3],
        epoch: "2013-12-28".into(),
    });
    let ctx = context(config, t0, t0.shift(3600.0));
    // Hobart 12 m is not in the 20-station sample: no loading coefficients, and that is on record
    let hobart = ctx.observer("hobart-new").unwrap();
    assert_eq!(hobart.name, "HOBART12");
    assert_eq!(hobart.site().unwrap().station().itrs_position(t0.to_tt()).unwrap(), Vec3::from(moved));
    assert!(!hobart.site().unwrap().options().ocean_loading);
    let onsala = ctx.observer("ONSALA60").unwrap();
    assert!(onsala.site().unwrap().options().ocean_loading);
    let provenance = ctx.provenance();
    assert_eq!(provenance.stations_without_ocean_loading, ["HOBART12"]);
    assert_eq!(provenance.station_coordinates["HOBART12"], "configuration override");
    assert!(
        provenance.files.iter().any(|f| f.role == "ocean loading (BLQ)" && f.sha256.len() == 64 && f.url.is_none())
    );
    // a station added by an override, or named by an alias, gets its block of the BLQ file too
    // (regression: the coefficients were attached before aliases and overrides existed)
    let blq = Path::new(env!("CARGO_TARGET_TMPDIR")).join("renamed.blq");
    let sample = text("doppio-station/tests/data/tpxo72_sample.blq");
    std::fs::write(&blq, sample.replace("ONSALA60", "NEWSTN").replace("DSS63", "MADRID-70")).unwrap();
    let mut config = Config::default();
    config.stations.blq = blq.to_string_lossy().into_owned();
    config.stations.aliases.insert("MADRID-70".into(), "DSS63".into());
    config.stations.overrides.push(doppio::StationOverride {
        name: "NEWSTN".into(),
        position: moved,
        velocity: [0.0; 3],
        epoch: "2013-12-28".into(),
    });
    let catalog = doppio::station_catalog(&config).unwrap();
    assert!(catalog.get("NEWSTN").unwrap().ocean_loading.is_some());
    assert!(catalog.get("DSS63").unwrap().ocean_loading.is_some());
    assert!(catalog.get("ONSALA60").unwrap().ocean_loading.is_none());
    // switched off altogether, nobody is listed as running without it
    let mut config = Config::default();
    config.stations.ocean_loading = false;
    let ctx = context(config, t0, t0.shift(3600.0));
    assert!(!ctx.observer("ONSALA60").unwrap().site().unwrap().options().ocean_loading);
    assert!(ctx.provenance().stations_without_ocean_loading.is_empty());
    // targets: spacecraft by NAIF id, planets by name (the mock has only the Mars barycenter), sources
    assert!(ctx.target("-41").unwrap().is_near_field() && ctx.target("moon").unwrap().is_near_field());
    assert_eq!(ctx.target("mars").unwrap().name(), "Mars barycenter");
    assert!(!ctx.target("3C273B").unwrap().is_near_field() && ctx.target("no such thing").is_err());
}

/// `[stations] kernels`: stations from an SPK kernel, here the ESTRACK kernel of the ESA SPICE
/// Service (frame EARTH_FIXED). The catalog comes first: a kernel adds the stations the
/// catalog lacks and replaces only what `prefer_kernel` names, and the coordinates say which
/// file they are from.
#[test]
fn station_kernels() {
    use sha2::Digest;
    let t = Epoch::<Utc>::from_ymd_hms(2013, 12, 28, 23, 30, 0.0);
    let kernel = "doppio-data/tests/data/ESTRACK_V07.BSP";
    let sha256: String = sha2::Sha256::digest(bytes(kernel)).iter().map(|b| format!("{b:02x}")).collect();
    let catalog = |kernels: &[PathBuf], prefer: &[&str]| {
        let mut config = Config::default();
        config.stations.kernels = kernels.iter().map(|k| k.to_string_lossy().into_owned()).collect();
        config.stations.earth_fixed_is_itrf93 = true;
        config.stations.prefer_kernel = prefer.iter().map(|p| p.to_string()).collect();
        doppio::station_catalog(&config)
    };
    let on = |cat: &doppio_station::StationCatalog, name: &str, t: Epoch<Utc>| {
        cat.get(name).unwrap().itrs_position(t.to_tt()).unwrap()
    };
    let at = |cat: &doppio_station::StationCatalog, name: &str| on(cat, name, t);
    let builtin = catalog(&[], &[]).unwrap();
    let filled = catalog(&[repo(kernel)], &[]).unwrap();
    // 15 of the 18 stations are new: New Norcia (under its NAIF name), Cebreros and Malargue are
    // in the catalog, and stay as they are there
    assert_eq!(filled.stations().len(), builtin.stations().len() + 15);
    assert_eq!(filled.get("new_norcia").unwrap().name, "NWNORCIA");
    assert!(["NWNORCIA", "CEBREROS", "MALARGUE"].iter().all(|n| at(&filled, n) == at(&builtin, n)));
    // Kourou as the comment area of the kernel gives it (5.2514391 deg, -52.8046646 deg, -14.67 m
    // on the ellipsoid of the SPICE constants): ITRF93 to ITRF2020 is 0.1 m, the ellipsoid 0.4 m
    let kourou = filled.get("kourou").unwrap();
    let g = kourou.geodetic(t.to_tt()).unwrap();
    assert!((g.lat / DEG - 5.251_439_1).abs() < 3e-6 && (g.lon / DEG + 52.804_664_6).abs() < 3e-6, "{g:?}");
    assert!((g.height + 14.67).abs() < 1.0, "{g:?}");
    for part in ["ESTRACK_V07.BSP", sha256.as_str(), "NAIF id 399501", "EARTH_FIXED taken as ITRF93"] {
        assert!(kourou.provenance.contains(part), "{part} in {}", kourou.provenance);
    }
    // the kernel covers 1950 to 2050
    assert!(kourou.itrs_position(Epoch::from_ymd(2051, 1, 1, 0.0)).is_err());
    // what "EARTH_FIXED taken as ITRF93" amounts to: it moves the 18 stations by 0.07 to 0.21 m
    let spk = doppio_ephem::Spk::from_bytes(kernel, &bytes(kernel)).unwrap();
    let tdb = doppio_ephem::epoch_from_et(t.to_tt() - Epoch::from_ymd(2000, 1, 1, 43_200.0));
    let shifts = spk.segments().iter().map(|seg| {
        let raw = spk.station_state(seg, tdb).unwrap();
        (doppio_station::itrf::itrf93_to_itrf2020(raw, t.to_tt()).pos - raw.pos).norm()
    });
    let (least, most) = shifts.fold((f64::INFINITY, 0.0f64), |(a, b), d| (a.min(d), b.max(d)));
    assert!((0.065..0.075).contains(&least) && (0.205..0.215).contains(&most), "{least} to {most} m");

    // asked for (by an alias, too), the kernel replaces the catalog's stations: New Norcia moves
    // by 3.85 m at this epoch, Cebreros by 0.54 m, Malargue by 22.67 m (22.2 m of it in height:
    // the kernel has the site at 1550 m, to the meter). Mount, axis offset and loading stay.
    // New Norcia, which the catalog moves with the plate and the kernel does not: 3.24 m at
    // 2000.0, 4.44 m at 2026.0; and 3.86 m from the value adopted for the Doppler experiment
    // (docs/verification/gr035_uplink_stations.json)
    let replaced = catalog(&[repo(kernel)], &["NNO", "CEBREROS", "MALARGUE"]).unwrap();
    for (year, meters) in [(2000, 3.24), (2026, 4.44)] {
        let t = Epoch::from_ymd(year, 1, 1, 0.0);
        let moved = (on(&replaced, "NWNORCIA", t) - on(&builtin, "NWNORCIA", t)).norm();
        assert!((moved - meters).abs() < 0.02, "{year}: {moved} m");
    }
    let adopted = Vec3::new(-2_414_067.594_2, 4_907_869.487_4, -3_270_604.724_5);
    assert!(((at(&replaced, "NWNORCIA") - adopted).norm() - 3.86).abs() < 0.02);
    for (name, meters) in [("NWNORCIA", 3.85), ("CEBREROS", 0.54), ("MALARGUE", 22.67)] {
        let moved = (at(&replaced, name) - at(&builtin, name)).norm();
        assert!((moved - meters).abs() < 0.02, "{name}: {moved} m");
        let st = replaced.get(name).unwrap();
        assert!(st.provenance.contains(&sha256) && st.provenance.ends_with("; antenna: RFC 2026c axof"));
        assert!(st.mount.is_some() && st.ocean_loading.is_some(), "{name}");
    }

    // a kernel station as the uplink of a three-way link: the 4.5-m antenna of New Norcia, which
    // only the kernel has, against the 35-m one 270 m away (below 0.6 Hz at 2e-8 rad/s x 270 m)
    let mut config = Config::default();
    config.stations.kernels = vec![repo(kernel).to_string_lossy().into_owned()];
    assert!(doppio::station_catalog(&config).unwrap_err().to_string().contains("earth_fixed_is_itrf93"));
    config.stations.earth_fixed_is_itrf93 = true;
    // an alias may name a station that only the kernel has
    config.stations.aliases.insert("NNO2".into(), "NEW_NORCIA2".into());
    config.stations.prefer_kernel = vec!["NNO2".into()];
    let ctx = context(config, t.shift(-600.0), t.shift(600.0));
    let (ht, orbiter, uplink) = (ctx.observer("HART15M").unwrap(), ctx.target("-41").unwrap(), Ramp::constant(7.166e9));
    let from = |name: &str| {
        let tx = ctx.observer(name).unwrap();
        let link = Link::ThreeWay { tx: &tx, uplink: &uplink, turnaround: 880.0 / 749.0 };
        ctx.doppler(&ht, &orbiter, &link, t, None).unwrap().vacuum
    };
    let shift = from("NNO2") - from("NWNORCIA");
    assert!(shift != 0.0 && shift.abs() < 0.6, "{shift} Hz");
    let provenance = ctx.provenance();
    assert!(provenance.station_coordinates["NEW_NORCIA2"].contains(&sha256));
    assert!(provenance.files.iter().any(|f| f.role == "station kernel" && f.sha256 == sha256));

    // refused by name: a station to prefer that no kernel holds, a kernel without a ground
    // station, and a station that does not move at the constant velocity its segment gives
    let message = |r: doppio_core::Result<doppio_station::StationCatalog>| r.unwrap_err().to_string();
    let missing = message(catalog(&[repo(kernel)], &["ONSALA60"]));
    assert!(missing.contains("\"ONSALA60\"") && missing.contains("KOUROU"), "{missing}");
    let orbit = message(catalog(&[repo("doppio-ephem/tests/data/mex_t19_excerpt.bsp")], &[]));
    assert!(orbit.contains("no ground station") && orbit.contains("mex_t19_excerpt.bsp"), "{orbit}");
    // Kiruna's x [km] is stored twice, at 1950 and at 2050: the second one a meter further out
    let x = 2_251.508_595_564_984_f64;
    let stored: Vec<usize> =
        bytes(kernel).windows(8).enumerate().filter(|(_, w)| *w == x.to_le_bytes()).map(|(i, _)| i).collect();
    let further = |name: &str, which: &[usize]| {
        let mut kernel = bytes(kernel);
        which.iter().for_each(|&i| kernel[i..i + 8].copy_from_slice(&(x + 1e-3).to_le_bytes()));
        let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
        std::fs::write(&path, kernel).unwrap();
        path
    };
    let curved = message(catalog(&[further("curved.bsp", &stored[1..])], &[]));
    assert!(curved.contains("KIRUNA1") && curved.contains("0.500 m"), "{curved}");

    // A malformed record must fail before any NaN coordinates reach the terrestrial model.
    let mut corrupt = bytes(kernel);
    corrupt[stored[0]..stored[0] + 8].copy_from_slice(&f64::NAN.to_le_bytes());
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("nonfinite-station.bsp");
    std::fs::write(&path, corrupt).unwrap();
    assert!(message(catalog(&[path], &[])).contains("non-finite station data"));
    let other = doppio_ephem::Spk::from_bytes(kernel, &bytes(kernel)).unwrap();
    assert!(spk.station_state(&other.segments()[0], tdb).is_err());
    assert!(spk.station_state(&spk.segments()[0], doppio_ephem::epoch_from_et(3.0e9)).is_err());

    // of two kernels with one station the later one is in force, as in SPICE: Kiruna with both
    // its x a meter further out
    let moved = further("moved.bsp", &stored);
    let kiruna = |kernels: &[PathBuf]| at(&catalog(kernels, &[]).unwrap(), "KIRUNA1").x;
    let first = kiruna(&[repo(kernel)]);
    assert!((kiruna(&[repo(kernel), moved.clone()]) - first - 1.0).abs() < 1e-6);
    assert_eq!(kiruna(&[moved.clone(), repo(kernel)]), first);

    // Two segment names for the same catalog station. Grouping by raw segment name
    // first would let KIRUNA1 win regardless of the order of the files.
    let mut renamed = std::fs::read(&moved).unwrap();
    let from = renamed.windows(7).rposition(|n| n == b"KIRUNA1").unwrap();
    renamed[from..from + 7].copy_from_slice(b"TESTALT");
    let alias = moved.with_file_name("renamed.bsp");
    std::fs::write(&alias, renamed).unwrap();
    let mut c = Config::default();
    c.stations.earth_fixed_is_itrf93 = true;
    c.stations.prefer_kernel = vec!["ONSALA60".into()];
    for name in ["KIRUNA1", "TESTALT"] {
        c.stations.aliases.insert(name.into(), "ONSALA60".into());
    }
    c.stations.kernels = vec![repo(kernel).display().to_string(), alias.display().to_string()];
    let position = |c: &Config| at(&doppio::station_catalog(c).unwrap(), "ONSALA60").x;
    assert!((position(&c) - first - 1.0).abs() < 1e-6);
    c.stations.kernels.push(repo(kernel).display().to_string());
    assert_eq!(position(&c), first);
}

/// `[media] solar_plasma`: a per-station electron column to the spacecraft, common to all
/// stations to a part in 1e4, with the group sign in delays and the phase sign in Doppler.
#[test]
fn solar_plasma_terms() {
    let t0 = Epoch::<Utc>::from_ymd_hms(2013, 12, 28, 20, 0, 0.0);
    let mut config = Config::default();
    config.media.solar_plasma = doppio::config::SolarPlasma::Leblanc;
    config.model.clock = doppio::config::StationClock::ProperJ2;
    let ctx = context(config, t0, t0.shift(3600.0));
    let (gc, hobart, tianma) = (ctx.geocenter(), ctx.observer("HOBART12").unwrap(), ctx.observer("TIANMA65").unwrap());
    let orbiter = ctx.target("-41").unwrap();
    let d = ctx.delay(&gc, &hobart, &orbiter, t0, Some(8.42e9)).unwrap();
    // 87 deg from the Sun, 1.4 au away: about 1e18 electrons/m^2, 2 ns at X band
    let column = d.station2.solar_plasma.unwrap();
    assert!(d.station1.solar_plasma.is_none() && column > 1e-10 && column < 1e-8, "{column}");
    assert_eq!(d.solar_plasma, column);
    assert_eq!(d.phase_delay(), d.total - 2.0 * (d.ionosphere + d.solar_plasma));
    let baseline = ctx.delay(&hobart, &tianma, &orbiter, t0, Some(8.42e9)).unwrap();
    assert!(baseline.solar_plasma.abs() < 1e-3 * column, "{} vs {column}", baseline.solar_plasma);
    assert!(ctx.delay(&gc, &hobart, &orbiter, t0, None).unwrap().station2.solar_plasma.is_none());
    // Doppler: both legs carry the term; a proper-time station clock shifts the two-way frequency
    // by nothing (the same clock at both ends) and the one-way frequency by ~1e-13
    let uplink = Ramp::constant(7.166e9);
    let link = Link::TwoWay { uplink: &uplink, turnaround: 880.0 / 749.0 };
    let f = ctx.doppler(&hobart, &orbiter, &link, t0, None).unwrap();
    let (down, up) = (f.downlink.solar_plasma.unwrap(), f.uplink.unwrap().solar_plasma.unwrap());
    assert!(down != 0.0 && up != 0.0 && down.abs() < 1e-3 && up.abs() < 1e-3, "{down} {up} Hz");
    assert!(f.utc_tx.unwrap().since(t0) < -1000.0);
    let tt = context(Config::default(), t0, t0.shift(3600.0));
    let hobart_tt = tt.observer("HOBART12").unwrap();
    let one_way = Link::OneWay { frequency: 8.42e9 };
    let (proper, steered) = (
        ctx.doppler(&hobart, &orbiter, &one_way, t0, None).unwrap(),
        tt.doppler(&hobart_tt, &orbiter, &one_way, t0, None).unwrap(),
    );
    let shift = proper.ratio / steered.ratio - 1.0;
    assert!(shift.abs() > 1e-15 && shift.abs() < 1e-12, "{shift}");
    assert!((f.ratio / tt.doppler(&hobart_tt, &orbiter, &link, t0, None).unwrap().ratio - 1.0).abs() < 1e-15);
    // Doppler is for bodies only, and the geocenter cannot transmit
    assert!(ctx.doppler(&hobart, &ctx.target("3C273B").unwrap(), &link, t0, None).is_err());
    assert!(ctx.doppler(&gc, &orbiter, &link, t0, None).is_err());
    // a count, a frequency or a ratio that is not a positive number is refused (regression: 0 and
    // NaN came back as NaN rows, or as an error about pole offsets)
    let refused = |r: doppio_core::Result<f64>| matches!(r, Err(Error::OutOfRange { .. }));
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(refused(ctx.doppler(&hobart, &orbiter, &link, t0, Some(bad)).map(|d| d.frequency)), "count {bad}");
        assert!(refused(ctx.delay(&gc, &hobart, &orbiter, t0, Some(bad)).map(|d| d.total)), "frequency {bad}");
        let one_way = Link::OneWay { frequency: bad };
        assert!(refused(ctx.doppler(&hobart, &orbiter, &one_way, t0, None).map(|d| d.frequency)), "downlink {bad}");
        let ratio = Link::TwoWay { uplink: &uplink, turnaround: bad };
        assert!(refused(ctx.doppler(&hobart, &orbiter, &ratio, t0, None).map(|d| d.frequency)), "turnaround {bad}");
        let silent = Ramp::constant(bad);
        let dead = Link::TwoWay { uplink: &silent, turnaround: 880.0 / 749.0 };
        assert!(refused(ctx.doppler(&hobart, &orbiter, &dead, t0, None).map(|d| d.frequency)), "uplink {bad}");
    }
}

/// The antenna axis offset is part of Doppler: tracking moves the phase center along the line of
/// sight. Regression: the term was missing (found against the GR035 detections of the HartRAO 15 m,
/// offset 1.49 m, whose residuals changed sign at transit).
#[test]
fn axis_offset_enters_doppler() {
    let t = Epoch::<Utc>::from_ymd_hms(2013, 12, 28, 23, 30, 0.0);
    let ctx = context(Config::default(), t.shift(-600.0), t.shift(600.0));
    let (ht, orbiter) = (ctx.observer("HART15M").unwrap(), ctx.target("-41").unwrap());
    let offset = ht.site().unwrap().station().axis_offset.unwrap();
    assert!((offset - 1.4901).abs() < 0.01, "{offset} m");
    let uplink = Ramp::constant(7.166e9);
    let link = Link::TwoWay { uplink: &uplink, turnaround: 880.0 / 749.0 };
    let d = ctx.doppler(&ht, &orbiter, &link, t, Some(1.0)).unwrap();
    let (down, up) = (d.downlink, d.uplink.unwrap());
    // azimuth-elevation mount: delay = -(AO/c) cos(el), so the shift is -f (AO/c) sin(el) d(el)/dt
    let expected = |leg: &doppio::LegTerms, scale: f64| -leg.carrier * scale * offset / C * leg.el.sin() * leg.el_rate;
    let (a, b) = (down.axis_offset.unwrap(), up.axis_offset.unwrap());
    assert!(down.el > 5.0 * DEG && a.abs() > 2e-4 && a.abs() < 3e-3, "el {} deg, term {a} Hz", down.el / DEG);
    // 2 %: the antenna points at the refracted direction
    assert!((a / expected(&down, 1.0) - 1.0).abs() < 0.02, "{a} vs {}", expected(&down, 1.0));
    assert!((b / expected(&up, 880.0 / 749.0) - 1.0).abs() < 0.02, "{b} vs {}", expected(&up, 880.0 / 749.0));
    assert_eq!(d.frequency, d.vacuum + down.total() + up.total());
    assert_eq!(down.total(), down.troposphere.unwrap() + down.ionosphere.unwrap() + a);
    // the rates behind every media term, against finite differences that do not use them
    // (the check above takes el_rate from the code on both sides): elevation rate ...
    let el = |dt: f64| ctx.pointing(&ht, &orbiter, t.shift(dt), false).unwrap().el;
    let el_rate = (el(10.0) - el(-10.0)) / 20.0;
    assert!((down.el_rate - el_rate).abs() < 1e-9, "{} vs {el_rate} rad/s", down.el_rate);
    // ... the ionosphere with the PHASE sign (a growing electron column advances the phase: the
    // received frequency rises with dSTEC/dt) ...
    let gc = ctx.geocenter();
    let stec = |dt: f64| ctx.delay(&gc, &ht, &orbiter, t.shift(dt), Some(down.carrier)).unwrap().station2.stec.unwrap();
    let advance = K_ION / down.carrier * (stec(10.0) - stec(-10.0)) / 20.0;
    let iono = down.ionosphere.unwrap();
    assert!(iono != 0.0 && (iono / advance - 1.0).abs() < 0.01, "{iono} vs {advance} Hz");
    // ... and the troposphere: a rising source has a shrinking path, so the frequency goes up
    assert!(down.troposphere.unwrap() * down.el_rate > 0.0);
    // an antenna with (almost) intersecting axes has (almost) none: Tianma, 7 mm
    let tm = ctx.observer("TIANMA65").unwrap();
    let small = ctx.doppler(&tm, &orbiter, &link, t, Some(1.0)).unwrap().downlink.axis_offset.unwrap();
    assert!(small.abs() < 2e-5, "{small} Hz");
}

/// Missing data is an error that names the resource and how to get it; nothing is fetched offline.
#[test]
fn missing_data_is_named() {
    let empty = Path::new(env!("CARGO_TARGET_TMPDIR")).join("empty-store");
    let mut config = Config::default();
    config.data.dir = empty.to_string_lossy().into_owned();
    config.data.offline = true;
    let t0 = Epoch::<Utc>::from_ymd(2013, 12, 28, 0.0);
    let Err(Error::Missing(message)) = Context::new(config.clone(), t0, t0.shift(3600.0)) else {
        panic!("an empty offline store must be an error")
    };
    assert!(message.contains("leap-seconds.list") && message.contains("https://"), "{message}");
    // with leap seconds injected the next missing thing is the planetary ephemeris
    let leap = doppio_data::parse_leap_seconds(&text("doppio-data/tests/data/leap-seconds.list")).unwrap();
    let Err(Error::Missing(message)) = Context::builder(config).leap_seconds(leap).build(t0, t0.shift(3600.0)) else {
        panic!("no ephemeris must be an error")
    };
    assert!(message.contains("kernels/de440s.bsp") && message.contains("naif.jpl.nasa.gov"), "{message}");
    assert!(!empty.exists(), "an offline run must not create the store");
}

/// Inputs that would be misread without a word are refused by name: a near-field pattern that
/// matches no source of the file (the spacecraft would stay on the plane-wave model) and source
/// coordinates that are not J2000.
#[test]
fn misread_inputs_are_refused() {
    let mut exp = gr035_evening();
    exp.scans.truncate(4); // calibrators only
    let (t0, t1) = span(&exp);
    let ctx = context(Config::default(), t0, t1);
    let typo = Plan { near_field: vec![("M37*".into(), "-41".into())], ..plan() };
    let Err(Error::Missing(message)) = doppio::delays(&ctx, &exp, &typo) else {
        panic!("a pattern that matches no source must be an error")
    };
    assert!(message.contains("\"M37*\"") && message.contains("M362-1820, "), "{message}");
    // the mapping of the whole experiment on scans without the spacecraft is a good request
    assert!(doppio::delays(&ctx, &exp, &plan()).unwrap().num_rows() > 0);

    exp.sources.iter_mut().find(|s| s.name == "J1232-0224").unwrap().frame = "B1950".into();
    let Err(Error::Parse { what, detail }) = doppio::delays(&ctx, &exp, &plan()) else {
        panic!("B1950 coordinates must not be read as J2000")
    };
    assert!(what.contains("J1232-0224") && detail.contains("B1950"), "{what}: {detail}");
}

/// Only an explicit @target mapping identifies a spacecraft by the VEX experiment type.
/// Also check that a catalog station whose
/// mount no antenna table knows (Pushchino) takes mount and axis offset of the VEX `$ANTENNA` def.
#[test]
fn what_the_schedule_says_of_targets_and_mounts() {
    let mut exp = gr035_evening();
    exp.scans.truncate(13); // twelve calibrator scans, then a pointing at the spacecraft
    let hobart = exp.stations.iter_mut().find(|s| s.code == "Hb").unwrap();
    (hobart.site_name, hobart.axis_offset) = ("PUSHCHIN".into(), 1.5);
    let (t0, t1) = span(&exp);
    let Target::Body { worldline, .. } = context(Config::default(), t0, t1).target("-41").unwrap() else {
        panic!("the mock orbiter is a body")
    };
    let craft = |names: &[&str]| {
        let targets = names.iter().fold(builder(Config::default()), |b, name| b.target(name, worldline.clone()));
        targets.build(t0, t1).unwrap()
    };
    let unmapped = Plan { near_field: Vec::new(), ..plan() };
    let near =
        |t: &RecordBatch| t.column_by_name("near_field").unwrap().as_any().downcast_ref::<BooleanArray>().cloned();
    let note = |ctx: &Context, word: &str| ctx.provenance().notes.into_iter().find(|n| n.contains(word));

    let one = craft(&["orbiter"]);
    let by_role = Plan { near_field: vec![("@target".into(), "orbiter".into())], ..plan() };
    let (by_pattern, by_type) =
        (doppio::delays(&one, &exp, &plan()).unwrap(), doppio::delays(&one, &exp, &by_role).unwrap());
    assert!(near(&by_type).unwrap().true_count() > 10 && by_pattern.columns() == by_type.columns());
    let named = note(&one, "source_type").unwrap();
    assert!(named.contains("near field of orbiter") && named.ends_with(": M362-1820"), "{named}");
    let single = craft(&["orbiter"]);
    assert_eq!(near(&doppio::delays(&single, &exp, &unmapped).unwrap()).unwrap().true_count(), 0);
    let two = craft(&["orbiter", "other"]);
    assert_eq!(near(&doppio::delays(&two, &exp, &unmapped).unwrap()).unwrap().true_count(), 0);
    let asks = note(&two, "source_type").unwrap();
    assert!(asks.contains("@target=NAME") && asks.contains("patterns"), "{asks}");

    // azimuth-elevation mount of the VEX def: delay = -(AO/c) cos(el)
    assert!(one.stations().get("PUSHCHIN").unwrap().mount.is_none());
    let said = note(&one, "$ANTENNA").unwrap();
    assert!(said.contains("PUSHCHIN") && said.contains("AzEl") && said.contains("1.5 m"), "{said}");
    assert!(one.provenance().stations_without_axis_offset.is_empty());
    let (station, axis, el) = (strs(&by_type, "station"), f64s(&by_type, "axis_offset"), f64s(&by_type, "el"));
    let hb = (0..by_type.num_rows()).find(|&i| station.value(i) == "Hb").unwrap();
    assert!((axis.value(hb) + 1.5 / C * el.value(hb).cos()).abs() < 1e-15, "{} s", axis.value(hb));
}

/// The SCHED locations catalog as a tier, on made-up entries in a store of the test. By default
/// it adds what the builtin catalog lacks and replaces only the row of Dwingeloo, which was
/// read off a map; `catalog = "sched"` puts its coordinates first, for a station under its own
/// name only. Without the file the default goes
/// on without it and says so; "sched" is an error that names the file and where it comes from.
#[test]
fn sched_locations_tier() {
    use doppio::config::StationCatalogKind::{Builtin, Sched};
    let root = Path::new(env!("CARGO_TARGET_TMPDIR")).join("sched-store");
    let file = root.join("catalogs/sched_locations.dat");
    std::fs::create_dir_all(file.parent().unwrap()).unwrap();
    let entries = "\
 VERSION = \"made up\"
 DBNAME=WETTZELL  X= 4075539.0  Y= 931735.0  Z= 4801629.0  EPOCH=58849  FRAME='not the ITRF' /
 DBNAME=SHANGHAI  X= 1.0  Y= 2.0  Z= 3.0  FRAME='an alias of SESHAN25 in the builtin catalog' /
 DBNAME=CAMB32  DBCODE=CM  AXISTYPE=ALTAZ  AXISOFF=1.503  X= 3920356.0  Y= 2542.0  Z= 5014284.0  FRAME='new' /
 DBNAME=CAMCOPY  DBCODE=Hh  X= 3920356.1  Y= 2542.0  Z= 5014284.0 /
 DBNAME=DWINGELO  AXISTYPE=ALTAZ  AXISOFF=1.9  X= 3839348.0  Y= 430403.0  Z= 5057990.0  FRAME='a survey' /
";
    std::fs::write(&file, entries).unwrap();
    let catalog = |choice| {
        let mut config = Config::default();
        (config.data.dir, config.data.offline) = (root.to_string_lossy().into_owned(), true);
        config.stations.catalog = choice;
        doppio::station_catalog(&config)
    };
    let fill = catalog(Builtin).unwrap();
    // added, and found by the name that SCHED writes into the VEX file
    let cambridge = fill.get("CAMBG32M").unwrap();
    assert_eq!((cambridge.name.as_str(), cambridge.axis_offset), ("CAMB32", Some(1.503)));
    // A second name for the same dish still works, but never takes an existing IVS code.
    assert_eq!(fill.get("Cm").unwrap().name, "CAMB32");
    assert_eq!(fill.get("CAMCOPY").unwrap().name, "CAMB32");
    assert_eq!(fill.get("Hh").unwrap().name, "HARTRAO");
    assert!(fill.get("WETTZELL").unwrap().provenance.starts_with("ITRF2020"));
    let dwingeloo = fill.get("DWINGELO").unwrap();
    assert_eq!(dwingeloo.provenance, "SCHED locations made up (a survey); antenna: SCHED locations");
    assert_eq!((dwingeloo.solutions[0].pos.z, dwingeloo.axis_offset), (5057990.0, Some(1.9)));
    let first = catalog(Sched).unwrap();
    let wettzell = first.get("WETTZELL").unwrap();
    assert!(wettzell.provenance.starts_with("SCHED locations made up (not the ITRF); antenna: IVS"));
    assert_eq!((wettzell.solutions[0].pos.x, wettzell.thermal.is_some()), (4075539.0, true));
    assert!(first.get("SHANGHAI").unwrap().provenance.starts_with("ITRF2020"));

    std::fs::remove_file(&file).unwrap();
    let without = catalog(Builtin).unwrap();
    assert!(without.get("CAMBG32M").is_err() && without.get("DWINGELO").unwrap().provenance.contains("GoogleMaps"));
    let Err(Error::Missing(message)) = catalog(Sched) else { panic!("the catalog that was asked for is not there") };
    assert!(message.contains("catalogs/sched_locations.dat") && message.contains("github"), "{message}");
    let t0 = Epoch::<Utc>::from_ymd(2013, 12, 28, 0.0);
    let said = context(Config::default(), t0, t0.shift(3600.0)).provenance().notes;
    assert!(said.iter().any(|note| note.contains("SCHED locations catalog")), "{said:?}");
}

/// A VEX station instead of the geocenter as station 1: the numbers of `Context::delay` and
/// `Context::uvw` on that baseline; the reference's own rows are left out.
#[test]
fn products_against_a_reference_station() {
    let mut exp = gr035_evening();
    exp.scans.truncate(6);
    let (t0, t1) = span(&exp);
    let ctx = context(Config::default(), t0, t1);
    let plan = Plan { step: 60.0, ..plan() };
    let site = |code: &str| ctx.observer(&exp.station(code).unwrap().site_name).unwrap();
    let (hb, ym) = (site("Hb"), site("Ym"));
    let delays = doppio::delays_against(&ctx, &exp, &plan, "Hb").unwrap();
    let uvw = doppio::uvw_against(&ctx, &exp, &plan, "Hb").unwrap();
    // two of the three stations of the plan are left, on the epochs of the geocentric table
    let geocentric = doppio::delays(&ctx, &exp, &plan).unwrap();
    assert_eq!((delays.num_rows() * 3, uvw.num_rows()), (geocentric.num_rows() * 2, delays.num_rows()));
    let mut checked = 0;
    for i in 0..delays.num_rows() {
        let (station, source) = (strs(&delays, "station").value(i), strs(&delays, "source").value(i));
        assert_ne!(station, "Hb");
        if station != "Ym" {
            continue;
        }
        let target = if source.starts_with('M') {
            ctx.target("-41").unwrap()
        } else {
            let s = exp.source(source).unwrap();
            Target::source(source, s.ra, s.dec)
        };
        let d = ctx.delay(&hb, &ym, &target, epoch(&delays, i), Some(8.42e9)).unwrap();
        assert_eq!(f64s(&delays, "delay").value(i), d.total);
        assert_eq!(f64s(&delays, "troposphere").value(i), d.troposphere);
        assert_eq!(f64s(&delays, "ionosphere").value(i), d.ionosphere);
        let b = ctx.uvw(&hb, &ym, &target, epoch(&uvw, i)).unwrap();
        assert_eq!((f64s(&uvw, "u").value(i), f64s(&uvw, "w").value(i)), (b.x, b.z));
        checked += 1;
    }
    assert!(checked > 10, "{checked}");
    assert!(doppio::delays_against(&ctx, &exp, &plan, "Xx").is_err());
    // the catalog a run uses is available without a context: bundled loading coefficients
    let catalog = doppio::station_catalog(&Config::default()).unwrap();
    assert!(catalog.get("HOBART26").unwrap().ocean_loading.is_some());
    assert!(Config::REFERENCE_TOML.contains("[ephemeris]"));
}

/// A valid_from inside a scan used to wait for the next scan. Sample on both sides and
/// exactly at the change, including the opposite sign when Hb is the reference.
#[test]
fn clock_changes_within_a_scan() {
    use doppio_io::experiment::ClockEntry;

    let (mut exp, _) = hobart_uplink();
    exp.scans.retain(|s| s.stations.iter().any(|x| x.code == "Ym"));
    exp.scans.truncate(1);
    let (t0, t1) = span(&exp);
    let ctx = context(Config::default(), t0, t1);
    let plan = Plan { stations: vec!["Hb".into(), "Ym".into()], ..plan() };
    for st in &mut exp.stations {
        st.clocks.clear();
    }
    let link = DopplerLink::OneWay { frequency: 8.4e9 };
    let original = doppio::doppler(&ctx, &exp, &plan, &link, None).unwrap();
    let at = t0.shift(plan.step);
    let clock = ClockEntry { valid_from: Some(at), offset: 25e-9, rate: 1e-11, epoch: Some(at) };
    exp.stations.iter_mut().find(|st| st.code == "Hb").unwrap().clocks.push(clock);
    let dop = doppio::doppler(&ctx, &exp, &plan, &link, None).unwrap();
    let geo = doppio::delays(&ctx, &exp, &plan).unwrap();
    let baseline = doppio::delays_against(&ctx, &exp, &plan, "Hb").unwrap();
    for (table, station, sign) in [(&geo, "Hb", 1.), (&baseline, "Ym", -1.)] {
        let mut checked = 0;
        for i in 0..table.num_rows() {
            if strs(table, "station").value(i) == station {
                let t = epoch(table, i);
                let expected = if t < at { 0. } else { sign * clock.at(t) };
                assert_eq!(f64s(table, "clock").value(i), expected, "{station} {t}");
                checked += 1;
            }
        }
        assert!(checked >= 3, "only {checked} rows for {station}");
    }
    for i in 0..dop.num_rows() {
        let t = epoch(&dop, i);
        let hz = f64s(&original, "vacuum").value(i);
        let rate = if t >= at && strs(&dop, "station").value(i) == "Hb" { clock.rate } else { 0. };
        let error = f64s(&dop, "vacuum").value(i) - hz / (1. + rate);
        assert!(error.abs() < 1e-5, "{t} row {i} differs by {error} Hz");
    }
    let err = doppio::doppler(&ctx, &exp, &plan, &link, Some(1.)).unwrap_err();
    assert!(err.to_string().contains("clock change"), "{err}");
}

/// The same frequency standard cancels only while its rate remains the same in flight.
#[test]
fn two_way_clock_at_transmission() {
    use doppio_io::experiment::ClockEntry;

    let (mut exp, link) = hobart_uplink();
    exp.scans.truncate(1);
    let (t0, t1) = span(&exp);
    let ctx = context(Config::default(), t0.shift(-25.), t1.shift(25.));
    let plan = Plan { stations: vec!["Hb".into()], ..plan() };
    let site = ctx.observer("HOBART12").unwrap();
    let target = ctx.target("-41").unwrap();
    let two = Link::TwoWay { uplink: &Ramp::constant(7.166e9), turnaround: 880. / 749. };
    let sent = ctx.doppler(&site, &target, &two, t0, None).unwrap().utc_tx.unwrap();
    let run = |at, rate, offset, link: &DopplerLink, count| {
        let mut changed = exp.clone();
        changed.stations.iter_mut().find(|st| st.code == "Hb").unwrap().clocks =
            vec![ClockEntry { valid_from: Some(at), offset, rate, epoch: Some(at) }];
        doppio::doppler(&ctx, &changed, &plan, link, count)
    };
    for count in [None, Some(1.)] {
        let vacuum = ctx.doppler(&site, &target, &two, t0, count).unwrap().vacuum;
        let table = run(t0.shift(-10.), 1e-11, 0., &link, count).unwrap();
        assert_eq!(epoch(&table, 0), t0);
        let error = f64s(&table, "vacuum").value(0) - vacuum / (1. + 1e-11);
        assert!(error.abs() < 1e-5, "{count:?} differs by {error} Hz");
    }

    // Reject an offset jump within the transmitted count, even with both rates zero.
    let err = run(sent, 0., 25e-9, &link, Some(1.)).unwrap_err();
    assert!(err.to_string().contains("clock change"), "{err}");
    // Unchanged entries and changes exactly on a count boundary are harmless.
    for at in [t0.shift(-1.), t0.shift(1.)] {
        run(at, 1e-11, 0., &link, Some(2.)).unwrap();
    }
    run(t0, 0., 0., &link, Some(1.)).unwrap();

    // No ramp at transmission means no row, regardless of the receiver clock.
    let ramp = Ramp::new(vec![RampSegment { start: t0, end: t1, f0: 7.166e9, rate: 0. }]).unwrap();
    let late = DopplerLink::Uplink { stations: vec![("HOBART12".into(), ramp)], turnaround: 880. / 749. };
    assert_eq!(run(t0, 1e-11, 0., &late, Some(1.)).unwrap().num_rows(), 0);

    let clock = ClockEntry { valid_from: Some(t0), offset: 25e-9, rate: 0., epoch: Some(t0) };
    exp.stations.iter_mut().find(|st| st.code == "Hb").unwrap().clocks = vec![clock];
    let padded = doppio::delays(&ctx, &exp, &Plan { padding: plan.step, ..plan }).unwrap();
    assert_eq!(f64s(&padded, "clock").value(0), 0.);
    assert_eq!(f64s(&padded, "clock").value(1), clock.offset);
}

/// A DiFX-like FITS-IDI file of one baseline, re-referenced to doppio's model. The correlator's
/// model is doppio's (a parabola through it per two minutes) with 300 ns and 0.42 Hz at 8.4 GHz
/// taken off at the second station, and a station clock inside its polynomial; the signal arrives
/// 3 ns later at the second station than doppio says. As correlated, the fringes turn and sit
/// 303 ns out; re-referenced, they stand still at 3 ns and the change is reported.
#[test]
fn fits_idi_rereferenced_to_doppios_model() {
    use doppio::idi::{CorrelatorModel, Selection, read_idi};
    use doppio_fringe::flag::Flagging;
    use doppio_fringe::legacy::FringeOptions;
    use doppio_fringe::{FitOptions, RateSearch};
    use doppio_io::idi::{Antenna, Band, Idi, ModelComps, ModelRow, Source, Visibilities, write};

    let exp = gr035_evening();
    let both = |s: &&doppio_io::experiment::Scan| {
        ["Hb", "Ym"].iter().all(|c| s.stations.iter().any(|x| &x.code == c && x.data_stop >= 60.0))
    };
    let scan = exp.scans.iter().find(both).expect("a scan of Hobart and Yamaguchi");
    let t0 = scan.start;
    let ctx = context(Config::default(), t0.shift(-60.0), t0.shift(300.0));
    let geocenter = ctx.geocenter();
    let observers = ["Hb", "Ym"].map(|code| ctx.observer(&exp.station(code).unwrap().site_name).unwrap());
    let quasar = exp.source(&scan.sources[0]).unwrap();
    // source ids 1 (far field), 2 and 3 (two phase centers on the orbiter)
    let targets =
        [Target::source("QSO", quasar.ra, quasar.dec), ctx.target("-41").unwrap(), ctx.target("-41").unwrap()];
    let ours = |antenna: usize, source: usize, t: Epoch<Utc>| {
        ctx.delay(&geocenter, &observers[antenna], &targets[source], t, None).unwrap().total
    };
    const NU: f64 = 8.4e9;
    const LATE: f64 = 3e-9;
    let taken_off = |antenna: usize, since_t0: f64| if antenna == 1 { 300e-9 + 5e-11 * since_t0 } else { 0.0 };
    let clock = |antenna: usize| (2e-6 * (antenna + 1) as f64, 1e-12);

    let rdate = Epoch::<Utc>::new(t0.day(), 0.0);
    let mut idi = Idi::new("DIFX", "SYNTH", rdate);
    idi.stokes = vec![-1];
    idi.n_chan = 64;
    idi.bands = vec![Band { freq: NU, ch_width: 250e3, bandwidth: 16e6, sideband: 1 }];
    let antenna = |no: i32, name: &str| Antenna {
        no,
        name: name.into(),
        xyz: [0.0; 3],
        velocity: [0.0; 3],
        mount: 0,
        axis_offset: 0.0,
    };
    idi.antennas = vec![antenna(1, "HB"), antenna(2, "YM")];
    idi.sources = ["QSO", "ORB0001", "ORB0002"]
        .iter()
        .zip(1..)
        .map(|(name, id)| Source {
            id,
            name: name.to_string(),
            ra: quasar.ra,
            dec: quasar.dec,
            equinox: "J2000".into(),
        })
        .collect();
    for source in 0..3 {
        for a in 0..2 {
            for start in [0.0, 120.0] {
                let y = [0.0, 60.0, 120.0].map(|dt| ours(a, source, t0.shift(start + dt)));
                let (c, rate) = clock(a);
                idi.model.push(ModelRow {
                    time: (t0.sec() + start) / 86400.0,
                    interval: 120.0 / 86400.0,
                    source_id: source as i32 + 1,
                    antenna_no: a as i32 + 1,
                    // geometry + atmosphere - clock, as DiFX writes it
                    gdelay: vec![
                        y[0] - taken_off(a, start) - c,
                        (-3.0 * y[0] + 4.0 * y[1] - y[2]) / 120.0 - taken_off(a, 1.0) + taken_off(a, 0.0) - rate,
                        (y[0] - 2.0 * y[1] + y[2]) / 7200.0,
                    ],
                    comps: Some(ModelComps { gdelay: y[0], atmos: 0.0, clock: c, clock_rate: rate }),
                });
            }
        }
    }
    // what the correlator applied, clock aside, written out once more
    let theirs = |antenna: usize, source: usize, since_t0: f64| {
        let start = if since_t0 < 120.0 { 0.0 } else { 120.0 };
        let y = [0.0, 60.0, 120.0].map(|dt| ours(antenna, source, t0.shift(start + dt)));
        let dt = since_t0 - start;
        y[0] + (-3.0 * y[0] + 4.0 * y[1] - y[2]) / 120.0 * dt + (y[0] - 2.0 * y[1] + y[2]) / 7200.0 * dt * dt
            - taken_off(antenna, since_t0)
    };
    let change = |source: usize, since_t0: f64| {
        let t = t0.shift(since_t0);
        (ours(1, source, t) - theirs(1, source, since_t0)) - (ours(0, source, t) - theirs(0, source, since_t0))
    };
    let mut vis = Visibilities {
        stokes: -1,
        n_band: 1,
        n_chan: 64,
        time: Vec::new(),
        baseline: Vec::new(),
        source: Vec::new(),
        inttim: Vec::new(),
        uvw: Vec::new(),
        weight: Vec::new(),
        data: Vec::new(),
    };
    let mut seed = 11u64;
    let mut noise = move || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        0.2 * (((seed >> 11) as f64 + 0.5) / (1u64 << 53) as f64 - 0.5)
    };
    // the quasar for a minute, the orbiter at once after it, and again after a pause
    for (source, start) in [(0usize, 0.0), (1, 60.0), (2, 130.0)] {
        for s in 0..60 {
            let since_t0 = start + f64::from(s) + 0.5;
            // a visibility has the phase of what the correlator's model left, with a minus
            let left = LATE + change(source, since_t0);
            vis.time.push(t0.shift(since_t0));
            vis.baseline.push((1, 2));
            vis.source.push(source as i32 + 1);
            vis.inttim.push(1.0);
            vis.weight.push(1.0);
            for k in 0..64 {
                let turns = idi.bands[0].channel(k) * left;
                let (sin, cos) = (-TAU * (turns - turns.round())).sin_cos();
                vis.data.push([(cos + noise()) as f32, (sin + noise()) as f32]);
            }
        }
    }
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("rereference.FITS");
    std::fs::write(&path, write(&idi, &vis)).unwrap();

    let select = Selection { near_field: vec![("ORB*".into(), "-41".into())], ..Default::default() };
    let mut opt = FringeOptions { flagging: Flagging::None, ..Default::default() };
    opt.fit.edge_channels = 6;
    let mut data = read_idi(&path, &select, Some(&exp)).unwrap();
    // Only the first pointing inherits the schedule name. No0002 and No0003 already
    // name later scans in the evening schedule and must not label either orbiter pointing.
    assert_eq!(data.scans, [scan.name.as_str(), "No0150", "No0151"]);
    for name in &data.scans[1..] {
        assert!(!exp.scans.iter().any(|s| s.name == *name));
    }
    assert_eq!(data.groups().len(), 2);

    // as correlated: the fringe turns at 5e-11 s/s x 8.4 GHz. Without noise to speak of, the
    // twentieth of it that survives the averaging is still detected, so the search is asked for.
    let search =
        FringeOptions { fit: FitOptions { rate_search: RateSearch::Always, ..opt.fit.clone() }, ..opt.clone() };
    let before = data.fringe((1, 2), "-41", 0, &search).unwrap();
    assert_eq!((before.scans.len(), before.keep.len(), before.undetected), (2, 6, 0));
    assert!(before.model_shift.is_empty());
    for ((_, fit), (source, start)) in before.scans.iter().zip([(1, 60.0), (2, 130.0)]) {
        assert!((fit.rate - 0.42).abs() < 0.01, "rate {}", fit.rate);
        for (i, delay) in fit.delay.iter().enumerate() {
            let expect = LATE + change(source, start + 10.0 + 20.0 * i as f64);
            assert!((300e-9..320e-9).contains(&expect), "{expect:e}");
            assert!((delay - expect).abs() < 0.5e-9, "delay {delay:e}, {expect:e} expected");
        }
    }

    data.rereference(&ctx, Some(&exp)).unwrap();
    // Same orbit and source changes with the two-hand reader used for inverse referencing.
    // Equatorial mounts isolate the model sign from the feed rotation.
    let mut pair = idi.clone();
    pair.stokes = vec![-1, -2];
    for (antenna, observer) in pair.antennas.iter_mut().zip(&observers) {
        antenna.name.clone_from(&observer.name);
        antenna.xyz = observer.site().unwrap().station().itrs_state(t0.to_tt()).unwrap().pos.to_array();
        antenna.mount = 1;
    }
    vis.uvw = vec![[0.; 3]; vis.rows()];
    let mut left = vis.clone();
    left.stokes = -2;
    let path2 = path.with_extension("pair.fits");
    std::fs::write(&path2, doppio_io::idi::write_products(&pair, &[vis.clone(), left])).unwrap();
    let spectra = doppio::astrometry::read(
        &path2,
        &doppio::phaseref::Options::new("QSO", "ORB0001"),
        doppio::feed::Hand::Right,
        false,
        Some((&ctx, &select.near_field)),
    )
    .unwrap();
    assert_eq!(spectra.values.len(), data.vis.data.len());
    for (z, &[re, im]) in spectra.values.iter().zip(&data.vis.data) {
        assert!((z.re - re).hypot(z.im - im) < 2e-5, "{z} vs {re}, {im}");
    }

    assert_eq!(data.stations.len(), 2);
    assert!(data.stations[0].starts_with("HB = ") && data.stations[0].ends_with("(schedule)"), "{:?}", data.stations);
    for (i, r) in data.shift.iter().enumerate() {
        let (source, since_t0) = (data.vis.source[i] as usize - 1, data.vis.time[i].since(t0));
        assert!((r - change(source, since_t0)).abs() < 1e-15, "row {i}: {r:e}");
    }
    for (name, starts) in [("QSO", vec![(0, 0.0)]), ("-41", vec![(1, 60.0), (2, 130.0)])] {
        let after = data.fringe((1, 2), name, 0, &opt).unwrap();
        assert_eq!((after.scans.len(), after.undetected), (starts.len(), 0));
        let mut shifts = after.model_shift.iter();
        for ((_, fit), (source, start)) in after.scans.iter().zip(starts) {
            assert_eq!((fit.rate, fit.delay.len()), (0.0, 3));
            for i in 0..3 {
                assert!((fit.delay[i] - LATE).abs() < 0.3e-9, "{name}: delay {:e}", fit.delay[i]);
                // the phase of the lowest channel, 2 pi nu x 3 ns
                let off = (fit.phase[i] - TAU * NU * LATE + PI).rem_euclid(TAU) - PI;
                assert!(off.abs() < 0.05, "{name}: phase {} is {off} off", fit.phase[i]);
                let (shift, expect) = (shifts.next().unwrap(), change(source, start + 10.0 + 20.0 * i as f64));
                assert!((shift - expect).abs() < 1e-13, "{name}: shift {shift:e}, {expect:e} expected");
            }
        }
        let table = after.table().unwrap();
        assert_eq!(f64s(&table, "model_shift").value(0), after.model_shift[0]);
        assert_eq!(strs(&table, "baseline").value(0), "HB-YM");
    }
    // a second time would turn them twice
    assert!(data.rereference(&ctx, Some(&exp)).is_err());

    // the clock is told from the rest by MODEL_COMPS, and other correlators have other conventions
    let correlator = |idi: &Idi| CorrelatorModel::new(idi).and_then(|m| m.delay(2, 2, t0.shift(70.0)));
    assert!((correlator(&idi).unwrap() - theirs(1, 1, 70.0)).abs() < 1e-15);
    assert!(matches!(CorrelatorModel::new(&idi).unwrap().delay(2, 2, t0.shift(400.0)), Err(Error::Missing(_))));
    let mut bare = idi.clone();
    bare.model.iter_mut().for_each(|m| m.comps = None);
    assert!(matches!(correlator(&bare), Err(Error::Missing(m)) if m.contains("MODEL_COMPS")));
    bare.model.clear();
    assert!(matches!(correlator(&bare), Err(Error::Missing(m)) if m.contains("INTERFEROMETER_MODEL")));
    let mut other = idi.clone();
    other.correlator = "SFXC".into();
    assert!(matches!(correlator(&other), Err(Error::Parse { .. })));

    // without a schedule, an antenna the catalog does not know stands where the file puts it
    let hobart = observers[0].site().unwrap().station().itrs_state(t0.to_tt()).unwrap().pos;
    let mut unknown = idi.clone();
    unknown.antennas[0] = Antenna { name: "QQ".into(), xyz: [hobart.x, hobart.y, hobart.z], ..antenna(1, "") };
    std::fs::write(&path, write(&unknown, &vis)).unwrap();
    let mut data = read_idi(&path, &select, None).unwrap();
    assert_eq!(data.scans, ["No0001", "No0002", "No0003"]);
    data.rereference(&ctx, None).unwrap();
    assert!(data.stations[0].starts_with("QQ: position of the file"), "{:?}", data.stations);
    assert!(data.stations[1].ends_with("(catalog)"), "{:?}", data.stations);
    // the same place, without what goes with a catalog entry (the axis offset of Hobart's X-Y
    // mount, ocean loading, thermal deformation): the model moves by 0.5 ns
    let moved = data
        .shift
        .iter()
        .enumerate()
        .map(|(i, r)| (r - change(data.vis.source[i] as usize - 1, data.vis.time[i].since(t0))).abs());
    assert!(moved.fold(0.0, f64::max) < 2e-9);
}
