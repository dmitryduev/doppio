//! Explore mode. From bundled data only: deterministic frames of the tabs at a fixed clock, every view drawn from
//! a made-up track at every size, and the Plan tab on a plan made offline (an orbiter in an analytic solar system).
//! With the data store (`DOPPIO_DATA=<store>`, else SKIP): the numbers of Mars Express on 2013-12-29 against direct
//! calls of the pipeline, and its plan for 2013-12-28/29 from the Plan tab onto the nine experiment screens.

use std::f64::consts::TAU;
use std::path::Path;
use std::sync::Arc;

use crossterm::event::KeyCode;
use doppio::config::{IonosphereModel, TroposphereModel};
use doppio::doppio_core::Epoch;
use doppio::doppio_core::constants::{AU, C, DEG};
use doppio::doppio_data::orbits::Shift;
use doppio::doppio_io::Experiment;
use doppio::library::{self, Calibrator, Flux, Spacecraft};
use doppio::proposals::{Decision, RequestSpec};
use doppio::{Config, Context, Link, SpacecraftConfig};
use doppio_tui::app::{App, Msg, Screen};
use doppio_tui::explore::plan::{Inbox, Outcome, PROPOSALS};
use doppio_tui::explore::worker::Worker;
use doppio_tui::explore::{
    BodyTrack, COARSE, CraftTrack, Dome, DomeObject, Explore, FINE, Fleet, Kind, LastSeen, Origin, Reply, SOLAR_ZOOMS,
    STATION_STEP, StationTrack, TABS, Tab, Track, day_of, epoch, parse_clock, plan, solar_half, solar_step,
};
use doppio_tui::export;
use doppio_tui::math::lonlat;
use doppio_tui::real::{Options, Pipeline};

const SIZES: [(u16, u16); 3] = [(80, 24), (120, 40), (200, 60)];

/// 2013-12-29 07:00:00 UTC, ten minutes before Mars Express passed Phobos.
fn clock() -> f64 {
    parse_clock("2013-12-29T07:00:00").unwrap()
}

/// Explore mode from what is bundled, on `tab` with the view a terminal `width` cells wide starts on.
fn explore(tab: Tab, width: u16) -> App {
    let mut app = App::explore(Explore::new(clock()));
    app.still(tab.slug(), 0.0).unwrap();
    app.explore.as_mut().unwrap().view = [usize::from(width >= 110); TABS];
    app
}

/// For a look at a state no command line reaches: with `CREMA_FRAMES=<dir>` the frame is also written there as
/// an SVG picture.
fn picture(app: &App, name: &str) {
    if let Some(dir) = std::env::var_os("CREMA_FRAMES") {
        let frame = export::svg(&export::frame(app, 160, 48));
        std::fs::write(Path::new(&dir).join(format!("{name}.svg")), frame).unwrap();
    }
}

fn snap(label: &str, tab: Tab, setup: impl Fn(&mut App)) {
    for (w, h) in SIZES {
        let mut app = explore(tab, w);
        setup(&mut app);
        app.refresh();
        insta::assert_snapshot!(format!("{label}_{w}x{h}"), export::text(&export::frame(&app, w, h)));
    }
}

/// The library card and drawing; without a data store the views say what is missing.
#[test]
fn spacecraft_tab_from_bundled_data() {
    snap("explore_spacecraft", Tab::Spacecraft, |app| {
        app.apply(Msg::Explore(Reply::Problem {
            error: "there is no data store: no ephemeris to compute positions from".into(),
            hint: "set DOPPIO_DATA or --data-dir and run `doppio data fetch plan` once with the network".into(),
        }));
    });
    // filter as you type: every word must be somewhere in the entry
    snap("explore_spacecraft_filter", Tab::Spacecraft, |app| {
        let e = app.explore.as_mut().unwrap();
        e.typing = true;
        "mars o".chars().for_each(|c| e.type_key(KeyCode::Char(c)));
    });
}

/// Every station on the globe with the card of the selected one; then the baseline fan of the VLBA.
#[test]
fn sites_tab_from_bundled_data() {
    snap("explore_sites", Tab::Sites, |_| {});
    snap("explore_sites_fan", Tab::Sites, |app| {
        let e = app.explore.as_mut().unwrap();
        e.filter[1] = "vlba".into();
        e.view[1] = 3;
    });
}

/// The planner catalogue, when the store has it: networks to list by, catalogue SEFDs and elevation limits.
/// (The input is made up, in the planner's format, at the positions of two stations of the built-in catalogue.)
#[test]
fn planner_catalogue_adds_networks_and_limits() {
    let mut app = explore(Tab::Sites, 80);
    let e = app.explore.as_mut().unwrap();
    let at = |name: &str| e.sites.iter().find(|s| s.name == name).map(|s| s.xyz).unwrap();
    let entry = |key: &str, sched: &str, networks: &str, xyz: [f64; 3]| {
        format!(
            "[{key}]\nstation = {key} (made up)\nsched_name = {sched}\ncode = {}\nnetworks = {networks}\ncountry = Nowhere\n\
             diameter = 100 m\nposition = {}, {}, {}\nmount = ALTAZ\nax1lim = -90, 450\nax2lim = 9, 88\nax1rate = 30\n\
             ax2rate = 16\nsefd_3.6 = 20\n\n",
            &key[..2],
            xyz[0],
            xyz[1],
            xyz[2]
        )
    };
    let text = entry("Effelsberg", "eflsberg", "EVN, GMVA", at("EFLSBERG"))
        + &entry("Medicina", "medicina", "EVN", at("MEDICINA"));
    let infos = doppio::doppio_station::planning::parse(&text).unwrap();
    let spacecraft = e.library.clone();
    e.apply(Reply::Library { spacecraft, infos, calibrators: vec![], notes: vec![] });
    assert_eq!(
        (e.networks(), e.sites[e.site].name.as_str()),
        (vec!["EVN".to_string(), "GMVA".to_string()], "EFLSBERG")
    );
    let site = &e.sites[e.site];
    assert!(
        (site.limit().to_degrees() - 9.0).abs() < 1e-9 && site.sefd[1].is_some_and(|s| s.jy == 20.0 && !s.estimated)
    );
    assert!(site.sefd[0].is_some_and(|s| s.estimated), "no S-band receiver is listed: an estimate from the dish");
    // n lists one network after the other, then all stations again
    let press = |app: &mut App| doppio_tui::app::update(app, crossterm::event::Event::Key(KeyCode::Char('n').into()));
    app.boot = None;
    press(&mut app);
    let e = app.explore.as_ref().unwrap();
    assert_eq!((e.network.as_deref(), e.listed_sites().len(), e.array().len()), (Some("EVN"), 2, 2));
    let frame = export::text(&export::frame(&app, 80, 30));
    for shown in [
        "EVN · 2 stations",
        "networks     EVN, GMVA",
        "SEFD X       20 Jy (catalogue)",
        "elevation    9° to 88° at 16°/min",
    ] {
        assert!(frame.contains(shown), "{shown} is not in the frame:\n{frame}");
    }
    press(&mut app);
    press(&mut app);
    let e = app.explore.as_ref().unwrap();
    assert!(e.network.is_none() && e.listed_sites().len() == e.sites.len());
}

/// A made-up day: a spacecraft that circles the sky once, seen from every listed station.
fn made_up(e: &Explore) -> (Track, Dome) {
    let wave = |n: usize, step: f64, period: f64, phase: f64| -> Vec<f64> {
        (0..n).map(|k| (TAU * (k as f64 * step / period + phase)).sin()).collect()
    };
    let fine = (86_400.0 / FINE) as usize + 1;
    let coarse = (4.0 * 86_400.0 / COARSE) as usize + 1;
    let station = (2.0 * 86_400.0 / STATION_STEP) as usize + 1;
    let ring = |r: f64, n: usize| (0..n).map(|k| lonlat(TAU * k as f64 / (n - 1) as f64, 0.0).map(|x| x * r)).collect();
    let body = |name: &'static str, r: f64, ra: f64| BodyTrack {
        name,
        ra: if name == "Earth" { vec![] } else { vec![ra; coarse] },
        dec: if name == "Earth" { vec![] } else { vec![0.1; coarse] },
        helio: vec![[r, 0.3 * r, 0.0]; coarse],
        orbit: if r > 0.0 { ring(r, 90) } else { vec![] },
    };
    let craft = CraftTrack {
        source: "made up".into(),
        coverage: Some(("2003-06-02".into(), "2033-01-01".into())),
        range: vec![2.0e11; fine],
        range_rate: vec![-1.7e4; fine],
        light_time: vec![667.0; fine],
        ra: wave(fine, FINE, 86_400.0, 0.0).iter().map(|s| 3.3 + 0.01 * s).collect(),
        dec: wave(fine, FINE, 86_400.0, 0.25).iter().map(|s| 0.01 * s).collect(),
        doppler: vec![5.7e-5; fine],
        ra_c: wave(coarse, COARSE, 86_400.0, 0.0).iter().map(|s| 3.3 + 0.01 * s).collect(),
        dec_c: wave(coarse, COARSE, 86_400.0, 0.25).iter().map(|s| 0.01 * s).collect(),
        helio: ring(2.2e11, coarse),
        geo: ring(1.5e9, coarse),
        about: "Mars",
        near: ring(1.2e7, fine),
        conic: ring(1.2e7, 90),
        period: Some(25_200.0),
        extrapolated: None,
        fresh: None,
    };
    let stations = e
        .array()
        .into_iter()
        .map(|site| StationTrack {
            site,
            az: wave(station, STATION_STEP, 86_400.0, site as f64 / 7.0).iter().map(|s| 3.0 + 3.0 * s).collect(),
            el: wave(station, STATION_STEP, 86_400.0, site as f64 / 9.0),
            u: wave(station, STATION_STEP, 86_400.0, site as f64 / 5.0).iter().map(|s| 3e6 * s).collect(),
            v: wave(station, STATION_STEP, 86_400.0, site as f64 / 3.0).iter().map(|s| 2e6 * s).collect(),
        })
        .collect();
    let track = Track {
        day: day_of(e.clock),
        slug: e.library[e.craft].slug.clone(),
        t0: e.clock - e.clock.rem_euclid(86_400.0),
        notes: vec!["PLANNING GRADE: made up".into()],
        bodies: vec![
            body("Sun", 0.0, 4.8),
            body("Earth", 1.5e11, 0.0),
            body("Moon", 1.5e11, 3.31),
            body("Mars", 2.2e11, 3.3),
        ],
        sun_lon: vec![1.2; coarse],
        sun_lat: vec![-0.4; coarse],
        craft: Ok(craft),
        last: None,
        stations,
    };
    let object =
        |label: &str, kind, el: f64| DomeObject { label: label.into(), kind, az: vec![2.0; 49], el: vec![el; 49] };
    let objects =
        vec![object("Sun", Kind::Sun, 0.3), object("Moon", Kind::Moon, -0.2), object("mex", Kind::Craft, 0.9)];
    (
        track,
        Dome {
            day: day_of(e.clock),
            site: e.site,
            t0: e.clock - e.clock.rem_euclid(86_400.0),
            objects,
            missing: 3,
            fetching: 2,
        },
    )
}

/// Every tab, view and zoom draws at every size, with positions and without, typing a filter and maximised; tiny
/// terminals get a message instead of a layout. The frames with positions show them.
#[test]
fn every_view_draws() {
    let sizes = [(1, 1), (20, 3), (39, 9), (40, 10), (53, 13), (80, 24), (97, 31), (120, 40), (300, 90)];
    for with_positions in [false, true] {
        for tab in Tab::ALL {
            let mut app = explore(tab, 120);
            let e = app.explore.as_mut().unwrap();
            e.filter[1] = "vlba".into();
            e.refresh();
            if with_positions {
                let (track, dome) = made_up(e);
                let outcome = mock_plan(e);
                app.apply(Msg::Explore(Reply::Track(Box::new(track))));
                app.apply(Msg::Explore(Reply::Dome(dome)));
                app.apply(Msg::Explore(Reply::Plan(Ok(Box::new(outcome)))));
            }
            for view in 0..tab.views().len() {
                for zoom in 0..tab.zooms(view) {
                    for focus in [false, true] {
                        let e = app.explore.as_mut().unwrap();
                        (e.view[tab.index()], e.zoom[tab.index()][view], e.typing) = (view, zoom, focus);
                        // (every step of the solar-system view, about each of its centres in turn)
                        (e.fit, e.origin) =
                            (false, [Origin::Sun, Origin::Earth, Origin::Craft, Origin::Body][zoom % 4]);
                        app.focus = focus;
                        for (w, h) in sizes {
                            assert_eq!(export::frame(&app, w, h).content.len(), w as usize * h as usize);
                        }
                    }
                }
            }
        }
    }
    let mut app = explore(Tab::Spacecraft, 160);
    let (track, _) = made_up(app.explore.as_ref().unwrap());
    app.apply(Msg::Explore(Reply::Track(Box::new(track))));
    let frame = export::text(&export::frame(&app, 160, 48));
    for shown in ["PLANNING GRADE", "1.33692 au", "667.0 s = 11.12 min", "-17.000 km/s", "+479.965 kHz at X 8420.432"] {
        assert!(frame.contains(shown), "{shown} is not in the frame:\n{frame}");
    }
    app.help = true;
    assert!(export::text(&export::frame(&app, 160, 48)).contains("this tab · Spacecraft"));
    assert!(export::text(&export::frame(&app, 30, 8)).contains("crema needs"));
}

/// Explore mode on the solar-system view with the made-up day (the spacecraft a third of an au from a Mars it
/// is bound to) and two more spacecraft of the library.
fn solar() -> App {
    let mut app = explore(Tab::Spacecraft, 120);
    let e = app.explore.as_mut().unwrap();
    let (track, _) = made_up(e);
    let (day, t0) = (track.day, track.t0);
    let place = |slug: &str, p: [f64; 3]| (slug.to_string(), vec![p; 49]);
    let craft = vec![place("juice", [-1.0e11, 2.5e11, 0.0]), place("mex", [9e11, -3e11, 0.0])];
    app.apply(Msg::Explore(Reply::Track(Box::new(track))));
    app.apply(Msg::Explore(Reply::Fleet(Fleet { day, t0, craft })));
    app
}

/// The solar-system view: the fit frames the spacecraft about every centre, `z` and `Z` walk the ladder one step
/// at a time from what is on screen and stop at its ends, `f` fits again, `c` goes round the centres; the
/// spacecraft is marked and named at every step, in the picture or by the way to it.
#[test]
fn solar_view_zooms_and_centres() {
    let mut app = solar();
    let shown = |app: &App| export::text(&export::frame(app, 160, 48));
    let title = |app: &App| shown(app).lines().nth(1).unwrap().to_string();
    // about the Sun the fit holds the spacecraft (2.2e11 m out, and a quarter more) and the Earth
    let k = solar_step(1.25 * 2.2e11);
    let wide = |k: usize| format!("±{:.2} au about the Sun", solar_half(k) / AU);
    assert!(title(&app).contains(&format!("{} · fit", wide(k))), "{}", title(&app));
    press(&mut app, KeyCode::Char('z'));
    assert!(title(&app).contains(&format!("{} ─", wide(k - 1))), "one step in, and the fit lets go: {}", title(&app));
    press(&mut app, KeyCode::Char('Z'));
    press(&mut app, KeyCode::Char('Z'));
    assert!(title(&app).contains(&format!("{} ─", wide(k + 1))), "{}", title(&app));
    for _ in 0..SOLAR_ZOOMS + 3 {
        press(&mut app, KeyCode::Char('Z'));
    }
    let e = app.explore.as_ref().unwrap();
    assert_eq!((e.zoom[0][1], e.fit), (SOLAR_ZOOMS - 1, false), "the ladder ends past the Voyagers");
    assert!(title(&app).contains("±238 au") && shown(&app).contains("MEX"), "{}", shown(&app));
    for k in (0..SOLAR_ZOOMS).rev() {
        // marked and named at every step: in the picture, or at its edge with how far it is
        let frame = shown(&app);
        assert!(frame.contains("MEX") && frame.contains(&format!("±{}", &title(&app).split('±').nth(1).unwrap()[..3])));
        assert_eq!(app.explore.as_ref().unwrap().zoom[0][1], k);
        press(&mut app, KeyCode::Char('z'));
    }
    assert!(title(&app).contains("±2000 km") && shown(&app).contains("from here"), "{}", shown(&app));
    assert!((solar_half(0) - 2e6).abs() < 1e-6);
    // the centres in turn, each with the fit: the Earth, the spacecraft, the body it is bound to, the Sun again
    press(&mut app, KeyCode::Char('f'));
    let mut seen = vec![];
    for _ in 0..4 {
        press(&mut app, KeyCode::Char('c'));
        seen.push((app.explore.as_ref().unwrap().origin, title(&app).split("about ").nth(1).unwrap().to_string()));
        assert!(shown(&app).contains("MEX") && seen.last().unwrap().1.contains("· fit"), "{seen:?}");
    }
    let centres: Vec<Origin> = seen.iter().map(|s| s.0).collect();
    assert_eq!(centres, [Origin::Earth, Origin::Craft, Origin::Body, Origin::Sun]);
    assert!(seen[1].1.starts_with("MEX") && seen[2].1.starts_with("Mars"), "{seen:?}");
    // the line of sight carries its length and light time, the rings theirs, and the others of the library are there
    let frame = shown(&app);
    for text in ["1.33692 au · 11.1 min", "1 au · 8.3 min", "▪juice", "━ 4.0 d flown", "┄ two-body about Mars, 7.0 h"]
    {
        assert!(frame.contains(text), "{text} is not in the frame:\n{frame}");
    }
}

/// The solar-system view at four scales, about the Sun, the Earth and the body the spacecraft is bound to.
#[test]
fn solar_view_frames() {
    for (name, zoom, origin) in [
        ("fit", None, Origin::Sun),
        ("moon", Some(20), Origin::Earth),
        ("jupiter", Some(46), Origin::Sun),
        ("voyager", Some(58), Origin::Sun),
        ("orbit", None, Origin::Body),
    ] {
        let mut app = solar();
        let e = app.explore.as_mut().unwrap();
        (e.origin, e.fit, e.zoom[0][1]) = (origin, zoom.is_none(), zoom.unwrap_or(0));
        insta::assert_snapshot!(format!("explore_solar_{name}_120x40"), export::text(&export::frame(&app, 120, 40)));
    }
}

/// An orbit that is a two-body continuation says so on every frame that shows it: a badge in the header, a banner
/// on the picture, the card, with the date of the last real state and how far the clock is from it. A mission
/// that has ended is not continued: it is shown where it was last known to be.
#[test]
fn extrapolated_and_last_seen() {
    let mut app = solar();
    let e = app.explore.as_mut().unwrap();
    let mut track = e.track.take().unwrap();
    let last = parse_clock("2013-12-25T18:00:00").unwrap();
    track.craft.as_mut().unwrap().extrapolated = Some((last, "horizons:-41".into()));
    track.craft.as_mut().unwrap().source = "two-body from horizons:-41".into();
    app.apply(Msg::Explore(Reply::Track(Box::new(track))));
    insta::assert_snapshot!("explore_extrapolated_160x48", export::text(&export::frame(&app, 160, 48)));
    picture(&app, "extrapolated");
    let said = "EXTRAPOLATED · the clock is 3.5 d past its last real state (2013-12-25 18:00 UTC, horizons:-41) · \
                two-body about Mars";
    for view in 0..5 {
        app.explore.as_mut().unwrap().view[0] = view;
        let frame = export::text(&export::frame(&app, 200, 60));
        assert!(frame.lines().next().unwrap().contains(" EXTRAPOLATED "), "view {view}: no badge\n{frame}");
        // (the card is beside every view but its own, where it is the view; the banner is on the solar system)
        let flat: String = frame.split(['\n', '│']).map(str::trim).collect::<Vec<_>>().join(" ");
        assert!(flat.contains("the clock is 3.5 d past") && flat.contains("two-body about"), "view {view}:\n{frame}");
        assert!(view != 1 || frame.contains(said), "the banner on the picture:\n{frame}");
        let narrow = export::text(&export::frame(&app, 120, 40));
        assert!(view != 1 || narrow.contains("(2013-12-25 18:00 UTC,"), "two rows of it where it is narrow:\n{narrow}");
    }

    // Rosetta, whose mission ended in 2016: no orbit for the day, its last state, and no extrapolation
    let mut app = solar();
    let e = app.explore.as_mut().unwrap();
    assert!(e.select_craft("rosetta"));
    let (mut track, _) = made_up(e);
    track.craft = Err(("horizons:-226: Horizons covers 2004-03-02 .. 2016-09-30".into(), String::new()));
    track.last = Some(LastSeen {
        unix: parse_clock("2016-09-30T10:39:00").unwrap(),
        source: "horizons:-226".into(),
        helio: [-3.1e11, 4.6e11, 0.0],
        about: "Sun",
    });
    app.apply(Msg::Explore(Reply::Track(Box::new(track))));
    insta::assert_snapshot!("explore_last_seen_160x48", export::text(&export::frame(&app, 160, 48)));
    let frame = export::text(&export::frame(&app, 200, 60));
    for text in [
        "no orbit for this day · the clock is 2.8 yr before its first real state (2016-09-30 10:39 UTC, horizons:-226)",
        "active mission: never extrapolated",
        "ROSETTA last seen 2016-09-30",
    ] {
        assert!(frame.contains(text), "{text} is not in the frame:\n{frame}");
    }
    assert!(!frame.lines().next().unwrap().contains("EXTRAPOLATED"));
}

/// A fresh orbit: the card says which upstream revision the orbit is from, when it was fetched and when upstream
/// was last asked; `r` asks the worker to ask now (`R`: about every orbit), and what came of it is in the status
/// bar: how far the orbit that was fetched again moved the spacecraft, or that the old one is still in use.
#[test]
fn orbit_refresh_on_the_card_and_in_the_status_bar() {
    let mut app = explore(Tab::Spacecraft, 80);
    let shown = |app: &App| export::text(&export::frame(app, 200, 60));
    let footer = |app: &App| shown(app).lines().last().unwrap().to_string();
    let (mut track, _) = made_up(app.explore.as_ref().unwrap());
    let craft = track.craft.as_mut().unwrap();
    // (oracle for the two times: `date -u -r 1795500000`)
    craft.fresh = Some(library::Freshness {
        revision: "2026-11-03/7c1d0a55".into(),
        fetched_unix: 1_795_500_000,
        predicted: true,
        checked_unix: 1_795_530_000,
        upstream: "2026-11-24/0badcafe".into(),
        ..Default::default()
    });
    app.apply(Msg::Explore(Reply::Track(Box::new(track))));
    let card = shown(&app);
    for text in [
        "2026-11-03/7c1d0a55 · fetched 2026-11-24 06:00 · holds predictions",
        "2026-11-24 14:20 UTC · upstream has 2026-11-24/0badcafe: r fetches it",
    ] {
        assert!(card.contains(text), "{text} is not on the card:\n{card}");
    }

    // r: one more request, for the selected spacecraft at the clock; R: for every orbit of the store
    let serial = app.explore.as_ref().unwrap().serial;
    press(&mut app, KeyCode::Char('r'));
    let e = app.explore.as_ref().unwrap();
    let sent = e.sent.clone().unwrap();
    assert_eq!((e.serial, sent.refresh, sent.at.0), (serial + 1, Some((1, false)), clock()));
    press(&mut app, KeyCode::Char('R'));
    assert_eq!(app.explore.as_ref().unwrap().sent.as_ref().unwrap().refresh, Some((2, true)));
    // the clock going on does not make another request
    app.explore.as_mut().unwrap().tick(1.0);
    assert_eq!(app.explore.as_ref().unwrap().serial, serial + 2);

    // what the worker answers: the news, for a few seconds; a failure goes first
    let news = "mpo moved 169.959 km · 0.1693″: its orbit was revised and fetched again";
    app.apply(Msg::Explore(Reply::Refreshed { news: news.into(), failed: None }));
    assert!(footer(&app).contains("✓ mpo moved 169.959 km · 0.1693″: its orbit was"), "{}", footer(&app));
    let failed = Some("JUICE: orbit not refreshed, the old one is in use: no table".to_string());
    app.apply(Msg::Explore(Reply::Refreshed { news: String::new(), failed }));
    assert!(footer(&app).contains("✗ JUICE: orbit not refreshed, the old one is in use"), "{}", footer(&app));
    app.anim += 10.0;
    assert!(!footer(&app).contains('✓') && !footer(&app).contains('✗'), "{}", footer(&app));

    // the track computed anew on the orbit that was fetched again: under the revision upstream has, and moved
    let (mut track, _) = made_up(app.explore.as_ref().unwrap());
    let craft = track.craft.as_mut().unwrap();
    craft.fresh = Some(library::Freshness {
        revision: "2026-11-24/0badcafe".into(),
        fetched_unix: 1_795_530_001,
        predicted: true,
        checked_unix: 1_795_530_000,
        upstream: "2026-11-24/0badcafe".into(),
        error: Some("vec_20261124T0000_20261125T0000_60m.txt: no table".into()),
        moved: Some(Shift {
            fetched_unix: 1_795_530_001,
            at_unix: 1_795_530_000,
            km: 169.959,
            arcsec: 0.1693,
            was: "2026-11-03/7c1d0a55".into(),
        }),
    });
    app.apply(Msg::Explore(Reply::Track(Box::new(track))));
    let card = shown(&app);
    for text in [
        "2026-11-24/0badcafe · fetched 2026-11-24 14:20 · holds predictions",
        "checked      2026-11-24 14:20 UTC  ",
        "fetched again 2026-11-24 14:20 (it was of 2026-11-03/7c1d0a55): that moved it 169.959 km, 0.1693″ from",
        "not refreshed, the orbit above is in use: vec_20261124T0000_20261125T0000_60m.txt: no table",
    ] {
        assert!(card.contains(text), "{text} is not on the card:\n{card}");
    }
    insta::assert_snapshot!("explore_fresh_orbit_200x60", card);
    picture(&app, "fresh-orbit");
}

/// What the worker is doing is in the status bar with a spinner and the number of what else waits; what it could
/// not do stays there for a few seconds.
#[test]
fn activity_in_the_status_bar() {
    let mut app = solar();
    let footer = |app: &App| export::text(&export::frame(app, 160, 48)).lines().last().unwrap().to_string();
    app.apply(Msg::Explore(Reply::Status("fetching the orbit of JUICE (horizons:-28)".into())));
    app.apply(Msg::Explore(Reply::Dome(Dome { fetching: 7, ..made_up(app.explore.as_ref().unwrap()).1 })));
    assert!(footer(&app).contains("UTC  ⠋ fetching the orbit of JUICE (horizons:-28) +1  ━"), "{}", footer(&app));
    insta::assert_snapshot!("explore_activity_160x48", export::text(&export::frame(&app, 160, 48)));
    picture(&app, "activity");
    // the spinner turns with the clock of the interface
    app.anim += 0.1;
    assert!(footer(&app).contains("⠙ fetching"), "{}", footer(&app));
    app.apply(Msg::Explore(Reply::Problem { error: "connection refused".into(), hint: String::new() }));
    assert!(footer(&app).contains("✗ connection refused") && !footer(&app).contains("fetching"), "{}", footer(&app));
    app.anim += 10.0;
    assert!(footer(&app).contains("fetching the orbit") && !footer(&app).contains("✗"), "{}", footer(&app));
    let serial = app.explore.as_ref().unwrap().serial;
    app.apply(Msg::Explore(Reply::Done(serial)));
    assert!(!footer(&app).contains("fetching") && app.jobs().is_empty(), "{}", footer(&app));
    // the clock of the status bar says which way it runs
    for _ in 0..3 {
        press(&mut app, KeyCode::Char('['));
    }
    assert!(footer(&app).starts_with(" ◂ ×−10 "), "{}", footer(&app));
}

/// Angle between two directions given as (right ascension, declination).
fn separation(a: (f64, f64), b: (f64, f64)) -> f64 {
    let (p, q) = (lonlat(a.0, a.1), lonlat(b.0, b.1));
    (p[0] * q[0] + p[1] * q[1] + p[2] * q[2]).clamp(-1.0, 1.0).acos()
}

/// What the Spacecraft tab says about Mars Express on 2013-12-29 is what the pipeline says when asked directly:
/// exactly on the samples of the worker's grids, and to the accuracy of the interpolation in between.
#[test]
fn mars_express_equals_direct_pipeline_calls() {
    let Some(dir) = std::env::var_os("DOPPIO_DATA") else {
        eprintln!("SKIP: DOPPIO_DATA is not set, no positions are computed");
        return;
    };
    let mut app = App::explore(Explore::new(clock()));
    let mut worker = Worker::new(Some(dir.clone().into()), true, false);
    app.apply(Msg::Explore(worker.library()));
    let e = app.explore.as_mut().unwrap();
    assert!(e.select_site("HARTRAO") && e.library[e.craft].slug == "mex");
    e.filter[1] = "hart".into();
    app.refresh();
    worker.settle(&mut app);
    let e = app.explore.as_ref().unwrap();
    assert!(e.problem.is_none() && !e.busy(), "{:?}", e.problem);
    let track = e.track(true).expect("a track of Mars Express for the day");
    let craft = track.craft.as_ref().expect("the orbit of Mars Express (is the store filled? `doppio data fetch`)");
    assert!(
        craft.source == "esa:MEX" && track.notes.iter().all(|n| !n.starts_with("PLANNING GRADE")),
        "{:?}",
        track.notes
    );

    // the pipeline, asked directly
    let mut config = Config::default();
    (config.data.dir, config.data.offline) = (dir.to_string_lossy().into_owned(), true);
    (config.media.troposphere, config.media.ionosphere) = (TroposphereModel::Off, IonosphereModel::Off);
    config.spacecraft.push(SpacecraftConfig { name: "mex".into(), mission: Some("mex".into()), ..Default::default() });
    let ctx = Context::new(config, epoch(clock() - 3600.0), epoch(clock() + 3600.0)).unwrap();
    let (geo, mex, sun) = (ctx.geocentre(), ctx.target("mex").unwrap(), ctx.target("sun").unwrap());
    let f = e.downlink().0;
    assert_eq!(f, 8_420_432_000.0, "the X-band carrier of the library entry");
    // on a sample (07:00:00) and half-way between two (07:00:30): (clock, tolerance in s, Hz, rad)
    for (at, lt_tol, hz_tol, rad_tol) in [(clock(), 1e-9, 1e-4, 1e-11), (clock() + 30.0, 5e-6, 5.0, 1e-8)] {
        let live = track.live(at).expect("numbers at the clock time");
        let point = ctx.pointing(&geo, &mex, epoch(at), false).unwrap();
        let shift = ctx.doppler(&geo, &mex, &Link::OneWay { frequency: f }, epoch(at), None).unwrap().frequency - f;
        assert!((live.light_time - point.light_time.unwrap()).abs() < lt_tol, "light time {}", live.light_time);
        assert!((f * live.doppler - shift).abs() < hz_tol, "Doppler {} against {shift}", f * live.doppler);
        assert!(separation((live.ra, live.dec), (point.ra, point.dec)) < rad_tol);
        let to_sun = ctx.pointing(&geo, &sun, epoch(at), false).unwrap();
        let angle = separation((to_sun.ra, to_sun.dec), (point.ra, point.dec));
        assert!((live.sun_angle - angle).abs() < 1e-7, "Sun-Earth-probe {} against {angle}", live.sun_angle);
        // the range is the light time less the gravitational delay; its rate is what the Doppler shift shows
        assert!((live.range - C * live.light_time).abs() < 5e4 && (live.range_rate + C * live.doppler).abs() < 5.0);
    }
    let live = track.live(clock()).unwrap();
    assert!((1.39..1.40).contains(&(live.range / 1.495_978_707e11)) && live.range_rate < -1.5e4, "{live:?}");

    // from Hartebeesthoek, on a sample of the station grid
    let hart = track.station(e.site).expect("Hartebeesthoek has a position in 2013");
    let (az, el) = hart.at((clock() - track.t0) / STATION_STEP);
    let direct = ctx.pointing(&ctx.observer("HARTRAO").unwrap(), &mex, epoch(clock()), false).unwrap();
    assert!(
        (el - direct.el).abs() < 1e-9 && (az - direct.az).abs() < 1e-9 && el > 0.5,
        "el {el} against {}",
        direct.el
    );
    let pass = hart.pass(track.t0, clock(), 0.0);
    assert!(pass.up && pass.set.is_some_and(|t| t > clock()), "{pass:?}");
    assert!(track.stations.len() >= 2 && track.stations.iter().all(|s| s.u.len() == s.el.len()), "the uv series");

    // and the pictures are drawn from it
    app.boot = None;
    for view in 0..Tab::Spacecraft.views().len() {
        app.explore.as_mut().unwrap().view[0] = view;
        let frame = export::text(&export::frame(&app, 160, 48));
        assert!(frame.contains("esa:MEX") && frame.contains("1.39195 au"), "view {view}:\n{frame}");
    }
}

/// Beyond the end of an orbit, on the real data store and offline, if the store holds the end of the two
/// Horizons trajectories (crema fetches them the first time it is asked online; else SKIP). Tianwen-1 is an active
/// mission whose Horizons trajectory ends on 2021-02-10, at its arrival at Mars: two days on it is continued as
/// a two-body orbit from that state (about the Sun: the state is a fly-by of Mars, which the capture burn that
/// followed made an orbit) and every number says so; with the setting off it is shown where it was last known
/// to be, as Rosetta always is five days after its mission ended, on the day its trajectory ends.
#[test]
fn beyond_the_end_of_an_orbit_on_real_data() {
    let Some(dir) = std::env::var_os("DOPPIO_DATA") else {
        eprintln!("SKIP: DOPPIO_DATA is not set, nothing is extrapolated");
        return;
    };
    let mut store = doppio::doppio_data::Store::at(&dir);
    store.offline = true;
    let craft = |slug: &str| library::find_spacecraft(&library::spacecraft().unwrap(), slug).cloned().unwrap();
    let day = |date: &str| epoch(parse_clock(date).unwrap());
    let ends = [("tianwen1", "2021-02-12T12:00:00"), ("rosetta", "2016-10-05T12:00:00")];
    if let Some(e) = ends.iter().find_map(|(slug, at)| library::last_state(&store, &craft(slug), day(at)).err()) {
        eprintln!("SKIP: {e}");
        return;
    }
    let shown = |slug: &str, at: &str, extrapolate: bool| {
        let mut app = App::explore(Explore::new(parse_clock(at).unwrap()));
        app.still("spacecraft", 0.0).unwrap();
        let e = app.explore.as_mut().unwrap();
        assert!(e.select_craft(slug));
        e.view = [1; TABS];
        e.refresh();
        Worker::new(Some(dir.clone().into()), true, extrapolate).settle(&mut app);
        app
    };
    let app = shown("tianwen1", "2021-02-12T12:00:00", true);
    let track = app.explore.as_ref().unwrap().track(true).expect("a track");
    let c = track.craft.as_ref().unwrap_or_else(|e| panic!("{e:?}"));
    let (from, source) = c.extrapolated.clone().expect("an extrapolated orbit");
    assert_eq!(
        (source.as_str(), c.source.as_str(), c.about),
        ("horizons:-9901491", "two-body from horizons:-9901491", "Sun")
    );
    assert!((from - parse_clock("2021-02-10T13:04:00").unwrap()).abs() < 120.0, "{from}");
    let live = track.live(parse_clock("2021-02-12T12:00:00").unwrap()).expect("numbers at the clock");
    // two days from Mars at a few km/s: still next to it, 1.3 au from the Earth
    let mars = track.bodies.iter().find(|b| b.name == "Mars").unwrap().helio[24];
    let apart = (0..3).map(|k| (c.helio[24][k] - mars[k]).powi(2)).sum::<f64>().sqrt();
    assert!((1.2 * AU..1.4 * AU).contains(&live.range) && apart < 2e9, "{} au, {apart} m from Mars", live.range / AU);
    let frame = export::text(&export::frame(&app, 160, 48));
    for text in
        [" EXTRAPOLATED ", "the clock is 46.9 h past its last real state", "(2021-02-10 13:04", "TIANWEN1 extrapolated"]
    {
        assert!(frame.contains(text), "{text} is not in the frame:\n{frame}");
    }
    // the same with the setting off, and a mission that has ended whatever the setting
    for (slug, at, last) in [
        ("tianwen1", "2021-02-12T12:00:00", "2021-02-10 13:04"),
        ("rosetta", "2016-10-05T12:00:00", "2016-10-04 23:59"),
    ] {
        let app = shown(slug, at, slug == "rosetta");
        let track = app.explore.as_ref().unwrap().track(true).expect("a track");
        assert!(track.craft.is_err() && track.last.is_some(), "{slug}");
        let frame = export::text(&export::frame(&app, 160, 48));
        assert!(frame.contains(&format!("{} last seen {}", slug.to_uppercase(), &last[..10])), "{slug}:\n{frame}");
        assert!(frame.contains(&format!("({last}")) && !frame.contains("EXTRAPOLATED"), "{slug}:\n{frame}");
    }
}

fn press(app: &mut App, code: KeyCode) {
    doppio_tui::app::update(app, crossterm::event::Event::Key(code.into()));
}

/// A plan made offline, as the planner's own test makes one: a Mars-Express-like orbiter in the analytic solar
/// system of `doppio_model::mock`, six stations of the built-in catalogue for five hours from 2013-12-28 18:00
/// and three made-up calibrators. The request is the one of the Plan tab, whose array and range are set here.
fn mock_plan(e: &mut Explore) -> Outcome {
    e.plan.picked = SIX.iter().map(|n| e.site_named(n).unwrap()).collect();
    e.plan.picked.sort_unstable();
    (e.plan.from, e.plan.hours) = (parse_clock("2013-12-28T18:00:00").unwrap(), 5);
    Outcome::new(mock_plan_for(&plan::request(e).unwrap()))
}

/// The six stations of the offline plan.
const SIX: [&str; 6] = ["HOBART12", "YARRA12M", "KATH12M", "URUMQI", "HARTRAO", "TIANMA65"];

/// What the planner makes of `ask` in the analytic solar system (whatever spacecraft it names is the orbiter).
fn mock_plan_for(ask: &doppio::plan::Request) -> doppio::plan::ObservingPlan {
    let text = |rel: &str| std::fs::read_to_string(Path::new(env!("CARGO_MANIFEST_DIR")).join("..").join(rel)).unwrap();
    let eph = doppio::doppio_model::mock::MockEphemeris::solar_system(
        Epoch::from_ymd(2013, 12, 29, 0.0),
        0.983 * AU,
        56.7 * DEG,
        200.0 * DEG,
    );
    let mut config = Config::default();
    config.model.bodies = eph.gravitating().iter().map(|b| b.0).collect();
    (config.media.troposphere, config.media.ionosphere) = (TroposphereModel::Off, IonosphereModel::Off);
    let leap = doppio::doppio_data::parse_leap_seconds(&text("doppio-data/tests/data/leap-seconds.list")).unwrap();
    let eop = doppio::doppio_earth::EopSeries::parse_c04(&text("doppio-earth/tests/data/eop/eopc04_14.2013-12.cat"));
    let mut store = doppio::doppio_data::Store::at(std::env::temp_dir().join("crema-no-store"));
    store.offline = true;
    let ctx = Context::builder(config)
        .store(store)
        .leap_seconds(leap)
        .ephemeris(Arc::new(eph))
        .eop(eop.unwrap())
        .build(ask.from, ask.to)
        .unwrap();
    let craft = Spacecraft { slug: "-41".into(), name: "mock orbiter".into(), ..Default::default() };
    let all = library::plan_stations(ctx.stations(), &[]);
    let (stations, _) = doppio::plan::select_stations(&all, ask, 8.4e9).unwrap();
    let p = ctx.pointing(&ctx.geocentre(), &ctx.target("-41").unwrap(), ask.from, false).unwrap();
    let source = |name: &str, ra: f64, dec: f64, unresolved: f64| Calibrator {
        name: name.into(),
        ivs: name.into(),
        ra,
        dec,
        ra_err: 0.0,
        dec_err: 0.0,
        nobs: 1,
        fluxes: [Flux { total: Some(1.2 * unresolved), unresolved: Some(unresolved) }; 5],
        icrf3: false,
    };
    let calibrators = [
        source("J-NEAR", p.ra + 1.5 * DEG, p.dec, 0.3),
        source("J-BRIGHT", p.ra - 3.0 * DEG, p.dec + 1.0 * DEG, 2.0),
        source("J-FAR", p.ra + 20.0 * DEG, p.dec + 10.0 * DEG, 5.0),
    ];
    doppio::plan::plan(&ctx, &craft, &stations, &calibrators, ask).unwrap()
}

/// Proposals of an agent, from the file to the decision: the list with the claims beside the planner's own
/// numbers (a claim the planner contradicts is marked), `p` through the candidates, `enter` takes one into the
/// request exactly as proposed, a changed row replaces only that field, and writing the VEX file writes the
/// decision beside the proposals. The file is read again when it changes; a plan of one's own is a decision too.
#[test]
fn proposals_from_the_file_to_the_decision() {
    let dir = std::env::temp_dir().join(format!("crema-proposals-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("plans.json");
    let stations = SIX.map(|s| format!("\"{s}\"")).join(", ");
    let proposal = |id: &str, title: &str, extra: &str, claims: &str| {
        format!(
            r#"{{ "id": "{id}", "title": "{title}", "rationale": "Six southern and eastern stations see it together in the evening.",
               "request": {{ "spacecraft": "mex", "stations": [{stations}], "from": "2013-12-28T18:00:00",
                            "to": "2013-12-28T23:00:00"{extra} }}, "claims": {{ {claims} }} }}"#
        )
    };
    let file = |proposals: &[String]| {
        format!(
            r#"{{ "version": 1, "author": "an agent", "created": "2013-12-27T09:00:00",
               "question": "Mars Express on the evening of 2013-12-28", "proposals": [ {} ] }}"#,
            proposals.join(", ")
        )
    };
    // the calibrator and its separation are what the planner finds; six stations are not seven, and the planner
    // has no number called `elevation_ok`
    let a = proposal(
        "a",
        "evening, as it comes",
        r#", "min_elevation_deg": 12.5, "cycle_s": 240"#,
        r#""calibrator": "J-NEAR", "separation_deg": 1.5, "stations": 7, "elevation_ok": true"#,
    );
    let b = proposal("b", "Doppler only", r#", "doppler_only": true"#, "");
    std::fs::write(&path, file(&[a.clone(), b.clone()])).unwrap();

    let mut app = App::explore(Explore::new(parse_clock("2013-12-28T19:00:00").unwrap()));
    app.still("plan", 0.0).unwrap();
    let e = app.explore.as_mut().unwrap();
    e.view = [1; TABS];
    mock_plan(e); // (the array of the form: the six)
    e.plan.inbox = Some(Inbox::open(&path));
    e.view[2] = PROPOSALS;
    e.refresh();
    assert_eq!(e.views(), 6);
    // the worker is asked for the planner's view of the proposal on screen, then of the other one
    let (id, ask) = plan::to_check(e).expect("a proposal to check");
    assert!(id == "a" && (ask.min_elevation - 12.5 * DEG).abs() < 1e-12 && ask.cycle == Some(240.0));
    assert_eq!(e.request.as_ref().and_then(|r| r.1.check.clone()), Some((id.clone(), ask.clone())));
    app.apply(Msg::Explore(Reply::Checked(id, Box::new(ask.clone()), Ok(Box::new(mock_plan_for(&ask))))));
    let e = app.explore.as_mut().unwrap();
    let (id, other) = plan::to_check(e).expect("the other proposal");
    assert!(id == "b" && other.doppler_only);
    app.apply(Msg::Explore(Reply::Checked(
        id,
        Box::new(other.clone()),
        Err(("no calibrator catalogue".into(), "fetch it".into())),
    )));
    assert!(plan::to_check(app.explore.as_ref().unwrap()).is_none(), "both are checked");
    insta::assert_snapshot!("explore_proposals_160x48", export::text(&export::frame(&app, 160, 48)));
    picture(&app, "proposals");
    let frame = export::text(&export::frame(&app, 160, 48));
    for text in [
        "✗ 1 of 4 claims contradicted",
        "✗ no plan: no calibrator catalogue",
        "calibrator         J-NEAR",
        "✗ contradicted",
        "no number of that name",
        "elevation ≥ 12.5°",
        "cycle 240 s",
    ] {
        assert!(frame.contains(text), "{text} is not in the frame:\n{frame}");
    }
    let verdicts = plan::verdicts(
        app.explore.as_ref().unwrap().plan.inbox.as_ref().unwrap().proposal().unwrap(),
        &mock_plan_for(&ask),
    );
    let mark = |key: &str| verdicts.iter().find(|v| v.0 == key).map(|v| v.3);
    assert_eq!(mark("calibrator"), Some(plan::Mark::Holds));
    assert_eq!(mark("separation_deg"), Some(plan::Mark::Holds));
    assert_eq!(mark("stations"), Some(plan::Mark::Contradicted));
    assert_eq!(mark("elevation_ok"), Some(plan::Mark::Unchecked));

    // p and P go through the candidates; enter takes the one on screen: the request is its own, to the half degree
    press(&mut app, KeyCode::Char('p'));
    assert_eq!(app.explore.as_ref().unwrap().plan.inbox.as_ref().unwrap().at, 1);
    press(&mut app, KeyCode::Char('P'));
    press(&mut app, KeyCode::Enter);
    let e = app.explore.as_mut().unwrap();
    let inbox = e.plan.inbox.as_ref().unwrap();
    assert!(inbox.at == 0 && inbox.taken.as_ref().is_some_and(|t| t.id == "a" && t.exact == ask));
    assert_eq!((e.plan.elevation, e.plan.hours, e.plan.picked.len()), (13, 5, 6), "the rows show it as they can");
    assert_eq!(plan::request(e), Some(ask.clone()), "and the request is the proposal's, exactly");
    // the plan for it arrives, e writes the VEX file and the decision: chosen a, not edited
    e.plan.dir = dir.clone();
    app.apply(Msg::Explore(Reply::Plan(Ok(Box::new(Outcome::new(mock_plan_for(&ask)))))));
    press(&mut app, KeyCode::Char('e'));
    let e = app.explore.as_ref().unwrap();
    let vex = e.plan.wrote.clone().unwrap().unwrap();
    let decided = e.plan.decided.clone().unwrap().unwrap();
    assert_eq!(decided, dir.join("plans.decision.json"));
    let decision = Decision::load(&decided).unwrap();
    assert_eq!((decision.chosen.as_deref(), decision.edited), (Some("a"), false));
    assert_eq!(decision.request, RequestSpec::from_request(&ask));
    assert_eq!(decision.vex.as_deref(), vex.to_str());
    assert!(vex.exists() && decision.decided.len() == 19 && decision.decided.contains('T'), "{decision:?}");
    assert!(export::text(&export::frame(&app, 160, 48)).contains("plans.decision.json"));
    picture(&app, "proposals-decided");

    // a changed row replaces that field alone: the limit goes from 12.5 to 14 degrees, the cycle stays
    press(&mut app, KeyCode::Char('v')); // (off the proposals view: the rows of the request)
    for _ in 0..5 {
        press(&mut app, KeyCode::Down);
    }
    press(&mut app, KeyCode::Char('l'));
    let e = app.explore.as_mut().unwrap();
    let edited = plan::request(e).unwrap();
    assert!((edited.min_elevation - 14.0 * DEG).abs() < 1e-12 && edited.cycle == Some(240.0));
    assert_eq!(doppio::plan::Request { min_elevation: ask.min_elevation, ..edited.clone() }, ask);
    app.apply(Msg::Explore(Reply::Plan(Ok(Box::new(Outcome::new(mock_plan_for(&edited)))))));
    assert!(app.explore.as_ref().unwrap().plan.decided.is_none(), "a new plan has no decision yet");
    press(&mut app, KeyCode::Char('e'));
    let decision = Decision::load(&decided).unwrap();
    assert_eq!((decision.chosen.as_deref(), decision.edited), (Some("a"), true));
    assert_eq!((decision.request.min_elevation_deg, decision.request.cycle_s), (Some(14.0), Some(240.0)));

    // the agent adds a candidate while the scientist looks: the file is read again, the selection stays
    let c = proposal("c", "one more", "", "");
    app.explore.as_mut().unwrap().plan.inbox.as_mut().unwrap().at = 1;
    assert!(!app.explore.as_mut().unwrap().plan.poll(), "nothing has changed yet");
    std::fs::write(&path, file(&[c, a, b.clone()])).unwrap();
    let later = std::time::SystemTime::now() + std::time::Duration::from_secs(2);
    std::fs::File::options().write(true).open(&path).unwrap().set_modified(later).unwrap();
    assert!(app.explore.as_mut().unwrap().plan.poll());
    let inbox = app.explore.as_ref().unwrap().plan.inbox.as_ref().unwrap();
    assert_eq!((inbox.file.as_ref().unwrap().proposals.len(), inbox.proposal().unwrap().id.as_str()), (3, "b"));
    // a version that cannot be read leaves the last good one in place and says why
    std::fs::write(&path, "{ not json").unwrap();
    let later = later + std::time::Duration::from_secs(2);
    std::fs::File::options().write(true).open(&path).unwrap().set_modified(later).unwrap();
    assert!(app.explore.as_mut().unwrap().plan.poll());
    let inbox = app.explore.as_ref().unwrap().plan.inbox.as_ref().unwrap();
    assert!(inbox.file.as_ref().is_some_and(|f| f.proposals.len() == 3) && inbox.error.is_some());

    // a plan of the scientist's own, with the proposals on the table and none taken, is a decision too
    std::fs::write(&path, file(&[b])).unwrap();
    let mut app = App::explore(Explore::new(parse_clock("2013-12-28T19:00:00").unwrap()));
    app.still("plan", 0.0).unwrap();
    let e = app.explore.as_mut().unwrap();
    let outcome = mock_plan(e);
    let own = outcome.plan.request.clone();
    (e.plan.inbox, e.plan.dir) = (Some(Inbox::open(&path)), dir.clone());
    app.apply(Msg::Explore(Reply::Plan(Ok(Box::new(outcome)))));
    press(&mut app, KeyCode::Char('e'));
    let decision = Decision::load(&decided).unwrap();
    assert_eq!((decision.chosen, decision.edited, decision.request), (None, false, RequestSpec::from_request(&own)));
    let _ = std::fs::remove_dir_all(&dir);
}

/// The Plan tab on the offline plan: the frame, the keys of the request and of the array, the VEX file and the
/// way to the experiment screens and back.
#[test]
fn plan_tab_from_an_offline_plan() {
    let mut app = App::explore(Explore::new(parse_clock("2013-12-28T19:00:00").unwrap()));
    app.still("plan", 0.0).unwrap();
    let e = app.explore.as_mut().unwrap();
    e.view = [1; TABS];
    let outcome = mock_plan(e);
    assert!(outcome.plan.scans.len() > 20 && outcome.plan.calibrator.as_deref() == Some("J-NEAR"));
    assert!(outcome.beam.fwhm().is_some_and(|(major, minor, _)| major >= minor && minor > 0.1 && major < 5.0));
    app.apply(Msg::Explore(Reply::Plan(Ok(Box::new(outcome)))));
    insta::assert_snapshot!("explore_plan_160x48", export::text(&export::frame(&app, 160, 48)));
    for view in [0, 2, 3, 4] {
        app.explore.as_mut().unwrap().view[2] = view;
        let frame = export::text(&export::frame(&app, 160, 48));
        let shown = ["RULE OF THUMB", "J-NEAR", "fringe finder", "RULE OF THUMB"][view.min(3)];
        assert!(frame.contains(shown), "view {view}: {shown} is not in the frame:\n{frame}");
    }

    // the request: the plan is asked for when the tab is on screen, and again when a row changes
    let e = app.explore.as_mut().unwrap();
    let (_, first) = e.request.take().expect("a request with the plan");
    assert!(first.plan.as_ref().is_some_and(|ask| ask.stations.len() == 6 && ask.to.since(ask.from) == 18_000.0));
    for _ in 0..5 {
        press(&mut app, KeyCode::Down); // from the spacecraft down to the elevation limit
    }
    press(&mut app, KeyCode::Char('L'));
    press(&mut app, KeyCode::Char('h'));
    let e = app.explore.as_mut().unwrap();
    let (_, second) = e.request.take().expect("the limit changed");
    assert!((second.plan.unwrap().min_elevation - 14.0 * DEG).abs() < 1e-12 && e.plan.elevation == 14);
    // the array: x takes the selected station out, the selection goes to the next one, x on that one too, and
    // x on a station of the rest takes it in
    for _ in 0..7 {
        press(&mut app, KeyCode::Down);
    }
    let e = app.explore.as_ref().unwrap();
    let (first, second) = (e.plan.picked[0], e.plan.picked[1]);
    assert_eq!(plan::rows(e).iter().position(|r| *r == e.plan.row), Some(12), "the first station of the array");
    press(&mut app, KeyCode::Char('x'));
    press(&mut app, KeyCode::Char('x'));
    let e = app.explore.as_ref().unwrap();
    assert!(e.plan.picked.len() == 4 && !e.plan.picked.contains(&first) && !e.plan.picked.contains(&second));
    for _ in 0..4 {
        press(&mut app, KeyCode::Down);
    }
    press(&mut app, KeyCode::Char('x'));
    press(&mut app, KeyCode::Char('x'));
    assert_eq!(app.explore.as_ref().unwrap().plan.picked.len(), 6, "two stations of the rest joined, one by one");

    // the plan that is held answers the request before these changes: nothing of it is written
    let dir = std::env::temp_dir().join(format!("crema-plan-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    app.explore.as_mut().unwrap().plan.dir = dir.clone();
    press(&mut app, KeyCode::Char('e'));
    let e = app.explore.as_ref().unwrap();
    assert!(matches!(&e.plan.wrote, Some(Err(why)) if why.starts_with("nothing written")), "{:?}", e.plan.wrote);
    assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 0, "a file of the plan for another request");
    // the VEX file of the plan for the request on screen, and the experiment it opens
    let plan = mock_plan_for(&plan::request(e).unwrap());
    app.apply(Msg::Explore(Reply::Plan(Ok(Box::new(Outcome::new(plan))))));
    press(&mut app, KeyCode::Char('o'));
    let opts = app.depart().expect("the planned experiment to open");
    let exp = Experiment::parse(&std::fs::read_to_string(&opts.vex).unwrap()).unwrap();
    assert!(exp.scans.len() > 20 && opts.vex.starts_with(&dir) && opts.near_field == ["SC41*=-41"], "{opts:?}");
    assert!(app.explore.is_none() && app.loading && app.boot.is_some());
    // the worker of explore mode may still answer; then back to the plan as it was
    app.apply(Msg::Explore(Reply::Status("still there".into())));
    app.apply(Msg::Failed { error: "no data store in this test".into(), hint: None });
    press(&mut app, KeyCode::Char('x'));
    let e = app.explore.as_ref().expect("explore mode again");
    assert!(!app.quit && !app.loading && e.tab == Tab::Plan && e.status == "still there");
    assert!(matches!(&e.plan.wrote, Some(Ok(path)) if *path == opts.vex));
    let _ = std::fs::remove_dir_all(&dir);
}

/// Mars Express on 2013-12-28/29 (the range of GR035) from six stations: the plan the worker makes on the real
/// data store, and that plan through the real-data path onto every experiment screen. The store is used without
/// the planner station catalogue and without the Horizons index, which a store may or may not have, so that the
/// frame is the same on every store that has the kernels of GR035.
#[cfg(unix)]
#[test]
fn mars_express_plan_and_its_experiment() {
    let Some(dir) = std::env::var_os("DOPPIO_DATA") else {
        eprintln!("SKIP: DOPPIO_DATA is not set, no plan is made");
        return;
    };
    let (dir, store) = (std::fs::canonicalize(dir).unwrap(), std::env::temp_dir().join("crema-plan-store"));
    let _ = std::fs::remove_dir_all(&store);
    std::fs::create_dir_all(store.join("catalogs")).unwrap();
    let link = |from: &Path, name: &str, skip: &str| {
        for entry in std::fs::read_dir(from).unwrap().flatten() {
            let file = entry.file_name().to_string_lossy().into_owned();
            if file != "catalogs" && !file.starts_with(skip) {
                std::os::unix::fs::symlink(entry.path(), store.join(name).join(&file)).unwrap();
            }
        }
    };
    link(&dir, "", "horizons");
    link(&dir.join("catalogs"), "catalogs", "planobs");
    // (and without the record of when upstream was last asked about the orbit, which is another on every store)
    let mex = "esa/MARS-EXPRESS";
    std::fs::remove_file(store.join("esa")).unwrap();
    std::fs::create_dir_all(store.join(mex)).unwrap();
    link(&dir.join(mex), mex, "orbits.json");

    let mut explore = Explore::new(parse_clock("2013-12-28T18:00:00").unwrap());
    let names = ["HARTRAO", "ONSALA60", "URUMQI", "HOBART12", "YEBES40M", "TIANMA65"];
    explore.plan.picked = names.iter().map(|n| explore.site_named(n).unwrap()).collect();
    explore.plan.picked.sort_unstable();
    explore.plan.dir = store.clone();
    let mut app = App::explore(explore);
    app.still("plan", 0.0).unwrap();
    app.explore.as_mut().unwrap().view = [1; TABS];
    let mut worker = Worker::new(Some(store.clone()), true, false);
    app.apply(Msg::Explore(worker.library()));
    worker.settle(&mut app);
    let e = app.explore.as_ref().unwrap();
    let Some(Ok(outcome)) = &e.plan.outcome else {
        let why = e.plan.outcome.as_ref().and_then(|o| o.as_ref().err());
        panic!("a plan for Mars Express (is the store filled? `doppio data fetch`): {why:?}");
    };
    let plan = &outcome.plan;
    assert_eq!((plan.orbit_source.as_str(), plan.stations.len(), plan.windows.len()), ("esa:MEX", 6, 2));
    assert!(plan.calibrators.iter().any(|c| c.name == "J1232-0224"), "the calibrator of GR035 is a candidate");
    insta::assert_snapshot!("explore_plan_mex_160x48", export::text(&export::frame(&app, 160, 48)));

    // o: the VEX file, then the experiment through `Pipeline::load` as the event loop runs it
    press(&mut app, KeyCode::Char('o'));
    let opts = app.depart().expect("the planned experiment to open");
    let opts = Options { step: 120.0, data_dir: Some(store.clone()), offline: true, ..opts };
    let (_, scene) = Pipeline::load(&opts, &|_| {}).expect("the planned experiment as a scene");
    app.apply(Msg::Loaded(Box::new(scene), true));
    assert!(app.scene.scans.len() > 300 && app.scene.n_rx() == 6 && app.scene.uplink.is_empty());
    assert!(app.scene.scans.iter().filter(|s| s.near_field).count() > 150, "the target scans are near field");
    for screen in Screen::ALL {
        app.still(screen.slug(), 0.5).unwrap();
        let frame = export::text(&export::frame(&app, 160, 48));
        assert!(frame.contains(" PLANNED ") && frame.contains("MEX13362"), "{}:\n{frame}", screen.slug());
    }
    let _ = std::fs::remove_dir_all(&store);
}
