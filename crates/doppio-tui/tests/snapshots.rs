//! Snapshot tests: every screen of the deterministic demo scene at 80x24, 120x40 and 200x60, rendered headlessly at
//! a fixed scene time with the animation clock frozen. Review changes with `cargo insta review` or accept with
//! `INSTA_UPDATE=always cargo test`. (The real pipeline is tested in `tests/real.rs`.)

use doppio_tui::app::{App, Msg, Screen};
use doppio_tui::export;
use doppio_tui::scene::Scene;

const SIZES: [(u16, u16); 3] = [(80, 24), (120, 40), (200, 60)];

/// Snapshots `screen` (a slug, or `boot`) at fraction `t` of the window after `setup` adjusted the app.
fn snap(label: &str, screen: &str, t: f64, setup: impl Fn(&mut App)) {
    let mut app = App::new(Scene::demo());
    app.still(screen, t).unwrap();
    setup(&mut app);
    app.refresh();
    for (w, h) in SIZES {
        insta::assert_snapshot!(format!("{label}_{w}x{h}"), export::text(&export::frame(&app, w, h)));
    }
}

fn zoom(z: usize) -> impl Fn(&mut App) {
    move |app| app.zoom[app.screen.index()] = z
}

fn mode(m: usize) -> impl Fn(&mut App) {
    move |app| app.mode[app.screen.index()] = m
}

#[test]
fn boot() {
    snap("boot", "boot", 0.45, |_| {});
    // while a scene is being built the loader's lines are shown; a failure says what to do
    snap("boot_loading", "boot", 1.0, |app| {
        app.loading = true;
        app.apply(Msg::Progress("GR035.vix: GR035 · 579 scans · 29 stations".into()));
        app.apply(Msg::Progress("29 stations × 746 epochs: near-field and plane-wave delays".into()));
        app.apply(Msg::Progress("   7/29 KUNMING".into()));
        app.apply(Msg::Progress("   8/29 KVNUS".into()));
    });
    snap("boot_failed", "boot", 1.0, |app| {
        app.loading = true;
        app.apply(Msg::Progress("GR035.vix: GR035 · 579 scans · 29 stations".into()));
        app.apply(Msg::Failed {
            error: "missing planetary ephemeris: kernels/de440s.bsp is not available in the data store".into(),
            hint: Some("run `doppio data fetch GR035.vix --spacecraft mex` once with the network".into()),
        });
    });
}

#[test]
fn mission() {
    snap("mission", "mission", 0.5, |_| {});
}

#[test]
fn orrery() {
    snap("orrery", "orrery", 0.5, |_| {});
    snap("orrery_mars", "orrery", 0.56, zoom(1));
    snap("orrery_moon", "orrery", 0.5, zoom(2));
}

#[test]
fn globe() {
    snap("globe", "globe", 0.5, |_| {});
}

#[test]
fn wavefront() {
    snap("wavefront", "wavefront", 0.5, |_| {});
}

#[test]
fn observables() {
    snap("observables", "observables", 0.5, |_| {});
    snap("observables_terms", "observables", 0.5, mode(1));
    snap("observables_residual", "observables", 0.5, |app| {
        app.mode[app.screen.index()] = 2;
        app.toggle(0);
    });
}

#[test]
fn uv() {
    snap("uv", "uv", 0.5, |_| {});
}

#[test]
fn museum() {
    snap("museum", "museum", 0.5, |_| {});
    // two defects switched on: the overlay is their sum (the demo has no pipeline to recompute with)
    snap("museum_toggled", "museum", 0.5, |app| {
        app.toggle(0);
        app.toggle(5);
        app.defect = 5;
    });
    // the station matrix, of the Doppler change
    snap("museum_matrix", "museum", 0.5, |app| {
        app.zoom[app.screen.index()] = 1;
        app.mode[app.screen.index()] = 1;
    });
}

#[test]
fn papers() {
    snap("papers", "papers", 0.5, |_| {});
    snap("papers_em081c", "papers", 0.5, zoom(2));
}

#[test]
fn data() {
    snap("data", "data", 0.5, |_| {});
}

#[test]
fn help_overlay() {
    snap("help", "mission", 0.5, |app| app.help = true);
}

/// No size, time, zoom, mode or focus state may panic; tiny terminals get a message instead of a layout.
#[test]
fn never_panics() {
    let mut app = App::new(Scene::demo());
    let sizes =
        [(1, 1), (2, 5), (20, 3), (39, 9), (40, 10), (41, 11), (53, 13), (64, 17), (80, 24), (97, 31), (300, 90)];
    for screen in Screen::ALL {
        for t in [0.0, 0.37, 1.0] {
            app.still(screen.slug(), t).unwrap();
            for focus in [false, true] {
                for z in 0..screen.zooms() {
                    for m in 0..screen.modes() {
                        app.focus = focus;
                        app.zoom[screen.index()] = z;
                        app.mode[screen.index()] = m;
                        app.waterfall = (z + m) % 5;
                        app.refresh();
                        for (w, h) in sizes {
                            let buf = export::frame(&app, w, h);
                            assert_eq!(buf.content.len(), w as usize * h as usize);
                        }
                    }
                }
            }
        }
    }
    // Degenerate selections and exports, with a defect on and with a scene on its way.
    app.sel = app.reference;
    app.toggle(1);
    for screen in Screen::ALL {
        app.still(screen.slug(), 0.5).unwrap();
        let buf = export::frame(&app, 100, 30);
        assert!(export::svg(&buf).len() > 1000 && export::ansi(&buf).lines().count() == 30);
    }
    assert!(export::text(&export::frame(&app, 30, 8)).contains("crema needs"));
    let mut loading = App::loading();
    loading.apply(Msg::Progress("reading".into()));
    for (w, h) in sizes {
        assert_eq!(export::frame(&loading, w, h).content.len(), w as usize * h as usize);
    }
    loading.boot = None; // even the placeholder scene can be drawn
    for screen in Screen::ALL {
        loading.screen = screen;
        assert_eq!(export::frame(&loading, 120, 40).content.len(), 4800);
    }
    assert!(app.still("nonsense", 0.5).is_err());
}
