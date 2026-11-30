//! What the screens show must agree with the scene they were given, and the scene with itself.

use doppio_tui::app::{App, Screen};
use doppio_tui::export;
use doppio_tui::math::{C, sample};
use doppio_tui::scene::Scene;
use doppio_tui::screens::wavefront;

#[test]
fn light_time_readout_is_range_over_c() {
    let mut app = App::new(Scene::demo());
    let tg = &app.scene.target;
    for (lt, range) in tg.light_time.iter().zip(&tg.range) {
        assert!((lt - range / C).abs() < 1e-6, "light time {lt} s against range / c = {} s", range / C);
    }
    // The mission screen quotes the light time that belongs to the range it quotes.
    app.still("mission", 0.5).unwrap();
    let range = sample(&app.scene.target.range, app.idx());
    let lt = range / C;
    let text = export::text(&export::frame(&app, 120, 40));
    assert!(text.contains(&format!("{:.2} Gm", range / 1e9)), "range readout");
    assert!(text.contains(&format!("{} min {:04.1} s", (lt / 60.0) as u32, lt % 60.0)), "light-time readout");
}

/// The wavefront reaches the station that is drawn higher (nearer the source) first, so the delay `t_b - t_a` of
/// every baseline has the sign opposite to the height difference in the picture.
#[test]
fn wavefront_arrival_order_matches_delay_signs() {
    let s = Scene::demo();
    let mut checked = 0;
    for i in (0..s.time.n).step_by(37) {
        for b in &s.baselines {
            let (ha, hb) = (wavefront::site(&s, i as f64, b.a).1, wavefront::site(&s, i as f64, b.b).1);
            // 0.02 Earth radii is 0.4 ms of delay: well clear of the ellipsoid and station heights.
            if (hb - ha).abs() > 0.02 {
                assert!(b.terms.geometric[i] * (hb - ha) < 0.0, "baseline {}-{} at sample {i}", b.a, b.b);
                assert!(b.delay[i] * (hb - ha) < 0.0);
                checked += 1;
            }
        }
    }
    assert!(checked > 5000);
}

/// Nothing may panic at absurd sizes: smaller than any layout, and far larger than any terminal.
#[test]
fn extreme_sizes_render() {
    let mut app = App::new(Scene::demo());
    for (w, h) in [(1, 1), (20, 8), (500, 200)] {
        for name in Screen::ALL.map(Screen::slug).into_iter().chain(["boot"]) {
            app.still(name, 0.6).unwrap();
            for (focus, help) in [(false, false), (true, false), (false, true)] {
                (app.focus, app.help) = (focus, help);
                let buf = export::frame(&app, w, h);
                assert_eq!(buf.content.len(), w as usize * h as usize);
                assert_eq!(export::ansi(&buf).lines().count(), h as usize);
            }
        }
    }
}
