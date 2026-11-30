//! Solar plasma: the closed-form electron column against numerical quadrature (mpmath) along rays
//! between real DE440 positions (`tools/oracle/media_plasma.py`, fixture `plasma.json`).

mod common;

use common::{close_rel, fixture, num};
use doppio_core::{State, Vec3};
use doppio_media::plasma::{ElectronDensity, R_SUN, solar_plasma, solar_plasma_far, solar_plasma_rate};
use doppio_media::{Observable, TECU, dispersive_delay};
use serde_json::Value;

fn vec3(v: &Value) -> Vec3 {
    let a: Vec<f64> = v.as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect();
    Vec3::new(a[0], a[1], a[2])
}

#[test]
fn closed_form_matches_quadrature() {
    // The oracle integrates numerically to 30 digits; the closed form is limited by f64 round-off in
    // the geometry (positions ~1e11 m known to 1e-5 m, impact parameters down to 2.5e9 m): 1e-11
    // relative is the right bound, and 1e-12 for the plain geometry (SEP, impact parameter).
    let f = fixture("plasma");
    let cases = f["cases"].as_array().unwrap();
    assert_eq!(cases.len(), 11);
    let r2 = ElectronDensity::inverse_square(5e6);
    let leblanc = ElectronDensity::LEBLANC_1998;
    let mut worst: f64 = 0.0;
    eprintln!("Earth-to-planet solar plasma (Leblanc 1998), X-band group delay:");
    for c in cases {
        let (o, s, sun) = (vec3(&c["observer"]), vec3(&c["source"]), vec3(&c["sun"]));
        let a = solar_plasma(&r2, o, s, sun).unwrap();
        let b = solar_plasma(&leblanc, o, s, sun).unwrap();
        close_rel(a.sep, num(c, "sep"), 1e-12, "SEP angle");
        close_rel(a.impact, num(c, "impact"), 1e-12, "impact parameter");
        assert_eq!((a.sep, a.impact), (b.sep, b.impact));
        close_rel(a.tec, num(c, "tec_inverse_square"), 1e-11, "inverse-square column");
        close_rel(b.tec, num(c, "tec_leblanc"), 1e-11, "Leblanc column");
        let dir = vec3(&c["direction"]);
        let fa = solar_plasma_far(&r2, o, dir, sun).unwrap();
        let fb = solar_plasma_far(&leblanc, o, dir, sun).unwrap();
        close_rel(fa.tec, num(c, "tec_far_inverse_square"), 1e-11, "far-field inverse-square column");
        close_rel(fb.tec, num(c, "tec_far_leblanc"), 1e-11, "far-field Leblanc column");
        close_rel(fa.sep, a.sep, 1e-12, "far-field SEP");
        for (got, key) in [(a.tec, "tec_inverse_square"), (b.tec, "tec_leblanc"), (fb.tec, "tec_far_leblanc")] {
            worst = worst.max((got / num(c, key) - 1.0).abs());
        }
        eprintln!(
            "  {:44} SEP {:6.2} deg  p {:6.1} Rs  {:8.1} TECU = {:7.2} ns",
            c["label"].as_str().unwrap(),
            b.sep.to_degrees(),
            b.impact / R_SUN,
            b.tec / TECU,
            dispersive_delay(b.tec, 8.4e9, Observable::Group) * 1e9
        );
    }
    eprintln!("closed form vs mpmath quadrature: worst relative difference {worst:.1e}");
}

#[test]
fn rate_matches_differenced_quadrature() {
    // Oracle: central difference over +-86.4 s of the numerical integral along the true DE440
    // trajectories. Here: +-1 s with linear motion. The curvature of the orbits over 86 s enters the
    // oracle's difference at second order (~1e-7 relative); the oracle's own subtraction of two
    // 30-digit integrals converted to f64 limits it to ~1e-16 * TEC / 172.8 s. 1e-5 relative + that.
    let f = fixture("plasma");
    eprintln!("mean solar-plasma Doppler (Leblanc 1998), one way at 8.4 GHz:");
    for c in f["cases"].as_array().unwrap() {
        let st = |p: &str, v: &str| State { pos: vec3(&c[p]), vel: vec3(&c[v]) };
        let (o, s, sun) = (st("observer", "observer_vel"), st("source", "source_vel"), st("sun", "sun_vel"));
        let (path, rate) = solar_plasma_rate(&ElectronDensity::LEBLANC_1998, o, s, sun).unwrap();
        let want = num(c, "tec_rate_leblanc");
        assert!((rate - want).abs() <= 1e-5 * want.abs() + 1e-15 * path.tec, "{}: {rate:e} vs {want:e}", c["label"]);
        // carrier Doppler shift: -f d(tau_phase)/dt
        let doppler = -8.4e9 * dispersive_delay(rate, 8.4e9, Observable::Phase);
        eprintln!(
            "  {:44} SEP {:6.2} deg  {:9.2e} TECU/s = {:8.4} mHz",
            c["label"].as_str().unwrap(),
            path.sep.to_degrees(),
            rate / TECU,
            doppler * 1e3
        );
    }
}

#[test]
fn sizes_and_signs() {
    let f = fixture("plasma");
    let cases = f["cases"].as_array().unwrap();
    let column = |label: &str, model: &ElectronDensity| {
        let c = cases.iter().find(|c| c["label"].as_str().unwrap().starts_with(label)).unwrap();
        solar_plasma(model, vec3(&c["observer"]), vec3(&c["source"]), vec3(&c["sun"])).unwrap()
    };
    let r2 = ElectronDensity::inverse_square(5e6);
    // Mars at opposition: ~29 TECU for 5 cm^-3 at 1 AU; near conjunction (SEP 1 deg) 500 times more
    let opp = column("Mars at opposition", &r2);
    let conj = column("Mars near conjunction", &r2);
    assert!((25.0..35.0).contains(&(opp.tec / TECU)) && opp.sep.to_degrees() > 170.0);
    assert!(conj.tec / opp.tec > 300.0 && conj.sep.to_degrees() < 1.0 && conj.impact < 4.0 * R_SUN);
    // inside ~10 solar radii the r^-4 and r^-6 terms matter: Leblanc / inverse-square grows from the
    // ratio of the 1 AU densities (7.2 / 5 = 1.43) to ~3
    let ratio = |label: &str| column(label, &ElectronDensity::LEBLANC_1998).tec / column(label, &r2).tec;
    close_rel(ratio("Mars at opposition"), 1.43, 0.01, "Leblanc / r^-2 far from the Sun");
    assert!(ratio("Mars near conjunction") > 2.5);
    // group delay positive, phase delay negative, both ~ 1/f^2
    let g = dispersive_delay(conj.tec, 8.4e9, Observable::Group);
    assert!(g > 2e-7 && g < 3e-7, "{g}"); // ~265 ns at 8.4 GHz for 13900 TECU
    assert_eq!(dispersive_delay(conj.tec, 8.4e9, Observable::Phase), -g);
    close_rel(dispersive_delay(conj.tec, 7.2e9, Observable::Group) / g, (8.4f64 / 7.2).powi(2), 1e-14, "1/f^2");
}
