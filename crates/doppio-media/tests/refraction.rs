//! Refraction against pyerfa (`erfa.refco`) and an exact solution of the refraction equation
//! (`tools/oracle/media_refraction.py`, fixture `refraction.json`).

mod common;

use common::{close, close_rel, fixture, num};
use doppio_media::refraction::{bending, refraction_constants};
use doppio_media::vmf_site::Meteo;

#[test]
fn constants_match_erfa_and_bending_matches_exact_root() {
    let f = fixture("refraction");
    let cases = f["cases"].as_array().unwrap();
    assert_eq!(cases.len(), 12);
    let mut worst: f64 = 0.0;
    for c in cases {
        let meteo = Meteo {
            pressure: num(c, "p_hPa") * 100.0,
            temperature: num(c, "T_C") + 273.15,
            wvp: num(c, "wvp_hPa") * 100.0,
        };
        let (a, b) = refraction_constants(&meteo);
        // same closed form as ERFA in f64; the hPa/Pa and K/deg C conversions cost a few ulp
        close_rel(a, num(c, "refa"), 1e-13, "refraction constant A");
        close_rel(b, num(c, "refb"), 1e-12, "refraction constant B");
        for (el, want) in c["el_deg"].as_array().unwrap().iter().zip(c["bending"].as_array().unwrap()) {
            let (el, want) = (el.as_f64().unwrap().to_radians(), want.as_f64().unwrap());
            // Newton iteration vs a bracketing root finder on dZ = A tan Z + B tan^3 Z: both converge
            // to round-off (1e-13 rad = 2e-8 arcsec)
            let got = bending(el, &meteo);
            close(got, want, 1e-13, "bending");
            worst = worst.max((got - want).abs());
        }
    }
    eprintln!("bending vs exact root of the refraction equation: worst {worst:.1e} rad");
}

#[test]
fn bending_is_sane() {
    let f = fixture("refraction");
    // standard atmosphere, 50 % humidity
    let c = &f["cases"][0];
    let meteo = Meteo {
        pressure: num(c, "p_hPa") * 100.0,
        temperature: num(c, "T_C") + 273.15,
        wvp: num(c, "wvp_hPa") * 100.0,
    };
    // an unrelated bending model (legacy `sbend`) agrees at the percent level from 10 to 45 deg; at
    // 5 deg the two-term tangent model is 6 % low, which is its documented limit
    for row in f["sbend"].as_array().unwrap() {
        let (el_deg, want) = (row[0].as_f64().unwrap(), row[1].as_f64().unwrap());
        let tol = if el_deg < 10.0 { 0.08 } else { 0.03 };
        close_rel(bending(el_deg.to_radians(), &meteo), want, tol, "bending vs sbend");
    }
    // zero at the zenith, ~1 arcmin at 45 deg, monotonic, finite at and below the horizon (clipped)
    close(bending(std::f64::consts::FRAC_PI_2, &meteo), 0.0, 1e-18, "zenith");
    let b45 = bending(45f64.to_radians(), &meteo);
    assert!((2.9e-4..3.3e-4).contains(&b45));
    assert!(bending(0.3, &meteo) > bending(0.5, &meteo));
    assert!(bending(0.0, &meteo).is_finite() && bending(-0.1, &meteo).is_finite());
    // a wetter atmosphere bends radio waves more
    let humid = Meteo { wvp: meteo.wvp * 2.0, ..meteo };
    assert!(bending(0.5, &humid) > bending(0.5, &meteo));
}
