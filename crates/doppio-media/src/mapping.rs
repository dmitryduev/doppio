//! Tropospheric mapping functions: VMF3 (default) and VMF1 (legacy), and the Chen & Herring
//! gradient mapping function.
//!
//! All take the *vacuum* (unrefracted) elevation `el` [rad] above the plane normal to the ellipsoid
//! normal, the ellipsoidal latitude `lat` and east longitude `lon` [rad], the ellipsoidal height
//! [m] and a single-f64 MJD (UTC; the seasonal terms do not care about the time scale).
//!
//! Attribution: `mf_vmf1` and `mf_vmf1_ht` are adapted from `VMF1.F` and `VMF1_HT.F` of the
//! IERS Conventions (2010) software collection (Copyright (C) 2008 IERS Conventions Center; see
//! `LICENSE-IERS-CONVENTIONS` at the root of the repository). They differ from the originals in
//! name, language, in taking the
//! elevation instead of the zenith distance and in sharing one continued-fraction kernel that also
//! returns partial derivatives. They are not IERS software and are not endorsed by the IERS
//! Conventions Center. VMF1 itself is the model of Boehm, Werl & Schuh (2006, J. Geophys. Res. 111,
//! doi:10.1029/2005JB003629).
//! `mf_vmf3` and `mf_vmf3_ht` are ports of `vmf3.f90` / `vmf3_ht.f90` by D. Landskron (TU Wien, 2018;
//! Landskron & Boehm 2018, J. Geod. 92, 349), including the coefficient tables. TU Wien states no
//! licence for these files; what its data server says about use is recorded in `REFERENCES.md` at the
//! root of the repository.

use std::f64::consts::{PI, TAU};

use doppio_core::time::{mjd_from_ymd, ymd_from_mjd};

use crate::sph::Harmonics;
use crate::tables::vmf3 as t3;

/// Chen & Herring (1997) gradient mapping constant for the hydrostatic gradient.
pub const GRADIENT_C_HYDROSTATIC: f64 = 0.0031;
/// Chen & Herring (1997) gradient mapping constant for the wet gradient.
pub const GRADIENT_C_WET: f64 = 0.0007;

/// A mapping factor with its partial derivatives with respect to elevation [1/rad] and to the
/// `a` coefficient.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Mf {
    pub value: f64,
    pub d_el: f64,
    pub d_a: f64,
}

/// Three-term continued fraction in `sin(el)` normalised to 1 at the zenith (Marini 1972, Herring 1992).
pub(crate) fn marini(a: f64, b: f64, c: f64, el: f64) -> Mf {
    let (s, cos_el) = el.sin_cos();
    let e = s + c;
    let f = s + b / e;
    let d = s + a / f;
    let top_da = 1.0 / (1.0 + b / (1.0 + c));
    let top = 1.0 + a * top_da;
    let df_ds = 1.0 - b / (e * e);
    let dd_ds = 1.0 - a / (f * f) * df_ds;
    Mf { value: top / d, d_el: -top / (d * d) * dd_ds * cos_el, d_a: top_da / d - top / (d * d * f) }
}

/// Niell (1996) height correction of a hydrostatic mapping function that refers to zero height:
/// (correction, d/d el) for the ellipsoidal `height` [m].
pub(crate) fn niell_height(height: f64, el: f64) -> (f64, f64) {
    let (s, c) = el.sin_cos();
    let m = marini(2.53e-5, 5.49e-3, 1.14e-3, el);
    let km = height / 1000.0;
    ((1.0 / s - m.value) * km, (-c / (s * s) - m.d_el) * km)
}

/// Day of year (1.0 = January 1, 0h) including the fraction of day, as used by VMF3 and GPT3.
pub(crate) fn day_of_year(mjd: f64) -> f64 {
    let day = mjd.floor();
    let (year, _, _) = ymd_from_mjd(day as i32);
    (day as i32 - mjd_from_ymd(year, 1, 1) + 1) as f64 + (mjd - day)
}

/// (bh, ch, bw, cw) of VMF1: constant b, hemisphere- and season-dependent hydrostatic c.
pub(crate) fn vmf1_bc(mjd: f64, lat: f64) -> [f64; 4] {
    // days since 1980 January 28 (the Niell reference day), deliberately not reduced modulo a year
    let doy = mjd - 44239.0 + 1.0 - 28.0;
    let (phase, c11, c10) = if lat < 0.0 { (PI, 0.007, 0.002) } else { (0.0, 0.005, 0.001) };
    let ch = 0.062 + (((doy / 365.25 * TAU + phase).cos() + 1.0) * c11 / 2.0 + c10) * (1.0 - lat.cos());
    [0.0029, ch, 0.00146, 0.04391]
}

/// (bh, ch, bw, cw) of VMF3: degree-12 spherical harmonics with annual and semi-annual terms.
pub(crate) fn vmf3_bc(mjd: f64, lat: f64, lon: f64) -> [f64; 4] {
    let h = Harmonics::<13>::new(lat, lon);
    let tables = [
        (&t3::ANM_BH, &t3::BNM_BH),
        (&t3::ANM_CH, &t3::BNM_CH),
        (&t3::ANM_BW, &t3::BNM_BW),
        (&t3::ANM_CW, &t3::BNM_CW),
    ];
    // amplitudes [A0, A1, B1, A2, B2] of each of the four coefficients
    let mut amp = [[0.0; 5]; 4];
    for (i, (v, w)) in h.terms().enumerate() {
        for (amp, (a, b)) in amp.iter_mut().zip(tables) {
            for k in 0..5 {
                amp[k] += a[i][k] * v + b[i][k] * w;
            }
        }
    }
    let (s1, c1) = (day_of_year(mjd) / 365.25 * TAU).sin_cos();
    let (s2, c2) = (day_of_year(mjd) / 365.25 * 2.0 * TAU).sin_cos();
    amp.map(|a| a[0] + a[1] * c1 + a[2] * s1 + a[3] * c2 + a[4] * s2)
}

/// Vienna Mapping Function 1 for site-wise coefficients `ah`, `aw` (no height correction):
/// (hydrostatic, wet) mapping factors.
pub fn mf_vmf1(ah: f64, aw: f64, mjd: f64, lat: f64, el: f64) -> (f64, f64) {
    let [bh, ch, bw, cw] = vmf1_bc(mjd, lat);
    (marini(ah, bh, ch, el).value, marini(aw, bw, cw, el).value)
}

/// VMF1 for gridded coefficients that refer to zero height: adds the Niell height correction for the
/// ellipsoidal `height` [m] to the hydrostatic factor.
pub fn mf_vmf1_ht(ah: f64, aw: f64, mjd: f64, lat: f64, height: f64, el: f64) -> (f64, f64) {
    let (h, w) = mf_vmf1(ah, aw, mjd, lat, el);
    (h + niell_height(height, el).0, w)
}

/// Vienna Mapping Function 3 for site-wise coefficients `ah`, `aw` (no height correction):
/// (hydrostatic, wet) mapping factors.
pub fn mf_vmf3(ah: f64, aw: f64, mjd: f64, lat: f64, lon: f64, el: f64) -> (f64, f64) {
    let [bh, ch, bw, cw] = vmf3_bc(mjd, lat, lon);
    (marini(ah, bh, ch, el).value, marini(aw, bw, cw, el).value)
}

/// VMF3 for coefficients that refer to zero height (gridded products, GPT3): adds the Niell height
/// correction for the ellipsoidal `height` [m] to the hydrostatic factor.
pub fn mf_vmf3_ht(ah: f64, aw: f64, mjd: f64, lat: f64, lon: f64, height: f64, el: f64) -> (f64, f64) {
    let (h, w) = mf_vmf3(ah, aw, mjd, lat, lon, el);
    (h + niell_height(height, el).0, w)
}

/// Chen & Herring (1997) gradient mapping function `1 / (sin el tan el + c)` and its derivative
/// with respect to elevation [1/rad]. The gradient delay is
/// `mg(el) * (G_north cos az + G_east sin az)`.
pub fn gradient_mf(el: f64, c: f64) -> (f64, f64) {
    let (s, cos_el) = el.sin_cos();
    let mg = 1.0 / (s * s / cos_el + c);
    (mg, -mg * mg * (s + s / (cos_el * cos_el)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn partials_match_finite_differences() {
        // central differences of the same closed form: O(h^2) truncation ~1e-9 relative
        let (a, b, c, el) = (0.00125, 0.0029, 0.0623, 0.2);
        let m = marini(a, b, c, el);
        let h = 1e-6;
        let d_el = (marini(a, b, c, el + h).value - marini(a, b, c, el - h).value) / (2.0 * h);
        let d_a = (marini(a + h * a, b, c, el).value - marini(a - h * a, b, c, el).value) / (2.0 * h * a);
        assert!((m.d_el / d_el - 1.0).abs() < 1e-8, "{} {}", m.d_el, d_el);
        assert!((m.d_a / d_a - 1.0).abs() < 1e-8, "{} {}", m.d_a, d_a);
        let (hc, dhc) = niell_height(1500.0, el);
        let num = (niell_height(1500.0, el + h).0 - niell_height(1500.0, el - h).0) / (2.0 * h);
        assert!(hc > 0.0 && (dhc / num - 1.0).abs() < 1e-7);
        let (mg, dmg) = gradient_mf(el, GRADIENT_C_HYDROSTATIC);
        let num = (gradient_mf(el + h, 0.0031).0 - gradient_mf(el - h, 0.0031).0) / (2.0 * h);
        assert!(mg > 0.0 && (dmg / num - 1.0).abs() < 1e-8);
        // every mapping function is exactly 1 at the zenith
        assert!((marini(a, b, c, PI / 2.0).value - 1.0).abs() < 1e-15);
    }

    #[test]
    fn day_of_year_calendar() {
        assert_eq!(day_of_year(51544.0), 1.0); // 2000-01-01
        assert_eq!(day_of_year(56141.25), 215.25); // 2012-08-02 (leap year)
        assert_eq!(day_of_year(56655.0), 363.0); // 2013-12-29
    }
}
