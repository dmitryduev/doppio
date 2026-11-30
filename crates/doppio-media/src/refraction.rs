//! Atmospheric bending of the elevation at radio wavelengths, for pointing and for the apparent
//! direction needed by axis-offset geometry. Delay models take the *vacuum* elevation and must not
//! be fed the refracted one.
//!
//! Model: `dZ = A tan Z + B tan^3 Z` in the observed zenith distance `Z`, with the constants from
//! surface pressure, temperature and water-vapour pressure. Adequate above ~10 deg elevation
//! (about 1 arcsec there, a few percent of the bending at 5 deg); the elevation is clipped at
//! 2.9 deg below which the two-term model is meaningless.
//!
//! Attribution: [`refraction_constants`] and [`bending`] are adapted from the ERFA routines
//! `eraRefco` and `eraAtioq` (Copyright (C) 2013, NumFOCUS Foundation, BSD-3-Clause, see
//! `LICENSE-ERFA.txt` in this crate; ERFA is derived from the SOFA software). They differ from the
//! originals in name, language, in handling the radio case only, in taking the water-vapour pressure
//! instead of the relative humidity and in iterating the refraction equation to convergence. They are
//! not ERFA or SOFA software. See also `REFERENCES.md` at the root of the repository.

// ponytail: two-term tangent model, radio only; upgrade = a ray-traced or Berman-Rockwell-type
// bending (legacy `sbend`) if pointing or axis-offset work below ~10 deg needs arcsecond accuracy

use crate::vmf_site::Meteo;

/// Refraction constants `(A, B)` [rad] of `dZ = A tan Z + B tan^3 Z` for radio wavelengths
/// (> 100 um) from the surface meteorology at the antenna.
pub fn refraction_constants(meteo: &Meteo) -> (f64, f64) {
    let p = meteo.pressure.max(0.0) / 100.0; // hPa
    let pw = meteo.wvp.max(0.0) / 100.0;
    let tk = meteo.temperature;
    let gamma = (77.6890e-6 * p - (6.3938e-6 - 0.375_463 / tk) * pw) / tk;
    let beta = 4.4474e-6 * tk * (1.0 - 0.0074 * pw);
    (gamma * (1.0 - beta), -gamma * (beta - gamma / 2.0))
}

/// Bending [rad] at vacuum elevation `el` [rad]: the apparent (refracted) elevation is
/// `el + bending`. Solves `Z_vacuum = Z + A tan Z + B tan^3 Z` for the observed zenith distance `Z`
/// by Newton iteration from the unrefracted direction (ERFA stops after the first step, which is
/// 0.07 arcsec short at 10 deg). Elevations below 2.87 deg are treated as 2.87 deg.
pub fn bending(el: f64, meteo: &Meteo) -> f64 {
    let (a, b) = refraction_constants(meteo);
    let zenith_distance = std::f64::consts::FRAC_PI_2 - el.max(0.05_f64.asin());
    let mut d = 0.0;
    for _ in 0..3 {
        let t = (zenith_distance - d).tan();
        d -= (d - a * t - b * t * t * t) / (1.0 + (a + 3.0 * b * t * t) * (1.0 + t * t));
    }
    d
}
