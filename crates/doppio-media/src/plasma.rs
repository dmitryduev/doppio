//! Solar-wind / coronal plasma: electron column along a straight ray in the BCRS for a spherically
//! symmetric electron density, integrated in closed form.
//!
//! Density model: `N_e(r) = a2 x^-2 + a4 x^-4 + a6 x^-6`, `x = r / R_sun` ([`ElectronDensity`]).
//! With the impact parameter `p` of the line and the angle `theta` of a point on it measured at the
//! Sun from the point of closest approach (`s = p tan theta` along the ray),
//!
//! ```text
//! int (R/r)^2 ds = R^2/p   [ theta ]
//! int (R/r)^4 ds = R^4/p^3 [ theta/2 + sin(2 theta)/4 ]
//! int (R/r)^6 ds = R^6/p^5 [ 3 theta/8 + sin(2 theta)/4 + sin(4 theta)/32 ]
//! ```
//!
//! evaluated between the two ends of the ray (in a form that does not cancel for nearly radial rays,
//! i.e. sources close to the anti-solar point). The delay is `+K TEC / f^2` for group delay and
//! `-K TEC / f^2` for carrier phase / Doppler: use [`crate::dispersive_delay`], once per link leg at
//! that leg's frequency (the same function converts a TEC rate to a delay rate).
//!
//! Scope: a smooth, steady, spherically symmetric mean density. Real solar-wind columns deviate from
//! it by tens of per cent (streamers, CMEs, heliographic latitude, solar cycle) and their
//! fluctuations dominate the Doppler noise near conjunction; ray bending is ignored (negligible at X
//! band outside a few solar radii). Legacy pypride had no plasma model at all.
//!
//! Sizes (one way, Earth to Mars, inverse-square with 5 cm^-3 at 1 AU, from `tests/fixtures/plasma.json`):
//! 29 TECU (0.55 ns of group delay at 8.4 GHz) at opposition, 75 TECU (1.4 ns) at quadrature
//! (2013-12-29, the GR035 fly-by), 390 TECU (7.5 ns) at a Sun-Earth-probe angle of 27 deg, 1500 TECU
//! (29 ns) at 8 deg and 14 000 TECU (265 ns) at 1 deg. Leblanc et al. give 1.43 times more far from
//! the Sun and 2.9 times more at 1 deg.

use std::f64::consts::{FRAC_PI_4, PI};

use doppio_core::constants::AU;
use doppio_core::{Error, Result, State, Vec3};

/// Nominal solar radius [m] (IAU 2015 Resolution B3).
pub const R_SUN: f64 = 6.957e8;

/// Spherically symmetric electron density `N_e(r) = a2 x^-2 + a4 x^-4 + a6 x^-6` [electrons/m^3],
/// `x = r / R_sun`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ElectronDensity {
    pub a2: f64,
    pub a4: f64,
    pub a6: f64,
}

impl ElectronDensity {
    /// Leblanc, Dulk & Bougeret (1998, Solar Phys. 183, 165): `3.3e5 x^-2 + 4.1e6 x^-4 + 8.0e7 x^-6`
    /// cm^-3, derived from type III radio bursts between 1.3 and 215 solar radii near solar minimum
    /// and normalised to 7.2 cm^-3 at 1 AU.
    pub const LEBLANC_1998: ElectronDensity = ElectronDensity { a2: 3.3e11, a4: 4.1e12, a6: 8.0e13 };

    /// Pure inverse-square solar wind with density `n_1au` [electrons/m^3] at 1 AU. Typical mean
    /// values are 5e6..1e7 (5..10 cm^-3); adequate for Sun-Earth-probe angles above ~20 deg.
    pub fn inverse_square(n_1au: f64) -> Self {
        ElectronDensity { a2: n_1au * (AU / R_SUN).powi(2), a4: 0.0, a6: 0.0 }
    }

    /// Density [electrons/m^3] at heliocentric distance `r` [m].
    pub fn density(&self, r: f64) -> f64 {
        let x2 = (R_SUN / r).powi(2);
        x2 * (self.a2 + x2 * (self.a4 + x2 * self.a6))
    }
}

/// Electron column along a ray and the geometry that determines it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlasmaPath {
    /// Electron column [electrons/m^2].
    pub tec: f64,
    /// Sun-observer-source angle [rad] (the "SEP" angle for an Earth station and a probe).
    pub sep: f64,
    /// Impact parameter [m]: distance of the Sun from the straight line through observer and source.
    /// For `sep > 90 deg` the closest point of that line lies behind the observer.
    pub impact: f64,
}

/// `[f4, f6](phi)` with `f4 = (2 phi - sin 2 phi) / 4` and `f6 = (12 phi - 8 sin 2 phi + sin 4 phi) / 32`:
/// the antiderivatives of `(R/r)^4` and `(R/r)^6` along the line in units of `R^n / p^(n-1)`, as functions
/// of the angle `phi` between the ray and the Sun-to-point radius (`tan phi = p / s`).
fn brackets(phi: f64) -> [f64; 2] {
    if phi > 0.25 {
        let (s2, s4) = ((2.0 * phi).sin(), (4.0 * phi).sin());
        return [(2.0 * phi - s2) / 4.0, (12.0 * phi - 8.0 * s2 + s4) / 32.0];
    }
    // Taylor series: the closed forms cancel to O(phi^3) and O(phi^5) for nearly radial rays
    let (mut f4, mut f6) = (0.0, 0.0);
    let mut term = phi; // phi^(2k+1) / (2k+1)!
    for k in 1..12 {
        term *= phi * phi / ((2 * k) as f64 * (2 * k + 1) as f64);
        let sign = if k % 2 == 1 { 1.0 } else { -1.0 };
        let (p2, p4) = (2f64.powi(2 * k + 1), 4f64.powi(2 * k + 1));
        f4 += sign * p2 * term / 4.0;
        f6 -= sign * (p4 - 8.0 * p2) * term / 32.0;
    }
    [f4, f6]
}

/// Column between the along-ray coordinates `s_a < s_b` [m] (measured from the point of closest
/// approach) of a line with impact parameter `p` [m]; `s_b = None` for a source at infinity.
fn column(model: &ElectronDensity, p: f64, s_a: f64, s_b: Option<f64>) -> f64 {
    // an exactly radial ray is the limit p -> 0 of the same expressions (relative change (p/s)^2)
    let p = p.max(1e-3);
    // theta_b - theta_a for the inverse-square term, formed without cancellation
    let dtheta = match s_b {
        Some(s_b) => (p * (s_b - s_a)).atan2(p * p + s_a * s_b),
        None => p.atan2(s_a),
    };
    // the r^-4 and r^-6 brackets, by the side(s) of the closest approach the ray covers
    let fa = brackets(p.atan2(s_a.abs()));
    let fb = s_b.map_or([0.0; 2], |s| brackets(p.atan2(s.abs())));
    let whole = [FRAC_PI_4, 3.0 * PI / 16.0]; // brackets(pi / 2): from closest approach to infinity
    let d: [f64; 2] = std::array::from_fn(|i| match s_b {
        _ if s_a >= 0.0 => fa[i] - fb[i],
        Some(s_b) if s_b <= 0.0 => fb[i] - fa[i],
        _ => 2.0 * whole[i] - fa[i] - fb[i],
    });
    let x = R_SUN / p;
    let x2 = x * x;
    R_SUN * x * (model.a2 * dtheta + model.a4 * x2 * d[0] + model.a6 * x2 * x2 * d[1])
}

// ponytail: straight ray through a steady, spherically symmetric corona; upgrade = heliolatitude- and
// solar-cycle-dependent densities (e.g. Verma et al. 2013) integrated numerically
fn path(model: &ElectronDensity, observer: Vec3, dir: Vec3, length: Option<f64>, sun: Vec3) -> Result<PlasmaPath> {
    let a = observer - sun;
    let s_a = a.dot(dir);
    let impact = (a - dir * s_a).norm();
    // closest approach of the ray itself (not of the infinite line) to the Sun
    let closest = match length {
        _ if s_a >= 0.0 => a.norm(),
        Some(l) if s_a + l < 0.0 => (a + dir * l).norm(),
        _ => impact,
    };
    if closest.is_nan() || closest < R_SUN {
        return Err(Error::out_of_range(
            "solar plasma",
            format!("ray passes {:.3} solar radii from the Sun's centre", closest / R_SUN),
        ));
    }
    Ok(PlasmaPath { tec: column(model, impact, s_a, length.map(|l| s_a + l)), sep: impact.atan2(-s_a), impact })
}

/// Electron column between `observer` and `source` for the Sun at `sun` (all BCRS positions [m] at
/// the epochs the signal passes them; a common origin is all that matters).
/// Fails if the ray passes through the Sun.
pub fn solar_plasma(model: &ElectronDensity, observer: Vec3, source: Vec3, sun: Vec3) -> Result<PlasmaPath> {
    let d = source - observer;
    let length = d.norm();
    if length.is_nan() || length == 0.0 {
        return Err(Error::out_of_range("solar plasma", "observer and source coincide".to_string()));
    }
    path(model, observer, d / length, Some(length), sun)
}

/// Electron column from `observer` to infinity along the unit vector `direction` (a natural radio
/// source): the far-field limit of [`solar_plasma`].
pub fn solar_plasma_far(model: &ElectronDensity, observer: Vec3, direction: Vec3, sun: Vec3) -> Result<PlasmaPath> {
    path(model, observer, direction.unit(), None, sun)
}

/// [`solar_plasma`] and the time derivative of the column [electrons/m^2/s], from BCRS states
/// (position [m], velocity [m/s]): symmetric difference of the closed form with all three bodies
/// moved linearly by +-1 s (truncation < 1e-10 relative; round-off < 1e-21 s/s of X-band delay rate).
pub fn solar_plasma_rate(
    model: &ElectronDensity,
    observer: State,
    source: State,
    sun: State,
) -> Result<(PlasmaPath, f64)> {
    let at = |dt: f64| {
        solar_plasma(model, observer.pos + observer.vel * dt, source.pos + source.vel * dt, sun.pos + sun.vel * dt)
    };
    Ok((at(0.0)?, (at(1.0)?.tec - at(-1.0)?.tec) / 2.0))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::FRAC_PI_2;

    #[test]
    fn closed_form_special_cases() {
        let m = ElectronDensity::inverse_square(5e6);
        assert!((m.density(AU) - 5e6).abs() < 1e-6);
        assert!((ElectronDensity::LEBLANC_1998.density(215.0 * R_SUN) / 1e6 - 7.2).abs() < 0.1);
        // radial ray from 1 AU outwards to 1.5 AU: int n0 (AU/r)^2 dr = n0 AU^2 (1/r1 - 1/r2)
        let sun = Vec3::new(1e9, -2e9, 3e8);
        let e = sun + Vec3::new(AU, 0.0, 0.0);
        let mars = sun + Vec3::new(1.5 * AU, 1.0, 0.0); // 1 m off axis: a degenerate impact parameter
        let p = solar_plasma(&m, e, mars, sun).unwrap();
        let exact = 5e6 * AU * AU * (1.0 / AU - 1.0 / (1.5 * AU));
        assert!((p.tec / exact - 1.0).abs() < 1e-9, "{} {}", p.tec, exact);
        assert!((p.sep - PI).abs() < 1e-9 && p.impact < 2.0);
        // symmetric chord: observer and source at 1 AU, 90 deg apart as seen from the Sun
        let a = sun + Vec3::new(AU, 0.0, 0.0);
        let b = sun + Vec3::new(0.0, AU, 0.0);
        let p = solar_plasma(&m, a, b, sun).unwrap();
        let imp = AU / 2f64.sqrt();
        assert!((p.impact / imp - 1.0).abs() < 1e-14 && (p.sep - PI / 4.0).abs() < 1e-14);
        assert!((p.tec / (5e6 * AU * AU * FRAC_PI_2 / imp) - 1.0).abs() < 1e-14);
        // reciprocity: the column does not depend on the direction of travel
        let q = solar_plasma(&ElectronDensity::LEBLANC_1998, b, a, sun).unwrap();
        let r = solar_plasma(&ElectronDensity::LEBLANC_1998, a, b, sun).unwrap();
        assert!((q.tec / r.tec - 1.0).abs() < 1e-14);
        // far field: the limit of a very distant source in the same direction
        let dir = (b - a).unit();
        let far = solar_plasma_far(&ElectronDensity::LEBLANC_1998, a, dir, sun).unwrap();
        let distant = solar_plasma(&ElectronDensity::LEBLANC_1998, a, a + dir * (1e6 * AU), sun).unwrap();
        assert!((far.tec / distant.tec - 1.0).abs() < 2e-6 && far.tec > r.tec);
        // a ray through the Sun is refused
        assert!(solar_plasma(&m, a, sun - Vec3::new(AU, 0.0, 0.0), sun).is_err());
    }

    #[test]
    fn rate_matches_wider_difference() {
        // Earth-like and Mars-like circular motion near conjunction; compare with a +-100 s difference
        let m = ElectronDensity::LEBLANC_1998;
        let st = |r: f64, ang: f64, v: f64| State {
            pos: Vec3::new(r * ang.cos(), r * ang.sin(), 0.0),
            vel: Vec3::new(-v * ang.sin(), v * ang.cos(), 0.0),
        };
        let (e, mars, sun) = (st(AU, 0.0, 29.8e3), st(1.5 * AU, 2.9, 24.1e3), State::default());
        let (p, rate) = solar_plasma_rate(&m, e, mars, sun).unwrap();
        let at = |dt: f64| solar_plasma(&m, e.pos + e.vel * dt, mars.pos + mars.vel * dt, sun.pos).unwrap().tec;
        let wide = (at(100.0) - at(-100.0)) / 200.0;
        assert!(p.sep.to_degrees() < 15.0 && rate != 0.0);
        assert!((rate / wide - 1.0).abs() < 1e-6, "{rate} {wide}");
    }
}
