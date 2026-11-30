//! Antenna terms: axis offset, thermal deformation (Nothnagel 2009) and gravitational deformation
//! (IVS models). Pure functions of the pointing direction.
//!
//! SIGN CONVENTION (all three): the value is the increment of the signal ARRIVAL TIME at that
//! station [s] - positive when the signal reaches the receiver later than the geometric model for
//! the station reference point predicts. With the workspace convention `tau = t2 - t1`, the
//! baseline delay contribution of a term is therefore `term(station 2) - term(station 1)`.

use doppio_core::constants::{C, DEG};
use doppio_core::interp::{lagrange, window};
use doppio_core::{Epoch, Error, Result, Tt, Vec3};

use crate::geodesy::enu_from_az_el;
use crate::station::{Focus, Mount, Station, Thermal};

/// Unit vector of the fixed axis in the local (East, North, Up) frame; `lat` = geodetic latitude
/// [rad] (only the equatorial mount needs it).
pub fn fixed_axis_enu(mount: Mount, lat: f64) -> Vec3 {
    match mount {
        Mount::AzEl => Vec3::new(0.0, 0.0, 1.0),
        Mount::Equatorial => Vec3::new(0.0, lat.cos(), lat.sin()),
        Mount::XyNorth => Vec3::new(0.0, 1.0, 0.0),
        Mount::XyEast => Vec3::new(1.0, 0.0, 0.0),
        // polar axis of a mount built for latitude 39.06 deg, pointing 0.12 deg west of north
        Mount::Richmond => enu_from_az_el(-0.12 * DEG, 39.06 * DEG),
    }
}

/// `sqrt(1 - (s.f)^2)`: sine of the angle between the source direction (`az`, `el` [rad]) and the
/// fixed axis - the projection factor of the axis offset on the line of sight.
/// AzEl: `cos(el)`; equatorial: `cos(dec)`; X-Y north: `sqrt(1 - cos^2(el) cos^2(az))`;
/// X-Y east: `sqrt(1 - cos^2(el) sin^2(az))`.
pub fn axis_offset_projection(mount: Mount, lat: f64, az: f64, el: f64) -> f64 {
    let sf = enu_from_az_el(az, el).dot(fixed_axis_enu(mount, lat));
    (1.0 - sf * sf).max(0.0).sqrt()
}

/// Axis-offset delay [s] (arrival-time increment at the station, see the module docs):
/// `-(AO/c) sqrt(1 - (s.f)^2)`. For a positive offset the moving axis is displaced towards the
/// source, so the wavefront arrives EARLIER than at the reference point (the invariant point on
/// the fixed axis): the term is negative. `axis_offset` [m], `lat` geodetic latitude [rad],
/// `az`/`el` [rad].
///
/// Pass the aberrated, UNREFRACTED (vacuum) direction. The antenna points at the refracted
/// direction and the offset path lies in air of index n, but `n cos(el_apparent) = cos(el_vacuum)`
/// (Snell, plane-parallel air), so bending and refractive index cancel exactly. Calc 10/11 store
/// `-AO cos(el_vacuum)/c` to 1 ppm (docs/verification/calc_end_to_end.md). Passing the refracted
/// elevation instead loses `n - 1 = 3e-4` of the term (2 mm for the 6.7 m HartRAO offset).
pub fn axis_offset_delay(mount: Mount, axis_offset: f64, lat: f64, az: f64, el: f64) -> f64 {
    -axis_offset / C * axis_offset_projection(mount, lat, az, el)
}

/// Thermal-deformation delay [s] (arrival-time increment at the station, see the module docs),
/// Nothnagel (2009), J. Geod. 83, 787 - the IVS/IERS conventional model:
///
/// `-(1/c) [ g_f dT_f h_f sin(el) + dT_a ( g_p h_p sin(el) + g_ao AO sqrt(1-(s.f)^2) + g_v h_v - F g_s h_s ) ]`
///
/// with `F` = 0.9 (prime focus) or 1.8 (secondary focus), `dT = T - T_ref`. A warmer antenna is
/// taller, so its reference point meets the wavefront earlier: the term is negative for `dT > 0`
/// at high elevation. Each element uses its own expansion coefficient from the antenna-info
/// record (they are all 1.2e-5/K for steel in practice, which reduces to Nothnagel's formula).
///
/// `temp_antenna`, `temp_foundation` [K]: structure temperatures. The convention is the air
/// temperature 2 h earlier for the steel antenna and 6 h earlier for the concrete foundation;
/// for antennas in a radome (`Thermal::radome`) use the inside temperature.
///
/// `legacy_thermal_sign` reproduces pypride (vintlib.py:14990-15016 with 12529-12533): the
/// correction was added with the opposite sign, i.e. an error of twice the effect (12 mm = 40 ps
/// for Effelsberg at 10 deg elevation and dT = 15 K).
#[allow(clippy::too_many_arguments)]
pub fn thermal_delay(
    th: &Thermal,
    mount: Mount,
    axis_offset: f64,
    lat: f64,
    az: f64,
    el: f64,
    temp_antenna: f64,
    temp_foundation: f64,
    legacy_thermal_sign: bool,
) -> f64 {
    let focus = match th.focus {
        Focus::Primary => 0.9,
        Focus::Secondary => 1.8,
    };
    let sin_el = el.sin();
    let foundation = th.foundation_expansion * (temp_foundation - th.t_ref) * th.foundation_height * sin_el;
    let antenna = (temp_antenna - th.t_ref)
        * (th.pillar_expansion * th.pillar_height * sin_el
            + th.axis_offset_expansion * axis_offset * axis_offset_projection(mount, lat, az, el)
            + th.vertex_expansion * th.vertex_height
            - focus * th.subreflector_expansion * th.subreflector_height);
    let earlier = (foundation + antenna) / C;
    if legacy_thermal_sign { earlier } else { -earlier }
}

/// Gravitational deformation of the antenna structure: excess delay versus elevation (IVS
/// `gravity_deform_model` files). "The EXTRA delay introduced by deformation of the antenna ...
/// ADDED to the theoretical value", i.e. an arrival-time increment in the convention of this module.
#[derive(Clone, Debug, PartialEq)]
pub struct GravityDeformation {
    /// Elevation nodes [rad], ascending.
    pub el: Vec<f64>,
    /// Excess delay [s] at the nodes.
    pub delay: Vec<f64>,
    /// Validity interval of the model, if limited.
    pub valid: Option<(Epoch<Tt>, Epoch<Tt>)>,
}

impl GravityDeformation {
    /// Excess delay [s] at elevation `el` [rad]; elevations outside the table are an error.
    // ponytail: 4-point Lagrange through the neighbouring nodes instead of a global cubic spline.
    // The IVS tables are sampled every degree so that interpolation error stays < 0.25 ps; the two
    // interpolants differ by < 0.01 ps there (tested against scipy's CubicSpline).
    pub fn delay(&self, el: f64) -> Result<f64> {
        let n = self.el.len().min(4);
        let tol = 1e-9;
        if n < 2 || el < self.el[0] - tol || el > self.el[self.el.len() - 1] + tol {
            return Err(Error::out_of_range("gravitational deformation", format!("elevation {:.3} deg", el / DEG)));
        }
        let i = window(&self.el, el, n);
        Ok(lagrange(&self.el[i..i + n], &self.delay[i..i + n], el).0)
    }

    /// Whether the model applies at `tt`.
    pub fn valid_at(&self, tt: Epoch<Tt>) -> bool {
        self.valid.is_none_or(|(a, b)| a <= tt && tt < b)
    }
}

impl Station {
    fn mount_and_offset(&self) -> Result<(Mount, f64)> {
        match (self.mount, self.axis_offset) {
            (Some(m), Some(ao)) => Ok((m, ao)),
            _ => Err(Error::Missing(format!("mount type / axis offset of {}", self.name))),
        }
    }

    /// [`axis_offset_delay`] for this station; `lat` = its geodetic latitude [rad].
    pub fn axis_offset_delay(&self, lat: f64, az: f64, el: f64) -> Result<f64> {
        let (mount, ao) = self.mount_and_offset()?;
        Ok(axis_offset_delay(mount, ao, lat, az, el))
    }

    /// [`thermal_delay`] for this station (correct sign). Temperatures [K].
    pub fn thermal_delay(&self, lat: f64, az: f64, el: f64, temp_antenna: f64, temp_foundation: f64) -> Result<f64> {
        let (mount, ao) = self.mount_and_offset()?;
        let th = self.thermal.as_ref().ok_or_else(|| Error::Missing(format!("thermal parameters of {}", self.name)))?;
        Ok(thermal_delay(th, mount, ao, lat, az, el, temp_antenna, temp_foundation, false))
    }

    /// Gravitational-deformation delay [s] at elevation `el` [rad]; `None` when the antenna has
    /// no model valid at `tt` (IVS convention: only the surveyed antennas are corrected).
    pub fn gravity_delay(&self, el: f64, tt: Epoch<Tt>) -> Result<Option<f64>> {
        self.gravity.as_ref().filter(|g| g.valid_at(tt)).map(|g| g.delay(el)).transpose()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn closed_forms() {
        let (lat, az, el) = (0.9f64, 2.2f64, 0.4f64);
        assert!((axis_offset_projection(Mount::AzEl, lat, az, el) - el.cos()).abs() < 1e-15);
        let xyn = (1.0 - (el.cos() * az.cos()).powi(2)).sqrt();
        let xye = (1.0 - (el.cos() * az.sin()).powi(2)).sqrt();
        assert!((axis_offset_projection(Mount::XyNorth, lat, az, el) - xyn).abs() < 1e-15);
        assert!((axis_offset_projection(Mount::XyEast, lat, az, el) - xye).abs() < 1e-15);
        // equatorial: cos(dec) with sin(dec) = sin(lat) sin(el) + cos(lat) cos(el) cos(az)
        let sin_dec = lat.sin() * el.sin() + lat.cos() * el.cos() * az.cos();
        let eq = axis_offset_projection(Mount::Equatorial, lat, az, el);
        assert!((eq - (1.0 - sin_dec * sin_dec).sqrt()).abs() < 1e-15);
        // a 2.13 m VLBA offset at 30 deg elevation: -(2.13/c) cos(30 deg) = -6.153 ns
        let d = axis_offset_delay(Mount::AzEl, 2.13, lat, 0.0, 30.0 * DEG);
        assert!((d + 2.13 / C * (30.0 * DEG).cos()).abs() < 1e-20 && d < 0.0);

        let g = GravityDeformation { el: vec![0.0, 0.5, 1.0, 1.5], delay: vec![0.0, 0.125, 1.0, 3.375], valid: None };
        assert!((g.delay(0.8).unwrap() - 0.512).abs() < 1e-14); // a cubic is reproduced exactly
        assert!(g.delay(1.6).is_err());
    }
}
