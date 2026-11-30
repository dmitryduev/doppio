//! Ionospheric slant TEC and delay from IONEX maps on a single-layer shell.
//!
//! Geometry (default): the ray from the station (true ITRS position on the GRS80 ellipsoid, height
//! included) along the vacuum line of sight is intersected with the sphere of radius
//! `BASE RADIUS + HGT` of the IONEX header. The intersection is the ionospheric pierce point (IPP):
//! its geocentric latitude and its longitude wrapped to [-180, 180) deg address the map, and the
//! single-layer mapping function is `1 / cos z'` with `z'` the angle between the ray and the
//! geocentric radial at the IPP. On a sphere through the station this is identical to the textbook
//! `sin z' = R / (R + H) sin z`; here `R` is the station's own geocentric radius and `z` its geocentric
//! zenith angle, so both hemispheres, all longitudes, the ellipsoid and the station height are exact.
//!
//! `STEC = VTEC(IPP, t) / cos z'`, and the delay is `+K STEC / f^2` for group delay and
//! `-K STEC / f^2` for carrier phase and Doppler ([`crate::Observable`]). For a spacecraft link call
//! this once per leg, with the station, direction, epoch and carrier frequency of that leg.
//!
//! The mapping function is a choice ([`IonoMapping`]): the default is the geometric single layer of
//! the header; CODE produces its maps with a *modified* single-layer mapping (alpha = 0.9782,
//! H = 506.7 km), which gives 0.8 % (el 60 deg), 3.8 % (30 deg) and 6.9 % (10 deg) less slant TEC.
//!
//! Not modelled: the plasmasphere above the GNSS orbits (1..3 TECU), higher-order terms (< 1 ps at
//! 8.4 GHz) and ray bending.
//!
//! # Rate
//!
//! [`SlantTec::stec_rate`] is the symmetric difference of the model itself over +-1 s along the
//! track (`az`, `el` advanced with their rates, the map time advanced). The model is piecewise
//! bilinear in space and linear in time, so its true derivative is piecewise smooth with small steps
//! at cell boundaries and map epochs; the 2 s baseline reproduces exactly that, with round-off below
//! 1e-24 s/s at X band. Convert with [`iono_delay`] (it is linear in TEC); the Doppler shift of a leg
//! is `-f d(delay)/dt`.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use doppio_core::{Epoch, Error, Result, Utc};

use crate::ionex::Ionex;
use crate::{AzEl, Geodetic, Observable, dispersive_delay};

/// Half-width [s] of the symmetric difference used for [`SlantTec::stec_rate`].
const RATE_STEP: f64 = 1.0;

/// Slant factor `STEC / VTEC`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum IonoMapping {
    /// `1 / cos z'` at the pierce point on the shell of the IONEX header (the IONEX / IGS convention).
    #[default]
    SingleLayer,
    /// The modified single-layer mapping CODE uses to produce its maps (Schaer 1999):
    /// `sin z' = R / (R + H) sin(alpha z)` with `R = 6371 km`, `H = 506.7 km`, `alpha = 0.9782` and `z`
    /// the geodetic zenith distance at the station. The pierce point stays on the header shell.
    Modified,
}

/// Modified single-layer mapping factor at geodetic elevation `el` [rad].
fn modified_mapping(el: f64) -> f64 {
    1.0 / (6371.0 / (6371.0 + 506.7) * (0.9782 * (FRAC_PI_2 - el)).sin()).asin().cos()
}

/// Options of the ionosphere model. The `legacy_*` switches reproduce defects of the legacy pypride
/// code and are all off by default.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct IonoOptions {
    /// Mapping function (ignored with `legacy_pierce_point`, which brings its own).
    pub mapping: IonoMapping,
    /// Reproduce the pierce point of legacy `ion_igs` (`vintlib.py:15493-15503`), i.e.
    /// `lon_ipp = lon_station[0..360 deg] + asin(sin(dz) sin(az) / sin(lat_station))`:
    /// (a) the longitude is never wrapped to the map range, so every station at a west longitude is
    /// looked up beyond the east edge of the map and gets the VTEC of the 180 deg meridian
    /// (`classes.py:1086-1088`, `2242`, `2328`); (b) the division by `sin(lat_station)` instead of
    /// `cos(lat_ipp)` flips the sign of the longitude offset in the southern hemisphere and mis-scales
    /// it elsewhere (no solution at all at low latitudes: an error here, NaN in legacy). Also uses the
    /// legacy mapping function `1 / cos(asin(cos(el) / (1 + H / R)))`, i.e. a station on the base
    /// sphere (0.7 % below / 1.4 % above the exact geometry at the equator / pole at 5..10 deg).
    /// The legacy bicubic-spline map interpolation is not reproduced (bilinear is used).
    ///
    /// Measured on the CODE map of 2013-12-28 (GR035), direction of Mars, el > 10 deg, as slant TEC
    /// error rms / max and the corresponding X-band (8.4 GHz) group delay (`tests/ionosphere.rs`):
    /// west longitudes YEBES40M 14.2 / 34.4 TECU (271 / 655 ps), DSS14 15.9 / 36.3 TECU (304 / 693 ps),
    /// SC-VLBA 33.0 / 91.5 TECU (629 / 1743 ps); southern stations HARTRAO 5.9 / 14.6 TECU
    /// (112 / 278 ps), NWNORCIA 4.6 / 11.4 TECU (87 / 217 ps), HOBART26 2.4 / 4.9 TECU (46 / 93 ps);
    /// northern stations at east longitudes ONSALA60 0.9 / 2.0 TECU (17 / 38 ps), BADARY 0.6 / 1.8 TECU.
    pub legacy_pierce_point: bool,
    /// Interpolate between the two bracketing maps at the same geographic longitude, without the
    /// Sun-fixed rotation (legacy `vintlib.py:15514-15534`). Measured on the same tracks:
    /// 0.8..2.0 TECU rms (16..38 ps at 8.4 GHz), up to 5.7 TECU (109 ps, HARTRAO).
    pub legacy_no_map_rotation: bool,
    /// Give carrier phase and Doppler the *group* sign `+K STEC / f^2` (legacy `vintlib.py:12812`
    /// applied `df = -f d(tau)/dt` to the group delay; `vispy.py:882-885` fringe-rotated with it):
    /// instead of being removed, the ionospheric phase / Doppler is doubled. Measured on the same
    /// day: downlink Doppler error at 8.42 GHz of 0.36 mHz rms (ONSALA60) to 1.6 mHz rms (HARTRAO),
    /// up to 2.7 mHz; the uplink leg of a two/three-way link adds (f_down / f_up)^2 = 1.38 times its own.
    pub legacy_group_sign_for_phase: bool,
}

/// Ionospheric pierce point of a ray on the single-layer shell.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PiercePoint {
    /// Geocentric latitude [rad].
    pub lat: f64,
    /// East longitude [rad]; in [-pi, pi) except in legacy mode.
    pub lon: f64,
    /// Slant factor `STEC / VTEC` (`1 / cos z'` for the single layer).
    pub mapping: f64,
}

/// Pierce point of the ray leaving `site` at azimuth `az`, elevation `el` [rad] on the sphere of
/// radius `shell_radius` [m] about the geocentre.
pub fn pierce_point(site: &Geodetic, az: f64, el: f64, shell_radius: f64) -> Result<PiercePoint> {
    let r = site.ecef();
    let u = site.line_of_sight(az, el);
    let b = r.dot(u);
    let disc = b * b - (r.norm2() - shell_radius * shell_radius);
    if disc.is_nan() || r.norm() >= shell_radius {
        return Err(Error::out_of_range("ionospheric shell", format!("station at {:.0} m is not below it", r.norm())));
    }
    let p = r + u * (disc.sqrt() - b);
    let (lon, lat) = p.to_lon_lat();
    Ok(PiercePoint { lat, lon: (lon + PI).rem_euclid(TAU) - PI, mapping: shell_radius / u.dot(p) })
}

/// The pierce point exactly as coded in legacy `ion_igs` (see [`IonoOptions::legacy_pierce_point`]).
fn legacy_pierce_point(site: &Geodetic, az: f64, el: f64, base_radius: f64, height: f64) -> Result<PiercePoint> {
    let r = site.ecef();
    let (lon_gcen, lat_gcen) = r.to_lon_lat(); // longitude in [0, 2 pi)
    // "WGS84" as typed in the legacy source
    let (a, f) = (6_378_137.0_f64, 1.0 / 298.257_223_563_0);
    let b = a * (1.0 - f);
    let ec2 = (a * a - b * b) / (a * a);
    let r_oscul = a * (1.0 - ec2).sqrt() / (1.0 - ec2 * site.lat.sin().powi(2));
    let z = FRAC_PI_2 - el;
    let dz = z - (r_oscul / (base_radius + height) * z.sin()).asin();
    let arg = dz.sin() * az.sin() / lat_gcen.sin();
    if arg.is_nan() || arg.abs() > 1.0 {
        return Err(Error::out_of_range(
            "legacy pierce point",
            format!("asin({arg:.3}) at latitude {:.1} deg", lat_gcen.to_degrees()),
        ));
    }
    let lat = (lat_gcen.sin() * dz.cos() + lat_gcen.cos() * dz.sin() * az.cos()).asin();
    let beta = (el.cos() / (1.0 + height / base_radius)).asin();
    Ok(PiercePoint { lat, lon: lon_gcen + arg.asin(), mapping: 1.0 / beta.cos() })
}

/// Slant TEC along one line of sight.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SlantTec {
    /// Slant TEC [electrons/m^2].
    pub stec: f64,
    /// d(STEC)/dt [electrons/m^2/s] along the track given by the direction rates (NaN if the
    /// product holds a single map).
    pub stec_rate: f64,
    /// Vertical TEC at the pierce point [electrons/m^2].
    pub vtec: f64,
    pub pierce: PiercePoint,
}

/// Slant TEC from `ionex` for a station at `site` looking in the vacuum direction `dir` at `utc`.
/// Fails for `el <= 0`, for epochs outside the maps and for missing map values.
pub fn slant_tec(ionex: &Ionex, site: &Geodetic, dir: &AzEl, utc: Epoch<Utc>, opts: &IonoOptions) -> Result<SlantTec> {
    if dir.el.is_nan() || dir.el <= 0.0 {
        return Err(Error::out_of_range("ionosphere", format!("elevation {:.3} deg", dir.el.to_degrees())));
    }
    let t = ionex.seconds(utc);
    let at = |dt: f64| -> Result<(f64, PiercePoint)> {
        let d = dir.shifted(dt);
        let ipp = if opts.legacy_pierce_point {
            legacy_pierce_point(site, d.az, d.el, ionex.base_radius, ionex.height)?
        } else {
            pierce_point(site, d.az, d.el, ionex.shell_radius())?
        };
        let ipp = match opts.mapping {
            IonoMapping::Modified if !opts.legacy_pierce_point => {
                PiercePoint { mapping: modified_mapping(d.el), ..ipp }
            }
            _ => ipp,
        };
        let vtec = ionex.vtec_at(ipp.lat, ipp.lon, t + dt, !opts.legacy_no_map_rotation, !opts.legacy_pierce_point)?;
        Ok((vtec, ipp))
    };
    let (vtec, pierce) = at(0.0)?;
    let (lo, hi) = ((-RATE_STEP).max(-t), RATE_STEP.min(ionex.span() - t));
    let stec_at = |dt: f64| at(dt).map(|(v, p)| v * p.mapping);
    let stec_rate = if hi > lo { (stec_at(hi)? - stec_at(lo)?) / (hi - lo) } else { f64::NAN };
    Ok(SlantTec { stec: vtec * pierce.mapping, stec_rate, vtec, pierce })
}

/// Ionospheric delay [s] of a slant TEC [electrons/m^2] at carrier frequency `freq` [Hz]:
/// `+K stec / f^2` for group delay, `-K stec / f^2` for phase / Doppler (unless
/// [`IonoOptions::legacy_group_sign_for_phase`]). Pass [`SlantTec::stec_rate`] to get the delay
/// rate [s/s]; a frequency ramp changes it by a negligible `2 (df/dt) / f` relative.
pub fn iono_delay(stec: f64, freq: f64, observable: Observable, opts: &IonoOptions) -> f64 {
    let observable = if opts.legacy_group_sign_for_phase { Observable::Group } else { observable };
    dispersive_delay(stec, freq, observable)
}

#[cfg(test)]
mod tests {
    use super::*;

    const SHELL: f64 = 6821e3;

    #[test]
    fn zenith_pierce_point_is_overhead() {
        // at the pole and on the equator the ellipsoid normal is radial: IPP straight above, M = 1
        for (lat, lon) in [(FRAC_PI_2, 0.3), (0.0, -2.0), (0.0, 3.0)] {
            let site = Geodetic { lat, lon, height: 500.0 };
            let p = pierce_point(&site, 1.0, FRAC_PI_2, SHELL).unwrap();
            assert!((p.lat - lat).abs() < 1e-12 && (p.mapping - 1.0).abs() < 1e-14, "{p:?}");
            if lat == 0.0 {
                assert!((p.lon - lon).abs() < 1e-12);
            }
        }
        // elsewhere the geodetic zenith is tilted by at most 0.19 deg from the radial
        let site = Geodetic { lat: 0.8, lon: 1.0, height: 0.0 };
        let p = pierce_point(&site, 0.0, FRAC_PI_2, SHELL).unwrap();
        assert!(p.mapping - 1.0 < 6e-6 && (p.lon - 1.0).abs() < 1e-12);
    }

    #[test]
    fn pierce_point_symmetries() {
        let el = 0.3;
        let north = Geodetic { lat: 0.6, lon: 0.4, height: 100.0 };
        let south = Geodetic { lat: -0.6, lon: 0.4, height: 100.0 };
        for az in [0.3, 1.2, 2.5, 4.0, 5.9] {
            let n = pierce_point(&north, az, el, SHELL).unwrap();
            // mirror image in the equator: azimuth measured from north becomes pi - az
            let s = pierce_point(&south, PI - az, el, SHELL).unwrap();
            assert!(
                (n.lat + s.lat).abs() < 1e-13 && (n.lon - s.lon).abs() < 1e-13 && (n.mapping - s.mapping).abs() < 1e-13
            );
            // looking east moves the pierce point east, in both hemispheres
            assert_eq!(n.lon > north.lon, az.sin() > 0.0);
            assert_eq!(s.lon > south.lon, az.sin() > 0.0);
            // east / west mirror
            let w = pierce_point(&north, TAU - az, el, SHELL).unwrap();
            assert!((w.lat - n.lat).abs() < 1e-13 && ((w.lon - north.lon) + (n.lon - north.lon)).abs() < 1e-13);
        }
        // the mapping function does not depend on azimuth on a sphere, and matches the textbook
        // sin z' = r / (R + H) sin z for a station on a sphere (equator: geodetic == geocentric)
        let eq = Geodetic { lat: 0.0, lon: 0.0, height: 0.0 };
        let r = eq.ecef().norm();
        let m = pierce_point(&eq, FRAC_PI_2, el, SHELL).unwrap().mapping;
        let textbook = 1.0 / (r / SHELL * (FRAC_PI_2 - el).sin()).asin().cos();
        assert!((m - textbook).abs() < 1e-13, "{m} {textbook}");
        // longitude is wrapped across the date line
        let fiji = Geodetic { lat: -0.3, lon: 179.5f64.to_radians(), height: 0.0 };
        let p = pierce_point(&fiji, FRAC_PI_2, 0.2, SHELL).unwrap();
        assert!((-PI..-2.5).contains(&p.lon), "{p:?}");
    }

    #[test]
    fn legacy_point_agrees_only_near_45_north_east() {
        // at 45 N the legacy sin(lat) equals cos(lat): the legacy point is then within ~1 deg of the
        // correct one (a fraction of a 2.5 x 5 deg map cell)
        let site = Geodetic { lat: 45f64.to_radians(), lon: 0.2, height: 0.0 };
        let good = pierce_point(&site, 1.0, 0.5, SHELL).unwrap();
        let old = legacy_pierce_point(&site, 1.0, 0.5, 6371e3, 450e3).unwrap();
        assert!((good.lon - old.lon).abs() < 0.02 && (good.lat - old.lat).abs() < 0.02, "{good:?} {old:?}");
        // southern hemisphere: the longitude offset has the wrong sign
        let south = Geodetic { lat: -45f64.to_radians(), lon: 0.2, height: 0.0 };
        let good = pierce_point(&south, 1.0, 0.5, SHELL).unwrap();
        let old = legacy_pierce_point(&south, 1.0, 0.5, 6371e3, 450e3).unwrap();
        assert!(good.lon > south.lon && old.lon < south.lon);
        // west longitude: not wrapped (stays near 350 deg instead of -10 deg)
        let west = Geodetic { lat: 0.7, lon: -0.17, height: 0.0 };
        assert!(legacy_pierce_point(&west, 1.0, 0.5, 6371e3, 450e3).unwrap().lon > 6.0);
        // low latitude: no solution
        let low = Geodetic { lat: 0.05, lon: 0.2, height: 0.0 };
        assert!(legacy_pierce_point(&low, 1.5, 0.2, 6371e3, 450e3).is_err());
    }
}
