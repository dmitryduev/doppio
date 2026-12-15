//! Propagation media for doppio: troposphere, ionosphere and solar plasma.
//!
//! * [`mod@troposphere`]: slant delays and their rates from site-wise VMF3 products, the gridded
//!   product for a station they lack, and an explicit GPT3 fallback ([`vmf_site`], [`vmf_grid`],
//!   [`gpt3`], [`mapping`], [`zenith`]).
//! * [`ionosphere`]: slant TEC from IONEX maps ([`ionex`]) on a single-layer shell.
//! * [`plasma`]: solar-wind / coronal electron column along a ray in the BCRS.
//! * [`refraction`]: bending of the elevation for pointing.
//!
//! Conventions: SI throughout (m, s, rad, Hz, Pa, K, electrons/m^2). Delays are per-station excess
//! path delays in seconds, positive when the signal arrives later. Elevation and azimuth describe the
//! *vacuum* direction to the source: elevation above the plane normal to the ellipsoid normal, azimuth
//! from north through east. Epochs are UTC. Dispersive delays carry opposite signs for group delay
//! and for carrier phase / Doppler ([`Observable`]).
//!
//! Nothing here is silently zero: a station or epoch that a data product does not cover is an
//! [`doppio_core::Error`], and every fallback is requested explicitly and reported in the result.

// units are written `[m]`, `[rad]`, ... in the docs, which rustdoc would take for links
#![allow(rustdoc::broken_intra_doc_links)]

pub mod gpt3;
pub mod ionex;
pub mod ionosphere;
pub mod mapping;
pub mod plasma;
pub mod refraction;
pub mod troposphere;
pub mod vmf_grid;
pub mod vmf_site;
pub mod zenith;

mod sph;
mod tables {
    pub(crate) mod vmf3;
}

use std::io::Read;

use doppio_core::constants::{GRS80_A, GRS80_INV_F, K_ION};
use doppio_core::{Error, Result, Vec3};

pub use gpt3::{Gpt3, Gpt3Grid};
pub use ionex::Ionex;
pub use ionosphere::{IonoMapping, IonoOptions, SlantTec, iono_delay, slant_tec};
pub use plasma::{ElectronDensity, PlasmaPath, solar_plasma, solar_plasma_far, solar_plasma_rate};
pub use troposphere::{TropoModel, TropoResult, TropoSource, Troposphere, troposphere};
pub use vmf_grid::GridSite;
pub use vmf_site::{Meteo, VmfKind, VmfSite, Zenith};

/// 1 TEC unit in electrons/m^2.
pub const TECU: f64 = 1e16;

/// Which observable a dispersive (ionosphere, plasma) delay is applied to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Observable {
    /// Group delay (VLBI multi-band delay, ranging): the plasma delays the signal, `+K TEC / f^2`.
    Group,
    /// Carrier phase delay and Doppler: the plasma advances the phase, `-K TEC / f^2`.
    Phase,
}

/// Dispersive delay [s] of an electron column `tec` [electrons/m^2] at frequency `freq` [Hz]:
/// `+K tec / f^2` for [`Observable::Group`], `-K tec / f^2` for [`Observable::Phase`], with
/// `K = 40.308193 / c` (first-order term; the higher orders are < 1 ps at 8.4 GHz).
/// Linear in `tec`, so it converts a TEC rate [electrons/m^2/s] to a delay rate [s/s] as well.
pub fn dispersive_delay(tec: f64, freq: f64, observable: Observable) -> f64 {
    let group = K_ION * tec / (freq * freq);
    match observable {
        Observable::Group => group,
        Observable::Phase => -group,
    }
}

/// Geodetic site coordinates on the GRS80 ellipsoid (ITRF): latitude and east longitude [rad],
/// ellipsoidal height [m].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Geodetic {
    pub lat: f64,
    pub lon: f64,
    pub height: f64,
}

impl Geodetic {
    /// ITRS Cartesian position [m].
    pub fn ecef(&self) -> Vec3 {
        let f = 1.0 / GRS80_INV_F;
        let e2 = f * (2.0 - f);
        let (sin_lat, cos_lat) = self.lat.sin_cos();
        let n = GRS80_A / (1.0 - e2 * sin_lat * sin_lat).sqrt();
        let rho = (n + self.height) * cos_lat;
        Vec3::new(rho * self.lon.cos(), rho * self.lon.sin(), (n * (1.0 - e2) + self.height) * sin_lat)
    }

    /// ITRS unit vector of the direction with azimuth `az` (from north through east) and elevation
    /// `el` above the plane normal to the ellipsoid normal [rad].
    pub fn line_of_sight(&self, az: f64, el: f64) -> Vec3 {
        let (sin_lat, cos_lat) = self.lat.sin_cos();
        let (sin_lon, cos_lon) = self.lon.sin_cos();
        let east = Vec3::new(-sin_lon, cos_lon, 0.0);
        let north = Vec3::new(-sin_lat * cos_lon, -sin_lat * sin_lon, cos_lat);
        let up = Vec3::new(cos_lat * cos_lon, cos_lat * sin_lon, sin_lat);
        east * (el.cos() * az.sin()) + north * (el.cos() * az.cos()) + up * el.sin()
    }
}

/// Vacuum direction to the source as seen from a station, and its time derivative.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AzEl {
    /// Azimuth from north through east [rad].
    pub az: f64,
    /// Elevation above the plane normal to the ellipsoid normal [rad].
    pub el: f64,
    /// d(az)/dt [rad/s]; leave 0 when only delays are needed.
    pub az_rate: f64,
    /// d(el)/dt [rad/s]; leave 0 when only delays are needed.
    pub el_rate: f64,
}

impl AzEl {
    /// A fixed direction (zero rates).
    pub fn new(az: f64, el: f64) -> Self {
        AzEl { az, el, az_rate: 0.0, el_rate: 0.0 }
    }

    /// The direction `dt` seconds later, extrapolated linearly with the rates.
    pub(crate) fn shifted(&self, dt: f64) -> Self {
        AzEl { az: self.az + self.az_rate * dt, el: self.el + self.el_rate * dt, ..*self }
    }
}

/// Inflate Unix `compress` (`.Z`, LZW) bytes, e.g. `CODG3620.13I.Z`.
pub fn inflate_z(bytes: &[u8]) -> Result<Vec<u8>> {
    Ok(lzw_z::decompress_slice(bytes)?)
}

/// Inflate gzip bytes, e.g. `COD0OPSFIN_20263000000_01D_01H_GIM.INX.gz`.
pub fn inflate_gz(bytes: &[u8]) -> Result<Vec<u8>> {
    let mut out = Vec::new();
    flate2::read::MultiGzDecoder::new(bytes).read_to_end(&mut out)?;
    Ok(out)
}

/// Text of a possibly compressed product file: `.Z` and gzip are recognised by their magic bytes,
/// anything else is taken as plain text. Fails on non-UTF-8 content.
pub fn inflate_text(bytes: &[u8]) -> Result<String> {
    let raw = match bytes {
        [0x1f, 0x9d, ..] => inflate_z(bytes)?,
        [0x1f, 0x8b, ..] => inflate_gz(bytes)?,
        _ => bytes.to_vec(),
    };
    String::from_utf8(raw).map_err(|e| Error::parse("product file", format!("not UTF-8 text: {e}")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn geodetic_geometry() {
        // equator / prime meridian at zero height is one equatorial radius along x
        let g = Geodetic { lat: 0.0, lon: 0.0, height: 0.0 };
        assert!((g.ecef() - Vec3::new(GRS80_A, 0.0, 0.0)).norm() < 1e-9);
        // the pole sits at the polar radius b = a (1 - f)
        let p = Geodetic { lat: std::f64::consts::FRAC_PI_2, lon: 1.0, height: 100.0 };
        assert!((p.ecef().z - (GRS80_A * (1.0 - 1.0 / GRS80_INV_F) + 100.0)).abs() < 1e-8);
        // zenith is the ellipsoid normal; azimuth 90 deg at the horizon is due east
        let s = Geodetic { lat: 0.7, lon: -2.0, height: 0.0 };
        let up = s.line_of_sight(0.3, std::f64::consts::FRAC_PI_2);
        assert!((up - Vec3::from_lon_lat(-2.0, 0.7)).norm() < 1e-15);
        let east = s.line_of_sight(std::f64::consts::FRAC_PI_2, 0.0);
        assert!(east.dot(up).abs() < 1e-15 && east.z.abs() < 1e-15);
        assert!(Vec3::new(0.0, 0.0, 1.0).cross(up).dot(east) > 0.0);
    }

    #[test]
    fn dispersive_signs() {
        // 1 TECU at 8.4 GHz: 19.05 ps of group delay (40.308193e16 / c / f^2), phase is the negative
        let g = dispersive_delay(TECU, 8.4e9, Observable::Group);
        assert!((g - 1.9055e-11).abs() < 1e-15, "{g}");
        assert_eq!(dispersive_delay(TECU, 8.4e9, Observable::Phase), -g);
    }
}
