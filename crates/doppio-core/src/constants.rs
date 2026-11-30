//! Physical and astronomical constants (SI). Sources: IERS Conventions 2010 Table 1.1,
//! IAU 2006 B3 / 2009 B2 / 2012 B2, DE440 (Park et al. 2021) for GMs.

/// Speed of light [m/s] (defining).
pub const C: f64 = 299_792_458.0;
/// Astronomical unit [m] (IAU 2012 B2, defining).
pub const AU: f64 = 149_597_870_700.0;
/// Seconds per day.
pub const DAY: f64 = 86_400.0;
/// MJD of J2000.0 (2000-01-01T12:00 TT).
pub const MJD_J2000: f64 = 51_544.5;
/// JD - MJD.
pub const JD_MJD: f64 = 2_400_000.5;
/// Days per Julian century.
pub const JULIAN_CENTURY: f64 = 36_525.0;
/// Julian year [s].
pub const JULIAN_YEAR: f64 = 365.25 * DAY;

/// TT - TAI [s] (defining).
pub const TT_MINUS_TAI: f64 = 32.184;
/// 1 - d(TT)/d(TCG) (IAU 2000 B1.9, defining).
pub const L_G: f64 = 6.969_290_134e-10;
/// 1 - d(TDB)/d(TCB) (IAU 2006 B3, defining).
pub const L_B: f64 = 1.550_519_768e-8;
/// 1 - <d(TCG)/d(TCB)> (IAU 2000 B1.5).
pub const L_C: f64 = 1.480_826_867_41e-8;
/// TDB0 [s] (IAU 2006 B3).
pub const TDB0: f64 = -6.55e-5;

/// GM of the Earth [m^3/s^2], TT-compatible (IERS 2010: 3.986004415e14).
pub const GM_EARTH_TT: f64 = 3.986_004_415e14;
/// GM of the Earth [m^3/s^2], TCG-compatible (IERS 2010).
pub const GM_EARTH_TCG: f64 = 3.986_004_418e14;
/// GM of the Sun [m^3/s^2], TDB-compatible (DE440).
pub const GM_SUN: f64 = 1.327_124_400_412_794_2e20;
/// Earth's dynamical form factor J2 (IERS 2010, zero-tide EGM2008-consistent).
pub const J2_EARTH: f64 = 1.082_635_9e-3;
/// Equatorial radius of the Earth [m] (IERS 2010 Table 1.1).
pub const R_EARTH: f64 = 6_378_136.6;
/// GRS80 ellipsoid (the ITRF reference ellipsoid): semi-major axis [m] and inverse flattening.
pub const GRS80_A: f64 = 6_378_137.0;
pub const GRS80_INV_F: f64 = 298.257_222_101;
/// Nominal mean angular velocity of the Earth [rad/s] (IERS 2010 Table 1.1).
pub const OMEGA_EARTH: f64 = 7.292_115e-5;
/// Geopotential at the geoid W0 [m^2/s^2] (IERS 2010; L_G = W0/c^2).
pub const W0: f64 = 62_636_856.0;

/// PPN gamma (general relativity).
pub const GAMMA: f64 = 1.0;

/// Ionospheric constant: delay [s] = K_ION * STEC[el/m^2] / f^2[Hz^2] with K = 40.3082/c.
pub const K_ION: f64 = 40.308_193 / C;

/// Total electron content unit [electrons/m^2].
pub const TECU: f64 = 1e16;
/// Nominal solar radius [m] (IAU 2015 B3).
pub const R_SUN: f64 = 6.957e8;

pub const ARCSEC: f64 = std::f64::consts::PI / 648_000.0;
pub const MAS: f64 = ARCSEC * 1e-3;
pub const DEG: f64 = std::f64::consts::PI / 180.0;
pub const TAU: f64 = std::f64::consts::TAU;
