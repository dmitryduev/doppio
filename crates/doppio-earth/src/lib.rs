//! Earth orientation for doppio: EOP series, sub-daily EOP models and the CIO-based
//! IAU 2006/2000A ITRS -> GCRS rotation with its exact time derivative.
//!
//! * [`EopSeries`]: daily EOP from IERS C04 and finals2000A files, stored in SI units with UT1 as
//!   the leap-second-free UT1 - TAI, interpolated the IERS way (zonal tides removed and restored).
//! * [`subdaily`]: diurnal/semidiurnal ocean tides (Desai & Sibois 2016 or IERS 2010) and libration,
//!   values and analytic rates; [`zonal`]: zonal tides in UT1.
//! * [`EarthModel`]: implements [`doppio_core::EarthOrientation`]; `Rotation::dm` is the analytic
//!   derivative including LOD, the tidal UT1 rates and the precession-nutation and polar-motion rates.
//! * [`itrs_to_gcrs`] / [`rotation_from`]: the same rotation for explicit EOP values (validation).
//!
//! Conventions: SI units (rad, s); rates per SI second of TT; `Rotation::m` maps ITRS to GCRS.
//! pypride defects in this domain are available as opt-in `legacy_*` switches of [`EarthOptions`].
//!
//! Third-party material: X, Y, s and s' are computed by `sofars` (a Rust port of IAU SOFA);
//! the tidal models are derived from the IERS Conventions (2010) software, see
//! `LICENSE-IERS-CONVENTIONS` and `REFERENCES.md` at the root of the repository.

pub mod eop;
pub mod fundarg;
pub mod rotation;
pub mod subdaily;
pub mod zonal;

mod tables;

pub use eop::{Eop, EopKind, EopRow, EopSeries};
pub use rotation::{
    EarthModel, EarthOptions, NutationModel, Orientation, cip, earth_rotation_angle, itrs_to_gcrs, rotation_from,
};
pub use subdaily::{OceanTideModel, SubDaily};
