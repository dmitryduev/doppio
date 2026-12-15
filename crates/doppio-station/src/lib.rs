//! Stations, sources, site motion and antenna models.
//!
//! * [`Station`] / [`StationCatalog`]: ITRF2020 positions with solution intervals and
//!   post-seismic deformation, mounts, axis offsets, thermal and gravitational deformation
//!   parameters, with an embedded default catalogue and readers for the raw files.
//! * [`sched`]: the locations catalogue of NRAO SCHED as stations, for the antennas that those lack.
//! * [`StationInfo`] ([`planning`]): what a planner needs besides the position (dish diameter,
//!   networks, mount limits, slew rates, SEFD per band), from an external catalogue.
//! * [`Source`] / [`SourceCatalog`]: ICRF3 S/X. [`rfc::Calibrator`]: the Radio Fundamental
//!   Catalogue with flux densities, and a cone search.
//! * [`geodesy`]: GRS80 geodetic coordinates, local frame, azimuth/elevation.
//! * Site displacements as pure functions ([`solid_tide`], [`pole_tide`], [`ocean_loading`]) and
//!   [`Site`], a station bound to Earth orientation and an ephemeris that implements
//!   [`doppio_core::GroundSite`].
//! * [`antenna`]: axis-offset, thermal and gravitational deformation delays.
//!
//! Units are SI (m, s, rad, K). Legacy pypride defects are reproduced only on request, through
//! the `legacy_*` switches of [`DisplacementOptions`], [`legacy::parse_stations`] and
//! [`antenna::thermal_delay`].

// Units are written in brackets in the docs ("[m]", "[rad]"), which rustdoc takes for links.
#![allow(rustdoc::broken_intra_doc_links)]

pub mod antenna;
pub mod catalog;
pub mod geodesy;
pub mod itrf;
pub mod ivs;
pub mod legacy;
pub mod ocean_loading;
mod otl_table;
pub mod planning;
pub mod pole_tide;
pub mod rfc;
pub mod sched;
pub mod site;
pub mod solid_tide;
pub mod source;
pub mod station;

pub use catalog::StationCatalog;
pub use planning::StationInfo;
pub use site::{DisplacementOptions, Displacements, Geocentre, Site};
pub use source::{Source, SourceCatalog};
pub use station::{Focus, Mount, Psd, PsdTerm, Solution, Station, Thermal};
