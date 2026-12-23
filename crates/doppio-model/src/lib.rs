//! The physics heart of doppio: stations lifted to the BCRS, light time, VLBI delays (far and
//! near field), Doppler, clocks, pointing and uvw.
//!
//! Everything comes in through the `doppio-core` traits (`Ephemeris`, `GroundSite`, `Worldline`);
//! this crate reads no files. Conventions (binding, see `docs/ARCHITECTURE.md`): SI units; BCRS
//! quantities TDB-compatible, GCRS station coordinates TT-compatible; a delay is
//! `tau = t2 - t1` in TT, time-tagged by the arrival of the wavefront at station 1 on that
//! station's clock; station clocks realize TT unless a [`Clock`] says otherwise.
//!
//! | module | what |
//! |---|---|
//! | [`terrestrial`] | GCRS <-> BCRS event transformation of a `GroundSite` (scale, Lorentz contraction, relativity of simultaneity), clock rate `dTT/dTDB` |
//! | [`clock`] | station frequency standards, proper-time rates |
//! | [`shapiro`], [`lighttime`] | relativistic light-time terms; light-time solver, both directions |
//! | [`farfield`] | IERS Conventions 2010 consensus delay |
//! | [`nearfield`] | light-time near-field delay (primary) and Sekido-Fukushima closed form (cross-check) |
//! | [`doppler`] | 1/2/3-way instantaneous and count-interval-averaged Doppler |
//! | [`pointing`], [`uvw`] | astrometric/apparent directions; baseline projections and near-field Jacobians |
//! | [`mock`] | analytic providers for tests |
//!
//! Where the legacy pypride deviated from correct physics the correct model is the default and a
//! `legacy_*` switch of [`ModelOptions`] reproduces the defect.

// units are written in square brackets ([m], [s], [rad], [Hz]) as in doppio-core
#![allow(rustdoc::broken_intra_doc_links)]

pub mod clock;
pub mod doppler;
pub mod farfield;
pub mod lighttime;
pub mod mock;
pub mod nearfield;
pub mod pointing;
pub mod quad;
pub mod shapiro;
pub mod terrestrial;
pub mod uvw;

mod options;

pub use clock::{Clock, ClockModel};
pub use doppler::{OneWay, ThreeWay, Uplink, one_way, received_frequency, three_way, three_way_averaged};
pub use farfield::{FarFieldDelay, FarFieldInput, consensus_delay, far_field_delay};
pub use lighttime::{LightTime, solve_emission, solve_reception};
pub use nearfield::{NearFieldDelay, near_field_delay, sekido_fukushima_delay};
pub use options::ModelOptions;
pub use pointing::{Pointing, aberrate, point_at, point_at_source};
pub use terrestrial::{EphemerisBody, Geocenter, GeocenterSite, StationEvent, Terrestrial, geocenter};
pub use uvw::{DelayPartials, delay_partials, uvw};
