//! File formats of doppio: parsed into plain data in SI units
//! (m, s, rad, Hz) with typed [`doppio_core::Epoch`]s. Baseband accepts a seekable source.
//! SFXC visibility files stream from a reader.
//!
//! | module | format | direction |
//! |---|---|---|
//! | [`recording`] | station-specific VEX channel and recorder layout | read |
//! | [`baseband`] | real two-bit VDIF and Mark 5B recordings | read |
//! | [`vex`] / [`experiment`] | VEX 1.5 schedule files (`.vex`, JIVE `.vix`): generic tree and typed view | read |
//! | [`vex_write`] | VEX 1.5 schedule file from the typed view (a template setup, see the module) | write |
//! | [`sfxc`] | SFXC v1 correlated spectra (`.cor`) | read |
//! | [`del`] | SFXC correlator delay tables (`.del`), all three header flavors | read + write |
//! | [`ramp`] | legacy pypride uplink ramp tables (`ramp.<sc>`, `ramp1w.<sc>`, `sc.freq`) | read |
//! | [`odf`] | DSN Orbit Data File (TRK-2-18): Doppler observables and ramp groups | read |
//! | [`mars_l2`] | ESA MaRS / VeRa level-2 closed-loop Doppler tables | read |
//! | [`fdets`] | PRIDE SDtracker frequency detections (`Fdets.*.txt`) | read |
//! | [`idi`] | FITS-IDI correlator output: visibilities and the correlator's delay model | read + write |
//! | [`uvfits`] | UVFITS (random groups): calibrated visibilities of one source | read + write |
//! | [`fits_image`] | FITS image: two axes with a tangent-plane WCS and the beam | read + write |
//! | [`npy`] | NumPy `.npy` arrays (spectra for the fringe fitter) | read |
//! | [`text`] | sign-safe sexagesimal angles | parse + format |
//!
//! Legacy pypride defects that live in the I/O layer are reproduced only on request:
//! [`text::parse_sexagesimal_legacy_sign`], [`del::DelTable::to_bytes`] (`legacy_negate_phase`),
//! [`experiment::Experiment::legacy_mode_frequency`], [`ramp::UplinkTable::row_at`] (`legacy_first_match`).

pub mod baseband;
pub mod del;
pub mod experiment;
pub mod fdets;
pub mod fits_image;
pub mod idi;
pub mod mars_l2;
pub mod npy;
pub mod odf;
pub mod ramp;
pub mod recording;
pub mod sfxc;
pub mod text;
pub mod uvfits;
pub mod vex;
pub mod vex_write;

pub use del::{DelFormat, DelScan, DelTable};
pub use experiment::{ClockRateUnit, Experiment};
pub use fdets::Fdets;
pub use fits_image::FitsImage;
pub use idi::Idi;
pub use mars_l2::MarsL2;
pub use npy::Npy;
pub use odf::Odf;
pub use ramp::{OnboardRamp, UplinkTable};
pub use uvfits::Uvfits;
pub use vex::Vex;
pub use vex_write::{VexAntenna, VexExtra, write_vex};
