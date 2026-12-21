//! Ephemerides for doppio: a native DAF/SPK reader, a kernel pool that resolves body chains inside
//! ONE self-consistent planetary ephemeris, GMs, the time ephemeris (TDB - TT), tabulated and
//! Keplerian orbits, and tools to compare ephemerides on the sky.
//!
//! Conventions: states are geometric, in ICRF axes (SPK frame `J2000` is taken as ICRF, as in
//! SPICE), SI units [m, m/s], tagged in TDB. Kilometers exist only inside the parsers.

mod daf;
mod eval;
mod neville;

pub mod compare;
mod gm;
mod kepler;
mod kernels;
mod spk;
mod tabulated;
mod worldline;

pub use gm::{GM_DE440_TPC, parse_gm};
pub use kepler::{KeplerElements, KeplerOrbit, propagate as two_body};
pub use kernels::{KernelOptions, Kernels, tdb_minus_tt_fb};
pub use spk::{FRAME_EARTH_FIXED, FRAME_ITRF93, Segment, Spk, epoch_from_et};
pub use tabulated::{Interp, TableOptions, TabulatedOrbit};
pub use worldline::{KernelBody, Spacecraft};
