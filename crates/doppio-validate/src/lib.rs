//! Ground truth for doppio from real geodetic VLBI data.
//!
//! * [`netcdf`]: a minimal pure-Rust netCDF-3 classic reader (CDF-1/CDF-2).
//! * [`wrapper`] + [`vgosdb`]: IVS vgosDB sessions as a typed [`Session`]: observables, Calc
//!   theoreticals with their per-term contributions, and the a-priori model state Calc stored.
//! * [`ngs`]: NGS card files, giving the same [`Observations`] table.
//! * [`stage_a`]: the consensus-model check that reproduces Calc's theoretical delay from the
//!   quantities stored in a vgosDB (the reference for later term-by-term comparisons).
//! * [`lsq`]: weighted least squares for clock polynomials and zenith wet delays.
//!
//! Units are SI at this crate's boundary (s, m, rad, Hz, K, Pa); epochs are typed
//! [`doppio_core::Epoch`]; delays are `t2 - t1`. Quantities a file does not carry are NaN.
//!
//! No pypride code corresponds to this crate (pypride never read IVS data), so it has no
//! `legacy_*` switches. Tests and the `stage_a` example look for the large sessions under
//! `$DOPPIO_VALIDATION_DATA` (default `<workspace>/.notes/downloads`). Without the variable the
//! tests skip when the default directory lacks them; with it set, their absence is a failure.

// units are written `[s]`, `[rad]`, ... in the docs, which rustdoc would take for links
#![allow(rustdoc::broken_intra_doc_links)]

pub mod lsq;
pub mod netcdf;
pub mod ngs;
pub mod obs;
pub mod stage_a;
pub mod vgosdb;
pub mod wrapper;

pub use ngs::NgsFile;
pub use obs::{AxisType, Observations, WithRate};
pub use vgosdb::Session;
pub use wrapper::Wrapper;
