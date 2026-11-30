//! doppio-data: the only doppio crate that touches the network.
//!
//! * [`Store`]: a download cache (`$DOPPIO_DATA`, else `~/.doppio`) with a JSON manifest.
//!   Downloads are atomic, checked against the magic bytes of their declared [`Kind`] (a login
//!   page served as a kernel is an error), optionally inflated, and refreshed when older than
//!   their `max_age`. `DOPPIO_OFFLINE=1` forbids the network. User files are never deleted.
//! * [`bundled`]: static files that ship inside doppio and are unpacked into the store instead
//!   of downloaded (the GPT3 grid).
//! * [`Resource`] constructors, grouped by topic: [`eop`] (leap seconds, finals, C04),
//!   [`kernels`] (NAIF), [`esa`] (ESA SPICE Service missions and orbit selection), [`media`]
//!   (IONEX, VMF3, GPT3), [`catalogs`] (ICRF3, ITRF2020, ocean pole tide, RFC, planner stations),
//!   [`horizons`] (JPL Horizons: spacecraft list, vector tables on demand), [`obsdata`] (vgosDB,
//!   MaRS level 2) and named [`packs`].
//! * Small parsers that the selection logic needs: `leap-seconds.list`, SPICE meta-kernels and
//!   SPK (DAF) segment summaries.
//!
//! Cache layout below the store root (what other crates' tests may look for): `kernels/`
//! (NAIF generic kernels, flat), `esa/<MISSION-DIR>/{mk,spk,...}/` (as on the ESA server),
//! `time/`, `eop/`, `ionex/<year>/`, `vmf3/`, `vmf1/`, `catalogs/`, `horizons/`, `vgosdb/<year>/`,
//! `pds/<volume>/level02/`, plus `manifest.json`.
//!
//! Legacy switches (inputs that reproduce pypride rather than the best present-day product):
//! [`eop::C04Series`] `Legacy*`, [`media::legacy_ionex`], [`media::legacy_vmf1_site`] and the
//! `legacy-de` pack.

pub mod bundled;
pub mod catalogs;
pub mod daf;
pub mod eop;
pub mod esa;
pub mod horizons;
pub mod kernels;
pub mod media;
pub mod obsdata;
pub mod orbits;
pub mod packs;

mod leapsec;
mod metakernel;
mod net;
mod resource;
mod store;

pub use leapsec::{LeapSeconds, parse_leap_seconds};
pub use metakernel::{MetaKernel, parse_meta_kernel};
pub use net::{USER_AGENT, host};
pub use resource::{Kind, Resource};
pub use store::{Cached, Entry, MAX_PER_HOST, MAX_TRANSFERS, Status, Store, Transfer, Verdict, Watch, offline_flag};
