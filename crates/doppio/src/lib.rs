//! # doppio
//!
//! VLBI delays (far and near field), Doppler (1-, 2-, 3-way), pointings and uvw for natural radio
//! sources and spacecraft: the Rust successor of pypride (Duev et al. 2012, A&A 541, A43; 2016,
//! A&A 593, A34). This crate is the one place that wires the data providers into the physics of
//! the `doppio-*` library crates and turns an experiment into products.
//!
//! ## In three steps
//!
//! ```no_run
//! use doppio::{Config, Context, SpacecraftConfig};
//! use doppio_core::{Epoch, Utc};
//!
//! # fn main() -> doppio_core::Result<()> {
//! // 1. what to compute with: the defaults are the correct modern physics
//! let mut config = Config::default();
//! config.spacecraft.push(SpacecraftConfig { name: "mex".into(), mission: Some("mex".into()), ..Default::default() });
//!
//! // 2. load everything for a time span (fetched into $DOPPIO_DATA on first use)
//! let t0: Epoch<Utc> = Epoch::parse("2013-12-28T18:00:00")?;
//! let ctx = Context::new(config, t0, t0.shift(86_400.0))?;
//!
//! // 3. ask: every answer is a struct with each contribution reported separately
//! let (geocenter, onsala, mex) = (ctx.geocenter(), ctx.observer("ONSALA60")?, ctx.target("mex")?);
//! let d = ctx.delay(&geocenter, &onsala, &mex, t0.shift(3600.0), Some(8.42e9))?;
//! println!("delay {:.6} us = geometric {:.6} us + troposphere {:.1} ps + ionosphere {:.1} ps ...",
//!     d.total * 1e6, d.geometric * 1e6, d.troposphere * 1e12, d.ionosphere * 1e12);
//! # Ok(()) }
//! ```
//!
//! ## The pieces
//!
//! * [`Config`]: plain data, TOML in and out (`config.example.toml` lists every key). The default
//!   is the correct physics; `[legacy] enable = ["double-shapiro", ...]` or [`Config::legacy`]
//!   switch pypride's defects back on, one by one, from the registry [`legacy::DEFECTS`].
//! * [`Context`]: resolves and loads what a UTC span needs through the `doppio_data` store:
//!   leap seconds first, then EOP, kernels, station and source catalogs, troposphere and
//!   ionosphere tables per day. Missing data is an error that names the file and its URL. With
//!   [`Context::builder`] a caller injects any provider instead (ephemeris, Earth orientation,
//!   EOP series, stations, spacecraft worldlines, media tables): that is how the tests run offline.
//! * Observation level, on a [`Context`]: [`Context::observer`] / [`Context::geocenter`],
//!   [`Context::target`] (spacecraft, planets, then radio sources), and
//!   [`Context::delay`] -> [`Delay`], [`Context::doppler`] -> [`Doppler`],
//!   [`Context::pointing`] -> [`Pointing`], [`Context::uvw`].
//! * Experiment level, from a `doppio_io::Experiment` (VEX; [`experiment_span`] gives the span to
//!   build the context for): [`delays`], [`doppler`],
//!   [`pointings`], [`uvw`] return Arrow `RecordBatch`es over scans x stations, computed in
//!   parallel; each table says what it was computed for in its schema metadata ([`PRODUCT_KEY`]);
//!   [`write_parquet`] / [`read_parquet`] keep that and the [`Provenance`] in the file metadata;
//!   [`write_del`] writes SFXC delay tables, by default without the dispersive terms
//!   ([`Dispersive`]), [`del_doppler_phase`] fills their phase column for the spacecraft scans,
//!   and [`del_rows`] gives the rows of a table that was read.
//!
//! * [`library`], for planning before an experiment exists: the spacecraft library (a curated
//!   table plus everything JPL Horizons has a trajectory for) with orbits on demand, calibrators
//!   with flux densities, station sensitivities and mount limits, and
//!   [`library::planning_context`], a context for any date that says what it had to assume.
//! * [`plan`], the observation planner on top of it: visibility windows, calibrators, a schedule
//!   ([`plan::ObservingPlan`], plain data) and its VEX file.
//!
//! ## Conventions
//!
//! SI units. Epochs are typed and two-part (`Epoch<Utc>`); tables store them as `mjd` (Int32) and
//! `sec` (Float64). A delay is `tau = t2 - t1` for the wavefront that reaches station 1 at the
//! given UTC; with the geocenter as station 1 this is SFXC's convention. A natural source uses
//! the IERS consensus model, a body with a worldline the light-time (near-field) model. Per-station
//! terms are arrival-time increments; a baseline term is `station 2 - station 1`. Dispersive
//! terms are reported with the group sign in delays ([`Delay::phase_delay`] flips them) and
//! applied with the phase sign in Doppler. Station clocks are reported, never added to a total.
//!
//! ## Honesty
//!
//! Nothing is silently zero: a term that is not modeled is `None` (null in tables), a station
//! without ocean-loading coefficients runs without them and is named in the [`Provenance`], a
//! troposphere that fell back to the gridded product or to the climatology says so. Ocean-loading coefficients are the
//! TPXO7.2 set bundled from pypride (225 stations) unless `[stations] blq` names another file.

// units are written in square brackets ([m], [s], [rad], [Hz]) as in doppio-core
#![allow(rustdoc::broken_intra_doc_links)]

pub mod align;
pub mod astrometry;
pub mod config;
pub mod correlate;
pub mod feed;
pub mod fringe;
pub mod idi;
pub mod image;
pub mod legacy;
pub mod library;
pub mod linear;
pub mod outputs;
pub mod phaseref;
pub mod plan;
pub mod proposals;
pub mod xy;

mod context;
mod observe;
mod products;

// the library crates, so that a user of the pipeline needs one dependency
pub use {
    doppio_core, doppio_data, doppio_earth, doppio_ephem, doppio_fringe, doppio_image, doppio_io, doppio_media,
    doppio_model, doppio_station,
};

pub use arrow_array::RecordBatch;
pub use config::{Config, SpacecraftConfig, StationOverride};
pub use context::{Context, ContextBuilder, EopKinds, FileUse, Provenance, station_catalog};
pub use observe::{Delay, DelayModel, Doppler, LegTerms, Link, Observer, Pointing, StationTerms, Target};
pub use plan::{ObservingPlan, plan_observation};
pub use products::{
    DELAY_COLUMNS, Dispersive, DopplerLink, PADDING_KEY, PRODUCT_KEY, Plan, REFERENCE_KEY, STEP_KEY, del_doppler_phase,
    del_rows, del_tables, delays, delays_against, doppler, experiment_span, file_in, observer_of, pointings,
    read_parquet, uvw, uvw_against, write_del, write_parquet,
};
