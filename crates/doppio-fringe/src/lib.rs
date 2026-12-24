//! Fringe fitting and phase-referenced astrometry for near-field (spacecraft) VLBI.
//!
//! The successor of frifit, the Python 2 fringe fitter behind Duev et al. 2016 (A&A 593, A34), as
//! doppio is the successor of pypride. What frifit computed is reproduced to rounding (the oracle is
//! frifit itself, commit 622de0c of 2015-08-14, `tools/oracle/fringe_frifit.py`); where it was wrong
//! the default is corrected and a `legacy_*` switch brings the old behavior back ([`legacy`]).
//!
//! | module | does |
//! |---|---|
//! | [`fit`] | group delay, phase and SNR of every averaging interval of a scan |
//! | [`flag`] | outlier flags over the scans of a baseline |
//! | [`connect`] | phase connection across scans with a wrapped Kalman filter |
//! | [`antenna`] | station phase, delay and rate of a scan from all its baselines |
//! | [`transfer`] | station solutions connected across scans and carried to other times and frequencies |
//! | [`whole`] | the turns of a station's phase decided from the whole run where two scans do not decide them |
//! | [`solve`] | phase-referenced position offset per epoch: least squares, dirty image, ambiguities |
//! | [`num`] | least squares, Chebyshev series, unwrapping, percentiles |
//!
//! The crate takes spectra and numbers, never files: reading correlator output and splitting it into
//! the scans of a VEX schedule is the pipeline's (`doppio::fringe`).

pub mod antenna;
pub mod clock;
pub mod connect;
#[cfg(feature = "cuda")]
pub mod cuda;
pub mod fit;
pub mod flag;
pub mod fx;
#[cfg(feature = "gpu")]
pub mod gpu;
pub mod legacy;
pub mod num;
pub mod sfxc_delay;
pub mod sfxc_lag;
pub mod solve;
pub mod tone;
pub mod transfer;
pub mod whole;

pub use fit::{FitOptions, Peak, RateSearch, ScanFit, Spectra, fit_scan};
