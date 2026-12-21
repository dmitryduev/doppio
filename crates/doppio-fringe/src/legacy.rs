//! frifit's defects, each behind a switch, as [`doppio::legacy`] does for pypride.
//!
//! Locations are in frifit commit 622de0c (2015-08-14), the code the 2016 Mars Express paper was
//! processed with. Effects were measured by the tests named in `effect` on GR035 data (T6Zc,
//! sub-band 5) and on the synthetic cases of `tools/oracle/fringe_frifit.py`. The last three act in
//! [`crate::solve::solve_epoch`] only: `doppio fringe` stops at the connected phases.

use crate::connect::ConnectOptions;
use crate::fit::FitOptions;
use crate::flag::Flagging;
use crate::solve::SolveOptions;

/// Every option of the fringe chain: fit, flag, connect, solve.
#[derive(Clone, Debug)]
pub struct FringeOptions {
    pub fit: FitOptions,
    /// Fringes whose [`crate::fit::ScanFit::detection`] is below this are flagged as not detected
    /// and take no part in outlier flagging or phase connection. 0 keeps every lag peak.
    pub min_detection: f64,
    pub flagging: Flagging,
    pub connect: ConnectOptions,
    pub solve: SolveOptions,
}

impl Default for FringeOptions {
    fn default() -> Self {
        FringeOptions {
            fit: FitOptions { rate_search: crate::fit::RateSearch::Auto, ..FitOptions::default() },
            min_detection: crate::fit::DETECTION_LIMIT,
            flagging: Flagging::default(),
            connect: ConnectOptions::default(),
            solve: SolveOptions::default(),
        }
    }
}

impl FringeOptions {
    /// frifit as it ran: every switch of [`DEFECTS`] on.
    pub fn legacy() -> FringeOptions {
        let mut o = FringeOptions::default();
        for d in &DEFECTS {
            (d.apply)(&mut o);
        }
        o
    }
    /// Turn on the defects with these ids.
    pub fn enable_legacy(&mut self, ids: &[&str]) -> doppio_core::Result<()> {
        for id in ids {
            let d = DEFECTS
                .iter()
                .find(|d| d.id == *id)
                .ok_or_else(|| doppio_core::Error::Missing(format!("frifit defect \"{id}\"")))?;
            (d.apply)(self);
        }
        Ok(())
    }
}

/// One frifit defect with a switch.
#[derive(Clone, Copy, Debug)]
pub struct Defect {
    pub id: &'static str,
    pub title: &'static str,
    /// `file:line` in frifit 622de0c.
    pub location: &'static str,
    pub effect: &'static str,
    pub apply: fn(&mut FringeOptions),
}

pub static DEFECTS: [Defect; 7] = [
    Defect {
        id: "no-detection-limit",
        title: "Every lag peak taken for a fringe, however low, and no search in fringe rate: noise gives a delay anywhere in the lag window",
        location: "frilib.py:1586-1612",
        effect: "on a source that is not detected every interval still yields a delay and a phase, which the flagging keeps and the phase connection joins (fit.rs, fringe.rs; nothing changes on GR035, where every fringe is detected)",
        apply: |o| {
            o.min_detection = 0.0;
            o.fit.rate_search = crate::fit::RateSearch::Never;
        },
    },
    Defect {
        id: "flag-tenth",
        title: "Outlier flagging drops the lowest tenth of one-class SVM decision values, outliers or not",
        location: "frilib.py:1834-1845",
        effect: "a tenth of the points of every baseline and source flagged, rounded up: 95 -> 85 (J1232-0224), 70 -> 63 (MEX), 10 -> 9 (CAL5), 5 -> 4 (J1222+0413) on T6Zc (tests/frifit.rs)",
        apply: |o| o.flagging = Flagging::LegacySvm,
    },
    Defect {
        id: "kalman-state-phase",
        title: "The wrapped Kalman filter's smoothed state reported as the measured phase",
        location: "frilib.py:2023-2028",
        effect: "phase replaced by its filtered estimate: measured minus reported up to 0.96 rad (rms 0.12) on T6Zc MEX, 0.08 rad (rms 0.01) on J1232-0224; 0.65 and 0.24 rad with the ionosphere in the correlator model (tests/frifit.rs)",
        apply: |o| o.connect.legacy_state_phase = true,
    },
    Defect {
        id: "peak-wrap",
        title: "A fringe in the first lag takes its left neighbour from the last lag (numpy index -1)",
        location: "frilib.py:193",
        effect: "only for a delay at the edge of the lag window (+-B/2 lags); off, such a scan is refused",
        apply: |o| o.fit.legacy_peak_wrap = true,
    },
    Defect {
        id: "half-turn-ambiguity",
        title: "Phase ambiguities searched in steps of pi, the minima of the dirty image included, by unweighted residual norm",
        location: "solve.py:2159-2168",
        effect: "an odd step puts the solution on a minimum of the dirty image; with two baselines every combination fits exactly and the choice is rounding noise (tests/frifit.rs)",
        apply: |o| o.solve.legacy_half_turn = true,
    },
    Defect {
        id: "sigma-unweighted-radians",
        title: "Least-squares errors from the unweighted residual sum of squares in radians, not cycles",
        location: "solve.py:1687-1688",
        effect: "formal errors 2 pi times too large for equal weights, otherwise also mis-scaled by the weights (solve.rs, synthetic)",
        apply: |o| o.solve.legacy_sigma = true,
    },
    Defect {
        id: "gauss-sigma-third",
        title: "Imaging errors: the fitted Gaussian width, a standard deviation, divided by 2 sqrt(2 ln 2) as if it were a FWHM, and by 3 without a reason",
        location: "solve.py:1773-1774",
        effect: "image-solution errors 1/7.06 of the fitted width, which is the resolution of the array and no error of the position (solve.rs, synthetic)",
        apply: |o| o.solve.legacy_gauss_third = true,
    },
];
