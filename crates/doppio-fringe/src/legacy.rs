//! frifit's defects, each behind a switch, as [`doppio::legacy`] does for pypride.
//!
//! Locations are in frifit commit 622de0c (2015-08-14), the code the 2016 Mars Express paper was
//! processed with. Effects were measured by the tests named in `effect` on GR035 data (T6Zc,
//! sub-band 5) and on the synthetic cases of `tools/oracle/fringe_frifit.py`.

use crate::connect::ConnectOptions;
use crate::fit::FitOptions;
use crate::flag::Flagging;
use crate::solve::SolveOptions;

/// Every option of the fringe chain: fit, flag, connect, solve.
#[derive(Clone, Debug, Default)]
pub struct FringeOptions {
    pub fit: FitOptions,
    pub flagging: Flagging,
    pub connect: ConnectOptions,
    pub solve: SolveOptions,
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
        id: "flag-tenth",
        title: "Outlier flagging drops the lowest tenth of one-class SVM decision values, outliers or not",
        location: "frilib.py:1834-1845",
        effect: "exactly 10% of the points of every baseline and source flagged: 95 -> 85 (J1232-0224), 70 -> 63 (MEX) on T6Zc (tests/frifit.rs)",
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
        id: "ambiguity-window-required",
        title: "Without a window on the offset the ambiguity search keeps nothing and returns the phases unchanged",
        location: "solve.py:2162",
        effect: "no search at all for ad_max=None (frifit's GR035 call passed a window)",
        apply: |o| o.solve.legacy_window_required = true,
    },
    Defect {
        id: "sigma-unweighted-radians",
        title: "Least-squares errors from the unweighted residual sum of squares in radians, not cycles",
        location: "solve.py:1687-1688",
        effect: "formal errors 2 pi times too large for equal weights, otherwise also mis-scaled by the weights",
        apply: |o| o.solve.legacy_sigma = true,
    },
    Defect {
        id: "gauss-sigma-third",
        title: "Imaging errors: the Gaussian width divided by 3 without a reason",
        location: "solve.py:1773-1774",
        effect: "image-solution errors a third of the fitted width",
        apply: |o| o.solve.legacy_gauss_third = true,
    },
];
