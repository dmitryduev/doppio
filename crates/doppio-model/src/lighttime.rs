//! Light-time solution in the BCRS between two worldlines, relativistic (Shapiro) terms of every
//! gravitating body inside the Newton iteration.
//!
//! `t_r - t_e = |X_r(t_r) - X_e(t_e)|/c + sum_b RLT_b`, with each body evaluated at the emission
//! epoch for the emitter end and at the reception epoch for the receiver end (Moyer 2000,
//! eq. 8-55; see [`crate::shapiro`]).

use doppio_core::constants::C;
use doppio_core::{Body, Ephemeris, Epoch, Error, Result, State, Tdb, Worldline};

use crate::ModelOptions;
use crate::shapiro::shapiro_terms;

const MAX_ITER: usize = 12;

/// One solved leg. All epochs TDB, states BCRS.
#[derive(Clone, Debug)]
pub struct LightTime {
    pub t_emit: Epoch<Tdb>,
    pub t_recv: Epoch<Tdb>,
    /// State of the emitter at `t_emit`.
    pub emitter: State,
    /// State of the receiver at `t_recv`.
    pub receiver: State,
    /// `|X_r - X_e|/c` [s].
    pub geometric: f64,
    /// Relativistic light-time term of each body [s].
    pub shapiro: Vec<(Body, f64)>,
    /// `t_recv - t_emit` [s] = `geometric` + sum of `shapiro`.
    pub total: f64,
}

impl LightTime {
    /// Sum of the relativistic terms [s].
    pub fn relativistic(&self) -> f64 {
        self.shapiro.iter().map(|&(_, x)| x).sum()
    }
}

/// Down-leg: given the reception event (`recv` at `t_recv`), find the emission epoch on `emitter`.
pub fn solve_emission(
    emitter: &dyn Worldline,
    recv: State,
    t_recv: Epoch<Tdb>,
    eph: &dyn Ephemeris,
    opts: &ModelOptions,
) -> Result<LightTime> {
    let mut lt = (recv.pos - emitter.state(t_recv)?.pos).norm() / C;
    solve(opts, &mut lt, |lt| {
        let t_emit = t_recv - lt;
        let e = emitter.state(t_emit)?;
        let d = recv.pos - e.pos;
        // d(rho)/d(lt) = +n.V_e: an earlier emission moves the emitter back along its velocity
        let slope = 1.0 - d.dot(e.vel) / (d.norm() * C);
        Ok((leg(eph, opts, e, t_emit, recv, t_recv)?, slope))
    })
}

/// Up-leg: given the emission event (`emit` at `t_emit`), find the reception epoch on `receiver`.
pub fn solve_reception(
    emit: State,
    t_emit: Epoch<Tdb>,
    receiver: &dyn Worldline,
    eph: &dyn Ephemeris,
    opts: &ModelOptions,
) -> Result<LightTime> {
    let mut lt = (receiver.state(t_emit)?.pos - emit.pos).norm() / C;
    solve(opts, &mut lt, |lt| {
        let t_recv = t_emit + lt;
        let r = receiver.state(t_recv)?;
        let d = r.pos - emit.pos;
        let slope = 1.0 - d.dot(r.vel) / (d.norm() * C);
        Ok((leg(eph, opts, emit, t_emit, r, t_recv)?, slope))
    })
}

fn leg(
    eph: &dyn Ephemeris,
    opts: &ModelOptions,
    emitter: State,
    t_emit: Epoch<Tdb>,
    receiver: State,
    t_recv: Epoch<Tdb>,
) -> Result<LightTime> {
    let geometric = (receiver.pos - emitter.pos).norm() / C;
    let shapiro = shapiro_terms(eph, opts, emitter.pos, t_emit, receiver.pos, t_recv)?;
    let total = geometric + shapiro.iter().map(|&(_, x)| x).sum::<f64>();
    Ok(LightTime { t_emit, t_recv, emitter, receiver, geometric, shapiro, total })
}

/// Newton on `f(lt) = lt - geometric(lt) - RLT(lt)`; `eval` returns the leg for a trial light
/// time and `df/d(lt)` (the 1e-12 contribution of d(RLT)/dt to the slope is left to the iteration).
fn solve(opts: &ModelOptions, lt: &mut f64, eval: impl Fn(f64) -> Result<(LightTime, f64)>) -> Result<LightTime> {
    let mut last = None;
    for _ in 0..MAX_ITER {
        let (l, slope) = eval(*lt)?;
        let step = (*lt - l.total) / slope;
        *lt -= step;
        // a light time is only resolved to ulp(L) (1.1e-13 s at 700 s), and so is rho/c
        if step.abs() <= opts.light_time_tol.max(2.0 * f64::EPSILON * lt.abs()) {
            return Ok(eval(*lt)?.0);
        }
        last = Some((step.abs(), l.emitter.pos.norm() + l.receiver.pos.norm()));
    }
    // Barycentric positions in metres resolve rho/c only to a few eps (|r1| + |r2|) / c (4e-13 s at
    // 5 au, more for an interpolated table): an iteration that ends jittering inside that band has
    // converged as far as f64 coordinates allow, whatever the requested tolerance.
    if let Some((step, reach)) = last
        && step <= 8.0 * f64::EPSILON * reach / C
    {
        return Ok(eval(*lt)?.0);
    }
    Err(Error::Convergence(format!("light time not converged after {MAX_ITER} iterations (last value {lt} s)")))
}
