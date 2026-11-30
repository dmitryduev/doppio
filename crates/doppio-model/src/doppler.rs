//! Doppler: the frequency ratio as the exact time derivative of the light-time equation.
//!
//! One leg (emitter at `t_e`, receiver at `t_r`, `n` = unit vector emitter -> receiver):
//! differentiating `t_r - t_e = rho/c + RLT(t_e, t_r)` with every body moving gives
//!
//! ```text
//! dt_e/dt_r = [1 - n.V_r/c - dRLT/dt_r] / [1 - n.V_e/c + dRLT/dt_e]
//! ```
//!
//! Legs are chained (2/3-way: transmitter -> spacecraft -> receiver) and multiplied by the rates
//! of the two station clocks against TDB; the spacecraft's proper time cancels in 2/3-way and
//! enters 1-way. The count-interval average (what closed-loop receivers measure; PRIDE Fdets are
//! instantaneous values at their time tag, see docs/verification/gr035_doppler.md)
//! is the Gauss-Legendre quadrature of the instantaneous ratio over the count interval, never the
//! difference of two absolute light times (0.3 ps of f64 granularity is 2.5 mHz at 1 s, X band).

use doppio_core::constants::{C, L_C};
use doppio_core::{Ephemeris, Epoch, Error, Ramp, Result, State, Tt, Utc, Vec3, Worldline};

use crate::ModelOptions;
use crate::clock::{clock_rate, proper_time_rate};
use crate::lighttime::{LightTime, solve_emission};
use crate::quad::gauss_legendre;
use crate::shapiro::{legacy_z_sh_sum, shapiro_rates_sum};
use crate::terrestrial::{StationEvent, Terrestrial};

/// `dt_e/dt_r` of a solved leg: emission-epoch interval per reception-epoch interval (TDB).
pub fn leg_rate(lt: &LightTime, eph: &dyn Ephemeris, opts: &ModelOptions) -> Result<f64> {
    let d = lt.receiver.pos - lt.emitter.pos;
    let n = d / (d.norm() * C);
    let (ne, nr) = (n.dot(lt.emitter.vel), n.dot(lt.receiver.vel));
    if opts.legacy_shapiro_rate_bracket {
        // vintlib.py:17336: (1 + z_sh) (1 + n_b.V_1/c) / (1 + n_b.V_0/c), n_b = receiver -> emitter
        let z = legacy_z_sh_sum(eph, opts, &lt.emitter, lt.t_emit, &lt.receiver, lt.t_recv)?;
        return Ok((1.0 + z) * (1.0 - nr) / (1.0 - ne));
    }
    let (de, dr) = shapiro_rates_sum(eph, opts, &lt.emitter, lt.t_emit, &lt.receiver, lt.t_recv)?;
    Ok((1.0 - nr - dr) / (1.0 - ne + de))
}

/// One-way link: spacecraft -> station.
#[derive(Clone, Debug)]
pub struct OneWay {
    /// Received / transmitted frequency: received on the station clock, transmitted in the
    /// spacecraft's proper time.
    pub ratio: f64,
    pub down: LightTime,
    /// The reception event.
    pub rx: StationEvent,
}

/// Two- or three-way link: transmitting station -> spacecraft -> receiving station.
#[derive(Clone, Debug)]
pub struct ThreeWay {
    /// d(transmitter clock)/d(receiver clock): received / transmitted frequency, without the
    /// transponder turnaround ratio.
    pub ratio: f64,
    pub up: LightTime,
    pub down: LightTime,
    /// The transmission event (its `tt` is the transmit epoch on the transmitter's clock).
    pub tx: StationEvent,
    /// The reception event.
    pub rx: StationEvent,
}

impl ThreeWay {
    /// Receiver clock reading minus transmitter clock reading [s] (round-trip time in station
    /// time), formed from the light times and the small TDB-TT terms.
    pub fn round_trip(&self) -> f64 {
        self.up.total + self.down.total - (self.rx.tdb_minus_tt - self.tx.tdb_minus_tt)
    }
    /// Transmit epoch on the transmitting station's UTC clock.
    pub fn utc_tx(&self) -> Epoch<Utc> {
        self.tx.tt.to_utc()
    }
}

/// BCRS state of the receiver for the down leg; with `legacy_receiver_velocity` the velocity of
/// vintlib.py:17172-17174 (element-wise square of the station velocity, `L_C` over `c^2`).
fn receiver_state(ev: &StationEvent, opts: &ModelOptions) -> State {
    let mut s = ev.state();
    if opts.legacy_receiver_velocity {
        let (c2, g, v) = (C * C, &ev.earth, ev.gcrs.vel);
        let t = v * (1.0 - g.pot / c2 - L_C) - g.vel * (g.vel.dot(v) / (2.0 * c2));
        let f = |vi: f64| 1.0 - (g.pot + 0.5 * vi * vi - L_C) / c2;
        s.vel = g.vel + Vec3::new(t.x * f(v.x), t.y * f(v.y), t.z * f(v.z));
    }
    s
}

/// Instantaneous one-way frequency ratio for reception at the station clock reading `tt_rx` (TT).
pub fn one_way(sc: &dyn Worldline, rx: &Terrestrial, tt_rx: Epoch<Tt>) -> Result<OneWay> {
    let (eph, opts) = (rx.eph, rx.opts);
    let ev = rx.at_tt(tt_rx)?;
    let down = solve_emission(sc, receiver_state(&ev, opts), ev.tdb, eph, opts)?;
    let ratio = proper_time_rate(&down.emitter, down.t_emit, eph, opts)? * leg_rate(&down, eph, opts)?
        / clock_rate(&ev, &rx.clock, eph, opts)?;
    Ok(OneWay { ratio, down, rx: ev })
}

/// Instantaneous two-way (`tx` and `rx` the same station) or three-way frequency ratio for
/// reception at the receiver's clock reading `tt_rx` (TT).
pub fn three_way(tx: &Terrestrial, sc: &dyn Worldline, rx: &Terrestrial, tt_rx: Epoch<Tt>) -> Result<ThreeWay> {
    let (eph, opts) = (rx.eph, rx.opts);
    let ev_rx = rx.at_tt(tt_rx)?;
    let down = solve_emission(sc, receiver_state(&ev_rx, opts), ev_rx.tdb, eph, opts)?;
    let up = solve_emission(tx, down.emitter, down.t_emit, eph, opts)?;
    let ev_tx = tx.at_tdb(up.t_emit)?;
    let ratio = clock_rate(&ev_tx, &tx.clock, eph, opts)? * leg_rate(&up, eph, opts)? * leg_rate(&down, eph, opts)?
        / clock_rate(&ev_rx, &rx.clock, eph, opts)?;
    Ok(ThreeWay { ratio, up, down, tx: ev_tx, rx: ev_rx })
}

/// The uplink of a 2/3-way link: transmitted frequency history and transponder turnaround ratio.
#[derive(Clone, Copy, Debug)]
pub struct Uplink<'a> {
    /// Transmitter frequency [Hz] on the transmitting station's UTC clock.
    pub ramp: &'a Ramp,
    /// Transponder turnaround ratio M2 (880/749 for X up / X down).
    pub turnaround: f64,
}

/// Instantaneous received frequency [Hz] of a 2/3-way link: `M2 * f_T(UTC_tx) * ratio`, the
/// uplink frequency evaluated at the transmit epoch on the transmitting station's UTC clock.
pub fn received_frequency(link: &ThreeWay, uplink: &Uplink) -> Result<f64> {
    Ok(uplink.turnaround * uplink.ramp.freq(link.utc_tx())? * link.ratio)
}

/// Mean received frequency [Hz] of a 2/3-way link over the count interval
/// `[tt_mid - count/2, tt_mid + count/2]` of the receiver's clock.
///
/// The transmitter-clock interval that maps onto the count interval is the `nodes`-point
/// Gauss-Legendre quadrature of the instantaneous ratio (smooth, so a few nodes are exact); the
/// cycles transmitted in it are the exact integral of the piecewise-linear ramp, so ramps and
/// retunes inside the interval are handled exactly. For an unramped carrier this is the
/// quadrature of the instantaneous frequency.
pub fn three_way_averaged(
    tx: &Terrestrial,
    sc: &dyn Worldline,
    rx: &Terrestrial,
    tt_mid: Epoch<Tt>,
    count: f64,
    nodes: usize,
    uplink: &Uplink,
) -> Result<f64> {
    let start = three_way(tx, sc, rx, tt_mid - 0.5 * count)?;
    let mut dt_tx = 0.0;
    for (x, w) in gauss_legendre(nodes) {
        dt_tx += w * three_way(tx, sc, rx, tt_mid + 0.5 * count * x)?.ratio;
    }
    Ok(uplink.turnaround * ramp_cycles(uplink.ramp, start.utc_tx(), 0.5 * count * dt_tx)? / count)
}

/// Mean one-way frequency ratio over the count interval `[tt_mid - count/2, tt_mid + count/2]`
/// of the receiver's clock (multiply by the spacecraft's proper transmit frequency).
// ponytail: constant on-board frequency only; a 1-way ramp table (USO drift, tagged in TDB at the
// spacecraft) needs the same cycle-integral treatment as the uplink ramp
pub fn one_way_averaged(
    sc: &dyn Worldline,
    rx: &Terrestrial,
    tt_mid: Epoch<Tt>,
    count: f64,
    nodes: usize,
) -> Result<f64> {
    let mut mean = 0.0;
    for (x, w) in gauss_legendre(nodes) {
        mean += 0.5 * w * one_way(sc, rx, tt_mid + 0.5 * count * x)?.ratio;
    }
    Ok(mean)
}

/// Cycles transmitted during `dt` seconds starting at `start`: the exact integral of the
/// piecewise-linear ramp. `dt` is used at full f64 precision (an epoch difference would lose
/// 0.1 cycle at X band): only the deviation from the frequency at `start` is integrated piecewise.
pub fn ramp_cycles(ramp: &Ramp, start: Epoch<Utc>, dt: f64) -> Result<f64> {
    let f_start = ramp.freq(start)?;
    let segs = ramp.segments();
    let gap = |t: Epoch<Utc>| Error::out_of_range("ramp table", format!("no uplink frequency at {t}"));
    let (mut cycles, mut t, mut left) = (f_start * dt, start, dt);
    loop {
        let i = segs.partition_point(|s| s.start <= t).checked_sub(1).ok_or_else(|| gap(t))?;
        let s = &segs[i];
        let room = s.end.since(t);
        if room < 0.0 || (room == 0.0 && left > 0.0) {
            return Err(gap(t));
        }
        let span = left.min(room);
        cycles += (s.f0 + s.rate * t.since(s.start) - f_start) * span + 0.5 * s.rate * span * span;
        left -= span;
        if left <= 0.0 {
            return Ok(cycles);
        }
        t = s.end;
    }
}
