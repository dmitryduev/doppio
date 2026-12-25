//! The solutions of one station in one band over the scans of a calibrator ([`crate::antenna`]),
//! connected in phase and carried to other times and frequencies: what phase referencing applies
//! to the sources between the calibrator scans.
//!
//! Connection. A phase is known to a whole number of turns. Between two scans the rates say how
//! far it went: from the phase of the first scan the mean of the two rates predicts the phase of
//! the second, and the number of turns is the one that brings the measured phase nearest to the
//! prediction. That choice is unique only while the prediction is good to well under half a turn.
//! Its error is that of the two phases and of the rates over the gap; a gap is refused as
//! [`Link::NotUnique`] when what is left over plus [`ConnectOptions::sigmas`] times that error
//! reaches half a turn, and as a [`Link::Jump`] when what is left over is more than
//! [`ConnectOptions::max_jump`], which the rates do not explain (a phase slip, or an atmosphere
//! faster than the cycle). Nothing is interpolated across a refused gap.
//!
//! A gap that two scans leave open is then put to the whole run ([`crate::whole`]): all the scans
//! of the station together know its rate far better than two, and the turns of all open gaps are
//! decided together where they are unique. What two scans decided stays as it is, unless the run
//! sees rates scatter more than the fits predict. A gap that two scans would not have bridged
//! with those errors is put to the run as well, even if the pairs left no gaps open.
//!
//! With fewer than [`whole::FEWEST`] scans there is no run to ask, and nothing in the phases tells
//! a wrong turn. The errors of the rates hold the noise of the scans alone, while a phase that
//! walks (the atmosphere) tilts every scan. So a gap of such a run is bridged only where the
//! prediction also survives a walk of [`WANDER`] ([`Gap::wander`]), or the stiffness that is
//! stated; else it is [`Link::NotUnique`].
//!
//! Transfer. Inside a connected gap the phase at the reference frequency and the delay go linearly
//! from one solution to the next (in a gap that the whole run bridged the error of that phase
//! grows with the gap, by what the run found the phase to do between scans, and in a run of fewer than
//! [`whole::FEWEST`] scans by a walk: [`Series::between`]); inside a scan next to a refused gap, and in the outer halves of
//! the first and the last scan, they follow the rate of that scan. At another frequency of the band
//! the phase is `psi(t) - 2 pi (nu - nu_ref) tau(t)`: a nanosecond is 36 degrees over 100 MHz, and
//! a narrow line need not sit at the reference frequency.

use std::f64::consts::{PI, TAU};

use crate::whole::{self, Given, Stiffness, Whole};

/// One solution of a station: [`crate::antenna::Station`] with the extent of its scan.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Point {
    /// The epoch of the solution [s], and the first and the last time of its scan.
    pub time: f64,
    pub start: f64,
    pub stop: f64,
    /// Phase [rad] at the reference frequency; after [`Series::connect`] continuous across the
    /// connected gaps.
    pub phase: f64,
    /// Delay [s] and delay rate [s/s].
    pub delay: f64,
    pub rate: f64,
    pub sigma_phase: f64,
    pub sigma_delay: f64,
    pub sigma_rate: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ConnectOptions {
    /// How many standard deviations of the predicted phase must fit within half a turn, together
    /// with what the prediction leaves over.
    pub sigmas: f64,
    /// The most the measured phase may differ from the predicted one [rad].
    pub max_jump: f64,
    /// Gaps that two scans leave open are decided from the whole run where it decides them
    /// ([`crate::whole`]): the turns that are unique by a chi-square of `4 sigmas^2` against the
    /// next best ones, for every stiffness the run allows.
    pub whole: bool,
    /// The stiffness of the phase over the run, where it is stated; estimated from the run where
    /// it is not.
    pub stiffness: Option<Stiffness>,
}

/// The walk of the phase between two stations that a run too short to show it is taken to have:
/// the variance of the delay per second [s^2/s], for 30 ps in the square root of an hour at each
/// of the two. The rate over a scan of a minute then wanders by 1e-13, what a wet troposphere does.
pub const WANDER: f64 = 2.0 * 30e-12 * 30e-12 / 3600.0;

/// The variance of the rate fitted to a phase that walks by `diffusion` [s^2/s] over a scan of
/// `length` seconds: a line through a random walk has the slope variance `6 D / (5 T)`.
fn tilt(diffusion: f64, length: f64) -> f64 {
    1.2 * diffusion / length
}

/// The walk to allow for in a run too short to be asked: [`WANDER`], or more where its rates
/// differ from scan to scan by more than two errors of that.
fn bound(points: &[Point]) -> f64 {
    let (mut sum, mut n) = (0.0, 0);
    for pair in points.windows(2) {
        let scale: f64 = pair.iter().map(|p| tilt(1.0, p.stop - p.start)).sum();
        let seen = (pair[1].rate - pair[0].rate).powi(2) / scale;
        if seen.is_finite() {
            sum += seen;
            n += 1;
        }
    }
    WANDER.max(sum / f64::from(n.max(1)) / 4.0)
}

/// What a run too short to be asked is allowed for.
pub(crate) fn unseen(points: &[Point], stiffness: Option<Stiffness>) -> Unseen {
    match stiffness {
        Some(s) => Unseen::Stated(s, whole::median(points.windows(2).map(|p| p[1].time - p[0].time).collect())),
        None => Unseen::Walk(bound(points)),
    }
}

impl Unseen {
    /// What the phase does beyond the errors of the fits, as an error [rad] of the phase that the
    /// rates of two scans of these lengths predict `gap` seconds on.
    ///
    /// The mean of two rates that are off by the tilt of their scans is off over the gap by
    /// `gap / 2` times both. What the phase walks between the scans adds nothing to that: it goes
    /// with the half of each scan that is next to the gap, which has tilted the rate already.
    pub(crate) fn allowance(&self, freq: f64, gap: f64, scans: [f64; 2]) -> f64 {
        match *self {
            Unseen::Walk(diffusion) => PI * freq * gap * scans.map(|t| tilt(diffusion, t)).iter().sum::<f64>().sqrt(),
            // (the rate walks: the mean of its ends leaves a quarter of the variance of a prediction)
            Unseen::Stated(s, cycle) => {
                (s.walk * s.walk / 4.0 * (gap / cycle).powi(3) + 2.0 * s.scatter * s.scatter).sqrt()
            }
        }
    }
}

/// The walk of the phase between two stations [s^2/s] that short runs show together: the rates of
/// the stations of one band (`series`, all against one reference station) differ from scan to
/// scan by their errors and by the tilt of the scans, and so do the phases from what the rates
/// predict, where the gap is short enough for [`WANDER`] to keep that within half a turn (bridged
/// or not: to leave out those that miss by more would make the walk too small). Every station
/// is taken to walk alike, the reference too, whose share all of them have. The mean of the variance over a flat
/// distribution of its root from 0 to twice that of [`WANDER`], weighted by the likelihood: with few
/// rates, or with rates too noisy to say, near [`WANDER`], and never zero.
pub fn walk(series: &[&Series]) -> f64 {
    // the changes of rate, and the misses of the phase [s], between two scans: each with the
    // variance that a unit walk of one station gives it, and per station the value and its variance
    // by the fits
    type Pair = ((u64, u64, bool), f64, Vec<(f64, f64)>);
    let mut pairs: Vec<Pair> = Vec::new();
    for (s, (pair, gap)) in series.iter().flat_map(|s| s.points.windows(2).zip(&s.gaps).map(move |g| (s, g))) {
        let (length, turn) = (pair[1].time - pair[0].time, TAU * s.freq);
        let scale: f64 = pair.iter().map(|p| tilt(0.5, p.stop - p.start)).sum();
        let rates = (pair[1].rate - pair[0].rate, pair[0].sigma_rate.powi(2) + pair[1].sigma_rate.powi(2));
        let phases = (gap.remainder / turn, (gap.sigma / turn).powi(2));
        // (the mean of the two rates is off by half of what their difference is, over the gap)
        let over = scale * length * length / 4.0;
        let told = !not_within_half_a_turn(3.0 * turn * (2.0 * WANDER * over).sqrt());
        for (phase, scale, row) in [(false, scale, rates), (true, over, phases)] {
            if !(scale.is_finite() && row.0.is_finite() && row.1.is_finite()) || (phase && !told) {
                continue;
            }
            let key = (pair[0].time.to_bits(), pair[1].time.to_bits(), phase);
            match pairs.iter_mut().find(|p| p.0 == key) {
                Some(p) => p.2.push(row),
                None => pairs.push((key, scale, vec![row])),
            }
        }
    }
    // -2 ln of the likelihood: every station has its own share and that of the reference
    let cost = |diffusion: f64| -> f64 {
        let of = |(_, scale, rows): &Pair| {
            let share = diffusion * scale;
            let [one, all, square, log] = rows.iter().fold([0.0; 4], |[one, all, square, log], (d, v)| {
                let own = v + share;
                [one + 1.0 / own, all + d / own, square + d * d / own, log + own.ln()]
            });
            let common = 1.0 + share * one;
            log + common.ln() + square - share * all * all / common
        };
        pairs.iter().map(of).sum()
    };
    const STEPS: usize = 200;
    let steps: Vec<(f64, f64)> = (0..STEPS)
        .map(|k| {
            let diffusion = WANDER * (2.0 * (k as f64 + 0.5) / STEPS as f64).powi(2);
            (diffusion, cost(diffusion))
        })
        .collect();
    let least = steps.iter().map(|s| s.1).fold(f64::INFINITY, f64::min);
    let (sum, norm) = steps.iter().fold((0.0, 0.0), |(sum, norm), (diffusion, cost)| {
        let weight = (-(cost - least) / 2.0).exp();
        (sum + weight * diffusion, norm + weight)
    });
    let mean = sum / norm;
    if mean.is_finite() { mean } else { WANDER }
}

impl Default for ConnectOptions {
    fn default() -> ConnectOptions {
        ConnectOptions { sigmas: 3.0, max_jump: PI / 2.0, whole: true, stiffness: None }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Link {
    Connected,
    /// The number of turns over the gap is not unique: the rates are not known well enough for a
    /// gap this long.
    NotUnique,
    /// The phase is not where the rates put it.
    Jump,
}

/// What stands between two consecutive solutions.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Gap {
    pub link: Link,
    /// Whole turns between the two phases as they were measured, each within half a turn of zero:
    /// what the connection adds to the second.
    pub turns: f64,
    /// Measured minus predicted phase of the second solution [rad], within `-pi..pi`: what the
    /// two scans say, also where the whole run decided the gap (with turns of its own).
    pub remainder: f64,
    /// One-sigma error of the prediction [rad], from the errors of the fits.
    pub sigma: f64,
    /// What a run of fewer than [`whole::FEWEST`] scans allows for on top of `sigma` [rad]: a walk
    /// of [`WANDER`] (or more, where the rates show more), or the stiffness that is stated.
    /// Zero in a longer run, which finds out by itself.
    pub wander: f64,
}

/// Why there is no phase at a time.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Refused {
    /// Before the first or after the last scan of the calibrator (or there is none).
    Outside,
    /// In a gap that is not connected.
    Unconnected,
}

/// A station at one time: its phase [rad] at the reference frequency of the band, its delay [s],
/// and their one-sigma errors.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Value {
    pub phase: f64,
    pub delay: f64,
    pub sigma_phase: f64,
    pub sigma_delay: f64,
}

/// The solutions of one station in one band, in time order.
#[derive(Clone, Debug, PartialEq)]
pub struct Series {
    /// The frequency the phases are at [Hz].
    pub freq: f64,
    pub points: Vec<Point>,
    /// `gaps[k]` stands between `points[k]` and `points[k + 1]`.
    pub gaps: Vec<Gap>,
    /// What the whole run made of the gaps that two scans left open; `None` where it was not
    /// asked ([`ConnectOptions::whole`]).
    pub whole: Option<Whole>,
    /// What the phase is taken to do inside the gaps of a run of fewer than [`whole::FEWEST`]
    /// scans; `None` for a longer run, which finds out by itself.
    pub short: Option<Unseen>,
}

/// What the phase does between scans that are too few to show it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Unseen {
    /// It walks with this variance of the delay per second [s^2/s]: what the gaps were allowed
    /// ([`Series::connect`]), or what [`walk`] finds over several stations.
    Walk(f64),
    /// The stiffness that was stated, and the cycle [s] it is for.
    Stated(Stiffness, f64),
}

/// Times are compared to this [s]: the last integration of a scan is in the scan.
const EDGE: f64 = 1e-6;

/// Whether what a phase misses by plus the sigmas of its prediction [rad] reaches half a turn. A
/// number that is not one does: an error that is not known decides nothing.
fn not_within_half_a_turn(reach: f64) -> bool {
    reach.is_nan() || reach >= PI
}

impl Series {
    /// Order the solutions in time and connect their phases.
    pub fn connect(freq: f64, mut points: Vec<Point>, opt: &ConnectOptions) -> Series {
        points.sort_by(|a, b| a.time.total_cmp(&b.time));
        // (the phases as they were measured, for the whole run)
        let measured = if opt.whole { points.clone() } else { Vec::new() };
        let mut gaps = Vec::with_capacity(points.len().saturating_sub(1));
        let short = (points.len() < whole::FEWEST).then(|| unseen(&points, opt.stiffness));
        // the turns the phase of the solution before has been moved by
        let mut carried = 0.0;
        for k in 1..points.len() {
            let (a, b) = (points[k - 1], points[k]);
            let gap = b.time - a.time;
            let predicted = a.phase - TAU * freq * gap * (a.rate + b.rate) / 2.0;
            let turns = ((predicted - b.phase) / TAU).round();
            let remainder = b.phase + TAU * turns - predicted;
            let rates = PI * freq * gap * a.sigma_rate.hypot(b.sigma_rate);
            let sigma = a.sigma_phase.hypot(b.sigma_phase).hypot(rates);
            let wander = short.map_or(0.0, |s| s.allowance(freq, gap, [a.stop - a.start, b.stop - b.start]));
            // (numbers that are not numbers decide nothing)
            let link = if not_within_half_a_turn(remainder.abs() + opt.sigmas * sigma.hypot(wander)) {
                Link::NotUnique
            } else if remainder.abs() > opt.max_jump {
                Link::Jump
            } else {
                Link::Connected
            };
            gaps.push(Gap { link, turns: turns - carried, remainder, sigma, wander });
            carried = if link == Link::Connected { turns } else { 0.0 };
            points[k].phase += TAU * carried;
        }
        let mut series = Series { freq, points, gaps, whole: None, short };
        if opt.whole {
            series.decide(&measured, opt);
        }
        series
    }

    /// RMS change of rate between scans in units of the error of that change. This can be
    /// real variation as well as noise. It can flag a dubious pair before any turns are fixed.
    /// Require at least as many independent scans as a whole-run fit.
    pub fn rate_scatter(&self) -> Option<f64> {
        let (mut sum, mut n) = (0.0, 0);
        for pair in self.points.windows(2) {
            let (a, b) = (pair[0], pair[1]);
            let sigma = a.sigma_rate.hypot(b.sigma_rate);
            if sigma.is_finite() && sigma > 0.0 && a.rate.is_finite() && b.rate.is_finite() {
                sum += ((b.rate - a.rate) / sigma).powi(2);
                n += 1;
            }
        }
        (n >= whole::FEWEST - 1).then(|| (sum / n as f64).sqrt())
    }

    /// Put the gaps that two scans left open to the whole run, and take what it decides.
    fn decide(&mut self, measured: &[Point], opt: &ConnectOptions) {
        let given = |gap: &Gap| match gap.link {
            Link::Connected => Given::Turns(gap.turns),
            Link::Jump => Given::Jump,
            Link::NotUnique => Given::Open,
        };
        let mut given: Vec<Given> = self.gaps.iter().map(given).collect();
        // A wrong turn fixed by a pair can make the run fit a rough phase and quite ordinary
        // rate errors. Screen those pairs *before* fixing the turns, even if every pair passed.
        // Real drift also separates rates, so this only hands the gap to the run. Its fit of
        // drift and measurement noise still determines the rate errors used in the search.
        let reopen = |given: &mut [Given], factor: f64| {
            let mut count = 0;
            for (k, gap) in self.gaps.iter().enumerate() {
                let (a, b) = (&measured[k], &measured[k + 1]);
                let rates = PI * self.freq * (b.time - a.time) * a.sigma_rate.hypot(b.sigma_rate);
                let sigma = a.sigma_phase.hypot(b.sigma_phase).hypot(factor * rates);
                if given[k] != Given::Open && not_within_half_a_turn(gap.remainder.abs() + opt.sigmas * sigma) {
                    given[k] = Given::Open;
                    count += 1;
                }
            }
            count
        };
        let mut reopened = self.rate_scatter().filter(|x| *x >= whole::RATES[1]).map_or(0, |x| reopen(&mut given, x));
        let mut whole = whole::decide(self.freq, measured, &given, opt);
        if whole.rates > 1.0 {
            let further = reopen(&mut given, whole.rates);
            if further > 0 {
                whole = whole::decide(self.freq, measured, &given, opt);
                reopened += further;
            }
        }
        whole.reopened = reopened;
        if whole.bridged + whole.jumps + whole.reopened > 0 {
            let mut carried = 0.0;
            for (k, gap) in self.gaps.iter_mut().enumerate() {
                if let Some(decided) = whole.gaps[k] {
                    gap.link = decided.link;
                    if decided.link != Link::NotUnique {
                        gap.turns = decided.turns;
                    }
                }
                carried = if gap.link == Link::Connected { carried + gap.turns } else { 0.0 };
                self.points[k + 1].phase = measured[k + 1].phase + TAU * carried;
            }
        }
        self.whole = Some(whole);
    }

    /// What the phase does between the two scans of a gap that the whole run bridged, beyond a
    /// straight line from one to the other [rad, one sigma], at the share `x` of the way: the
    /// stiffness that the run found says it. The phases of the two scans scatter by its scatter,
    /// and the phase wanders between them as it does over a cycle, by the power 1.5 of the length
    /// of the gap; it is taken to be off the line by as much as a phase that walks would be
    /// (`sqrt(x (1 - x))` of that), which is twice what a rate that walks leaves in the middle.
    /// Excess rate noise in the fitted model may also be a phase random walk during a scan.
    /// A line fitted over T seconds then has slope variance 6 D / (5 T) at phase diffusion D.
    /// Use that interpretation as a floor for the excursion, without adding the same process
    /// twice. An explicit stiffness opts out of that estimate.
    /// In a run of fewer than [`whole::FEWEST`] scans the phase does what [`Series::short`] says:
    /// a walk that is pinned at both scans is off the line by the variance `D L x (1 - x)`. Zero for a pair-only gap of a longer run.
    pub fn between(&self, gap: usize, x: f64) -> f64 {
        let length = self.points[gap + 1].time - self.points[gap].time;
        if let Some(short) = self.short {
            let variance = match short {
                Unseen::Walk(diffusion) => (TAU * self.freq).powi(2) * diffusion * length * x * (1.0 - x),
                Unseen::Stated(s, cycle) => {
                    s.walk * s.walk * (length / cycle).powi(3) * x * (1.0 - x)
                        + s.scatter * s.scatter * ((1.0 - x).powi(2) + x * x)
                }
            };
            return variance.max(0.0).sqrt();
        }
        let Some(whole) = self.whole.as_ref().filter(|w| w.gaps.get(gap).is_some_and(Option::is_some)) else {
            return 0.0;
        };
        let mut walk = whole.interpolation.walk * (length / whole.cycle).powf(1.5);
        if whole.rates > 1.0 && !whole.stated {
            let diffusion = |p: &Point| {
                (5.0 / 6.0)
                    * (p.stop - p.start)
                    * (TAU * self.freq * p.sigma_rate).powi(2)
                    * (whole.rates.powi(2) - 1.0)
            };
            let mean = (diffusion(&self.points[gap]) + diffusion(&self.points[gap + 1])) / 2.0;
            if mean.is_finite() {
                walk = walk.max((length * mean).sqrt());
            }
        }
        let variance =
            |walk: f64, scatter: f64| walk * walk * x * (1.0 - x) + scatter * scatter * ((1.0 - x).powi(2) + x * x);
        let fitted = whole.stiffness.walk * (length / whole.cycle).powf(1.5);
        variance(walk, whole.interpolation.scatter).max(variance(fitted, whole.stiffness.scatter)).max(0.0).sqrt()
    }

    /// How many gaps the whole run bridged, and how many it found to be jumps.
    pub fn by_run(&self) -> (usize, usize) {
        self.whole.as_ref().map_or((0, 0), |w| (w.bridged, w.jumps))
    }

    /// How many gaps are of this kind.
    pub fn count(&self, link: Link) -> usize {
        self.gaps.iter().filter(|g| g.link == link).count()
    }

    /// The phase of the station [rad] at `time` [s] and `freq` [Hz], and its one-sigma error.
    pub fn at(&self, time: f64, freq: f64) -> Result<(f64, f64), Refused> {
        let offset = TAU * (freq - self.freq);
        self.value(time).map(|v| (v.phase - offset * v.delay, v.sigma_phase.hypot(offset * v.sigma_delay)))
    }

    /// What [`Series::value`] at `time` is made of: for each of up to two solutions its index
    /// into `points`, the share of its phase and delay, and the seconds its rate is followed for.
    pub fn shares(&self, time: f64) -> Result<[(usize, f64, f64); 2], Refused> {
        let (first, last) = match (self.points.first(), self.points.last()) {
            (Some(first), Some(last)) => (first, last),
            _ => return Err(Refused::Outside),
        };
        if time < first.start - EDGE || time > last.stop + EDGE {
            return Err(Refused::Outside);
        }
        let along = |k: usize| [(k, 1.0, time - self.points[k].time), (k, 0.0, 0.0)];
        let k = self.points.partition_point(|p| p.time <= time);
        if k == 0 || k == self.points.len() {
            return Ok(along(k.saturating_sub(1)));
        }
        let (a, b) = (&self.points[k - 1], &self.points[k]);
        if self.gaps[k - 1].link != Link::Connected {
            return if time <= a.stop + EDGE {
                Ok(along(k - 1))
            } else if time >= b.start - EDGE {
                Ok(along(k))
            } else {
                Err(Refused::Unconnected)
            };
        }
        let x = (time - a.time) / (b.time - a.time);
        Ok([(k - 1, 1.0 - x, 0.0), (k, x, 0.0)])
    }

    /// The station at `time` [s].
    pub fn value(&self, time: f64) -> Result<Value, Refused> {
        let (first, last) = match (self.points.first(), self.points.last()) {
            (Some(first), Some(last)) => (first, last),
            _ => return Err(Refused::Outside),
        };
        if time < first.start - EDGE || time > last.stop + EDGE {
            return Err(Refused::Outside);
        }
        // within a scan, by its rate
        let along = |p: &Point| {
            let dt = time - p.time;
            Value {
                phase: p.phase - TAU * self.freq * dt * p.rate,
                delay: p.delay + dt * p.rate,
                sigma_phase: p.sigma_phase.hypot(TAU * self.freq * dt * p.sigma_rate),
                sigma_delay: p.sigma_delay.hypot(dt * p.sigma_rate),
            }
        };
        // the last solution at or before the time
        let k = self.points.partition_point(|p| p.time <= time);
        if k == 0 {
            return Ok(along(first));
        }
        if k == self.points.len() {
            return Ok(along(last));
        }
        let (a, b) = (&self.points[k - 1], &self.points[k]);
        if self.gaps[k - 1].link != Link::Connected {
            return if time <= a.stop + EDGE {
                Ok(along(a))
            } else if time >= b.start - EDGE {
                Ok(along(b))
            } else {
                Err(Refused::Unconnected)
            };
        }
        let x = (time - a.time) / (b.time - a.time);
        let mix = |a: f64, b: f64| (1.0 - x) * a + x * b;
        Ok(Value {
            phase: mix(a.phase, b.phase),
            delay: mix(a.delay, b.delay),
            sigma_phase: ((1.0 - x) * a.sigma_phase).hypot(x * b.sigma_phase).hypot(self.between(k - 1, x)),
            sigma_delay: ((1.0 - x) * a.sigma_delay).hypot(x * b.sigma_delay),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const NU: f64 = 8.4e9;

    /// The station of the tests: a clock 25 ns late that runs at `rate` and drifts.
    fn delay(t: f64, rate: f64) -> f64 {
        25e-9 + rate * t + 1e-17 * t * t
    }

    /// Solutions of 60 s scans every `cycle` seconds, with wrapped phases and the errors given.
    fn scans(n: usize, cycle: f64, rate: f64, sigma_phase: f64, sigma_rate: f64) -> Vec<Point> {
        (0..n)
            .map(|k| {
                let time = 30.0 + cycle * k as f64;
                Point {
                    time,
                    start: time - 30.0,
                    stop: time + 30.0,
                    phase: (-TAU * NU * delay(time, rate) + PI).rem_euclid(TAU) - PI,
                    delay: delay(time, rate),
                    rate: rate + 2e-17 * time,
                    sigma_phase,
                    sigma_delay: 1e-11,
                    sigma_rate,
                }
            })
            .collect()
    }

    fn wrap(x: f64) -> f64 {
        (x + PI).rem_euclid(TAU) - PI
    }

    /// A clock that turns the phase 2.5 times between scans is followed through its turns, and the
    /// phase is right between the scans and at a frequency away from the reference one.
    #[test]
    fn rates_carry_the_phase_across_the_turns() {
        // 1e-12 s/s at 8.4 GHz: 8.4 mHz, 2.5 turns in 300 s
        let series = Series::connect(NU, scans(8, 300.0, 1e-12, 0.02, 1e-14), &ConnectOptions::default());
        assert_eq!((series.count(Link::Connected), series.gaps.len()), (7, 7));
        assert!(series.gaps.iter().all(|g| g.turns == -3.0 || g.turns == -2.0), "{:?}", series.gaps);
        // the rate error over 300 s: pi nu dt sqrt(2) sigma = 0.11 rad; the drift leaves 1e-17 dt^2 / 4 of a delay
        assert!(series.gaps.iter().all(|g| (g.sigma - 0.115).abs() < 0.005 && g.remainder.abs() < 0.02));
        for (time, freq) in [(30.0, NU), (100.0, NU), (615.0, NU + 8e6), (1234.5, NU - 8e6), (2130.0, NU + 3e6)] {
            let (phase, sigma) = series.at(time, freq).unwrap();
            // linear between the scans: the drift is off by at most 1e-17 (150 s)^2 = 0.2 ps
            assert!(wrap(phase + TAU * freq * delay(time, 1e-12)).abs() < 0.015, "{time} {freq}: {phase}");
            assert!((0.01..0.03).contains(&sigma));
        }
        // applied at the reference frequency, the phase of a line 8 MHz away is off by 2 pi 8e6 x 25 ns
        let (center, edge) = (series.at(615.0, NU).unwrap().0, series.at(615.0, NU + 8e6).unwrap().0);
        assert!((wrap(center - edge) - wrap(TAU * 8e6 * delay(615.0, 1e-12))).abs() < 1e-3);
        assert!(wrap(center - edge).abs() > 1.0);
        // in the outer halves of the first and the last scan the rate of the scan is followed
        for time in [0.0, 10.0, 2140.0, 2160.0] {
            let (phase, _) = series.at(time, NU).unwrap();
            assert!(wrap(phase + TAU * NU * delay(time, 1e-12)).abs() < 1e-3, "{time}");
        }
        assert_eq!(series.at(-1.0, NU), Err(Refused::Outside));
        assert_eq!(series.at(2161.0, NU), Err(Refused::Outside));
        assert_eq!(Series::connect(NU, Vec::new(), &ConnectOptions::default()).at(0.0, NU), Err(Refused::Outside));
    }

    /// The same rate error over a cycle twelve times longer does not single out a number of turns:
    /// the gap is refused, and so is every time in it that is in neither scan. (The phase is stated
    /// not to wander: the errors of the fits are all there is.)
    #[test]
    fn a_cycle_too_long_for_the_rate_error_is_refused() {
        let still = Stiffness { walk: 0.0, scatter: 0.0 };
        let opt = ConnectOptions { stiffness: Some(still), ..Default::default() };
        let short = Series::connect(NU, scans(4, 300.0, 1e-12, 0.02, 1e-14), &opt);
        assert_eq!(short.count(Link::NotUnique), 0);
        let long = Series::connect(NU, scans(4, 3600.0, 1e-12, 0.02, 1e-14), &opt);
        // pi nu dt sqrt(2) sigma = 1.34 rad: three of them are more than half a turn
        assert_eq!(long.count(Link::NotUnique), 3);
        assert!(long.gaps.iter().all(|g| (g.sigma - 1.34).abs() < 0.01));
        assert_eq!(long.at(1800.0, NU), Err(Refused::Unconnected));
        // the calibrator's own scans keep their solutions
        for time in [45.0, 3600.0, 3659.0] {
            let (phase, _) = long.at(time, NU).unwrap();
            assert!(wrap(phase + TAU * NU * delay(time, 1e-12)).abs() < 1e-3, "{time}");
        }
        // asked for one sigma only, the gap is taken
        let bold = Series::connect(NU, scans(4, 3600.0, 1e-12, 0.02, 1e-14), &ConnectOptions { sigmas: 1.0, ..opt });
        assert_eq!(bold.count(Link::Connected), 3);
    }

    /// A phase that is a third of a turn from where the rates put it is a jump, not a wrap.
    #[test]
    fn a_slip_between_scans_is_a_jump() {
        let mut points = scans(6, 300.0, 1e-13, 0.02, 1e-15);
        for p in &mut points[3..] {
            p.phase = wrap(p.phase + TAU / 3.0);
        }
        let series = Series::connect(NU, points, &ConnectOptions::default());
        let links: Vec<Link> = series.gaps.iter().map(|g| g.link).collect();
        assert_eq!(links, [Link::Connected, Link::Connected, Link::Jump, Link::Connected, Link::Connected]);
        assert!((series.gaps[2].remainder - TAU / 3.0).abs() < 0.01);
        assert_eq!(series.at(800.0, NU), Err(Refused::Unconnected));
        assert!(series.at(500.0, NU).is_ok() && series.at(1100.0, NU).is_ok());
        // allowed half a turn, it is taken as it is
        let mut points = scans(6, 300.0, 1e-13, 0.02, 1e-15);
        points[3..].iter_mut().for_each(|p| p.phase = wrap(p.phase + TAU / 3.0));
        let lenient = Series::connect(NU, points, &ConnectOptions { max_jump: PI, ..Default::default() });
        assert_eq!(lenient.count(Link::Connected), 5);
    }
}
