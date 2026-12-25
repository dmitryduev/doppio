//! The turns of a station's phase decided from the whole run, where two scans do not decide them.
//!
//! Two neighboring scans bridge their gap when their two rates predict the phase across it to
//! well under half a turn ([`crate::transfer`]). A weak calibrator on a long cycle fails that in
//! every gap by itself, while the run as a whole knows more: the rate of a station is nearly the
//! same from scan to scan, so that all the scans together give it far better than two, and every
//! gap that is bridged gives it better still.
//!
//! The model. The phase of a station at the reference frequency is `psi(t)`, with the rate
//! `omega = d psi / dt` wandering as a random walk: `d omega / dt` is white noise of density `q`.
//! Each scan measures `omega` (its delay rate) and `psi` to a whole number of turns (its phase,
//! with its error and a scatter `s` from scan to scan that no error knows of). The change of
//! its delay is not used: what is dispersive moves delay and phase in opposite directions, and
//! a delay that is good to a fraction of a turn would force turns that the phase does not have.
//! `q` and `s` are the stiffness of the model. With the turns of
//! every scan given, everything is linear and Gaussian, and a filter along the run gives the
//! chi-square of that assignment of turns: the sum of the squares of what each measurement
//! misses its prediction by, over the variances of the predictions.
//!
//! The turns. Every gap that two scans leave open can have any number of turns that is not
//! behind the nearest by more than what is dropped (where the prediction is looser than
//! [`WIDEST`] turns the search is not complete, and nothing is bridged), or a jump: the
//! phase after it has nothing to do with the phase before. A jump fits any phase, so it costs a
//! fixed chi-square ([`JUMP_COST`]: jumps are rare) in place of what the phase misses by. The
//! assignments are followed along the run together: those whose state is the same from some
//! scan on are one from there, and one that is behind the best so far by a chi-square of 150
//! (or four times the margin asked for) is dropped. At the end each open gap has the chi-square
//! of the best assignment and of the best one with other turns in that gap (or, where the best
//! has a jump there, with none): their difference is the margin of the gap. A jump is tried
//! where a phase misses its prediction by 2 of its errors or more. A bridged phase that
//! is more than [`ConnectOptions::max_jump`] from where the run puts it, read from the side that
//! predicts it better (the first gaps of a run are predicted from little), is a jump as well,
//! and one that is [`ConnectOptions::sigmas`] of the errors of that prediction from it stays
//! open: it may be a jump, which at the start of a run nothing else would show.
//!
//! The errors of the rates. With equal cycles, turns that are off by one in every gap fit the
//! phases as well as the right ones: the rates alone tell them apart, and rates whose errors are
//! larger than the fits state tell them apart wrongly, by any margin. So the errors of the
//! rates are not taken at their word: they are multiplied by the factor of [`RATES`] that the
//! run makes most likely (1 where the rates miss by no more than they should), found together
//! with the stiffness. One wrong pair can fix wrong turns throughout a run and even bias that
//! estimate. Before the fit, [`crate::transfer::Series`] checks the scatter of successive rates
//! independently of the phases. When that scatter reaches the first higher factor, any pair
//! that would fail with those errors goes to the run. The fitted factor can reopen more gaps.
//!
//! What it does not see. The model is a rate that wanders, a scatter, and rate errors of one
//! size. A phase that swings with a period of exactly three cycles by a third of a turn, a
//! rate that every scan has wrong by the same 0.4 turns a cycle, rates with twice their stated
//! errors that happen to lie no further apart than the stated ones allow, and, in runs of 6 to
//! 12 scans with gaps of 220 s and many times that under a rough atmosphere, wrong turns that
//! happen to look like a straight phase, fit a wrong number of turns better than the right one
//! in some runs (`docs/VERIFICATION.md` has the counts).
//!
//! What is accepted. The stiffness is not known: `q` and `s` run over a grid, and every pair
//! within a log-likelihood of [`ALLOWED`] of the most likely one is a stiffness the data allow.
//! Short runs use a wider range ([`allowed`]) unless the scans are regular and the rates agree
//! with their errors.
//! A gap is decided where the best assignment gives it the same turns for every allowed
//! stiffness, and the margin is at least `4 sigmas^2` for each of them (36 for the 3 sigma of
//! [`ConnectOptions::sigmas`]: the least that the test of two scans asks of the next number of
//! turns). Anything else stays open. Phases that are unrelated from scan to scan are fitted by a
//! large scatter alone, which leaves no margin anywhere: nothing is bridged.

use std::collections::HashMap;
use std::f64::consts::{PI, TAU};

use crate::transfer::{self, ConnectOptions, Link, Point};

/// A stiffness is one the data allow where its log-likelihood is within this of the largest: 95 %
/// for the two numbers of a stiffness.
pub const ALLOWED: f64 = 3.0;

/// A run of fewer scans than this allows more ([`allowed`]).
pub const LONG: usize = 24;

/// The conservative range for `scans` scans ([`ALLOWED`]): half as much again with 16 scans or fewer,
/// and that less from there to [`LONG`]. The likelihood of a stiffness is that of its best
/// turns, and in a short run wrong turns that happen to look like a straight phase make a
/// stiff phase the most likely one by more than the loose phase that is true is behind.
pub fn allowed(scans: usize) -> f64 {
    ALLOWED * (LONG as f64 / scans.max(1) as f64).clamp(1.0, 1.5)
}

/// A long gap in a short run can make the wrong turns look unusually smooth. There is
/// no such gap on a regular grid. Use the ordinary likelihood range there only if the
/// rates need no inflation, every turn is free and we have at least eight measurements.
/// Keep the same margin against competing turns everywhere, including a whole turn per
/// cycle (the exact alias of a regular grid).
fn likelihood_range(points: &[Point], cycle: f64, rates: f64, given: &[Given]) -> f64 {
    let regular = points.len() >= SHORT
        && rates == 1.0
        && given.iter().all(|g| *g == Given::Open)
        && points.windows(2).all(|p| ((p[1].time - p[0].time) / cycle - 1.0).abs() <= 0.01);
    if regular { ALLOWED } else { allowed(points.len()) }
}

/// What the errors of the rates may be multiplied by: the factor that the run makes most likely
/// is taken.
pub const RATES: [f64; 6] = [1.0, 1.5, 2.0, 3.0, 4.5, 7.0];

/// What a jump costs, as a chi-square: a phase is taken to have jumped where it misses the
/// prediction of the run by 4 of its errors, and that is decided where it misses by more than
/// the margin asked for on top of this.
pub const JUMP_COST: f64 = 16.0;

/// A jump is tried where a phase misses its prediction by this many of its errors or more.
const JUMP_FROM: f64 = 2.0;

/// The fewest scans of a station for which the run is asked. With fewer nothing checks the turns,
/// and two scans bridge a gap only with room for a phase that walks ([`crate::transfer::WANDER`]).
pub const FEWEST: usize = 5;

/// Below eight scans a single best estimate of wander is especially uncertain.
const SHORT: usize = 8;

/// The most assignments followed at one time; with more, nothing is decided with that stiffness,
/// and this many of the best go on for what the best one costs.
/// The turns that are followed to either side of the nearest at a gap, at most: where the
/// prediction is looser than that the search is not complete, and nothing is bridged.
const WIDEST: f64 = 64.0;
const MOST: usize = 300;
const FEW: usize = 8;

/// States closer than this [rad] are one state.
const SAME: f64 = 1e-3;

/// The least error a phase is given [rad]: variances have to be divided by.
const LEAST: f64 = 1e-6;

/// How stiff the phase of a station is over a run.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stiffness {
    /// What the wandering of the rate adds to the error of a phase predicted over one cycle from
    /// a phase and a rate that are known [rad]: `sqrt(q cycle^3 / 3)`.
    pub walk: f64,
    /// The scatter of the phase from scan to scan beyond its errors [rad].
    pub scatter: f64,
}

/// What two scans made of a gap, for [`decide`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Given {
    /// Left open.
    Open,
    /// Bridged with this many turns.
    Turns(f64),
    /// A jump.
    Jump,
}

/// What the run made of a gap that two scans left open.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Decided {
    /// [`Link::Connected`] with `turns`, [`Link::Jump`], or [`Link::NotUnique`]: still open.
    pub link: Link,
    /// Whole turns the phase after the gap is moved by against the one before it.
    pub turns: f64,
    /// The chi-square by which the best assignment that differs in this gap is worse than the
    /// best one, the least over the stiffnesses the data allow; 0 where they disagree.
    pub margin: f64,
}

/// Why the run decided nothing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Why {
    /// Fewer than [`FEWEST`] scans.
    TooFew,
}

/// Separate changes that should let a typical pair pass 80% of the time under the fitted
/// Gaussian model. Each assumes the other settings stay fixed. A missing value means the
/// corresponding change alone cannot reach the target within the available range.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PairTarget {
    /// Longest cycle [s], at least one scan.
    pub cycle: Option<f64>,
    /// Shortest scan [s], at most one cycle.
    pub scan: Option<f64>,
    /// Factor on bandwidth, up to 64.
    pub bandwidth: Option<f64>,
}

/// What could decide the gaps that stay open, each by itself with the rest as it is. For a run
/// it is the least: short of it the run bridges none or next to none, and with it not all (a
/// phase that misses what is predicted, a run too short to fix the rate, and the looser
/// stiffnesses that the run allows all ask for more, by how much the run cannot say). For two
/// scans by themselves it is what decides a gap whose phase misses by one error.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Needed {
    /// The longest cycle [s] from one scan to the next at which a gap can be decided, and the
    /// cycle now; `None` where none does it.
    pub cycle: Option<f64>,
    pub cycle_now: f64,
    /// The shortest scan [s] with which one can, and now.
    pub scan: Option<f64>,
    pub scan_now: f64,
    /// The least factor on the bandwidth (the errors of phase and rate fall as its square root,
    /// that of the delay as its power of 1.5).
    pub bandwidth: Option<f64>,
    /// The largest error of a predicted phase with which a gap can be decided [rad]
    /// ([`deciding_sigma`]), and what the error is now.
    pub sigma: f64,
    pub sigma_now: f64,
    /// The numbers are those of two scans by themselves (a run too short to help); else those
    /// of a gap in the middle of a long run of such scans with the stiffest phase that the run
    /// allows.
    pub two_scans: bool,
    /// A separate planning estimate with room for the measured noise and wander.
    pub pair_target: PairTarget,
}

/// What the whole run made of the gaps of one station that two scans left open.
#[derive(Clone, Debug, PartialEq)]
pub struct Whole {
    /// Gaps left open by two scans, and of those: bridged, found to be jumps.
    pub tried: usize,
    pub bridged: usize,
    pub jumps: usize,
    /// Per gap of the series; `None` for one that two scans decided.
    pub gaps: Vec<Option<Decided>>,
    /// The most likely stiffness, and the cycle it is stated for [s].
    pub stiffness: Stiffness,
    /// Stiffness used to estimate interpolation uncertainty. A short run that
    /// detects wander uses the mean variance over the allowed stiffness grid.
    pub interpolation: Stiffness,
    pub cycle: f64,
    /// What the errors of the rates were multiplied by: the factor that the run makes most
    /// likely, 1 where they are as the fits state them.
    pub rates: f64,
    /// Of `tried`: pairs reconsidered because of the scatter of the rates or the fitted `rates`
    /// factor. Both checks use the errors of the original measurements.
    pub reopened: usize,
    /// The stiffness was stated, not estimated.
    pub stated: bool,
    /// The margin asked for: `4 sigmas^2`.
    pub margin: f64,
    pub why: Option<Why>,
    /// Where gaps stay open.
    pub needed: Option<Needed>,
}

type Matrix = [[f64; 3]; 3];

/// One assignment of turns up to some scan: the state `(psi, omega, psi of the scan before)`
/// with its covariance, and what it cost.
#[derive(Clone, Debug)]
struct Path {
    x: [f64; 3],
    p: Matrix,
    chi2: f64,
    logdet: f64,
    /// Whole turns added to the phase of the last scan.
    turns: f64,
    /// Per gap so far: the turns across it, or [`JUMP`].
    choice: Vec<i32>,
    /// Per gap so far: by how much the chi-square of the best assignment that became one with
    /// this and differs in that gap is above this one's.
    other: Vec<f64>,
    /// Per gap so far: what the phase missed its prediction by [rad], the error of the
    /// prediction, and the whole turns the phase after the gap has in all.
    miss: Vec<f64>,
    sigma: Vec<f64>,
    absolute: Vec<f64>,
}

const JUMP: i32 = i32::MIN;

/// Whether an assignment that has `other` in a gap is another answer than `own` there: other
/// turns; or, for a jump, anything else. A jump is not another answer to a number of turns: it
/// is judged by its cost.
fn differs(own: i32, other: i32) -> bool {
    other != own && other != JUMP
}

/// What an assignment that became one with another (or stands beside the best at the end), its
/// chi-square `above` that one's, says of another answer in gap `g` than `own`: by how much
/// the chi-square of the best such is above.
fn another(own: i32, path: &Path, above: f64, g: usize) -> f64 {
    above + if differs(own, path.choice[g]) { 0.0 } else { path.other[g] }
}

fn wrap(x: f64) -> f64 {
    (x + PI).rem_euclid(TAU) - PI
}

/// The state a time `dt` on, the rate walking with density `q`; the third component becomes the
/// phase as it was.
fn predict(path: &mut Path, dt: f64, q: f64) {
    let f: Matrix = [[1.0, dt, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]];
    let x = path.x;
    path.x = [x[0] + dt * x[1], x[1], x[0]];
    let fp: Matrix = std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| f[i][k] * path.p[k][j]).sum()));
    let mut out: Matrix = std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| fp[i][k] * f[j][k]).sum()));
    out[0][0] += q * dt * dt * dt / 3.0;
    out[0][1] += q * dt * dt / 2.0;
    out[1][0] += q * dt * dt / 2.0;
    out[1][1] += q * dt;
    path.p = out;
}

/// The variance of what `h x` is predicted to be measured as, with the variance `r` of the
/// measurement.
fn variance(p: &Matrix, h: &[f64; 3], r: f64) -> f64 {
    let mut s = r;
    for i in 0..3 {
        for j in 0..3 {
            s += h[i] * p[i][j] * h[j];
        }
    }
    s
}

/// One measurement `z` of `h x` with the variance `r` taken into the state; what it missed its
/// prediction by, and the variance of that.
fn update(path: &mut Path, h: &[f64; 3], z: f64, r: f64) -> (f64, f64) {
    let s = variance(&path.p, h, r);
    let miss = z - (0..3).map(|i| h[i] * path.x[i]).sum::<f64>();
    let ph: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| path.p[i][j] * h[j]).sum());
    for (x, gain) in path.x.iter_mut().zip(&ph) {
        *x += gain * miss / s;
    }
    let before = path.p;
    for i in 0..3 {
        for j in 0..3 {
            // (kept symmetric)
            path.p[i][j] = before[i][j] - ph[i] * ph[j] / s;
        }
    }
    (miss, s)
}

/// The scans of a run as the filter takes them: what each measures and how well.
#[derive(Clone, Copy)]
struct Run<'a> {
    freq: f64,
    points: &'a [Point],
    given: &'a [Given],
    /// The density of the walk of the rate [rad^2 / s^3] and the scatter of the phases [rad].
    q: f64,
    scatter: f64,
    /// What the errors of the rates are multiplied by.
    rates: f64,
    /// The chi-square a jump costs, and the one beyond which an assignment is dropped.
    jump: f64,
    prune: f64,
}

/// What the search over the assignments of one stiffness found.
struct Found {
    /// The best assignment: per gap its choice, its miss, the error of the prediction that was
    /// missed, and the whole turns of the phase after the gap.
    choice: Vec<i32>,
    miss: Vec<f64>,
    sigma: Vec<f64>,
    absolute: Vec<f64>,
    /// `-2 ln` of its likelihood, constants apart.
    cost: f64,
    /// Per gap: the chi-square of the best assignment that differs there, above the best.
    margin: Vec<f64>,
    /// Every assignment that could matter was followed: the margins are what they say.
    complete: bool,
}

impl Run<'_> {
    fn phase_variance(&self, k: usize) -> f64 {
        (self.points[k].sigma_phase.powi(2) + self.scatter * self.scatter).max(LEAST * LEAST)
    }

    fn rate(&self, k: usize) -> (f64, f64) {
        let turn = TAU * self.freq;
        (-turn * self.points[k].rate, (turn * self.rates * self.points[k].sigma_rate).powi(2))
    }

    /// `path` with the phase of scan `k` taken at `turns` whole turns.
    fn with_turns(&self, path: &Path, k: usize, turns: f64) -> Path {
        let b = &self.points[k];
        let mut taken = path.clone();
        let (miss, s) = update(&mut taken, &[1.0, 0.0, 0.0], b.phase + TAU * turns, self.phase_variance(k));
        taken.chi2 += miss * miss / s;
        taken.logdet += s.ln();
        taken.choice.push((turns - path.turns) as i32);
        taken.turns = turns;
        taken.other.push(f64::INFINITY);
        taken.miss.push(miss);
        taken.sigma.push(s.sqrt());
        taken.absolute.push(turns);
        taken
    }

    /// `path` with a jump before scan `k`, at the cost `cost`: the phase is taken as it is
    /// measured (nearest to where it was expected), and nothing is known of it from before.
    fn with_jump(&self, path: &Path, k: usize, cost: f64) -> Path {
        let b = &self.points[k];
        let mut taken = path.clone();
        let nearest = ((path.x[0] - b.phase) / TAU).round();
        let s = variance(&path.p, &[1.0, 0.0, 0.0], self.phase_variance(k));
        taken.x[0] = b.phase + TAU * nearest;
        for i in 0..3 {
            (taken.p[0][i], taken.p[i][0]) = (0.0, 0.0);
        }
        taken.p[0][0] = self.phase_variance(k);
        taken.chi2 += cost;
        // (a phase anywhere on the circle, in the units of the others)
        taken.logdet += TAU.ln();
        taken.choice.push(JUMP);
        taken.turns = nearest;
        taken.other.push(f64::INFINITY);
        taken.miss.push(wrap(b.phase - path.x[0]));
        taken.sigma.push(s.sqrt());
        taken.absolute.push(nearest);
        taken
    }

    /// What the assignment `choice` costs here (with another stiffness, or other errors of the
    /// rates, than it was found with): `-2 ln` of its likelihood, as [`Found::cost`].
    fn cost_of(&self, choice: &[i32]) -> f64 {
        let fixed = |(c, g): (&i32, &Given)| match (g, *c) {
            (Given::Open, JUMP) => Given::Jump,
            (Given::Open, turns) => Given::Turns(f64::from(turns)),
            (given, _) => *given,
        };
        let given: Vec<Given> = choice.iter().zip(self.given).map(fixed).collect();
        let jumps = choice.iter().zip(self.given).filter(|(c, g)| **g == Given::Open && **c == JUMP).count();
        Run { given: &given, ..*self }.search().cost + self.jump * jumps as f64
    }

    /// The assignments of turns followed along the run.
    fn search(&self) -> Found {
        let first = &self.points[0];
        let (omega, omega_variance) = self.rate(0);
        let mut paths = vec![Path {
            x: [first.phase, omega, first.phase],
            p: [[self.phase_variance(0), 0.0, 0.0], [0.0, omega_variance, 0.0], [0.0, 0.0, 0.0]],
            chi2: 0.0,
            logdet: 0.0,
            turns: 0.0,
            choice: Vec::new(),
            other: Vec::new(),
            miss: Vec::new(),
            sigma: Vec::new(),
            absolute: Vec::new(),
        }];
        let mut complete = true;
        for k in 1..self.points.len() {
            let (a, b) = (&self.points[k - 1], &self.points[k]);
            let (omega, omega_variance) = self.rate(k);
            let phase_variance = self.phase_variance(k);
            let mut next: Vec<Path> = Vec::with_capacity(paths.len() * 3);
            for mut path in paths {
                predict(&mut path, b.time - a.time, self.q);
                // (the change of the delay is not held against the phase: what is dispersive moves
                // the two in opposite directions, and two scans do not use it either)
                if omega_variance.is_finite() && omega_variance > 0.0 {
                    let (miss, s) = update(&mut path, &[0.0, 1.0, 0.0], omega, omega_variance);
                    path.chi2 += miss * miss / s;
                    path.logdet += s.ln();
                }
                match self.given[k - 1] {
                    Given::Turns(turns) => next.push(self.with_turns(&path, k, path.turns + turns)),
                    Given::Jump => next.push(self.with_jump(&path, k, 0.0)),
                    Given::Open => {
                        let s = variance(&path.p, &[1.0, 0.0, 0.0], phase_variance);
                        let nearest = ((path.x[0] - b.phase) / TAU).round();
                        let cost = |turns: f64| (b.phase + TAU * turns - path.x[0]).powi(2) / s;
                        // every number of turns that is not behind the nearest by more than
                        // what is dropped below: a prediction that is loose by turns has that
                        // many to follow, and where they are more than WIDEST each way the
                        // search is not complete
                        let mut reach = ((self.prune * s).sqrt() / TAU).floor() + 1.0;
                        if reach.is_nan() || reach > WIDEST {
                            (reach, complete) = (WIDEST, false);
                        }
                        let mut step = -reach;
                        while step <= reach {
                            let turns = nearest + step;
                            if cost(turns) - cost(nearest) <= self.prune {
                                next.push(self.with_turns(&path, k, turns));
                            }
                            step += 1.0;
                        }
                        // (a phase that is where it was expected has not jumped)
                        if cost(nearest) >= JUMP_FROM * JUMP_FROM {
                            next.push(self.with_jump(&path, k, self.jump));
                        }
                    }
                }
            }
            // those that are far behind the best are dropped, and those in one state are one
            let best = next.iter().map(|p| p.chi2).fold(f64::INFINITY, f64::min);
            next.retain(|p| p.chi2 <= best + self.prune);
            next.sort_by(|a, b| a.chi2.total_cmp(&b.chi2));
            let cycle = b.time - a.time;
            let mut kept: Vec<Path> = Vec::new();
            let mut at: HashMap<[i64; 5], usize> = HashMap::new();
            for path in next {
                let key = [
                    (wrap(path.x[0]) / SAME).round() as i64,
                    (path.x[1] * cycle / SAME).round() as i64,
                    (path.p[0][0].ln() / SAME).round() as i64,
                    (path.p[1][1].ln() / SAME).round() as i64,
                    (path.p[0][1] / (path.p[0][0] * path.p[1][1]).sqrt() / SAME).round() as i64,
                ];
                match at.get(&key) {
                    None => {
                        at.insert(key, kept.len());
                        kept.push(path);
                    }
                    Some(&to) => {
                        let into = &mut kept[to];
                        let above = path.chi2 - into.chi2;
                        for g in 0..path.choice.len() {
                            into.other[g] = into.other[g].min(another(into.choice[g], &path, above, g));
                        }
                    }
                }
            }
            if kept.len() > if complete { MOST } else { FEW } {
                // too many to follow: the best few go on, for what the best one costs
                complete = false;
                kept.truncate(FEW);
            }
            if kept.is_empty() {
                // (numbers that are not numbers: nothing is decided)
                let gaps = self.points.len() - 1;
                return Found {
                    choice: vec![JUMP; gaps],
                    miss: vec![0.0; gaps],
                    sigma: vec![f64::INFINITY; gaps],
                    absolute: vec![0.0; gaps],
                    cost: f64::INFINITY,
                    margin: vec![0.0; gaps],
                    complete: false,
                };
            }
            paths = kept;
        }
        let best = &paths[0];
        let mut margin = best.other.clone();
        for path in &paths[1..] {
            for (g, m) in margin.iter_mut().enumerate() {
                *m = m.min(another(best.choice[g], path, path.chi2 - best.chi2, g));
            }
        }
        // (one that was dropped was behind by more than that)
        margin.iter_mut().for_each(|m| *m = m.min(self.prune));
        Found {
            choice: best.choice.clone(),
            miss: best.miss.clone(),
            sigma: best.sigma.clone(),
            absolute: best.absolute.clone(),
            cost: best.chi2 + best.logdet,
            margin,
            complete,
        }
    }
}

pub(crate) fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    values.get(values.len() / 2).copied().unwrap_or(0.0)
}

/// The largest error of a predicted phase with which a gap can be decided at the margin
/// `margin`: a phase that is where it was predicted has its next best turns a whole turn away,
/// `(2 pi / sigma)^2` behind. With a larger error no gap is decided, whatever the phases do; with
/// this one, only those that miss their prediction by nothing.
pub fn deciding_sigma(margin: f64) -> f64 {
    TAU / margin.sqrt()
}

/// The error with which a whole turn across one gap is told in the middle of a long run of equal
/// scans [rad]: every `cycle` seconds a phase and a rate with these errors [rad, rad/s] (the
/// third, of the delay, is not used). The scans before the gap say where phase and rate are
/// after it, and so do the scans after it, read backward (the same errors, with the sign of what
/// phase and rate share turned); a turn is the difference of the two in phase alone.
fn steady(cycle: f64, errors: [f64; 3], q: f64, scatter: f64) -> f64 {
    let phase_variance = errors[0] * errors[0] + scatter * scatter;
    let mut path = Path {
        x: [0.0; 3],
        p: [[phase_variance, 0.0, 0.0], [0.0, errors[1] * errors[1], 0.0], [0.0; 3]],
        chi2: 0.0,
        logdet: 0.0,
        turns: 0.0,
        choice: Vec::new(),
        other: Vec::new(),
        miss: Vec::new(),
        sigma: Vec::new(),
        absolute: Vec::new(),
    };
    let mut s = f64::INFINITY;
    for _ in 0..400 {
        predict(&mut path, cycle, q);
        let before = path.p;
        update(&mut path, &[0.0, 1.0, 0.0], 0.0, errors[1] * errors[1]);
        update(&mut path, &[1.0, 0.0, 0.0], 0.0, phase_variance);
        let after = path.p;
        let both = [before[0][0] + after[0][0], before[0][1] - after[0][1], before[1][1] + after[1][1]];
        let now = both[0] - both[1] * both[1] / both[2];
        if (now - s).abs() <= 1e-9 * now {
            s = now;
            break;
        }
        s = now;
    }
    s.sqrt()
}

/// The least `x` in `from..=to` at which `good(x)` holds, where it holds at `to` and not at
/// `from` and changes once between; `None` where it does not hold at `to`.
fn least(from: f64, to: f64, good: &dyn Fn(f64) -> bool) -> Option<f64> {
    if !good(to) {
        return None;
    }
    let (mut low, mut high) = (from, to);
    for _ in 0..40 {
        let middle = (low + high) / 2.0;
        if good(middle) { high = middle } else { low = middle }
    }
    Some(high)
}

/// The grid of stiffnesses: the walk and the scatter in degrees.
const WALKS: [f64; 9] = [0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0];
const SCATTERS: [f64; 8] = [0.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0];

/// Decide the gaps of one station that two scans left open (`given`, one per gap of `points`,
/// which are in time order with their phases as measured) from the whole run. The stiffness is
/// that of [`ConnectOptions::stiffness`] where one is stated, for the cycle that is the median
/// of the gaps; else it is estimated.
pub fn decide(freq: f64, points: &[Point], given: &[Given], opt: &ConnectOptions) -> Whole {
    let stiffness = opt.stiffness;
    let tried = given.iter().filter(|g| **g == Given::Open).count();
    let margin = 4.0 * opt.sigmas * opt.sigmas;
    let cycle = median(points.windows(2).map(|w| w[1].time - w[0].time).collect());
    let scan = median(points.iter().map(|p| p.stop - p.start).collect());
    let open = |g: &Given| (*g == Given::Open).then_some(Decided { link: Link::NotUnique, turns: 0.0, margin: 0.0 });
    let mut whole = Whole {
        tried,
        bridged: 0,
        jumps: 0,
        gaps: given.iter().map(open).collect(),
        stiffness: stiffness.unwrap_or(Stiffness { walk: 0.0, scatter: 0.0 }),
        interpolation: stiffness.unwrap_or(Stiffness { walk: 0.0, scatter: 0.0 }),
        cycle,
        rates: 1.0,
        reopened: 0,
        stated: stiffness.is_some(),
        margin,
        why: None,
        needed: None,
    };
    if tried == 0 {
        return whole;
    }
    // numbers that are not numbers decide nothing (an error of a rate that is infinite is one:
    // that rate says nothing)
    let number = |p: &Point| {
        p.time.is_finite()
            && p.phase.is_finite()
            && p.sigma_phase.is_finite()
            && p.sigma_phase >= 0.0
            && !p.sigma_rate.is_nan()
            && (p.rate.is_finite() || p.sigma_rate.is_infinite())
    };
    if !points.iter().all(number) {
        return whole;
    }
    let density = |walk: f64| 3.0 * walk * walk / cycle.powi(3);
    let errors = [
        median(points.iter().map(|p| p.sigma_phase).collect()),
        TAU * freq * median(points.iter().map(|p| p.sigma_rate).collect()),
        TAU * freq * median(points.iter().map(|p| p.sigma_delay).collect()),
    ];
    // what a gap is decided with: by two scans (their phases, and their rates over half the gap
    // each), or in a long run of such scans
    // (`stiffnesses`: every one that the run allows, each with its factor on the errors of the
    // rates. What the stiffest of them needs is the least that any run needs whose phase is one
    // of them; the looser ones need more, and which of them the phase is the run does not say.)
    let needed = |stiffnesses: &[(Stiffness, f64)], two_scans: bool, likely: Stiffness, rates: f64| -> Needed {
        // what two scans of a short run allow for beyond their errors, with scans of this length
        let unseen = two_scans.then(|| transfer::unseen(points, stiffness));
        let allowance = |cycle: f64, scan: f64| unseen.map_or(0.0, |u| u.allowance(freq, cycle, [scan, scan]));
        let of = |cycle: f64, errors: [f64; 3], scan: f64| match two_scans {
            true => {
                (2.0 * errors[0].powi(2) + (cycle * errors[1]).powi(2) / 2.0 + allowance(cycle, scan).powi(2)).sqrt()
            }
            false => stiffnesses
                .iter()
                .map(|(s, rates)| steady(cycle, [errors[0], rates * errors[1], errors[2]], density(s.walk), s.scatter))
                .fold(f64::INFINITY, f64::min),
        };
        // two scans decide where the miss and `sigmas` of the error stay within half a turn: a
        // miss of one error, then. The run: the largest error with which a turn can be told at
        // all, where the next best turns are behind by the margin
        let sigma = if two_scans { (PI / (opt.sigmas + 1.0)).min(opt.max_jump) } else { deciding_sigma(margin) };
        let sigma_now = of(cycle, errors, scan);
        // a scan `x` times as long: the phase and the delay by its root, the rate by its power
        // 1.5; a band `x` times as wide: the phase and the rate by its root, the delay by 1.5
        let longer = |x: f64| [errors[0] / x.sqrt(), errors[1] / x.powf(1.5), errors[2] / x.sqrt()];
        let wider = |x: f64| [errors[0] / x.sqrt(), errors[1] / x.sqrt(), errors[2] / x.powf(1.5)];
        // (the shortest cycle is one scan after the other; the longest scan fills the cycle)
        let shortest = scan.min(cycle);
        let settings = |accept: &dyn Fn(f64, [f64; 3], f64) -> bool| {
            if !scan.is_finite() || !cycle.is_finite() || scan <= 0.0 || cycle < scan {
                return PairTarget::default();
            }
            if accept(cycle, errors, scan) {
                return PairTarget { cycle: Some(cycle), scan: Some(scan), bandwidth: Some(1.0) };
            }
            PairTarget {
                cycle: least(-cycle, -shortest, &|x| accept(-x, errors, scan)).map(|x| -x),
                scan: least(1.0, cycle / scan, &|x| accept(cycle, longer(x), x * scan)).map(|x| x * scan),
                bandwidth: least(1.0, 64.0, &|x| accept(cycle, wider(x), scan)),
            }
        };
        let floor = if !two_scans && sigma_now <= sigma {
            PairTarget::default()
        } else {
            settings(&|c, e, t| of(c, e, t) <= sigma)
        };
        // Central 80% of a normal residual. Averaging the endpoint rates leaves variance
        // q c^3 / 12 from rate wander. The pre-fit check also sees the change of rate:
        // its variance q c over half a cycle contributes q c^3 / 4. Budget the larger
        // of those, with independent phase scatter at both ends. Increasing S/N cannot
        // make this term vanish. A fast wander can require a shorter cycle.
        const Z80: f64 = 1.281_551_565_544_600_4;
        let limit = (PI / (opt.sigmas + Z80)).min(opt.max_jump / Z80);
        let pair_target = settings(&|c, e, t| {
            let variance = 2.0 * (e[0].powi(2) + likely.scatter.powi(2))
                + (c * rates * e[1]).powi(2) / 2.0
                + density(likely.walk) * c.powi(3) / 4.0
                + allowance(c, t).powi(2);
            variance.sqrt() <= limit
        });
        Needed {
            cycle: floor.cycle,
            cycle_now: cycle,
            scan: floor.scan,
            scan_now: scan,
            bandwidth: floor.bandwidth,
            sigma,
            sigma_now,
            two_scans,
            pair_target,
        }
    };
    if points.len() < FEWEST {
        whole.why = Some(Why::TooFew);
        whole.needed = Some(needed(&[], true, Stiffness { walk: 0.0, scatter: 0.0 }, 1.0));
        return whole;
    }
    let run = |stiffness: Stiffness, rates: f64| Run {
        freq,
        points,
        given,
        q: density(stiffness.walk),
        scatter: stiffness.scatter,
        rates,
        jump: JUMP_COST,
        prune: (4.0 * margin).max(150.0),
    };
    let stiffnesses: Vec<Stiffness> = match stiffness {
        Some(stated) => vec![stated],
        None => WALKS
            .iter()
            .flat_map(|w| SCATTERS.iter().map(|s| Stiffness { walk: w.to_radians(), scatter: s.to_radians() }))
            .collect(),
    };
    // The errors of the rates are not taken at their word. With the turns given, what the rates
    // miss says how large they are, nearly whatever the turns: the stiffnesses are searched with
    // the errors as stated, the best assignment of each says which factor on them is most likely,
    // and they are searched again with that, until no other factor is more likely than the best
    // that was searched.
    type Searched = Vec<(Stiffness, Found)>;
    let search = |rates: f64| -> Searched { stiffnesses.iter().map(|s| (*s, run(*s, rates).search())).collect() };
    let least = |found: &Searched| found.iter().map(|(_, f)| f.cost).fold(f64::INFINITY, f64::min);
    let mut searched: Vec<(f64, Searched)> = vec![(1.0, search(1.0))];
    while searched.len() < RATES.len() {
        let best = searched.iter().map(|(_, found)| least(found)).fold(f64::INFINITY, f64::min);
        let other = RATES
            .iter()
            .filter(|r| searched.iter().all(|(done, _)| done != *r))
            .map(|r| {
                let costs =
                    searched.iter().flat_map(|(_, found)| found).filter(|(_, f)| f.complete || f.cost.is_finite());
                (*r, costs.map(|(s, f)| run(*s, *r).cost_of(&f.choice)).fold(f64::INFINITY, f64::min))
            })
            .min_by(|a, b| a.1.total_cmp(&b.1));
        match other {
            Some((rates, cost)) if cost < best - 1e-9 => searched.push((rates, search(rates))),
            _ => break,
        }
    }
    let (rates, found) = searched.iter().min_by(|a, b| least(&a.1).total_cmp(&least(&b.1))).unwrap();
    let rates = *rates;
    let (likely, best) = found.iter().min_by(|a, b| a.1.cost.total_cmp(&b.1.cost)).map(|(s, f)| (*s, f)).unwrap();
    whole.stiffness = likely;
    whole.rates = rates;
    // what each phase of the best assignment misses the scans after it by: the run read from its
    // end, with the turns as they were found (the first gaps are predicted from little, and what
    // the phase misses there says nothing; the scans after them know better)
    let n = points.len();
    let turned = |k: usize| if k == 0 { 0.0 } else { best.absolute[k - 1] };
    let back: Vec<Point> = (0..n)
        .rev()
        .map(|k| Point {
            time: -points[k].time,
            start: -points[k].stop,
            stop: -points[k].start,
            phase: points[k].phase + TAU * turned(k),
            rate: -points[k].rate,
            ..points[k]
        })
        .collect();
    let as_found: Vec<Given> =
        (0..n - 1).rev().map(|g| if best.choice[g] == JUMP { Given::Jump } else { Given::Turns(0.0) }).collect();
    let from_end = Run { points: &back, given: &as_found, ..run(likely, rates) }.search();
    // by the side that predicts it better: the miss, and the error of the prediction
    let miss = |g: usize| {
        let r = n - 2 - g;
        if from_end.sigma[r] < best.sigma[g] {
            (from_end.miss[r], from_end.sigma[r])
        } else {
            (best.miss[g], best.sigma[g])
        }
    };
    // every stiffness the data allow
    let allow = likelihood_range(points, cycle, rates, given);
    let within: Vec<&(Stiffness, Found)> = found.iter().filter(|(_, f)| f.cost <= best.cost + 2.0 * allow).collect();
    // A few scans can agree on a turn yet disagree strongly about the path in between.
    // Give each allowed grid point the same weight for the interpolation variance in
    // that case. Keep a solution on the noise boundary at its fitted value.
    let wander = likely.walk > WALKS[0].to_radians() || likely.scatter > 0.0;
    whole.interpolation = if n < SHORT && wander && !within.is_empty() {
        let rms = |of: fn(Stiffness) -> f64| {
            (within.iter().map(|(s, _)| of(*s).powi(2)).sum::<f64>() / within.len() as f64).sqrt()
        };
        Stiffness { walk: rms(|s| s.walk), scatter: rms(|s| s.scatter) }
    } else {
        likely
    };
    let allowed: Vec<&Found> = within.iter().map(|(_, f)| f).collect();
    for g in (0..given.len()).filter(|g| given[*g] == Given::Open) {
        let mut least_margin = f64::INFINITY;
        for other in &allowed {
            let same = other.complete && other.choice[g] == best.choice[g];
            least_margin = least_margin.min(if same { other.margin[g] } else { 0.0 });
        }
        let decided = least_margin >= margin;
        let link = match (decided, best.choice[g]) {
            (false, _) => Link::NotUnique,
            (true, JUMP) => Link::Jump,
            // a phase that is this far from where the run puts it is a jump, whatever its turns
            (true, _) if miss(g).0.abs() > opt.max_jump => Link::Jump,
            // and one that is that many of its errors from it is not bridged: the first gap of a
            // run is predicted from little when it is reached, and a jump there shows only so
            (true, _) if miss(g).0.abs() >= opt.sigmas * miss(g).1 => Link::NotUnique,
            (true, _) => Link::Connected,
        };
        let turns = if link == Link::Connected { f64::from(best.choice[g]) } else { 0.0 };
        whole.gaps[g] = Some(Decided { link, turns, margin: least_margin });
        whole.bridged += usize::from(link == Link::Connected);
        whole.jumps += usize::from(link == Link::Jump);
    }
    if whole.bridged + whole.jumps < tried {
        let loosest: Vec<(Stiffness, f64)> = within.iter().map(|(s, _)| (*s, rates)).collect();
        whole.needed = Some(needed(&loosest, false, likely, rates));
    }
    whole
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::transfer::Series;

    const NU: f64 = 8.4e9;

    /// A small generator of normal deviates (a 64-bit mix and Box-Muller): enough for tests.
    struct Rng(u64);

    impl Rng {
        fn uniform(&mut self) -> f64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
        }

        fn normal(&mut self) -> f64 {
            (-2.0 * (1.0 - self.uniform()).ln()).sqrt() * (TAU * self.uniform()).cos()
        }
    }

    /// What a station of the tests does: its delay [s] at a time, and the rate.
    #[derive(Clone, Copy)]
    struct Clock {
        rate: f64,
        /// A slow wander: `amplitude sin(2 pi t / period)` of delay [s].
        amplitude: f64,
        period: f64,
    }

    impl Clock {
        fn delay(&self, t: f64) -> f64 {
            25e-9 + self.rate * t + self.amplitude * (TAU * t / self.period).sin()
        }

        fn delay_rate(&self, t: f64) -> f64 {
            self.rate + self.amplitude * TAU / self.period * (TAU * t / self.period).cos()
        }
    }

    /// `n` scans of 60 s every `cycle` seconds of a station on `clock`, measured with these errors
    /// of phase [rad], delay [s] and rate [s/s]; and the turns of each phase, for the truth.
    fn measured(n: usize, cycle: f64, clock: Clock, errors: [f64; 3], rng: &mut Rng) -> (Vec<Point>, Vec<f64>) {
        let mut turns = Vec::new();
        let points = (0..n)
            .map(|k| {
                let time = 30.0 + cycle * k as f64;
                let phase = -TAU * NU * clock.delay(time) + errors[0] * rng.normal();
                turns.push(((phase + PI) / TAU).floor());
                Point {
                    time,
                    start: time - 30.0,
                    stop: time + 30.0,
                    phase: wrap(phase),
                    delay: clock.delay(time) + errors[1] * rng.normal(),
                    rate: clock.delay_rate(time) + errors[2] * rng.normal(),
                    sigma_phase: errors[0],
                    sigma_delay: errors[1],
                    sigma_rate: errors[2],
                }
            })
            .collect();
        (points, turns)
    }

    /// A weak calibrator on a long cycle: phases to 4 deg, rates to 0.1 ps/s, which is 82 deg
    /// over the 270 s to the next scan, delays to 0.3 ns (2.5 turns).
    const WEAK: [f64; 3] = [0.07, 0.3e-9, 0.1e-12];
    const CYCLE: f64 = 270.0;

    /// The turns across each gap of a connected series against the truth: bridged, and wrong.
    fn score(series: &Series, turns: &[f64]) -> (usize, usize) {
        let (mut bridged, mut wrong) = (0, 0);
        for (g, gap) in series.gaps.iter().enumerate() {
            if gap.link == Link::Connected {
                bridged += 1;
                wrong += usize::from(gap.turns != turns[g + 1] - turns[g]);
            }
        }
        (bridged, wrong)
    }

    /// The same of the gaps that the whole run bridged.
    fn score_of_the_run(series: &Series, turns: &[f64]) -> (usize, usize) {
        let (mut bridged, mut wrong) = (0, 0);
        let whole = series.whole.as_ref().unwrap();
        for (g, gap) in series.gaps.iter().enumerate() {
            if gap.link == Link::Connected && whole.gaps[g].is_some() {
                bridged += 1;
                wrong += usize::from(gap.turns != turns[g + 1] - turns[g]);
            }
        }
        (bridged, wrong)
    }

    /// Two scans rarely decide a gap when the error of a rate times the cycle is near a quarter
    /// turn. The run decides nearly all of them, and none wrongly, over 300 realizations of a
    /// station whose rate wanders slowly; with the run not asked, nothing changes.
    #[test]
    fn the_run_bridges_what_two_scans_cannot() {
        let clock = Clock { rate: 2.1e-12, amplitude: 40e-12, period: 5400.0 };
        let pairs = ConnectOptions { whole: false, ..Default::default() };
        let (mut by_pairs, mut by_run, mut wrong, mut gaps, mut opened) = (0, 0, 0, 0, 0);
        for seed in 0..300 {
            let (points, turns) = measured(24, CYCLE, clock, WEAK, &mut Rng(seed));
            let two = Series::connect(NU, points.clone(), &pairs);
            let all = Series::connect(NU, points, &ConnectOptions::default());
            assert!(two.whole.is_none() && score(&two, &turns).1 == 0);
            let (bridged, bad) = score(&all, &turns);
            assert_eq!(all.count(Link::Jump), 0, "nothing jumps in run {seed}");
            // never fewer than two scans give, and never other turns. (Where the run finds the
            // errors of the rates larger than stated, which a few of 300 runs do by chance, a gap
            // of two scans is opened again; the run bridges it with the same turns here.)
            opened += all.whole.as_ref().map_or(0, |w| w.reopened);
            assert!(bridged >= score(&two, &turns).0, "run {seed}");
            for (a, b) in two.gaps.iter().zip(&all.gaps) {
                assert!(a.link != Link::Connected || (b.link, b.turns) == (a.link, a.turns), "run {seed}");
            }
            by_pairs += score(&two, &turns).0;
            by_run += bridged;
            wrong += bad;
            gaps += all.gaps.len();
        }
        println!(
            "{gaps} gaps: {by_pairs} bridged by two scans, {by_run} with the whole run, {wrong} wrong; {opened} gaps of \
             two scans opened again"
        );
        assert!(by_pairs * 5 < gaps && by_run * 100 >= gaps * 97 && wrong == 0, "{by_pairs} {by_run} {wrong}");
        assert!(opened * 10 < by_pairs, "{opened}");
    }

    /// Phases that have nothing to do with each other from scan to scan (a turn of its own for
    /// each) are not bridged by the run, whatever the rates say, and the scatter it finds is that
    /// of phases anywhere on the circle.
    #[test]
    fn unrelated_phases_are_not_bridged() {
        let clock = Clock { rate: 2.1e-12, amplitude: 0.0, period: 1.0 };
        let (mut bridged, mut tried, mut jumps) = (0, 0, 0);
        let mut scatters = Vec::new();
        for seed in 0..200 {
            let mut rng = Rng(1000 + seed);
            let (mut points, _) = measured(24, CYCLE, clock, WEAK, &mut rng);
            points.iter_mut().for_each(|p| p.phase = wrap(p.phase + TAU * rng.uniform()));
            let series = Series::connect(NU, points, &ConnectOptions::default());
            let whole = series.whole.as_ref().unwrap();
            bridged += whole.bridged;
            jumps += whole.jumps;
            tried += whole.tried;
            scatters.push(whole.stiffness.scatter.to_degrees());
            assert!(whole.needed.is_some());
        }
        println!("{tried} gaps tried: {bridged} bridged, {jumps} jumps; scatter {:.0} deg", median(scatters.clone()));
        assert!(tried > 4000 && bridged == 0 && jumps == 0, "{bridged} {jumps}");
        assert!(median(scatters) >= 64.0);
    }

    /// A phase that jumps by 140 deg between two scans and stays there: the run finds the jump
    /// in that gap, bridges the others, and does not bend the phase through it.
    #[test]
    fn a_jump_is_found_and_not_smoothed_over() {
        let clock = Clock { rate: 2.1e-12, amplitude: 40e-12, period: 5400.0 };
        let (mut found, mut wrong, mut others) = (0, 0, 0);
        for seed in 0..200 {
            let (mut points, turns) = measured(24, CYCLE, clock, WEAK, &mut Rng(5000 + seed));
            // (the turns of the phases after the jump are counted from the phases as they are)
            let jumped: Vec<f64> = points[12..].iter().map(|p| p.phase + 140f64.to_radians()).collect();
            let mut truth = turns.clone();
            for (k, phase) in jumped.iter().enumerate() {
                points[12 + k].phase = wrap(*phase);
                truth[12 + k] += ((phase + PI) / TAU).floor();
            }
            let series = Series::connect(NU, points, &ConnectOptions::default());
            found += usize::from(series.gaps[11].link == Link::Jump);
            // a jump that the run bridges is smoothed over (two scans bridge it by themselves where
            // their rates happen to miss by as much: that is not the run's)
            let by_the_run = series.whole.as_ref().is_some_and(|w| w.gaps[11].is_some());
            wrong += usize::from(series.gaps[11].link == Link::Connected && by_the_run);
            for (g, gap) in series.gaps.iter().enumerate().filter(|(g, _)| *g != 11) {
                others += usize::from(gap.link == Link::Connected);
                wrong += usize::from(gap.link == Link::Connected && gap.turns != truth[g + 1] - truth[g]);
                wrong += usize::from(gap.link == Link::Jump);
            }
        }
        println!("the jump found in {found} of 200 runs; {others} of {} other gaps bridged; {wrong} wrong", 200 * 22);
        // (where it is not found it is left open: with the errors of this run a jump is decided
        // from 7 errors of the loosest prediction the run allows, which 140 deg is not always)
        assert!(found >= 160 && wrong == 0 && others * 100 >= 200 * 22 * 97, "{found} {others} {wrong}");
    }

    /// Rates three times worse (0.3 ps/s: 0.7 turns over a cycle) and a first gap of three
    /// cycles: the prediction across it is loose by turns, and every number of turns that it
    /// allows is followed, not the nearest few (which let a run settle a whole turn per cycle
    /// off, in every gap). Nothing is wrong; and where a long run of such scans would decide,
    /// no cycle or bandwidth is named as what the open gaps need.
    #[test]
    fn a_prediction_that_is_loose_by_turns_is_followed_through_all_of_them() {
        let clock = Clock { rate: 2.1e-12, amplitude: 0.0, period: 1.0 };
        let (mut bridged, mut wrong, mut gaps, mut none_named) = (0, 0, 0, 0);
        for seed in 0..300 {
            let (mut points, mut turns) =
                measured(26, CYCLE, clock, [WEAK[0], WEAK[1], 0.3e-12], &mut Rng(9000 + seed));
            points.drain(1..3);
            turns.drain(1..3);
            let series = Series::connect(NU, points, &ConnectOptions::default());
            let (b, w) = score_of_the_run(&series, &turns);
            (bridged, wrong, gaps) = (bridged + b, wrong + w, gaps + series.gaps.len());
            if let Some(needed) = series.whole.as_ref().and_then(|w| w.needed).filter(|n| n.sigma_now <= n.sigma) {
                assert!(needed.cycle.is_none() && needed.scan.is_none() && needed.bandwidth.is_none());
                none_named += 1;
            }
        }
        println!(
            "a first gap of three cycles, rates to 0.3 ps/s: {bridged} of {gaps} gaps bridged, {wrong} wrong; {none_named} runs with open gaps that no cycle would close"
        );
        assert!(wrong == 0 && bridged * 2 > gaps, "{bridged} {wrong}");
    }

    /// A jump of 100 deg before the second scan, where the run has nothing behind it to predict
    /// from: seen from the scans after it, and rarely bridged (it is 3 errors of that prediction
    /// or more in all but a few runs). And numbers that are not numbers decide nothing.
    #[test]
    fn a_jump_at_the_start_is_not_bridged() {
        let clock = Clock { rate: 2.1e-12, amplitude: 40e-12, period: 5400.0 };
        let (mut bridged, mut jumps) = (0, 0);
        for seed in 0..200 {
            let (mut points, _) = measured(24, CYCLE, clock, WEAK, &mut Rng(11000 + seed));
            points[1..].iter_mut().for_each(|p| p.phase = wrap(p.phase + 100f64.to_radians()));
            let series = Series::connect(NU, points, &ConnectOptions::default());
            let by_the_run = series.whole.as_ref().is_some_and(|w| w.gaps[0].is_some());
            bridged += usize::from(series.gaps[0].link == Link::Connected && by_the_run);
            jumps += usize::from(series.gaps[0].link == Link::Jump);
        }
        println!("a jump of 100 deg in the first gap: bridged by the run in {bridged} of 200 runs, a jump in {jumps}");
        assert!(bridged <= 12, "{bridged}");
        let (mut points, _) = measured(8, CYCLE, clock, WEAK, &mut Rng(1));
        points[0].sigma_rate = f64::INFINITY;
        points[3].sigma_phase = f64::NAN;
        let series = Series::connect(NU, points, &ConnectOptions::default());
        assert_eq!(series.whole.as_ref().map(|w| w.bridged), Some(0));
        // an error that is not a number is no small error: neither two scans nor the run bridge
        // a gap next to it (the run bridges none), whichever number it is
        type Spoil = fn(&mut Point);
        let spoils: [Spoil; 4] =
            [|p| p.sigma_phase = f64::NAN, |p| p.sigma_rate = f64::NAN, |p| p.phase = f64::NAN, |p| p.rate = f64::NAN];
        for spoil in spoils {
            let (mut points, _) = measured(12, CYCLE, clock, [0.02, WEAK[1], 0.02e-12], &mut Rng(3));
            let sound = Series::connect(NU, points.clone(), &ConnectOptions::default());
            assert_eq!(sound.count(Link::Connected), 11);
            spoil(&mut points[4]);
            let series = Series::connect(NU, points, &ConnectOptions::default());
            assert!(
                series.gaps[3].link != Link::Connected && series.gaps[4].link != Link::Connected,
                "{:?}",
                series.gaps
            );
            assert_eq!(series.by_run(), (0, 0));
        }
    }

    /// Rates whose errors are larger than the fits state. With the errors taken at their word a
    /// run of rates that happen to lie to one side fits a whole turn per cycle off better than
    /// the truth, by any margin; and one gap that two scans got wrong with them holds the run to
    /// that. The run finds how large the errors are from what the rates miss, takes them so, and
    /// opens again what two scans decided with less: nothing is wrong at 1.5, 2 and 3 times the
    /// stated errors, with 6 scans and with 24, where 5 of 446 were at three times with 6 scans
    /// (and, with the errors found and the gaps of two scans held, 110 of 733 with 24).
    #[test]
    fn rate_errors_larger_than_stated_are_found() {
        let clock = Clock { rate: 2.1e-12, amplitude: 0.0, period: 1.0 };
        for n in [6usize, 24] {
            let runs = if n == 6 { 300 } else { 40 };
            for factor in [1.0f64, 1.5, 2.0, 3.0] {
                let (mut bridged, mut wrong, mut reopened, mut found) = (0, 0, 0, Vec::new());
                for seed in 0..runs {
                    let mut rng = Rng(20000 + seed);
                    let (mut points, turns) = measured(n, CYCLE, clock, WEAK, &mut rng);
                    let more = (factor * factor - 1.0).sqrt() * WEAK[2];
                    points.iter_mut().for_each(|p| p.rate += more * rng.normal());
                    let series = Series::connect(NU, points, &ConnectOptions::default());
                    let (b, w) = score(&series, &turns);
                    (bridged, wrong) = (bridged + b, wrong + w);
                    let whole = series.whole.as_ref().unwrap();
                    reopened += whole.reopened;
                    found.push(whole.rates);
                }
                println!(
                    "{n} scans, rate errors {factor} times what is stated: {wrong} wrong of {bridged} bridged (of {}); \
                     found {} times in the median; {reopened} gaps of two scans opened again",
                    runs as usize * (n - 1),
                    median(found.clone())
                );
                assert_eq!(wrong, 0, "{n} scans, {factor} times");
                // 24 scans say how large the errors are
                assert!(n < 24 || (median(found) / factor - 1.0).abs() < 0.3, "{n} scans, {factor} times");
            }
        }
    }

    /// One bad rate gives two adjacent gaps a plausible but wrong turn. Every pair can pass,
    /// leaving the fit no reason to run unless the rates are checked first.
    #[test]
    fn the_rates_can_reopen_a_run_that_every_pair_passes() {
        let points: Vec<_> = (0..5)
            .map(|k| {
                let time = f64::from(k) * CYCLE;
                Point {
                    time,
                    start: time - 30.0,
                    stop: time + 30.0,
                    rate: if k == 2 { 2.0 / (NU * CYCLE) } else { 0.0 },
                    sigma_phase: 4f64.to_radians(),
                    sigma_rate: 62f64.to_radians() / (TAU * NU * CYCLE),
                    ..Default::default()
                }
            })
            .collect();
        let pairs = ConnectOptions { whole: false, ..Default::default() };
        let two = Series::connect(NU, points.clone(), &pairs);
        let truth = [0.0; 5];
        assert_eq!(score(&two, &truth), (4, 2));
        assert!(two.rate_scatter().unwrap() > 3.0);
        let all = Series::connect(NU, points, &ConnectOptions::default());
        assert_eq!(all.whole.as_ref().unwrap().reopened, 4);
        assert_eq!(score(&all, &truth).1, 0);
        for (k, gap) in all.gaps.iter().enumerate() {
            if gap.link == Link::NotUnique {
                assert!(all.value((k as f64 + 0.5) * CYCLE).is_err());
            }
        }
    }

    /// The same where the rates say least: errors of 140 deg over a cycle as stated (phases to
    /// 9 deg in scans of 60 s) and twice that in truth. Two scans decide nothing there. Three
    /// runs that were a turn per cycle off in every gap, of 3000 with 12 scans and 3000 with 24,
    /// are open now; with the errors as stated most gaps are bridged as before.
    #[test]
    fn rates_that_lie_to_one_side_do_not_carry_a_run_a_turn_per_cycle_off() {
        let clock = Clock { rate: 2.1e-12, amplitude: 0.0, period: 1.0 };
        let phase = 9f64.to_radians();
        let loose = [phase, WEAK[1], 12f64.sqrt() * phase / 60.0 / (TAU * NU)];
        // 140 deg over a cycle
        assert!((TAU * NU * loose[2] * CYCLE).to_degrees().round() == 140.0);
        let run = |n: usize, seed: u64, factor: f64| {
            let mut rng = Rng(30000 + seed);
            let (mut points, turns) = measured(n, CYCLE, clock, loose, &mut rng);
            let more = (factor * factor - 1.0).sqrt() * loose[2];
            points.iter_mut().for_each(|p| p.rate += more * rng.normal());
            let series = Series::connect(NU, points, &ConnectOptions::default());
            let (bridged, wrong) = score(&series, &turns);
            (bridged, wrong, series.whole.unwrap().rates)
        };
        for (n, seed) in [(12, 189), (12, 386), (24, 2358)] {
            let (bridged, wrong, rates) = run(n, seed, 2.0);
            println!(
                "{n} scans, run {seed}: {bridged} bridged, {wrong} wrong, rate errors found {rates} times the stated"
            );
            assert!(wrong == 0 && rates > 1.0, "{n} {seed}: {bridged} {wrong} {rates}");
        }
        for n in [12usize, 24] {
            let (mut twice, mut wrong, mut stated, mut gaps) = (0, 0, 0, 0);
            for seed in 0..60 {
                let (b, w, _) = run(n, seed, 2.0);
                (twice, wrong) = (twice + b, wrong + w);
                let (b, w, _) = run(n, seed, 1.0);
                (stated, wrong, gaps) = (stated + b, wrong + w, gaps + n - 1);
            }
            println!(
                "{n} scans: of {gaps} gaps {stated} bridged with the errors as stated, {twice} with twice those; {wrong} wrong"
            );
            assert!(
                wrong == 0 && stated * 10 >= gaps * if n == 12 { 7 } else { 9 } && twice < stated,
                "{n}: {stated} {twice} {wrong}"
            );
        }
    }

    /// The regular short-run case from the independent review. Require recovery at the
    /// stated errors without lowering the margin or weakening the irregular-run guard.
    #[test]
    fn a_regular_short_run_can_use_the_ordinary_likelihood_range() {
        let station = Wanderer { walk: 0.0, over: CYCLE, scatter: 0.0, phase: 9f64.to_radians() };
        let (mut bridged, mut wrong) = (0, 0);
        for seed in 0..100 {
            let (points, turns) = station.run(8, CYCLE, 60.0, 1.0, &mut Rng(90_000 + seed));
            let (b, w) = score(&Series::connect(NU, points, &ConnectOptions::default()), &turns);
            bridged += b;
            wrong += w;
        }
        println!("{bridged} of 700 regular gaps bridged, {wrong} wrong");
        assert!(bridged > 350 && wrong == 0);
        let (mut points, _) = station.run(8, CYCLE, 60.0, 1.0, &mut Rng(1));
        let open = [Given::Open; 7];
        assert_eq!(likelihood_range(&points, CYCLE, 1.0, &open), ALLOWED);
        assert_eq!(likelihood_range(&points, CYCLE, 1.5, &open), allowed(8));
        points[7].time += 2.0 * CYCLE;
        assert_eq!(likelihood_range(&points, CYCLE, 1.0, &open), allowed(8));
    }

    /// A short run with long gaps under a rough atmosphere: six scans 810, 810, 810, 270 and 270 s
    /// apart, phases to 4 deg, a phase that wanders by 50 deg rms in 270 s (a case of an
    /// independent review, its numbers as they were). One turn too many in the first gap makes
    /// the phase look straight: a stiff phase was the most likely, the loose ones that are true
    /// were not allowed, and the gap was bridged with the wrong turns at a margin of 51. With
    /// more allowed in a short run ([`allowed`]) and the errors of the rates found (twice the
    /// stated here), the three long gaps stay open and the short ones have their turns.
    #[test]
    fn wrong_turns_that_look_straight_in_a_short_run_are_left_open() {
        let scans = [
            (30.0, -1.9620621911455913, -7.505352060502094e-13, 2.0),
            (840.0, 0.4341414838267603, -4.715159498722407e-13, 5.0),
            (1650.0, 2.6494192360990745, -6.359105398396299e-13, 9.0),
            (2460.0, -0.9792456395774956, -8.981738762615417e-13, 14.0),
            (2730.0, 1.6663474430443408, -4.139250217845923e-13, 15.0),
            (3000.0, -1.6433311972233078, -7.357874894736332e-13, 17.0),
        ];
        let points: Vec<Point> = scans
            .iter()
            .map(|(time, phase, rate, _)| Point {
                time: *time,
                start: time - 30.0,
                stop: time + 30.0,
                phase: *phase,
                delay: 1e-9,
                rate: *rate,
                sigma_phase: 0.06981317007977318,
                sigma_delay: 3e-10,
                sigma_rate: 7.636908322614098e-14,
            })
            .collect();
        let turns: Vec<f64> = scans.iter().map(|s| s.3).collect();
        let series = Series::connect(NU, points, &ConnectOptions::default());
        let links: Vec<(Link, f64)> = series.gaps.iter().map(|g| (g.link, g.turns)).collect();
        println!("{links:?}, rate errors found {} times the stated", series.whole.as_ref().unwrap().rates);
        assert_eq!(score(&series, &turns).1, 0, "{links:?}");
        assert!(links[..3].iter().all(|l| l.0 == Link::NotUnique), "{links:?}");
        assert_eq!(&links[3..], &[(Link::Connected, 1.0), (Link::Connected, 2.0)]);
        assert_eq!((allowed(6), allowed(16), allowed(24), allowed(500)), (4.5, 4.5, 3.0, 3.0));
        assert!((allowed(20) - 3.6).abs() < 1e-12);
    }

    /// What the model does not hold, counted so that it can be said: a rate that every scan has
    /// wrong by the same amount, a phase that swings with a period of exactly three cycles, and
    /// a run whose rates are no further apart than their stated errors allow while those errors
    /// are twice that (one of the 3000 runs of 12 scans above: nothing in it says so).
    #[test]
    fn what_the_model_does_not_hold() {
        let clock = Clock { rate: 2.1e-12, amplitude: 0.0, period: 1.0 };
        type Change<'a> = &'a dyn Fn(&mut [Point], &mut [f64], &mut Rng);
        let count = |n: usize, runs: u64, change: Change| {
            let (mut bridged, mut wrong) = (0, 0);
            for seed in 0..runs {
                let mut rng = Rng(20000 + seed);
                let (mut points, mut turns) = measured(n, CYCLE, clock, WEAK, &mut rng);
                change(&mut points, &mut turns, &mut rng);
                let (b, w) = score_of_the_run(&Series::connect(NU, points, &ConnectOptions::default()), &turns);
                (bridged, wrong) = (bridged + b, wrong + w);
            }
            (bridged, wrong)
        };
        for n in [6usize, 24] {
            let runs = if n == 6 { 300 } else { 40 };
            for bias in [0.2, 0.4] {
                let biased = |points: &mut [Point], _: &mut [f64], _: &mut Rng| {
                    points.iter_mut().for_each(|p| p.rate += bias / (NU * CYCLE));
                };
                let (bridged, wrong) = count(n, runs, &biased);
                println!("{n} scans, every rate off by {bias} turns a cycle: {wrong} wrong of {bridged} bridged");
            }
            for period in [3.0, 4.0] {
                // a swing of the phase by 0.35 turns, with the rate that goes with it
                let swing = |points: &mut [Point], turns: &mut [f64], _: &mut Rng| {
                    let t0 = points[0].time;
                    for (p, turn) in points.iter_mut().zip(turns.iter_mut()) {
                        let pace = TAU / (period * CYCLE);
                        let (sin, cos) = (pace * (p.time - t0)).sin_cos();
                        let phase = p.phase + TAU * *turn + 0.35 * TAU * sin;
                        (p.phase, *turn) = (wrap(phase), ((phase + PI) / TAU).floor());
                        p.rate -= 0.35 * pace * cos / NU;
                    }
                };
                let (bridged, wrong) = count(n, runs, &swing);
                println!("{n} scans, a swing of 0.35 turns every {period} cycles: {wrong} wrong of {bridged} bridged");
            }
        }
        // rates with twice their stated errors (140 deg over a cycle stated) that happen to lie
        // within the stated ones of a rate a turn per cycle off
        let phase = 9f64.to_radians();
        let loose = [phase, WEAK[1], 12f64.sqrt() * phase / 60.0 / (TAU * NU)];
        let mut rng = Rng(30000 + 2309);
        let (mut points, turns) = measured(12, CYCLE, clock, loose, &mut rng);
        points.iter_mut().for_each(|p| p.rate += 3f64.sqrt() * loose[2] * rng.normal());
        let apart = points.windows(2).map(|w| ((w[1].rate - w[0].rate) / loose[2]).powi(2) / 2.0).sum::<f64>() / 11.0;
        let series = Series::connect(NU, points, &ConnectOptions::default());
        let (bridged, wrong) = score(&series, &turns);
        println!(
            "rates of twice their errors that are {:.2} of the stated ones apart: {wrong} wrong of {bridged} bridged",
            apart.sqrt()
        );
        assert!(apart.sqrt() < 1.0 && series.whole.unwrap().rates == 1.0);
    }

    /// Between a stiff phase and an unrelated one: a phase that wanders from scan to scan by a
    /// random step (an atmosphere on a cycle too long for it), which is not what the model takes
    /// it for. The more it wanders the fewer gaps the run bridges, and none wrongly at any size.
    /// (Two scans by themselves bridge 3 to 4 % of the gaps at any size, where their rates happen
    /// to put the phase within 7 deg: with steps of 90 deg and more some of those are wrong, as
    /// they are without the run.)
    #[test]
    fn a_wandering_phase_is_bridged_less_and_never_wrongly() {
        let clock = Clock { rate: 2.1e-12, amplitude: 0.0, period: 1.0 };
        let mut shares = Vec::new();
        for (level, step) in [5.0f64, 10.0, 20.0, 30.0, 45.0, 60.0, 90.0, 120.0].into_iter().enumerate() {
            let (mut bridged, mut wrong, mut gaps, mut jumps, mut pairs, mut pairs_wrong) = (0, 0, 0, 0, 0, 0);
            for seed in 0..40 {
                let mut rng = Rng(20_000 + 1000 * level as u64 + seed);
                let (mut points, _) = measured(24, CYCLE, clock, WEAK, &mut rng);
                // the phase as it went, with its steps, and the turns of what was measured
                let mut wander = 0.0;
                let mut turns = Vec::new();
                for (k, p) in points.iter_mut().enumerate() {
                    wander += if k == 0 { 0.0 } else { step.to_radians() * rng.normal() };
                    let phase = -TAU * NU * clock.delay(p.time) + wander + WEAK[0] * rng.normal();
                    p.phase = wrap(phase);
                    turns.push(((phase + PI) / TAU).floor());
                }
                let series = Series::connect(NU, points, &ConnectOptions::default());
                let (b, w) = score_of_the_run(&series, &turns);
                bridged += b;
                wrong += w;
                pairs += score(&series, &turns).0 - b;
                pairs_wrong += score(&series, &turns).1 - w;
                jumps += series.count(Link::Jump);
                gaps += series.gaps.len();
            }
            println!(
                "steps of {step:5.1} deg rms: of {gaps} gaps {pairs:3} bridged by two scans ({pairs_wrong} wrong), \
                 {bridged:4} by the run ({wrong} wrong); {jumps} jumps"
            );
            assert_eq!(wrong, 0, "steps of {step} deg");
            shares.push(bridged as f64 / gaps as f64);
        }
        assert!(shares[0] > 0.9 && shares[7] < 0.01, "{shares:?}");
        assert!(shares.windows(2).all(|w| w[1] <= w[0] + 0.02), "{shares:?}");
    }

    /// A station as the model has it: a rate that walks so that a phase predicted over `cycle`
    /// seconds from a phase and a rate that are known is off by `walk` [rad], phases that scatter
    /// by `scatter` [rad] beyond their errors, and scans of `scan` seconds with `band` times the
    /// bandwidth at which a scan of 60 s has its phase to `phase` [rad].
    #[derive(Clone, Copy)]
    struct Wanderer {
        walk: f64,
        over: f64,
        scatter: f64,
        phase: f64,
    }

    impl Wanderer {
        fn run(&self, n: usize, cycle: f64, scan: f64, band: f64, rng: &mut Rng) -> (Vec<Point>, Vec<f64>) {
            let q = 3.0 * self.walk * self.walk / self.over.powi(3);
            let error = self.phase / (scan / 60.0 * band).sqrt();
            let rate_error = 12f64.sqrt() * error / scan;
            let (mut phase, mut rate) = (TAU * rng.uniform(), TAU * (rng.uniform() - 0.5) * 4.0 / cycle);
            let mut turns = Vec::new();
            let points = (0..n)
                .map(|k| {
                    let time = scan / 2.0 + cycle * k as f64;
                    let measured = phase + error.hypot(self.scatter) * rng.normal();
                    turns.push(((measured + PI) / TAU).floor());
                    let point = Point {
                        time,
                        start: time - scan / 2.0,
                        stop: time + scan / 2.0,
                        phase: wrap(measured),
                        delay: 1e-9,
                        rate: -(rate + rate_error * rng.normal()) / (TAU * NU),
                        sigma_phase: error,
                        sigma_delay: 0.3e-9,
                        sigma_rate: rate_error / (TAU * NU),
                    };
                    // the rate walks, and the phase with it
                    let (a, b) = (rng.normal(), rng.normal());
                    let step = (q * cycle).sqrt() * a;
                    phase += rate * cycle + cycle * step / 2.0 + (q * cycle.powi(3) / 12.0).sqrt() * b;
                    rate += step;
                    point
                })
                .collect();
            (points, turns)
        }
    }

    /// Inside a gap that the run bridged, the phase is not on the straight line between its two
    /// scans to the errors of those: it wanders, as the run found. The phase in the middle of
    /// such gaps (known here: the station is followed twice as often as it is observed) is off
    /// the line by 1.2, 2.5 and 4.5 of the errors of the line for rates that walk 10, 25 and 40
    /// deg over a cycle, and by 0.6 to 0.8 of the error that is stated with what the run found
    /// added.
    #[test]
    fn the_error_inside_a_gap_bridged_by_the_run_grows_with_what_the_phase_does() {
        for (walk, phase) in [(10.0f64, 6.0f64), (25.0, 4.0), (40.0, 3.0)] {
            let station = Wanderer { walk: walk.to_radians(), over: 300.0, scatter: 0.0, phase: 1e-6 };
            let (mut by_line, mut stated, mut gaps, mut off) = (0.0, 0.0, 0usize, 0.0);
            for seed in 0..40 {
                let mut rng = Rng(60_000 + seed);
                // the truth every 150 s; a scan of 60 s with its errors at every other one
                let (truth, turns) = station.run(47, 150.0, 60.0, 1.0, &mut rng);
                let error = phase.to_radians();
                let rate_error = 12f64.sqrt() * error / 60.0 / (TAU * NU);
                let points: Vec<Point> = truth
                    .iter()
                    .step_by(2)
                    .map(|p| Point {
                        phase: wrap(p.phase + error * rng.normal()),
                        rate: p.rate + rate_error * rng.normal(),
                        sigma_phase: error,
                        sigma_rate: rate_error,
                        ..*p
                    })
                    .collect();
                let series = Series::connect(NU, points, &ConnectOptions::default());
                let by_run = series.whole.as_ref().map(|w| w.gaps.clone()).unwrap_or_default();
                for gap in
                    (0..series.gaps.len()).filter(|g| by_run[*g].is_some() && series.gaps[*g].link == Link::Connected)
                {
                    let middle = &truth[2 * gap + 1];
                    let value = series.value(middle.time).unwrap();
                    let miss = wrap(value.phase - middle.phase - TAU * turns[2 * gap + 1]);
                    let line = (series.points[gap].sigma_phase / 2.0).hypot(series.points[gap + 1].sigma_phase / 2.0);
                    assert!((value.sigma_phase - line.hypot(series.between(gap, 0.5))).abs() < 1e-12);
                    by_line += (miss / line).powi(2);
                    stated += (miss / value.sigma_phase).powi(2);
                    off += miss * miss;
                    gaps += 1;
                }
            }
            let rms = |sum: f64| (sum / gaps as f64).sqrt();
            println!(
                "a rate that walks {walk} deg over a cycle of 300 s, phases to {phase} deg: in the middle of {gaps} gaps that \
                 the run bridged the phase is {:.1} deg rms off the line, {:.1} times the error of the line and {:.2} \
                 times the error that is stated",
                rms(off).to_degrees(),
                rms(by_line),
                rms(stated)
            );
            assert!(gaps > 100 && (0.5..1.1).contains(&rms(stated)), "{gaps} {}", rms(stated));
            assert!(walk < 20.0 || rms(by_line) > 2.0, "{}", rms(by_line));
        }
    }

    #[test]
    fn excess_rate_noise_limits_precision_inside_a_long_gap() {
        let clock = Clock { rate: 2.1e-12, amplitude: 0.0, period: 1.0 };
        let rate = 0.05f64.to_radians() / (TAU * NU);
        let (points, _) = measured(24, 2500.0, clock, [1f64.to_radians(), WEAK[1], rate], &mut Rng(77));
        let mut series = Series::connect(NU, points, &ConnectOptions::default());
        let g = series.gaps.iter().position(|gap| gap.link == Link::Connected).unwrap();
        let run = series.whole.as_mut().unwrap();
        assert!(run.gaps[g].is_some());
        run.rates = 3.0;
        run.stiffness = Stiffness { walk: 0.0, scatter: 0.0 };
        run.interpolation = run.stiffness;
        let point = series.points[g];
        let expected = 0.05 * (2500.0 * (point.stop - point.start) * 5.0 / 6.0 * 8.0 / 4.0).sqrt();
        assert!((series.between(g, 0.5).to_degrees() - expected).abs() < 1e-9);
        assert_eq!(series.between(g, 0.0), 0.0);
    }

    /// What a run names for the gaps that stay open is the least that could decide one, and it
    /// says so. Runs of phases that wander and scatter bridge nothing as they are; each run that
    /// names a cycle, a scan or a bandwidth is observed again a little short of it (a cycle 15 %
    /// longer, scans 15 % shorter, 30 % less bandwidth) and the run bridges none or next to none
    /// there: 0, 0 and 6 of 460 gaps. With what is named it bridges few (0, 3 and 3): that is not
    /// what the numbers promise. (Two scans, which take the errors as stated, bridge more with
    /// more bandwidth; what is named is what the run needs.)
    #[test]
    fn less_than_what_is_named_bridges_next_to_nothing() {
        let station =
            Wanderer { walk: 90f64.to_radians(), over: 300.0, scatter: 10f64.to_radians(), phase: 6f64.to_radians() };
        let by_run = |cycle: f64, scan: f64, band: f64, seed: u64| -> usize {
            let (points, _) = station.run(24, cycle, scan, band, &mut Rng(50_000 + seed));
            Series::connect(NU, points, &ConnectOptions::default()).by_run().0
        };
        let (mut named, mut as_it_is, mut short, mut with) = (0, 0, [0; 3], [0; 3]);
        for seed in 0..60 {
            let (points, _) = station.run(24, 300.0, 60.0, 1.0, &mut Rng(40_000 + seed));
            let series = Series::connect(NU, points, &ConnectOptions::default());
            as_it_is += series.by_run().0;
            let Some(needed) = series.whole.and_then(|w| w.needed) else { continue };
            assert!(!needed.two_scans);
            named += [needed.cycle, needed.scan, needed.bandwidth].iter().any(Option::is_some) as usize;
            if let Some(cycle) = needed.cycle {
                assert!(cycle < 300.0);
                short[0] += by_run(1.15 * cycle, 60.0, 1.0, seed);
                with[0] += by_run(cycle, 60.0, 1.0, seed);
            }
            if let Some(scan) = needed.scan {
                assert!(scan > 60.0);
                short[1] += by_run(300.0, scan / 1.15, 1.0, seed);
                with[1] += by_run(300.0, scan, 1.0, seed);
            }
            if let Some(band) = needed.bandwidth {
                assert!(band > 1.0);
                short[2] += by_run(300.0, 60.0, band / 1.3, seed);
                with[2] += by_run(300.0, 60.0, band, seed);
            }
        }
        println!(
            "{as_it_is} gaps bridged by the run as it is; {named} of 60 runs name what is needed at least; a little short \
             of the cycle, the scan and the bandwidth: {short:?} bridged by the run; with them: {with:?} (of {} each)",
            23 * named
        );
        assert!(named >= 10 && as_it_is == 0, "{named} {as_it_is}");
        assert!(short[0] + short[1] == 0 && short[2] * 50 <= 23 * named, "{short:?}");
    }

    /// What would decide the gaps is said in numbers: with the errors of the weak calibrator and
    /// no run to help (4 scans), a shorter cycle, longer scans or more bandwidth, each of which
    /// brings the predicted phase to the error that decides.
    #[test]
    fn what_is_needed_is_said() {
        let clock = Clock { rate: 2.1e-12, amplitude: 0.0, period: 1.0 };
        let (points, _) = measured(4, CYCLE, clock, WEAK, &mut Rng(7));
        let still = ConnectOptions { stiffness: Some(Stiffness { walk: 0.0, scatter: 0.0 }), ..Default::default() };
        let series = Series::connect(NU, points.clone(), &still);
        let whole = series.whole.as_ref().unwrap();
        assert_eq!((whole.why, whole.bridged), (Some(Why::TooFew), 0));
        let needed = whole.needed.unwrap();
        println!("{needed:?}");
        // two scans decide where a miss of one error and three more stay within half a turn; the
        // run can where the next best turns, a whole turn away, are behind by a chi-square of 36
        assert!((needed.sigma.to_degrees() - 45.0).abs() < 1e-9 && needed.two_scans);
        assert!((deciding_sigma(36.0).to_degrees() - 60.0).abs() < 1e-9);
        assert_eq!((needed.cycle_now, needed.scan_now), (CYCLE, 60.0));
        assert!(needed.cycle.is_some_and(|c| (60.0..CYCLE).contains(&c)), "{:?}", needed.cycle);
        assert!(needed.scan.is_some_and(|s| (60.0..CYCLE).contains(&s)), "{:?}", needed.scan);
        assert!(needed.bandwidth.is_some_and(|b| (1.0..64.0).contains(&b)), "{:?}", needed.bandwidth);
        assert!(needed.pair_target.cycle.unwrap() < needed.cycle.unwrap());
        assert!(needed.pair_target.scan.unwrap() > needed.scan.unwrap());
        assert!(needed.pair_target.bandwidth.unwrap() > needed.bandwidth.unwrap());
        // with room for a phase that walks no bandwidth helps, and the cycle has to be shorter
        let walks = Series::connect(NU, points, &ConnectOptions::default()).whole.unwrap().needed.unwrap();
        assert!(walks.bandwidth.is_none() && walks.cycle.unwrap() < needed.cycle.unwrap(), "{walks:?}");
        assert!(walks.scan.unwrap() > needed.scan.unwrap() && walks.sigma_now > needed.sigma_now);
    }

    /// Reobserve at the proposed scan length with fresh noise. The cycle and bandwidth
    /// alternatives would overlap scans and exceed the bandwidth range respectively.
    #[test]
    fn the_pair_target_leaves_room_for_the_noise_and_walk() {
        let station = Wanderer { walk: 40f64.to_radians(), over: 600.0, scatter: 0.0, phase: 15f64.to_radians() };
        let options = ConnectOptions {
            stiffness: Some(Stiffness { walk: station.walk, scatter: station.scatter }),
            ..Default::default()
        };
        let (points, _) = station.run(24, 600.0, 60.0, 1.0, &mut Rng(44));
        let before = Series::connect(NU, points, &options);
        let target = before.whole.unwrap().needed.unwrap().pair_target;
        assert!(target.cycle.is_none() && target.bandwidth.is_none(), "{target:?}");
        let scan = target.scan.unwrap();
        assert!((60.0..600.0).contains(&scan));
        let (mut connected, mut wrong) = (0, 0);
        for seed in 0..100 {
            let (points, turns) = station.run(24, 600.0, scan, 1.0, &mut Rng(80_000 + seed));
            let after = Series::connect(NU, points, &options);
            let (good, bad) = score(&after, &turns);
            connected += good;
            wrong += bad;
        }
        println!("at {scan:.1} s, {connected} of 2300 bridged, {wrong} wrong");
        assert!(connected >= 1840 && wrong == 0);
    }
}
