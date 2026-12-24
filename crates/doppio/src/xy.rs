//! The phase between X and Y of a linear station in time ([`crate::linear`]).
//!
//! The electronics of the two feeds of a station are not one chain, and the phase between them
//! is not a constant of the run: it drifts, and it steps where a sampler or a delay is set anew.
//! It is measured wherever something shows it (the scans of a source that is not polarized, a
//! circularly polarized tone every few integrations), and a [`Track`] is what is known of it in
//! every band of every station between those measurements:
//!
//! * a step ([`Step`]) is where the measurements before and after a time differ by more than
//!   [`XY_STEP`] and by more than [`STEP_SIGMAS`] of the error of that difference, with a drift
//!   that is common to both sides taken out: up to [`WINDOW`] measurements on each side (more
//!   where it takes more to know a side to 0.1 rad) are fitted by one slope and two levels. A
//!   phase measured at a few times its noise is far off now and then, more often than its error
//!   says: a side is a measurement to [`XY_SURE`] or [`LEAST_WEAK`] poorer ones, and where the
//!   nearest of a side are all poorer the step takes [`WEAK_STEP_SIGMAS`]. The
//!   measurements next to the step differ by half of it or more themselves: what bends
//!   without a break (the phases of feeds that leak, with the feed angle) is no step. The
//!   most significant step of any band is taken first, and it cuts every band of the station:
//!   a band that is measured to 20 deg does not show by itself what one that is measured to 2
//!   deg shows. Then the rest is looked at again, each side by itself, until nothing steps;
//! * a step happened between the last measurement before it and the first after it, in the band
//!   that shows it. A measurement next to it whose error is twice that of the others of its
//!   side has the step in its own data (a few integrations of a tone, some before the step
//!   and some after): it is taken out, and the step is between its neighbors. A measurement
//!   of another band that lies between those two (a calibrator
//!   scan between two scans of the tone) is put before or after the step where it fits one side
//!   better than the other by a chi-square of [`SIDE`], over all bands it is measured in; else
//!   it is in neither, and its time has no phase;
//! * between two steps the phase at a time is taken from the measurements nearest to it, as many
//!   as it takes to know it to [`XY_GOOD`] (half of that on each side, where a side has
//!   them), or all there are: by their mean, or by a line in time, which is not followed
//!   beyond the first and the last of them. A tone that gives 2 deg every few seconds is so
//!   followed from one integration to the next, and a calibrator that gives 20 deg per scan is
//!   averaged over the scans between two steps;
//! * a line is a claim that the phase drifted and did not step, and it takes showing: a slope
//!   at [`SLOPE_SIGMAS`] of its error (with any one poor measurement left out too), and a line
//!   that fits better than two levels with a break between them, by a chi-square of [`SIDE`].
//!   Where the two levels fit better by as much, the phase is the level of its side. Where
//!   neither does, the measurements do not say whether the phase drifted or stepped (a step
//!   too small or too poorly measured to be found): the error then has what the two differ by
//!   at that time, so that a time between is known only as well as they agree. Measurements
//!   that do not fit their mean without showing a slope give it their spread for an error;
//! * the delay between X and Y is the mean of the measurements between the two steps that have
//!   one (a tone has none). Where there is none, a tone away from the middle of the band and
//!   the scans at the middle say it: they are apart by the delay times their distance in
//!   frequency, to a turn of that, and of those delays the one nearest to the delay of another
//!   time is taken ([`Delayed`]; to [`DELAY_PHASE`] or it is not taken). Else the delay of the
//!   nearest measurement in time is kept and it is said ([`At::delay_carried`],
//!   [`Track::without_delay`]): a step of the phase may be a step of the delay, and nothing
//!   in that stretch shows it;
//! * a measurement is at a frequency: the middle of its band, or that of the tone
//!   ([`Point::offset`]). The phase at the middle of the band is that of the tone plus the delay
//!   times the distance, and its error has the error of the delay times that distance in it.
//!
//! What is carried from one band to another: the times of the steps, and between two steps the
//! drift. A delay that is set anew steps the phase of every band by another amount, and the
//! file does not say where in the chain it happened: the size of a step is never carried, and
//! a band without a measurement between two steps has no phase there. A drift is the path
//! before the bands are parted (a cable, a local oscillator), and the bands of a receiver are
//! a percent of its frequency apart: where one band of a station has [`CARRY`] times the good
//! measurements of another between two steps (a tone in one band), the other band takes the changes
//! in time of that band, at a level of its own that its own measurements give
//! ([`Carried`]). Not where those measurements say otherwise: their chi-square about that path
//! above [`CARRY_CHI`] per measurement, or more than [`SIDE`] above what they have about their
//! own mean. A time without a phase has a reason ([`Why`]), and its visibilities are left out.

use std::f64::consts::{PI, TAU};

/// Measurements that differ by more than this [rad] across a time (and by [`STEP_SIGMAS`] of
/// the error of the difference) are a step: half a radian is 3 % of the amplitude if it is
/// averaged over.
pub const XY_STEP: f64 = 0.5;

/// A step is one at this many of the errors of the difference.
pub const STEP_SIGMAS: f64 = 4.0;

/// The measurements on each side of a time that say whether the phase steps there: this many,
/// and more (up to three times as many) while the side is not known to 0.1 rad.
pub const WINDOW: usize = 8;

/// A measurement between the two that show a step is before or after it where it fits one side
/// better by this chi-square.
pub const SIDE: f64 = 9.0;

/// A side of a step is a measurement to this [rad] or better, or [`LEAST_WEAK`] poorer ones.
pub const XY_SURE: f64 = 0.1;
pub const LEAST_WEAK: usize = 3;
/// A step with a side whose [`LEAST_WEAK`] nearest measurements are all poorer is one at this
/// many of its errors.
pub const WEAK_STEP_SIGMAS: f64 = 4.5;

/// A band takes the changes in time of another band of its station that has this many times
/// its measurements to [`XY_SURE`] between two steps (this many, where it has none), unless
/// its own measurements have a chi-square above [`CARRY_CHI`] each about that path.
pub const CARRY: f64 = 4.0;
pub const CARRY_CHI: f64 = 4.0;

/// A slope of the phase in time is followed where the measurements around a time show it at
/// this many of its errors.
pub const SLOPE_SIGMAS: f64 = 4.0;

/// The delay of a stretch is taken from a tone against the scans of its band where the two
/// are this far apart [rad] to this or better.
pub const DELAY_PHASE: f64 = 0.35;

/// The phase at a time is taken from as many measurements around it as bring its error to
/// this [rad].
pub const XY_GOOD: f64 = 0.05;

/// A measurement with an error above this [rad] is none: a phase at 1.5 sigma is anywhere.
pub const XY_USABLE: f64 = 0.7;

fn wrap(x: f64) -> f64 {
    (x + PI).rem_euclid(TAU) - PI
}

/// One measurement of the phase between X and Y of a station in a band.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Point {
    pub time: f64,
    /// First and last time [s] of the data it is from.
    pub span: (f64, f64),
    /// Phase [rad] at `offset` from the middle of the band, and its error.
    pub phase: f64,
    pub sigma: f64,
    /// Delay [s] and its error; the error is infinite where the delay is not measured.
    pub delay: f64,
    pub sigma_delay: f64,
    /// The frequency the phase is at, from the middle of the band [Hz]: 0 for a scan of a
    /// source with a spectrum, the place of the line for a tone.
    pub offset: f64,
    /// What it was measured on: an index into the sources of the track.
    pub source: usize,
}

/// A step of the phase between X and Y of a station.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Step {
    pub station: usize,
    /// The band that shows it best.
    pub band: usize,
    /// It happened between these times [s].
    pub from: f64,
    pub to: f64,
    /// The change [rad] in that band, and in its errors.
    pub phase: f64,
    pub sigmas: f64,
    /// Sources bracketing the step after narrowing the interval across bands.
    /// Each is an index into the sources of the track.
    pub before: usize,
    pub after: usize,
}

/// Why a station has no phase between X and Y in a band at a time.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Why {
    /// The band was never measured.
    Never,
    /// The time is between two measurements across which the phase stepped.
    Stepped { from: f64, to: f64 },
    /// The band has no measurement between the steps before and after the time (the start or
    /// the end of the run where there is none).
    Unmeasured { from: f64, to: f64 },
    /// What there is leaves an error above the limit [rad].
    Poor { sigma: f64 },
}

/// The phase and the delay between X and Y at a time.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct At {
    /// Phase [rad] at the middle of the band, and its error.
    pub phase: f64,
    pub sigma: f64,
    pub delay: f64,
    pub sigma_delay: f64,
    /// The delay is that of a measurement beyond a step, or none at all (zero): the stretch
    /// has none of its own.
    pub delay_carried: bool,
}

/// A band that follows another band of its station between two steps: the changes in time of
/// the band `from`, at the level that the band's own measurements give.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Carried {
    pub station: usize,
    pub band: usize,
    /// The band whose changes are taken.
    pub from: usize,
    /// Which stretch of the station, counted from 0 at the start, a step further at each step.
    pub stretch: usize,
    /// What the band has more than `from` [rad], the error of that, and how many measurements
    /// say it.
    pub level: f64,
    pub sigma: f64,
    pub measurements: usize,
}

/// The delay between X and Y of a band between two steps where no scan measures one: a tone
/// away from the middle of the band and the scans at its middle differ by the delay times how
/// far apart they are in frequency, to a turn of that.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Delayed {
    pub station: usize,
    pub band: usize,
    pub stretch: usize,
    /// Delay [s], its error, and how many scans say it.
    pub delay: f64,
    pub sigma: f64,
    pub measurements: usize,
}

/// What is known of the phase between X and Y of every station in every band.
#[derive(Clone, Debug, PartialEq)]
pub struct Track {
    pub stations: usize,
    pub bands: usize,
    /// The sources of the measurements, by name.
    pub sources: Vec<String>,
    /// `points[station * bands + band]`, in time order.
    pub points: Vec<Vec<Point>>,
    /// The steps, in time order per station.
    pub steps: Vec<Step>,
    /// The bands that follow another between two steps.
    pub carried: Vec<Carried>,
    /// The delays that a tone and the scans of its band give between two steps.
    pub delays: Vec<Delayed>,
    /// The error [rad] of the level of the measurements away from the middle of a band (a tone
    /// whose level is taken from the scans, [`Track::leveled`]), `level[station * bands + band]`:
    /// it is in every phase that such measurements give, and more of them do not bring it down.
    pub level: Vec<f64>,
    /// Station and stretch pairs where the weak scans contradict the bright scans.
    /// Keep direct measurements there but do not interpolate across the disagreement.
    pub inconsistent: Vec<(usize, usize)>,
    /// Scans at odds with both neighbours or with a well measured drift, one entry per band.
    pub outliers: Vec<(usize, f64, f64)>,
}

/// The mean of values with errors, or the line through them at `time` (not beyond the first
/// and the last) where they show a drift, and the error of that. Follow phases in time order, taking
/// the shorter way round between adjacent measurements.
///
/// A change that the values show is a drift where a line fits them better than two levels
/// with a step between them do, by a chi-square of [`SIDE`], and a step the other way round
/// (one that was too small to be found, or has too little on a side): the value is then the
/// level of the side the time is on. Where neither is shown, nothing says which it is: the
/// value is that of the one that fits better, and what the two differ by at that time is in
/// its error, so that the time between is known only as well as the two agree.
fn estimate(points: &[(f64, f64, f64)], time: f64, turns: bool) -> (f64, f64) {
    let weight = |s: f64| 1.0 / (s * s).max(1e-24);
    // A bright measurement at each end can put the circular mean on the wrong side of
    // a drift of more than half a turn. The intervening scans say which way it went.
    let origin = points[0].1;
    let back = |found: f64| if turns { wrap(origin + found) } else { origin + found };
    let mut rows: Vec<_> = points.iter().map(|&(t, v, s)| (t, v - origin, weight(s))).collect();
    rows.sort_by(|a, b| a.0.total_cmp(&b.0));
    if turns {
        let mut previous = rows[0].1;
        for (_, value, _) in &mut rows[1..] {
            *value = previous + wrap(*value - previous);
            previous = *value;
        }
    }
    // the mean of some of them, the error of that (no less than their scatter says), and
    // their chi-square about it
    let flat = |of: &[(f64, f64, f64)]| -> (f64, f64, f64) {
        let w: f64 = of.iter().map(|r| r.2).sum();
        let mean = of.iter().map(|r| r.2 * r.1).sum::<f64>() / w;
        let chi2: f64 = of.iter().map(|r| r.2 * (r.1 - mean).powi(2)).sum();
        let scale = if of.len() > 1 { (chi2 / (of.len() - 1) as f64).max(1.0) } else { 1.0 };
        (mean, (scale / w).sqrt(), chi2)
    };
    let (mean, sigma, _) = flat(&rows);
    let (w, wt): (f64, f64) = rows.iter().fold((0.0, 0.0), |(w, wt), r| (w + r.2, wt + r.2 * r.0));
    let mid = wt / w;
    let (first, last) = (rows[0].0, rows[rows.len() - 1].0);
    let (mut wtt, mut wty) = (0.0, 0.0);
    for (t, y, k) in &rows {
        wtt += k * (t - mid).powi(2);
        wty += k * (t - mid) * (y - mean);
    }
    // a slope is shown at 4 of its errors. A poor measurement is far off now and then, more
    // often than its error says: it has to be shown without any one of them too
    let sigmas = |w: f64, wt: f64, wy: f64, wtt: f64, wty: f64| -> f64 {
        // (from the sums about `mid` and `mean`, of all or with one taken away)
        let (stt, sty) = (wtt - wt * wt / w, wty - wt * wy / w);
        if w > 0.0 && stt > 1e-6 * (last - first).powi(2) * w { sty.abs() / stt.sqrt() } else { 0.0 }
    };
    let sure = 1.0 / (XY_SURE * XY_SURE);
    let mut least = sigmas(w, 0.0, 0.0, wtt, wty);
    for (t, y, k) in rows.iter().filter(|r| r.2 < sure) {
        let (dt, dy) = (t - mid, y - mean);
        least = least.min(sigmas(w - k, -k * dt, -k * dy, wtt - k * dt * dt, wty - k * dt * dy));
    }
    // A bright endpoint can have nearly all the weight. If even without the worst
    // weak scan the model fails, its error must reflect the discrepancies of the
    // intervening scans, not only the small scatter of the endpoints.
    let misfit = |slope: f64, free: usize| {
        let (mut chi2, mut worst, mut scatter) = (0.0, 0.0_f64, 0.0);
        for &(t, y, k) in &rows {
            let r2 = (y - mean - slope * (t - mid)).powi(2);
            chi2 += k * r2;
            scatter += r2;
            if k < sure {
                worst = worst.max(k * r2);
            }
        }
        let dof = rows.len().saturating_sub(free + usize::from(worst > 0.0)) as f64;
        if dof >= 1.0 && chi2 - worst > dof + 3.0 * (2.0 * dof).sqrt() {
            if rows.iter().filter(|r| r.2 < sure).count() >= LEAST_WEAK {
                (scatter / rows.len() as f64).sqrt()
            } else {
                (chi2 / w).sqrt()
            }
        } else {
            0.0
        }
    };
    let weak = rows.iter().all(|r| r.2 < sure);
    if !(rows.len() >= 2 && last > first && least >= SLOPE_SIGMAS) {
        // A trend that disappears when a weak scan is left out is no basis for
        // extrapolation. Away from the scans allow for its full departure from the mean.
        let trend =
            if weak && wtt > 0.0 && wty.abs() >= SLOPE_SIGMAS * wtt.sqrt() { (time - mid) * wty / wtt } else { 0.0 };
        return (back(mean), sigma.hypot(trend).max(misfit(0.0, 1)));
    }
    // the line, and the two levels that fit best
    let slope = wty / wtt;
    let chi2_line: f64 = rows.iter().map(|(t, y, k)| k * (y - mean - slope * (t - mid)).powi(2)).sum();
    let levels = |k: usize| flat(&rows[..k]).2 + flat(&rows[k..]).2;
    let split = (1..rows.len())
        .filter(|k| rows[*k].0 > rows[*k - 1].0)
        .min_by(|a, b| levels(*a).total_cmp(&levels(*b)))
        .unwrap_or(1);
    let (before, after) = rows.split_at(split);
    let at = time.clamp(first, last) - mid;
    let scale = if rows.len() > 2 { (chi2_line / (rows.len() - 2) as f64).max(1.0) } else { 1.0 };
    // Do not extrapolate a measured drift beyond the interval that supports it.
    // The difference from continuing at the measured rate is unknown there.
    let beyond = if weak { (time - time.clamp(first, last)) * slope } else { 0.0 };
    let on_line = (mean + slope * at, ((1.0 / w + at * at / wtt) * scale).sqrt().hypot(beyond).max(misfit(slope, 2)));
    // the level of the side the time is on; between the two sides, the one further from the line
    let (left, right) = (flat(before), flat(after));
    let between = time > before[before.len() - 1].0 && time < after[0].0;
    let further = (left.0 - on_line.0).abs() >= (right.0 - on_line.0).abs();
    let on_level = if time <= before[before.len() - 1].0 || (between && further) { left } else { right };
    let says = |side: &[(f64, f64, f64)]| side.len() >= LEAST_WEAK || side.iter().any(|r| r.2 >= sure);
    let apart = levels(split) - chi2_line;
    if rows.len() >= 3 && apart >= SIDE {
        (back(on_line.0), on_line.1)
    } else if rows.len() >= 3 && -apart >= SIDE && !between && says(before) && says(after) {
        (back(on_level.0), on_level.1)
    } else {
        // neither is shown: the one that fits better, and what they differ by is not known
        let (value, sigma) = if apart >= 0.0 { on_line } else { (on_level.0, on_level.1) };
        (back(value), sigma.hypot(on_line.0 - on_level.0))
    }
}

/// The mean of phases on the circle by their errors, and the sum of their weights.
fn level(points: &[&Point]) -> (f64, f64) {
    let (mut re, mut im, mut w) = (0.0, 0.0, 0.0);
    for p in points {
        let weight = 1.0 / (p.sigma * p.sigma).max(1e-24);
        (re, im, w) = (re + weight * p.phase.cos(), im + weight * p.phase.sin(), w + weight);
    }
    (im.atan2(re), w)
}

/// Squared residual of a scan in units of its variance. Compare with a drift of `angle`
/// between the bright scans, holding the endpoint outside them or with one scan alone.
fn drift_residual(p: &Point, a: &Point, b: &Point, angle: f64) -> f64 {
    let fraction = if b.time > a.time { ((p.time - a.time) / (b.time - a.time)).clamp(0.0, 1.0) } else { 0.0 };
    (wrap(p.phase - a.phase - fraction * angle) / p.sigma.max(1e-12)).powi(2)
}

/// The better of the short and long paths, and its chi-square.
fn drift(a: &Point, b: &Point, points: &[&Point]) -> (f64, f64) {
    let short = wrap(b.phase - a.phase);
    let long = short - short.signum() * TAU;
    let fit = |angle| points.iter().map(|p| drift_residual(p, a, b, angle)).sum::<f64>();
    let (near, far) = (fit(short), fit(long));
    if near <= far { (short, near) } else { (long, far) }
}

/// Whether a drift between two bright scans also fits the weak ones between them.
/// Test the short and long ways round. A single weak scan near one end can tell
/// neither the sense of the drift nor even whether the change was sudden.
fn fits_drift(points: &[&Point]) -> bool {
    if points.len() < 3 || !points.iter().any(|p| p.sigma > XY_SURE) {
        return false;
    }
    let (a, b) = (points[0], points[points.len() - 1]);
    if a.sigma > XY_SURE || b.sigma > XY_SURE || b.time <= a.time {
        return false;
    }
    let between = &points[1..points.len() - 1];
    drift(a, b, between).1 < between.len() as f64 + SIDE
}

/// What the measurements `before` and `after` a time (nearest first) say of a step between
/// them: its size [rad] and the error of that, with one slope for both sides taken out where
/// they show one.
fn across(before: &[&Point], after: &[&Point]) -> (f64, f64) {
    let ((left, wl), (right, wr)) = (level(before), level(after));
    let plain = (wrap(right - left), (1.0 / wl + 1.0 / wr).sqrt());
    if before.len() + after.len() < 4 {
        return plain;
    }
    // levels of the two sides and one slope: y = a_side + b (t - t0)
    let t0 = (before[0].time + after[0].time) / 2.0;
    let rows: Vec<(usize, f64, f64, f64)> = before
        .iter()
        .map(|p| (0, p, left))
        .chain(after.iter().map(|p| (1, p, right)))
        .map(|(side, p, origin)| (side, p.time - t0, wrap(p.phase - origin), 1.0 / (p.sigma * p.sigma).max(1e-24)))
        .collect();
    let (mut n, mut r) = ([[0.0f64; 3]; 3], [0.0f64; 3]);
    for (side, t, y, w) in &rows {
        let g = [if *side == 0 { 1.0 } else { 0.0 }, if *side == 1 { 1.0 } else { 0.0 }, *t];
        for i in 0..3 {
            r[i] += w * g[i] * y;
            for j in 0..3 {
                n[i][j] += w * g[i] * g[j];
            }
        }
    }
    let Some(inv) = inverse3(&n) else { return plain };
    let x: Vec<f64> = (0..3).map(|i| (0..3).map(|j| inv[i][j] * r[j]).sum()).collect();
    let chi2: f64 = rows.iter().map(|(side, t, y, w)| w * (y - x[*side] - x[2] * t).powi(2)).sum();
    let scale = (chi2 / (rows.len() - 3) as f64).max(1.0);
    let variance = (inv[0][0] + inv[1][1] - 2.0 * inv[0][1]) * scale;
    if !variance.is_finite() || variance <= 0.0 {
        return plain;
    }
    (wrap(right + x[1] - left - x[0]), variance.sqrt())
}

/// The inverse of a symmetric positive definite 3 x 3 matrix; `None` where it is not one.
fn inverse3(a: &[[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let c = |i: usize, j: usize| {
        let (i1, i2, j1, j2) = ((i + 1) % 3, (i + 2) % 3, (j + 1) % 3, (j + 2) % 3);
        a[i1][j1] * a[i2][j2] - a[i1][j2] * a[i2][j1]
    };
    let det = a[0][0] * c(0, 0) + a[0][1] * c(0, 1) + a[0][2] * c(0, 2);
    let scale = a[0][0] * a[1][1] * a[2][2];
    if !det.is_finite() || !scale.is_finite() || det <= 1e-10 * scale {
        return None;
    }
    let mut out = [[0.0; 3]; 3];
    for (i, row) in out.iter_mut().enumerate() {
        for (j, cell) in row.iter_mut().enumerate() {
            *cell = c(j, i) / det;
        }
    }
    Some(out)
}

impl Track {
    /// The track of measurements per station and band (`points[station * bands + band]`, in any
    /// order), with its steps found. Measurements with errors above [`XY_USABLE`] are dropped.
    pub fn new(stations: usize, bands: usize, sources: Vec<String>, mut points: Vec<Vec<Point>>) -> Track {
        points.resize(stations * bands, Vec::new());
        for of in &mut points {
            of.retain(|p| p.sigma.is_finite() && p.sigma <= XY_USABLE && p.phase.is_finite());
            of.sort_by(|a, b| a.time.total_cmp(&b.time));
        }
        let level = vec![0.0; stations * bands];
        let mut track = Track {
            stations,
            bands,
            sources,
            points,
            steps: Vec::new(),
            carried: Vec::new(),
            delays: Vec::new(),
            inconsistent: Vec::new(),
            outliers: Vec::new(),
            level,
        };
        for station in 0..stations {
            // A weak scan near a null can land half a turn away in several bands
            // at once. Do not unwrap through it or reject the rest of the stretch.
            for band in 0..bands {
                let of = &mut track.points[station * bands + band];
                let mut isolated = Vec::new();
                for trio in of.windows(3) {
                    let (a, p, b) = (trio[0], trio[1], trio[2]);
                    if p.offset == 0.0
                        && p.sigma > XY_SURE
                        && a.offset == 0.0
                        && b.offset == 0.0
                        && wrap(a.phase - b.phase).abs() < XY_STEP.max(2.0 * a.sigma.hypot(b.sigma))
                        && [a, b].iter().all(|q| wrap(p.phase - q.phase).abs() > PI / 2.0)
                    {
                        isolated.push(p.time);
                        track.outliers.push((station, p.span.0, p.span.1));
                    }
                }
                of.retain(|p| !isolated.contains(&p.time));
            }
            // the most significant step of any band, then again with every band cut there
            for _ in 0..64 {
                let Some((step, within)) = track.next_step(station) else { break };
                // (a measurement that holds the step in its own data says nothing of either side)
                let of = &mut track.points[station * bands + step.band];
                of.retain(|p| !within.iter().any(|(offset, time)| p.offset == *offset && p.time == *time));
                track.steps.push(step);
                track.steps.sort_by(|a, b| (a.station, a.from).partial_cmp(&(b.station, b.from)).unwrap());
            }
        }
        // the measurements of other bands between the two that show a step: before it or after
        for k in 0..track.steps.len() {
            track.narrow(k);
        }
        // A weak scan next to the gap locates the step only to its midpoint. Its
        // average can still fit one side when the last few integrations belong to
        // the other. Keep the measurement itself as the boundary of the stretch.
        // The tone times steps inside its own scans, but a calibrator scan
        // in a gap between tone scans still needs the same protection.
        for step in &mut track.steps {
            let (from, to) = (step.from, step.to);
            for of in &track.points[step.station * bands..(step.station + 1) * bands] {
                for p in of.iter().filter(|p| p.sigma > XY_SURE && p.offset == 0.0) {
                    if p.span.1 == from {
                        step.from = step.from.min(p.time);
                    }
                    if p.span.0 == to {
                        step.to = step.to.max(p.time);
                    }
                }
            }
        }
        for station in 0..stations {
            for stretch in 0..=track.steps_of(station).count() {
                for band in 0..bands {
                    let found = track.delay_of(station, band, stretch);
                    track.delays.extend(found);
                }
            }
        }
        for station in 0..stations {
            for stretch in 0..=track.steps_of(station).count() {
                let found = track.carry(station, stretch);
                track.carried.extend(found);
                if track.inconsistent_scans(station, stretch) {
                    track.inconsistent.push((station, stretch));
                }
            }
        }
        track
    }

    /// A step missed by one band can put the scans of another in the wrong stretch.
    /// Test all weak continuum measurements against the bright ones there, both in
    /// each scan across bands and over the stretch. The per-scan test catches a short
    /// excursion that would disappear among many well measured scans.
    fn inconsistent_scans(&self, station: usize, stretch: usize) -> bool {
        // With a common measured drift, carry checks each scan against that
        // path. It can follow a real drift even with a single bright scan on
        // this side of a step, where the endpoint check below would fail.
        if self.bands > 1
            && self.carried.iter().filter(|c| c.station == station && c.stretch == stretch).count() == self.bands - 1
        {
            return false;
        }
        let mut residuals = Vec::new();
        for band in 0..self.bands {
            let rows = self
                .of(station, band)
                .iter()
                .filter(|p| p.offset == 0.0 && self.stretch(station, p.time) == Some(stretch));
            let mut bright = rows.clone().filter(|p| p.sigma <= XY_SURE);
            let Some(a) = bright.next() else { continue };
            let b = bright.next_back().unwrap_or(a);
            // With a series of precise scans the outermost pair alone is no
            // reference for all the rest. The local fits already use those scans.
            if bright.next().is_some() {
                continue;
            }
            let weak: Vec<_> = rows.filter(|p| p.sigma > XY_SURE).collect();
            let (angle, _) = drift(a, b, &weak);
            for p in weak {
                let z2 = drift_residual(p, a, b, angle);
                let r2 = z2 * p.sigma.powi(2);
                // A single scan can trigger the veto only if two bands are
                // individually more than one error beyond the minimum step.
                let large = z2 > 4.0 && r2 > (XY_STEP + p.sigma).powi(2);
                residuals.push((p.span, z2, r2, large));
            }
        }
        // One noisy scan can be far off. Require evidence in more than one
        // measurement and a change comparable to the steps we seek.
        let n = residuals.len().saturating_sub(1) as f64;
        let (mut chi2, mut peak, mut scatter) = (0.0, 0.0_f64, 0.0);
        for &(_, z2, r2, _) in &residuals {
            chi2 += z2;
            peak = peak.max(z2);
            scatter += r2;
        }
        if scatter > (n + 1.0) * XY_STEP.powi(2)
            && chi2 - peak - n > (WEAK_STEP_SIGMAS * (2.0 * n).sqrt()).max(STEP_SIGMAS.powi(2))
        {
            return true;
        }
        residuals.sort_by(|((a, _), ..), ((b, _), ..)| a.total_cmp(b));
        let (mut end, mut excess, mut large) = (f64::NEG_INFINITY, 0.0, 0);
        for ((from, to), z2, _, significant) in residuals {
            if from > end {
                excess = 0.0;
                large = 0;
            }
            excess += z2 - 1.0;
            large += usize::from(significant);
            end = end.max(to);
            if large >= 2 && excess > WEAK_STEP_SIGMAS.powi(2) {
                return true;
            }
        }
        false
    }

    /// The delay of a band in a stretch that no scan there measures, from a tone away from the
    /// middle of the band against the scans at the middle: of the delays a turn of that apart,
    /// the one nearest to the delay measured at another time.
    fn delay_of(&self, station: usize, band: usize, stretch: usize) -> Option<Delayed> {
        let inside = |p: &&Point| self.stretch(station, p.time) == Some(stretch);
        let here: Vec<&Point> = self.of(station, band).iter().filter(inside).collect();
        if here.iter().any(|p| p.sigma_delay.is_finite()) {
            return None;
        }
        // the tone: the frequency away from the middle with the most measurements
        let mut offsets: Vec<f64> = here.iter().map(|p| p.offset).filter(|x| *x != 0.0).collect();
        offsets.sort_by(f64::total_cmp);
        let count = |x: f64| offsets.iter().filter(|o| **o == x).count();
        let offset = offsets.iter().copied().max_by_key(|x| count(*x))?;
        let mut alone = Track {
            stations: self.stations,
            bands: self.bands,
            sources: Vec::new(),
            points: vec![Vec::new(); self.points.len()],
            steps: self.steps.clone(),
            carried: Vec::new(),
            delays: Vec::new(),
            inconsistent: Vec::new(),
            outliers: Vec::new(),
            level: vec![0.0; self.points.len()],
        };
        alone.points[station * self.bands + band] = here.iter().filter(|p| p.offset == offset).map(|p| **p).collect();
        let prior = here.first().map_or(0.0, |p| self.delay(station, band, p.time).0);
        let (mut re, mut im, mut w, mut rows) = (0.0, 0.0, 0.0, Vec::new());
        for p in here.iter().filter(|p| p.offset == 0.0) {
            // (with no delay in it, the track of the tone is the phase at the tone)
            let Ok(path) = alone.own(station, band, p.time) else { continue };
            let (apart, sigma) = (wrap(p.phase - path.phase - TAU * offset * prior), p.sigma.hypot(path.sigma));
            let k = 1.0 / (sigma * sigma).max(1e-24);
            (re, im, w) = (re + k * apart.cos(), im + k * apart.sin(), w + k);
            rows.push((apart, k));
        }
        if rows.is_empty() {
            return None;
        }
        let mean = im.atan2(re);
        let chi2: f64 = rows.iter().map(|(apart, k)| k * wrap(apart - mean).powi(2)).sum();
        let scale = if rows.len() > 1 { (chi2 / (rows.len() - 1) as f64).max(1.0) } else { 1.0 };
        let sigma = (scale / w).sqrt();
        (sigma <= DELAY_PHASE).then(|| Delayed {
            station,
            band,
            stretch,
            delay: prior + mean / (TAU * offset),
            sigma: sigma / (TAU * offset.abs()),
            measurements: rows.len(),
        })
    }

    /// The bands of a station that have measurements between two steps and no delay there:
    /// `(band, stretch)`. Their delay is that of another time ([`At::delay_carried`]).
    pub fn without_delay(&self, station: usize) -> Vec<(usize, usize)> {
        let mut out = Vec::new();
        for stretch in 0..=self.steps_of(station).count() {
            for band in 0..self.bands {
                let first = self.of(station, band).iter().find(|p| self.stretch(station, p.time) == Some(stretch));
                if first.is_some_and(|p| self.delay(station, band, p.time).2) {
                    out.push((band, stretch));
                }
            }
        }
        out
    }

    /// The first and the last time of the measurements of a station in a stretch.
    pub fn span_of(&self, station: usize, stretch: usize) -> Option<(f64, f64)> {
        let times = (0..self.bands)
            .flat_map(|band| self.of(station, band))
            .filter(|p| self.stretch(station, p.time) == Some(stretch));
        times.fold(None, |span: Option<(f64, f64)>, p| {
            Some(span.map_or((p.span.0, p.span.1), |(a, b)| (a.min(p.span.0), b.max(p.span.1))))
        })
    }

    /// The bands of a station that follow its best band in a stretch.
    fn carry(&mut self, station: usize, stretch: usize) -> Vec<Carried> {
        let inside = |p: &&Point| self.stretch(station, p.time) == Some(stretch);
        // how well a band is followed in time: by how many good measurements it has
        let good = |band: usize| self.of(station, band).iter().filter(inside).filter(|p| p.sigma <= XY_SURE).count();
        let counts: Vec<usize> = (0..self.bands).map(good).collect();
        let Some(from) = (0..self.bands).max_by_key(|b| counts[*b]) else { return Vec::new() };
        let follows = |b: &usize| {
            *b != from
                && self.of(station, *b).iter().any(|p| inside(&p))
                && counts[from] as f64 >= CARRY * counts[*b].max(1) as f64
        };
        let mut out = Vec::new();
        let mut outliers = Vec::new();
        for band in (0..self.bands).filter(follows) {
            // the measurements of the band against the path of the other, at the middle of the band
            let mut rows = Vec::new();
            for p in self.of(station, band).iter().filter(inside) {
                let (Ok(path), delay) = (self.own(station, from, p.time), self.delay(station, band, p.time).0) else {
                    continue;
                };
                rows.push((p.phase + TAU * p.offset * delay, path.phase, p.sigma.hypot(path.sigma), p));
            }
            if rows.is_empty() {
                continue;
            }
            let about = |values: &[(f64, f64)]| -> (f64, f64, f64) {
                let (mut re, mut im, mut w) = (0.0, 0.0, 0.0);
                for (v, s) in values {
                    let k = 1.0 / (s * s).max(1e-24);
                    (re, im, w) = (re + k * v.cos(), im + k * v.sin(), w + k);
                }
                let mean = im.atan2(re);
                (mean, w, values.iter().map(|(v, s)| (wrap(v - mean) / s.max(1e-12)).powi(2)).sum())
            };
            let against: Vec<(f64, f64)> = rows.iter().map(|r| (wrap(r.0 - r.1), r.2)).collect();
            let alone: Vec<(f64, f64)> = rows.iter().map(|r| (r.0, r.2)).collect();
            let ((level, w, chi2), (_, _, flat)) = (about(&against), about(&alone));
            let spare = (rows.len() - 1).max(1) as f64;
            if rows.len() > 1 && (chi2 > CARRY_CHI * spare || chi2 > flat + SIDE) {
                continue;
            }
            let scale = if rows.len() > 1 { (chi2 / spare).max(1.0) } else { 1.0 };
            let sigma = (scale / w).sqrt();
            // One excursion can disappear in a good fit over a long stretch.
            // Compare each scan with the actual path plus this band's level.
            // Two bands must each supply half the required squared significance
            // for Track::at to leave out the scan. Other times remain usable.
            for &(phase, path, error, p) in &rows {
                let off = wrap(phase - path - level).abs();
                if p.offset == 0.0 && off > XY_STEP && off * 2.0_f64.sqrt() > WEAK_STEP_SIGMAS * error.hypot(sigma) {
                    outliers.push((station, p.span.0, p.span.1));
                }
            }
            out.push(Carried { station, band, from, stretch, level, sigma, measurements: rows.len() });
        }
        self.outliers.extend(outliers);
        out
    }

    /// The most significant step of a station that its measurements show between the steps
    /// that are known.
    fn next_step(&self, station: usize) -> Option<(Step, Vec<(f64, f64)>)> {
        let mut best: Option<(Step, Vec<(f64, f64)>)> = None;
        for band in 0..self.bands {
            let all = self.of(station, band);
            // the measurements of one kind (at one frequency) are one series
            let mut offsets: Vec<f64> = all.iter().map(|p| p.offset).collect();
            offsets.sort_by(f64::total_cmp);
            offsets.dedup();
            for offset in offsets {
                let series: Vec<&Point> = all.iter().filter(|p| p.offset == offset).collect();
                let stretch: Vec<Option<usize>> = series.iter().map(|p| self.stretch(station, p.time)).collect();
                for i in 0..series.len().saturating_sub(1) {
                    let (Some(here), true) = (stretch[i], stretch[i] == stretch[i + 1]) else { continue };
                    if series[i + 1].span.0 <= series[i].span.1 {
                        continue;
                    }
                    let inside = |k: usize| stretch[k] == Some(here);
                    let side = |indices: &mut dyn Iterator<Item = usize>| -> Vec<&Point> {
                        let (mut taken, mut w) = (Vec::new(), 0.0);
                        for k in indices {
                            if !inside(k) || taken.len() >= 3 * WINDOW || (taken.len() >= WINDOW && w >= 100.0) {
                                break;
                            }
                            taken.push(series[k]);
                            w += 1.0 / (series[k].sigma * series[k].sigma).max(1e-24);
                        }
                        taken
                    };
                    let before = side(&mut (0..=i).rev());
                    let after = side(&mut (i + 1..series.len()));
                    // (a phase measured at a few times its noise is far off now and then, more
                    // often than its error says: one or two of those are no side of a step)
                    let said = |side: &[&Point]| side.len() >= LEAST_WEAK || side.iter().any(|p| p.sigma <= XY_SURE);
                    if !(said(&before) && said(&after)) {
                        continue;
                    }
                    let (change, sigma) = across(&before, &after);
                    let sigmas = if sigma > 0.0 { change.abs() / sigma } else { f64::INFINITY };
                    // (and between sides of poor measurements alone it takes more: there are
                    // many places for a step among them)
                    let sure = |side: &[&Point]| side.iter().take(LEAST_WEAK).any(|p| p.sigma <= XY_SURE);
                    let needed = if sure(&before) && sure(&after) { STEP_SIGMAS } else { WEAK_STEP_SIGMAS };
                    // a step is between the measurements next to it: the nearest of each side
                    // that say something differ by half of it or more, the same way. (What
                    // bends without a break, as the phases of feeds that leak do with the feed
                    // angle, fits two levels and a slope as a step does, and is none.)
                    let nearest = |side: &[&Point]| -> usize {
                        side.iter()
                            .position(|p| p.sigma <= XY_SURE)
                            .map_or(LEAST_WEAK, |k| k + 1)
                            .min(LEAST_WEAK)
                            .min(side.len())
                    };
                    let (b, a) = (nearest(&before), nearest(&after));
                    let here = wrap(level(&after[..a]).0 - level(&before[..b]).0);
                    let there = here * change.signum() > XY_STEP / 2.0;
                    if there
                        && change.abs() > XY_STEP
                        && sigmas > needed
                        && best.as_ref().is_none_or(|b| sigmas > b.0.sigmas)
                        && !fits_drift(&series[i + 1 - before.len()..i + 1 + after.len()])
                    {
                        // a measurement next to the step whose error is twice that of the others
                        // of its side has the step in its own data: the step is then between
                        // the measurements around it, and it is taken out (`offset`, `time`)
                        let odd = |side: &[&Point]| -> bool {
                            let mut others: Vec<f64> = side.iter().skip(1).map(|p| p.sigma).collect();
                            others.sort_by(f64::total_cmp);
                            others.len() >= 2 && side[0].sigma > 2.0 * others[others.len() / 2]
                        };
                        let (mut from, mut to, mut within) = (series[i].span.1, series[i + 1].span.0, Vec::new());
                        let mut sides = (before[0].source, after[0].source);
                        if odd(&before) {
                            (from, within, sides.0) =
                                (before[1].span.1, vec![(offset, series[i].time)], before[1].source);
                        }
                        if odd(&after) {
                            (to, sides.1) = (after[1].span.0, after[1].source);
                            within.push((offset, series[i + 1].time));
                        }
                        let step =
                            Step { station, band, from, to, phase: change, sigmas, before: sides.0, after: sides.1 };
                        best = Some((step, within));
                    }
                }
            }
        }
        best
    }

    /// The measurements of the station between the two that show step `k`, from each end: one
    /// that fits the side it is nearer to better than the other moves the step past it.
    fn narrow(&mut self, k: usize) {
        let step = self.steps[k];
        let station = step.station;
        // by time: what was measured together is judged together
        let mut held: Vec<(usize, Point)> = (0..self.bands)
            .flat_map(|band| self.of(station, band).iter().map(move |p| (band, *p)))
            .filter(|(_, p)| step.from < p.time && p.time < step.to)
            .collect();
        held.sort_by(|a, b| a.1.time.total_cmp(&b.1.time));
        let mut groups: Vec<Vec<(usize, Point)>> = Vec::new();
        for item in held {
            match groups.last_mut() {
                Some(group) if group.iter().any(|(_, p)| item.1.span.0 <= p.span.1) => group.push(item),
                _ => groups.push(vec![item]),
            }
        }
        // how far a group is from what a side says [chi-square], and whether the side says anything
        let misfit = |track: &Track, group: &[(usize, Point)], time: f64| -> (f64, usize) {
            let (mut chi2, mut n) = (0.0, 0);
            for (band, p) in group {
                let Ok(at) = track.at(station, *band, time) else { continue };
                let there = at.phase - TAU * p.offset * at.delay;
                chi2 += wrap(p.phase - there).powi(2) / (p.sigma * p.sigma + at.sigma * at.sigma);
                n += 1;
            }
            (chi2, n)
        };
        let (before, after) = (step.from, step.to);
        let (mut first, mut last) = (0, groups.len());
        while first < last {
            let (near, n) = misfit(self, &groups[first], before);
            let (far, m) = misfit(self, &groups[first], after);
            if n == 0 || m != n || far - near < SIDE {
                break;
            }
            for (_, p) in &groups[first] {
                if p.span.1 > self.steps[k].from {
                    self.steps[k].from = p.span.1;
                    self.steps[k].before = p.source;
                }
            }
            first += 1;
        }
        while last > first {
            let (near, n) = misfit(self, &groups[last - 1], after);
            let (far, m) = misfit(self, &groups[last - 1], before);
            if n == 0 || m != n || far - near < SIDE {
                break;
            }
            for (_, p) in &groups[last - 1] {
                if p.span.0 < self.steps[k].to {
                    self.steps[k].to = p.span.0;
                    self.steps[k].after = p.source;
                }
            }
            last -= 1;
        }
    }

    /// The track with the errors of the levels of what is measured away from the middle of each
    /// band ([`Track::level`]).
    pub fn leveled(mut self, level: Vec<f64>) -> Track {
        self.level = level;
        self.level.resize(self.points.len(), 0.0);
        self
    }

    /// Whether a tone measurement is within `within` seconds of the scan, on the same side
    /// of every step seen on either track. The scans may show a step after the tone ends.
    pub fn beside(&self, scans: &Track, station: usize, band: usize, span: (f64, f64), within: f64) -> bool {
        let time = (span.0 + span.1) / 2.0;
        let stretch = |t| Some((self.stretch(station, t)?, scans.stretch(station, t)?));
        let Some(here) = stretch(time) else { return false };
        self.of(station, band).iter().any(|p| {
            p.offset != 0.0
                && p.span.1 >= span.0 - within
                && p.span.0 <= span.1 + within
                && stretch(p.time) == Some(here)
        })
    }

    /// Between what a step is: the scans of which sources, and the times (as `clock` writes
    /// them) at which the one ends and the other starts.
    pub fn sides(&self, step: &Step, clock: &dyn Fn(f64) -> String) -> String {
        let name = |k: usize| self.sources.get(k).map_or("?", String::as_str);
        if step.before == step.after {
            format!("{} and {}, both on {}", clock(step.from), clock(step.to), name(step.before))
        } else {
            format!(
                "{} and {} ({} before, {} after)",
                clock(step.from),
                clock(step.to),
                name(step.before),
                name(step.after)
            )
        }
    }

    /// The measurements of a station in a band.
    pub fn of(&self, station: usize, band: usize) -> &[Point] {
        &self.points[station * self.bands + band]
    }

    /// The steps of a station, in time order.
    pub fn steps_of(&self, station: usize) -> impl Iterator<Item = &Step> {
        self.steps.iter().filter(move |s| s.station == station)
    }

    /// Which stretch of a station a time is in: its steps part them, a time at the start of a
    /// step is before it and one at its end after it. `None` between the two.
    pub fn stretch(&self, station: usize, time: f64) -> Option<usize> {
        let mut n = 0;
        for step in self.steps_of(station) {
            if time > step.from && time < step.to {
                return None;
            }
            n += usize::from(time >= step.to);
        }
        Some(n)
    }

    /// The start and the end of the stretch a time is in: the steps around it, or the ends of
    /// everything.
    fn bounds(&self, station: usize, time: f64) -> (f64, f64) {
        let from = self.steps_of(station).filter(|s| s.to <= time).map(|s| s.to).fold(f64::NEG_INFINITY, f64::max);
        let to = self.steps_of(station).filter(|s| s.from >= time).map(|s| s.from).fold(f64::INFINITY, f64::min);
        (from, to)
    }

    /// Phase and delay between X and Y of a station in a band at `time`, or why there is none.
    pub fn at(&self, station: usize, band: usize, time: f64) -> Result<At, Why> {
        // A single bad measurement does not invalidate the scan in other bands.
        // Agreement of two bands leaves the entire scan in doubt.
        if self.outliers.iter().filter(|&&(s, a, b)| s == station && a <= time && time <= b).nth(1).is_some() {
            return Err(Why::Poor { sigma: f64::INFINITY });
        }
        let stretch = self.stretch(station, time);
        if stretch.is_some_and(|k| self.inconsistent.contains(&(station, k)))
            && !self.of(station, band).iter().any(|p| p.sigma <= XY_SURE && p.span.0 <= time && time <= p.span.1)
        {
            return Err(Why::Poor { sigma: f64::INFINITY });
        }
        let carried = self.carried.iter().find(|c| (c.station, c.band, Some(c.stretch)) == (station, band, stretch));
        if let Some((c, Ok(path))) = carried.map(|c| (c, self.own(station, c.from, time))) {
            let (delay, sigma_delay, delay_carried) = self.delay(station, band, time);
            let phase = wrap(c.level + path.phase);
            return Ok(At { phase, sigma: c.sigma.hypot(path.sigma), delay, sigma_delay, delay_carried });
        }
        self.own(station, band, time)
    }

    /// The delay between X and Y at a time, its error, and whether it is carried from beyond a
    /// step (or zero, for want of any).
    fn delay(&self, station: usize, band: usize, time: f64) -> (f64, f64, bool) {
        let points = self.of(station, band);
        let stretch = self.stretch(station, time);
        let inside = |p: &Point| stretch.is_some() && self.stretch(station, p.time) == stretch;
        // of the measurements of the stretch that have one
        let with_delay = |p: &&Point| p.sigma_delay.is_finite();
        let own: Vec<(f64, f64, f64)> =
            points.iter().filter(|p| inside(p)).filter(with_delay).map(|p| (p.time, p.delay, p.sigma_delay)).collect();
        let found = self.delays.iter().find(|d| (d.station, d.band, Some(d.stretch)) == (station, band, stretch));
        if let (true, Some(d)) = (own.is_empty(), found) {
            (d.delay, d.sigma, false)
        } else if own.is_empty() {
            let nearest =
                points.iter().filter(with_delay).min_by(|a, b| (a.time - time).abs().total_cmp(&(b.time - time).abs()));
            nearest.map_or((0.0, f64::INFINITY, true), |p| (p.delay, f64::INFINITY, true))
        } else {
            // (their mean: a delay that drifts between two steps is not followed)
            let weight: f64 = own.iter().map(|p| 1.0 / (p.2 * p.2).max(1e-40)).sum();
            let mean = own.iter().map(|p| p.1 / (p.2 * p.2).max(1e-40)).sum::<f64>() / weight;
            let chi2: f64 = own.iter().map(|p| (p.1 - mean).powi(2) / (p.2 * p.2).max(1e-40)).sum();
            let scale = if own.len() > 1 { (chi2 / (own.len() - 1) as f64).max(1.0) } else { 1.0 };
            (mean, (scale / weight).sqrt(), false)
        }
    }

    /// [`Track::at`] from the measurements of the band alone.
    fn own(&self, station: usize, band: usize, time: f64) -> Result<At, Why> {
        let points = self.of(station, band);
        if points.is_empty() {
            return Err(Why::Never);
        }
        let Some(stretch) = self.stretch(station, time) else {
            let step = self.steps_of(station).find(|s| time > s.from && time < s.to);
            return Err(step.map_or(Why::Never, |s| Why::Stepped { from: s.from, to: s.to }));
        };
        let inside = |p: &Point| self.stretch(station, p.time) == Some(stretch);
        let (delay, sigma_delay, delay_carried) = self.delay(station, band, time);
        // the phase: from the measurement nearest to the time outwards, on both sides, in its
        // stretch, each taken to the middle of the band
        let middle = points.partition_point(|p| p.time <= time);
        let (mut low, mut high) = (middle, middle);
        let mut taken: Vec<(f64, f64, f64)> = Vec::new();
        let (mut weight, mut far, mut away_weight) = (0.0, 0.0, 0.0);
        // (as many as it takes on each side for half of that, where a side has them: what is
        // before a time and what is after it both say what it is between them)
        let (enough, mut sides) = (1.0 / (XY_GOOD * XY_GOOD), [0.0f64; 2]);
        while taken.len() < 256 {
            let wants = |side: usize| weight < enough || sides[side] < enough / 2.0;
            let before = (low > 0 && inside(&points[low - 1]) && wants(0)).then(|| low - 1);
            let after = (high < points.len() && inside(&points[high]) && wants(1)).then_some(high);
            let k = match (before, after) {
                (Some(b), Some(a)) => {
                    if time - points[b].time <= points[a].time - time {
                        b
                    } else {
                        a
                    }
                }
                (Some(b), None) => b,
                (None, Some(a)) => a,
                (None, None) => break,
            };
            let p = &points[k];
            taken.push((p.time, p.phase + TAU * p.offset * delay, p.sigma));
            let w = 1.0 / (p.sigma * p.sigma).max(1e-24);
            (weight, far) = (weight + w, far + w * p.offset);
            away_weight += if p.offset != 0.0 { w } else { 0.0 };
            sides[usize::from(k >= middle)] += w;
            (low, high) = (low.min(k), high.max(k + 1));
        }
        if taken.is_empty() {
            let (from, to) = self.bounds(station, time);
            return Err(Why::Unmeasured { from, to });
        }
        let (phase, sigma) = estimate(&taken, time, true);
        // what the error of the delay leaves in a phase that was measured away from the middle
        let away = TAU * (far / weight) * if sigma_delay.is_finite() { sigma_delay } else { 0.0 };
        // and the error of the level of what was measured there, by its share
        let level = self.level.get(station * self.bands + band).copied().unwrap_or(0.0) * away_weight / weight;
        Ok(At { phase, sigma: sigma.hypot(away).hypot(level), delay, sigma_delay, delay_carried })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn point(time: f64, phase: f64, sigma: f64) -> Point {
        Point {
            time,
            span: (time - 1.0, time + 1.0),
            phase: wrap(phase),
            sigma,
            delay: 0.0,
            sigma_delay: f64::INFINITY,
            offset: 0.0,
            source: 0,
        }
    }

    /// Normal deviates, enough for a test.
    struct Rng(u64);
    impl Rng {
        fn uniform(&mut self) -> f64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((self.0 >> 11) as f64 + 0.5) / (1u64 << 53) as f64
        }
        fn normal(&mut self) -> f64 {
            (-2.0 * self.uniform().ln()).sqrt() * (TAU * self.uniform()).cos()
        }
    }

    /// A tone every 10 s in one band (in scans of 240 s every 300 s) and a calibrator scan
    /// every 300 s in another, with a step of 2 rad at 1005 s that only the tone can time: both
    /// bands are cut there, the weak band is the mean of its scans on either side, and the time
    /// across the step has no phase.
    #[test]
    fn a_step_is_a_step_in_every_band() {
        let truth = |t: f64| if t < 1005.0 { 0.3 + 1e-4 * t } else { 2.3 + 1e-4 * t };
        let tone: Vec<Point> =
            (0..200).filter(|k| k % 30 < 24).map(|k| point(10.0 * k as f64, truth(10.0 * k as f64), 0.03)).collect();
        let mut rng = Rng(1);
        let weak: Vec<Point> = [270.0, 570.0, 870.0, 1170.0, 1470.0, 1770.0]
            .iter()
            .map(|t| point(*t, truth(*t) + 0.3 * rng.normal(), 0.3))
            .collect();
        let track = Track::new(1, 2, vec!["TONE".into()], vec![tone, weak]);
        assert_eq!(track.steps.len(), 1, "{:?}", track.steps);
        let step = track.steps[0];
        assert!(step.from < 1005.0 && step.to > 1005.0 && (step.phase - 2.0).abs() < 0.2 && step.band == 0, "{step:?}");
        assert!(step.to - step.from < 10.0);
        // the tone is followed from one measurement to the next
        for time in [5.0, 505.0, 995.0, 1205.0, 1995.0] {
            let at = track.at(0, 0, time).unwrap();
            assert!(wrap(at.phase - truth(time)).abs() < 0.05 && at.sigma < 0.06, "{time}: {at:?}");
        }
        // across the step: nothing
        let across = (step.from + step.to) / 2.0;
        assert!(matches!(track.at(0, 0, across), Err(Why::Stepped { .. })));
        // the weak band: the scans of each side, and none of the other
        for time in [100.0, 900.0, 1100.0, 1900.0] {
            let at = track.at(0, 1, time).unwrap();
            assert!(wrap(at.phase - truth(time)).abs() < 0.5 && at.sigma < 0.25, "{time}: {at:?}");
            assert!(at.delay_carried && at.sigma_delay.is_infinite());
        }
        assert_eq!(track.at(0, 1, across), Err(Why::Stepped { from: step.from, to: step.to }));
        assert_eq!(Track::new(1, 1, vec![], vec![vec![]]).at(0, 0, 0.0), Err(Why::Never));
    }

    /// Without a step two measurements are joined by a line, and the first and the last hold
    /// before and after; a delay is taken from those that have one. Two that differ by more
    /// than a step with nothing between them are a step, and the time between has no phase.
    #[test]
    fn between_two_measurements_the_phase_goes_by_the_shorter_way() {
        let mut points = vec![point(0.0, 3.0, 0.01), point(100.0, -3.0, 0.01)];
        points[0].delay = 1e-9;
        points[0].sigma_delay = 1e-10;
        let track = Track::new(1, 1, vec![], vec![points]);
        assert!(track.steps.is_empty());
        let at = |time: f64| track.at(0, 0, time).unwrap();
        assert!((wrap(at(50.0).phase - PI)).abs() < 0.2 && (at(-10.0).phase - 3.0).abs() < 0.2);
        assert!((at(200.0).phase + 3.0).abs() < 0.2);
        assert!((at(50.0).delay - 1e-9).abs() < 1e-15 && !at(50.0).delay_carried);
        let apart = Track::new(1, 1, vec![], vec![vec![point(0.0, 0.0, 0.01), point(100.0, 2.0, 0.01)]]);
        assert_eq!(apart.steps.len(), 1);
        assert_eq!(apart.at(0, 0, 50.0), Err(Why::Stepped { from: 1.0, to: 99.0 }));
        assert!(apart.at(0, 0, 0.5).is_ok() && apart.at(0, 0, 100.0).is_ok());
    }

    /// A drift is not a step: scans of 0.3 rad each every 300 s that drift by 2 rad in an hour
    /// between two good measurements are followed, and nothing is cut. With a step of 2 rad in
    /// the middle of the same scans it is found, between the two scans it happened between or
    /// their neighbors.
    #[test]
    fn a_drift_is_followed_and_a_step_among_weak_scans_is_found() {
        let (mut drifts, mut found, mut near, mut unsure) = (0, 0, 0, 0);
        for seed in 0..200 {
            let mut rng = Rng(100 + seed);
            let mut series = |truth: &dyn Fn(f64) -> f64| -> Vec<Point> {
                let mut points: Vec<Point> =
                    (1..12).map(|k| 300.0 * k as f64).map(|t| point(t, truth(t) + 0.3 * rng.normal(), 0.3)).collect();
                points.push(point(0.0, truth(0.0), 0.02));
                points.push(point(3600.0, truth(3600.0), 0.02));
                points
            };
            let drift = |t: f64| 1.0 + 2.0 * t / 3600.0;
            let track = Track::new(1, 1, vec![], vec![series(&drift)]);
            drifts += track.steps.len();
            if track.steps.is_empty() {
                let at = track.at(0, 0, 1650.0).unwrap();
                assert!(wrap(at.phase - drift(1650.0)).abs() < 5.0 * at.sigma.max(0.1), "{seed}: {at:?}");
                unsure += usize::from(at.sigma > 0.35);
            }
            let step = |t: f64| if t < 1650.0 { 1.0 } else { 3.0 };
            let track = Track::new(1, 1, vec![], vec![series(&step)]);
            found += usize::from(track.steps.len() == 1);
            near += usize::from(track.steps.len() == 1 && track.steps[0].from >= 1200.0 && track.steps[0].to <= 2100.0);
        }
        println!(
            "a drift of 2 rad in an hour: {drifts} steps in 200 runs, and in {unsure} the scans do not tell it from a \
             step (the middle is then not known); a step of 2 rad: one found in {found}, within a scan of its place \
             in {near}"
        );
        assert!(drifts <= 4 && unsure <= 20 && found >= 180 && near >= 175, "{drifts} {unsure} {found} {near}");
    }

    /// A calibrator scan between the two tone scans that show a step is put on the side it
    /// fits, and the step is between it and the tone on its other side. A tone away from the
    /// middle of its band gives the phase there with the delay of the stretch.
    #[test]
    fn a_scan_between_is_put_on_its_side_and_a_tone_is_taken_to_the_middle() {
        // the tone 8 MHz above the middle; the delay 5 ns before the step and 12 ns after it
        let offset = 8e6;
        let step_at = 1285.0;
        let delay = |t: f64| if t < step_at { 5e-9 } else { 12e-9 };
        let middle = |t: f64| if t < step_at { 0.4 } else { -2.0 };
        let mut tone = Vec::new();
        let mut scans = Vec::new();
        let mut rng = Rng(7);
        for cycle in 0..8 {
            let start = 300.0 * cycle as f64;
            for k in 0..24 {
                let t = start + 10.0 * k as f64;
                let phase = middle(t) - TAU * offset * delay(t) + 0.02 * rng.normal();
                tone.push(Point { offset, ..point(t, phase, 0.02) });
            }
            let t = start + 270.0;
            let mut scan = point(t, middle(t) + 0.15 * rng.normal(), 0.15);
            scan.span = (t - 25.0, t + 25.0);
            (scan.delay, scan.sigma_delay) = (delay(t) + 1e-9 * rng.normal(), 1e-9);
            scans.push(scan);
        }
        let mut all = tone.clone();
        all.extend(scans.iter().copied());
        let track = Track::new(1, 1, vec![], vec![all]);
        assert_eq!(track.steps.len(), 1, "{:?}", track.steps);
        // the step at 1285 s is inside a scan of the tone, and found there
        let step = track.steps[0];
        assert!(step.from < step_at && step_at < step.to && step.to - step.from <= 10.0, "{step:?}");
        for t in [100.0, 1000.0, 1275.0, 1295.0, 2000.0] {
            let at = track.at(0, 0, t).unwrap();
            assert!(wrap(at.phase - middle(t)).abs() < 0.1 && (at.delay - delay(t)).abs() < 1.5e-9, "{t}: {at:?}");
            assert!(!at.delay_carried && at.sigma > 0.02);
        }
        // the same with the step during a calibrator scan's gap in the tone: at 1140 s, between
        // the tone that ends at 1130 and the scan at 1170
        let step_at = 1140.0;
        let delay = |t: f64| if t < step_at { 5e-9 } else { 12e-9 };
        let middle = |t: f64| if t < step_at { 0.4 } else { -2.0 };
        let mut all = Vec::new();
        for cycle in 0..8 {
            let start = 300.0 * cycle as f64;
            for k in 0..24 {
                let t = start + 10.0 * k as f64;
                let phase = middle(t) - TAU * offset * delay(t) + 0.02 * rng.normal();
                all.push(Point { source: 1, offset, ..point(t, phase, 0.02) });
            }
            let t = start + 270.0;
            let mut scan = point(t, middle(t) + 0.15 * rng.normal(), 0.15);
            scan.span = (t - 25.0, t + 25.0);
            (scan.delay, scan.sigma_delay) = (delay(t) + 1e-9 * rng.normal(), 1e-9);
            all.push(scan);
        }
        let track = Track::new(1, 1, vec!["CAL".into(), "TONE".into()], vec![all]);
        assert_eq!(track.steps.len(), 1, "{:?}", track.steps);
        let step = track.steps[0];
        assert_eq!(track.sides(&step, &|t| t.to_string()), "1131 and 1170 (TONE before, CAL after)");
        // The scan at 1170 is after the step, but the tone alone cannot
        // place its first integrations. Keep the midpoint and the later ones.
        assert!(step.from <= 1131.0 + 1e-9 && (step.to - 1170.0).abs() < 1e-9, "{step:?}");
        assert!(matches!(track.at(0, 0, 1145.0), Err(Why::Stepped { .. })));
        let at = track.at(0, 0, 1170.0).unwrap();
        assert!(wrap(at.phase - middle(1170.0)).abs() < 0.1, "{at:?}");
    }

    /// What a review of the track found, each as it was put. A step that the scans are too few
    /// or too poor to show as one is not followed as a drift: six scans of 0.15 rad, three on
    /// each side of a step of 1 rad, give a phase with an error that covers what it is off by,
    /// or none. Two good measurements of different kinds with a step between them (the last of
    /// a tone and a scan after it) are not joined by a line. A measurement of a tone that has
    /// the step in its own data is taken out, and the step lies between its neighbors.
    #[test]
    fn a_change_that_may_be_a_step_is_not_followed_as_a_drift() {
        let step_at = 1050.0;
        let truth = |t: f64| if t < step_at { 0.3 } else { 1.3 };
        let (mut found, mut of, mut far, mut known) = (0, 0, 0, 0);
        for seed in 0..500 {
            let mut rng = Rng(900 + seed);
            let scans: Vec<Point> =
                (1..=6).map(|k| 300.0 * k as f64).map(|t| point(t, truth(t) + 0.15 * rng.normal(), 0.15)).collect();
            let track = Track::new(1, 1, vec![], vec![scans]);
            found += track.steps.len();
            for k in 1..=6 {
                let time = 300.0 * k as f64;
                of += 1;
                let Ok(at) = track.at(0, 0, time) else { continue };
                if at.sigma <= 0.35 {
                    known += 1;
                    far += usize::from(wrap(at.phase - truth(time)).abs() > 3.0 * at.sigma);
                }
            }
        }
        println!(
            "a step of 1 rad among six scans of 0.15 rad: found as a step in {found} of 500 runs; of {of} phases at \
             the scans, {known} are given to 0.35 rad, {far} of them off by more than 3 of their errors"
        );
        assert!(far * 100 <= known, "{far} of {known}");

        // the last of a tone at 600 s, a step, and a scan of a bright source at 1500 s: what is
        // between them is not known, and each of them is what it is
        let mut points: Vec<Point> =
            (0..=60).map(|k| Point { offset: 2e6, ..point(10.0 * k as f64, 0.2, 0.03) }).collect();
        let mut bright = point(1500.0, 1.4, 0.02);
        (bright.delay, bright.sigma_delay) = (0.0, 1e-10);
        points.push(bright);
        let track = Track::new(1, 1, vec![], vec![points]);
        for time in [800.0, 1050.0, 1300.0] {
            assert!(track.at(0, 0, time).is_ok_and(|at| at.sigma > 0.35), "{time}: {:?}", track.at(0, 0, time));
        }
        assert!(track.at(0, 0, 300.0).is_ok_and(|at| (at.phase - 0.2).abs() < 0.05 && at.sigma < 0.1));

        // a tone every 40 s whose measurement at 400 s holds a step of 2 rad in its data (three
        // of its four integrations before it): its error says so, and the step is between the
        // measurements around it
        let level = |t: f64| if t < 400.0 { 0.0 } else { 2.0 };
        let mut tone: Vec<Point> = (0..20).map(|k| 40.0 * k as f64).map(|t| point(t, level(t), 0.1)).collect();
        tone.iter_mut().for_each(|p| p.span = (p.time - 15.0, p.time + 15.0));
        (tone[10].phase, tone[10].sigma) = (0.36, 0.43);
        let track = Track::new(1, 1, vec![], vec![tone]);
        assert_eq!(track.steps.len(), 1);
        let step = track.steps[0];
        assert!((step.from, step.to) == (375.0, 425.0), "{step:?}");
        assert!(track.of(0, 0).iter().all(|p| p.time != 400.0));
        assert!(matches!(track.at(0, 0, 400.0), Err(Why::Stepped { .. })));
    }

    /// The delay between two steps where no scan measures one: a tone 8 MHz from the middle
    /// of the band and the scans at the middle are apart by that delay, and it is found from
    /// them; without the scans it is the delay of another time, and that is said.
    #[test]
    fn the_delay_after_a_step_is_taken_from_the_tone_and_the_scans() {
        let (offset, step_at) = (8e6, 1285.0);
        let delay = |t: f64| if t < step_at { 5e-9 } else { 12e-9 };
        let middle = |t: f64| if t < step_at { 0.4 } else { -2.0 };
        let mut rng = Rng(11);
        let (mut tone, mut scans) = (Vec::new(), Vec::new());
        for cycle in 0..8 {
            let start = 300.0 * cycle as f64;
            for k in 0..24 {
                let t = start + 10.0 * k as f64;
                let phase = middle(t) - TAU * offset * delay(t) + 0.02 * rng.normal();
                tone.push(Point { offset, ..point(t, phase, 0.02) });
            }
            let t = start + 270.0;
            let mut scan = point(t, middle(t) + 0.2 * rng.normal(), 0.2);
            scan.span = (t - 25.0, t + 25.0);
            scans.push(scan);
        }
        // one scan of a bright source before the step has the delay
        (scans[0].delay, scans[0].sigma_delay, scans[0].sigma) = (5e-9, 1e-10, 0.02);
        scans[0].phase = middle(270.0);
        let all: Vec<Point> = tone.iter().chain(&scans).copied().collect();
        let track = Track::new(1, 1, vec![], vec![all]);
        assert_eq!(track.steps.len(), 1, "{:?}", track.steps);
        assert_eq!(track.delays.len(), 1);
        let found = track.delays[0];
        assert!((found.stretch, found.measurements) == (1, 4), "{found:?}");
        assert!((found.delay - 12e-9).abs() < 3.0 * found.sigma && found.sigma < 3e-9, "{found:?}");
        assert!(track.without_delay(0).is_empty());
        for t in [1400.0, 2000.0] {
            let at = track.at(0, 0, t).unwrap();
            assert!(
                !at.delay_carried && wrap(at.phase - middle(t)).abs() < 3.0 * at.sigma && at.sigma > 0.05,
                "{at:?}"
            );
        }
        // the tone alone after the step: its delay is that of before the step, and said to be
        let all: Vec<Point> = tone.iter().chain(&scans[..4]).copied().collect();
        let track = Track::new(1, 1, vec![], vec![all]);
        assert!(track.delays.is_empty());
        assert_eq!(track.without_delay(0), vec![(0, 1)]);
        assert!(track.at(0, 0, 2000.0).is_ok_and(|at| at.delay_carried && at.delay == 5e-9));
    }

    #[test]
    fn scans_after_a_step_beyond_the_tone_cannot_set_its_level() {
        let mut tone = point(100.0, 0.0, 0.02);
        tone.offset = 8e6;
        let alone = Track::new(1, 1, vec![], vec![vec![tone]]);
        let scans = Track::new(1, 1, vec![], vec![vec![point(110.0, 0.0, 0.02), point(130.0, 1.5, 0.02)]]);
        assert!(alone.beside(&scans, 0, 0, (109.0, 111.0), 40.0));
        assert!(!alone.beside(&scans, 0, 0, (129.0, 131.0), 40.0));
    }

    #[test]
    fn the_scans_between_decide_which_way_round_a_drift_went() {
        for degrees in [190.0_f64, 220.0, -220.0] {
            let truth = |t: f64| 2.0 + degrees.to_radians() * t / 14.0;
            let rows: Vec<_> = (0..=14)
                .rev()
                .map(|i| {
                    let t = f64::from(i);
                    (t, wrap(truth(t)), if i == 0 || i == 14 { 0.01 } else { 0.3 })
                })
                .collect();
            let (phase, sigma) = estimate(&rows, 7.0, true);
            assert!(wrap(phase - truth(7.0)).abs() < 5.0 * sigma && sigma < 0.05, "{degrees} {phase} {sigma}");
        }
    }

    #[test]
    fn weak_scans_that_contradict_the_bright_ones_count() {
        let rows: Vec<_> = (0..=14)
            .map(|i| {
                let t = f64::from(i);
                if i == 0 || i == 14 { (t, 0.0, 0.01) } else { (t, if (5..=9).contains(&i) { 2.0 } else { 0.0 }, 0.3) }
            })
            .collect();
        let (phase, sigma) = estimate(&rows, 7.0, true);
        assert!(wrap(phase - 2.0).abs() < 5.0 * sigma || sigma > 0.35, "{phase} {sigma}");
    }

    /// At one scan the departure looks marginal in either band alone, but together the
    /// bands rule out using the bright endpoints to a fraction of a degree there.
    #[test]
    fn the_weak_scans_test_a_stretch_across_bands() {
        let band = |off| vec![point(0.0, 0.0, 0.01), point(300.0, off, 0.3), point(600.0, 0.0, 0.01)];
        // Two precise measurements can disagree significantly with a constant
        // yet fall within one error of the minimum step. Keep their stretch.
        let mut marginal = band(0.57);
        marginal[1].sigma = 0.15;
        let close = Track::new(1, 2, vec![], vec![marginal.clone(), marginal]);
        assert!(close.inconsistent.is_empty());
        let one = Track::new(1, 1, vec![], vec![band(1.1)]);
        assert!(one.at(0, 0, 300.0).is_ok());
        let track = Track::new(1, 2, vec![], vec![band(1.1), band(-1.1)]);
        assert!(matches!(track.at(0, 0, 300.0), Err(Why::Poor { .. })));
        assert!(track.at(0, 0, 0.0).is_ok());
    }

    #[test]
    fn a_weak_scan_cannot_locate_a_step_better_than_its_midpoint() {
        let points = (0..=12)
            .map(|i| {
                point(300.0 * f64::from(i), if i < 6 { 0.0 } else { 2.5 }, if i == 0 || i == 12 { 0.01 } else { 0.2 })
            })
            .collect();
        let track = Track::new(1, 1, vec![], vec![points]);
        assert_eq!(track.steps.len(), 1);
        assert!(matches!(track.at(0, 0, 1500.5), Err(Why::Stepped { .. })));
        assert!(matches!(track.at(0, 0, 1799.5), Err(Why::Stepped { .. })));
        assert!(track.at(0, 0, 1499.5).is_ok());
    }

    /// The same weak scan shows an apparent half-turn in two bands. Do not
    /// unwrap through the outlier or discard the rest of the observation.
    #[test]
    fn an_isolated_half_turn_is_confined_to_its_scan() {
        let band = |sign| {
            vec![
                point(0.0, 0.0, 0.01),
                point(300.0, 0.1, 0.2),
                point(600.0, sign * 3.1, 0.2),
                point(900.0, -0.1, 0.2),
                point(1200.0, 0.0, 0.01),
            ]
        };
        let track = Track::new(1, 2, vec![], vec![band(1.0), band(-1.0)]);
        assert!(track.steps.is_empty() && track.inconsistent.is_empty());
        assert!(matches!(track.at(0, 0, 600.0), Err(Why::Poor { .. })));
        assert!(track.at(0, 0, 900.0).unwrap().phase.abs() < 0.1);
    }

    #[test]
    fn a_common_drift_cannot_hide_a_disagreement_in_one_scan() {
        let phase = |t: f64| 0.0002 * t;
        let tone = (0..=200)
            .map(|i| {
                let t = f64::from(i) * 30.0;
                Point { offset: 4e6, ..point(t, phase(t), 0.007) }
            })
            .collect();
        let band = |offset: f64| {
            (0..=20)
                .map(|i| {
                    let t = f64::from(i) * 300.0;
                    let excursion = if i == 10 { offset } else { 0.0 };
                    point(t, phase(t) + excursion, if i == 0 || i == 20 { 0.02 } else { 0.22 })
                })
                .collect()
        };
        // Either band alone accepts the drift in a fit over the whole stretch.
        let track = Track::new(1, 5, vec![], vec![tone, band(1.1), band(1.1), band(0.0), band(0.0)]);
        assert_eq!(track.carried.len(), 4);
        assert!(matches!(track.at(0, 1, 3000.0), Err(Why::Poor { .. })));
        assert!(track.at(0, 1, 3300.0).is_ok());
    }
}
