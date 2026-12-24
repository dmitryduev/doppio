//! Antenna-based fringe fit of one scan in one band: phase, delay and rate of every station
//! against a reference station, from all baselines at once.
//!
//! The model. A station `s` has a phase `psi_s` [rad] at the reference frequency and epoch of the
//! scan, a delay `tau_s` [s] and a delay rate `rho_s` [s/s]; a signal at the frequency `nu` and
//! the time `t` leaves it with the phase
//!
//! `Phi_s(t, nu) = psi_s - 2 pi (nu - nu_ref) tau_s - 2 pi nu (t - t_ref) rho_s`
//!
//! and the visibility of the baseline of stations 1 and 2 has the phase `Phi_2 - Phi_1`. A delay
//! `tau` at station 2 minus station 1, whatever it comes from, so turns the visibility by
//! `-2 pi nu tau`: the sign of `doppio_image::synth` and of the correlator's residuals
//! (`doppio::idi`). The delay [`crate::fit_scan`] reports for such a baseline is `-tau`: it
//! counts the slope of the phase over the band. The reference station is all zeros by definition.
//!
//! The fit. 1. Every baseline is searched over delay and rate ([`crate::fit::search_delay_rate`],
//! the search of `doppio fringe`). 2. The baselines whose peak is a detection are the edges of a
//! tree from the reference station that gives every station it reaches a start. A detection is
//! not worth its height there: a strong station with a few integrations at one end of the scan is
//! detected on every baseline and determines no rate. An edge counts by the variance of the phase
//! it predicts over the scan, and the tree takes every station by the way with the least.
//! 3. The starts are refined by least squares on the visibilities of all baselines between the
//! stations reached, weak ones included: each baseline has an amplitude of its own (the source is
//! not assumed to be a point of known flux, only to have no phase), and the station parameters
//! minimize `sum w |V - A exp(i (Phi_2 - Phi_1))|^2` by Gauss-Newton steps. 4. Those steps end on
//! the maximum next to the start. Every station, alone and with the stations behind it in the
//! tree, and all of them against the reference, is tried at every other rate against the rest
//! (the sum over its baselines at the amplitudes of the fit, as a function of rate): a higher
//! maximum is taken and refined, and a station with a second maximum that the data do not put
//! clearly below the first has no solution ([`Why::Ambiguous`], [`Why::Reference`]): one within
//! a chi-square of [`SolveOptions::ambiguity`], or one at which the baselines that can tell the
//! two rates apart keep [`SolveOptions::share`] of their coherence. Where the channels have a gap
//! in frequency (bands fitted together, [`Scan::freq`] on one grid) the same is done in delay:
//! the bands agree again at every delay that is a multiple of one over their spacing away, and
//! only what each band says of the delay by itself tells these apart. A higher maximum is
//! taken, and a station with another delay within the same chi-square has no solution
//! ([`Why::Delay`]). 5. The fit
//! is held against the peak of every detected baseline: a station that most of its detections
//! contradict has no solution ([`Why::Contradicted`]), a single baseline that does is left out
//! ([`Solution::dropped`]). A station that fails takes no other with it: the rest are fitted
//! again without it.
//!
//! Errors are those of that least squares, with the variance of a visibility of unit weight taken
//! from the residuals: the weights need to be right relative to each other only. A station that no
//! detected baseline ties to the reference has no solution ([`Outcome::Weak`], or [`Why::Untied`]
//! where it is detected with stations that have none); nothing is guessed for it. Over many noise realizations the errors are the scatter to 3 % for detections of 10
//! standard deviations and more, and 3 to 6 % too small at 6 (`docs/VERIFICATION.md`).

use std::f64::consts::TAU;

use doppio_core::{Error, Result};
use rustfft::num_complex::Complex64;

use crate::fit::{DETECTION_LIMIT, FitOptions, RateFound, Spectra, search_delay_rate};

/// The visibilities of one baseline in a scan.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Baseline {
    /// The two stations, first and second as the visibility was made, counted from 0.
    pub stations: (usize, usize),
    /// Time of each row [s] from an origin common to the scan, ascending.
    pub time: Vec<f64>,
    /// Row-major `rows x channels`.
    pub vis: Vec<Complex64>,
    /// Weight of each visibility: `1 / sigma^2` up to a factor common to the scan; 0: flagged.
    pub weight: Vec<f64>,
    /// What was put together into `vis`, piece by piece (each band and hand of a joint fit), in
    /// the same order on every baseline; empty for data of one piece. The fit is of `vis`. The
    /// pieces are asked, each by itself, whether another rate fits as well: a piece that is
    /// noise must not hide what the piece with the signal shows.
    pub parts: Vec<Part>,
}

/// One piece of the data of a baseline: some channels of the scan, before pieces that share them
/// (two hands) were averaged.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Part {
    /// Its first channel among those of the scan, and how many it has.
    pub first: usize,
    pub channels: usize,
    /// Row-major `rows x channels`, the rows of the baseline.
    pub vis: Vec<Complex64>,
    pub weight: Vec<f64>,
}

/// One scan on one source in one band.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Scan {
    /// How many stations the array has.
    pub stations: usize,
    /// Channel frequencies [Hz], ascending and evenly spaced. Several bands are fitted together
    /// as the channels of one grid that holds them all, with weight 0 where no band is.
    pub freq: Vec<f64>,
    pub baselines: Vec<Baseline>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolveOptions {
    /// The station whose phase, delay and rate are zero.
    pub reference: usize,
    /// A baseline is a detection when its search peak reaches this many robust standard deviations
    /// above the background of one lag spectrum (the search raises it for its number of cells).
    pub limit: f64,
    pub max_iterations: usize,
    /// A station has no solution when another rate fits its baselines with a chi-square within
    /// this of the best: at 25 the other rate is 270,000 times less likely, and not excluded.
    pub ambiguity: f64,
    /// Nor has it one when at another rate its baselines keep this share of their coherence,
    /// whatever the noise: a likelihood holds for the model, and data that put two rates so close
    /// are not a steady source with one rate (fringes in two bursts, a dish that sweeps across
    /// the source and takes it in its sidelobes with the opposite sign). Only baselines whose
    /// sampling can tell the two rates apart are asked: a strong station with a few integrations
    /// keeps everything at every rate nearby, and would speak for all in a sum it dominates.
    pub share: f64,
}

impl Default for SolveOptions {
    fn default() -> SolveOptions {
        SolveOptions { reference: 0, limit: DETECTION_LIMIT, max_iterations: 50, ambiguity: 25.0, share: 0.8 }
    }
}

/// Baselines keep [`SolveOptions::share`] of their coherence at another rate when they do so by
/// this many standard deviations of the noise.
const SHARE_SIGMAS: f64 = 3.0;

/// A piece of a joint fit ([`Baseline::parts`]) is asked by itself at another rate where it can
/// answer: where a steady source would keep this many standard deviations of the noise less
/// than the share. There it has another rate unless the noise excludes it: unless what it keeps
/// is [`SHARE_SIGMAS`] below the share. (A steady source has then to throw 5 standard deviations
/// of noise at that rate to be refused; a piece that cannot answer is left to the joint fit,
/// where the noise of many weak baselines would otherwise look like coherence that is kept.)
const PART_SIGMAS: f64 = 8.0;

/// With fewer channels than this a band has no delay to fit: the delay is held at zero.
pub const MIN_CHANNELS: usize = 4;

/// The solution of one station.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Station {
    /// Phase [rad] at the reference frequency and epoch, within `-pi..pi`.
    pub phase: f64,
    /// Delay [s]: positive for a signal that is late.
    pub delay: f64,
    /// Delay rate [s/s].
    pub rate: f64,
    /// One-sigma errors of the three.
    pub sigma_phase: f64,
    pub sigma_delay: f64,
    pub sigma_rate: f64,
    /// Detection of the baseline that tied the station to the reference (the weakest link of its
    /// path): the height of the search peak in robust standard deviations. Infinite for the
    /// reference itself.
    pub detection: f64,
}

/// What a scan gave for one station.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Outcome {
    Solved(Station),
    /// The station has data and is detected on no baseline: the highest detection among its
    /// baselines.
    Weak(f64),
    /// The station is detected, and its fit is not to be trusted.
    Unsure(Why),
    /// No data of the station in the scan.
    Absent,
}

/// Why a detected station has no solution.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Why {
    /// Another rate fits its baselines nearly as well ([`SolveOptions::ambiguity`],
    /// [`SolveOptions::share`]): data in bursts, or too few of them, leave turns of phase between
    /// the integrations uncounted.
    Ambiguous,
    /// The fit of all baselines leaves less than half of their own peak to most of its detected
    /// baselines.
    Contradicted,
    /// Its parameters did not come to rest in [`SolveOptions::max_iterations`] steps.
    Unsettled,
    /// Its baselines do not determine its parameters.
    Undetermined,
    /// The reference station itself has another rate, or another delay, that fits nearly as well
    /// against all the others: in this scan nothing is solved against it.
    Reference,
    /// It is detected, on baselines that do not lead to the reference station: to stations that
    /// have no solution themselves, or among stations of which none is detected with the
    /// reference.
    Untied,
    /// Another delay fits its baselines nearly as well ([`SolveOptions::ambiguity`]): the
    /// channels have a gap in frequency, and what each band says of the delay by itself does not
    /// tell which of the delays that the bands agree at is the one.
    Delay,
}

impl Why {
    pub const ALL: [Why; 7] =
        [Why::Ambiguous, Why::Contradicted, Why::Unsettled, Why::Undetermined, Why::Reference, Why::Untied, Why::Delay];

    pub fn name(self) -> &'static str {
        match self {
            Why::Ambiguous => "ambiguous",
            Why::Contradicted => "contradicted",
            Why::Unsettled => "unsettled",
            Why::Undetermined => "undetermined",
            Why::Reference => "reference_ambiguous",
            Why::Untied => "untied",
            Why::Delay => "delay_ambiguous",
        }
    }
}

impl Outcome {
    pub fn solved(&self) -> Option<&Station> {
        match self {
            Outcome::Solved(s) => Some(s),
            _ => None,
        }
    }
}

/// The station solutions of a scan.
#[derive(Clone, Debug, PartialEq)]
pub struct Solution {
    /// The epoch the phases are at [s]: the mean time of the visibilities by their weights.
    pub time: f64,
    /// The frequency the phases are at [Hz]: the middle of the band.
    pub freq: f64,
    /// Per station of the array.
    pub stations: Vec<Outcome>,
    /// Whether a delay was fitted (see [`MIN_CHANNELS`]).
    pub delay_fitted: bool,
    pub iterations: usize,
    /// Detected baselines that were left out of the fit: each loses more than half of its own
    /// peak in the fit of the others, and its stations have more detections for them than against.
    pub dropped: Vec<(usize, usize)>,
    /// The covariance of the solved stations: row-major, of the side `3 x stations`, the
    /// parameter of a station at `3 * station + (0 phase, 1 delay, 2 rate)` [rad, s, s/s]. Its
    /// diagonal is the squares of their one-sigma errors; off it is what the stations share: the
    /// noise of the reference station is in all of them. Zero for a station without a solution.
    pub covariance: Vec<f64>,
}

impl Solution {
    /// The covariance of parameter `a` of station `s` with parameter `b` of station `t`.
    pub fn covariance(&self, (s, a): (usize, usize), (t, b): (usize, usize)) -> f64 {
        let side = P * self.stations.len();
        self.covariance.get((P * s + a) * side + P * t + b).copied().unwrap_or(0.0)
    }
}

/// Parameters of a station: phase, delay, rate.
const P: usize = 3;

/// The sums of one baseline that the weights alone decide.
struct Moments {
    /// `sum w`, `sum w |V|^2`.
    weight: f64,
    power: f64,
    /// How many visibilities have weight.
    samples: usize,
    /// `sum w g g^T`, with `g = d phase / d (phase, delay, rate)`.
    gg: [[f64; P]; P],
}

/// `d phase / d (phase, delay, rate)` of a baseline at one visibility.
fn partials(freq: f64, time: f64, at: (f64, f64)) -> [f64; P] {
    [1.0, -TAU * (freq - at.1), -TAU * freq * (time - at.0)]
}

/// `sum w V exp(-i phase)` and `sum w Im(V exp(-i phase)) g` of a baseline for the difference
/// `d` of its stations' parameters, second minus first.
fn coherent(b: &Baseline, freq: &[f64], at: (f64, f64), d: &[f64; P]) -> (Complex64, [f64; P]) {
    let (mut sum, mut y) = (Complex64::new(0.0, 0.0), [0.0; P]);
    for (row, time) in b.time.iter().enumerate() {
        for (chan, nu) in freq.iter().enumerate() {
            let w = b.weight[row * freq.len() + chan];
            if w > 0.0 {
                let g = partials(*nu, *time, at);
                let phase = d[0] * g[0] + d[1] * g[1] + d[2] * g[2];
                let z = b.vis[row * freq.len() + chan] * Complex64::from_polar(w, -phase);
                sum += z;
                (0..P).for_each(|k| y[k] += z.im * g[k]);
            }
        }
    }
    (sum, y)
}

/// The search of `doppio fringe` on one baseline: `None` where it has nothing to search.
fn search(b: &Baseline, freq: &[f64], limit: f64) -> Result<Option<RateFound>> {
    let nf = freq.len();
    let rows: Vec<usize> =
        (0..b.time.len()).filter(|r| b.weight[r * nf..(r + 1) * nf].iter().any(|w| *w > 0.0)).collect();
    if rows.len() < 2 {
        return Ok(None);
    }
    let data = rows.iter().flat_map(|r| (0..nf).map(move |c| r * nf + c));
    let data = data.map(|i| if b.weight[i] > 0.0 { [b.vis[i].re as f32, b.vis[i].im as f32] } else { [0.0; 2] });
    let spectra = Spectra {
        time_mjd: rows.iter().map(|r| b.time[*r] / 86400.0).collect(),
        weight: vec![1.0; rows.len()],
        nf,
        data: data.collect(),
    };
    let spacing = if nf > 1 { (freq[nf - 1] - freq[0]) / (nf - 1) as f64 } else { 1.0 };
    let opt = FitOptions {
        bandwidth: spacing * nf as f64,
        padd: 2,
        w_cut: 0.5,
        edge_channels: 0,
        rate_limit: limit,
        ..Default::default()
    };
    search_delay_rate(&spectra, &opt, 2)
}

/// The fringe that several sets of visibilities of one baseline share ([`search_together`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Together {
    /// The epoch [s] the phases of [`stopped`] are at.
    pub time: f64,
    /// Delay [s] and delay rate of the second station against the first, as [`Station`] has them.
    pub delay: f64,
    pub rate: f64,
    /// The sum of the powers at the peak in units of their noise, the sum that noise passes once
    /// in a thousand searches, and whether the first is above the second.
    pub power: f64,
    pub limit: f64,
    pub detected: bool,
}

/// The delay and rate that sets of visibilities of one baseline share where their phases are
/// not known against each other: its four products, in every band. Each set is a [`Baseline`]
/// with the same rows and its channels at `freq` (the same number in every set, at one
/// spacing). The powers of the searches are added ([`crate::fit::search_delay_rate_sum`]): a
/// fringe that no set shows alone is found in their sum. `None` where there is nothing to search.
pub fn search_together(sets: &[(&Baseline, &[f64])]) -> Result<Option<Together>> {
    let Some((first, freq)) = sets.first() else { return Ok(None) };
    let nf = freq.len();
    let same = |(b, f): &(&Baseline, &[f64])| f.len() == nf && b.time == first.time && b.vis.len() == b.time.len() * nf;
    if nf < 2 || first.time.len() < 2 || !sets.iter().all(same) {
        return Ok(None);
    }
    let spacing = (freq[nf - 1] - freq[0]) / (nf - 1) as f64;
    let spectra: Vec<Spectra> = sets
        .iter()
        .map(|(b, _)| Spectra {
            time_mjd: b.time.iter().map(|t| t / 86400.0).collect(),
            weight: (0..b.time.len())
                .map(|r| if b.weight[r * nf..(r + 1) * nf].iter().any(|w| *w > 0.0) { 1.0 } else { 0.0 })
                .collect(),
            nf,
            data: (0..b.vis.len())
                .map(|i| if b.weight[i] > 0.0 { [b.vis[i].re as f32, b.vis[i].im as f32] } else { [0.0; 2] })
                .collect(),
        })
        .collect();
    let opt =
        FitOptions { bandwidth: spacing * nf as f64, padd: 2, w_cut: 0.5, edge_channels: 0, ..Default::default() };
    let Some(found) = crate::fit::search_delay_rate_sum(&spectra, &opt)? else { return Ok(None) };
    let time = first.time.iter().sum::<f64>() / first.time.len() as f64;
    let middle = sets.iter().map(|(_, f)| (f[0] + f[nf - 1]) / 2.0).sum::<f64>() / sets.len() as f64;
    Ok(Some(Together {
        time,
        delay: -found.delay,
        rate: -found.rate / middle,
        power: found.power,
        limit: found.limit,
        detected: found.power >= found.limit,
    }))
}

/// The mean of the visibilities of a baseline in the channels `from..to` with the delay and
/// rate of `at` taken out, about the middle of all its channels and the epoch of `at`, and the
/// error of its real and of its imaginary part, from the scatter of the visibilities about it.
/// `None` with fewer than three of them.
pub fn stopped(b: &Baseline, freq: &[f64], at: &Together, from: usize, to: usize) -> Option<(Complex64, f64)> {
    let nf = freq.len();
    let epoch = (at.time, (freq[0] + freq[nf - 1]) / 2.0);
    let d = [0.0, at.delay, at.rate];
    let mut turned = Vec::new();
    for (row, time) in b.time.iter().enumerate() {
        for (chan, at) in freq.iter().enumerate().take(to.min(nf)).skip(from) {
            let w = b.weight[row * nf + chan];
            if w > 0.0 {
                let g = partials(*at, *time, epoch);
                let phase = d[1] * g[1] + d[2] * g[2];
                turned.push((b.vis[row * nf + chan] * Complex64::from_polar(1.0, -phase), w));
            }
        }
    }
    let weight: f64 = turned.iter().map(|t| t.1).sum();
    if turned.len() < 3 || weight.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return None;
    }
    let mean = turned.iter().map(|(v, w)| v * *w).sum::<Complex64>() / weight;
    // the variance of the weighted mean from the scatter: of both parts together, so a half each
    let scatter: f64 = turned.iter().map(|(v, w)| w * w * (v - mean).norm_sqr()).sum::<f64>() / (weight * weight);
    let n = turned.len() as f64;
    Some((mean, (scatter * n / (n - 1.0) / 2.0).sqrt()))
}

/// The fringe of one baseline by itself.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Peak {
    /// The amplitude of the visibilities added up at the delay and rate of the search peak.
    pub amplitude: f64,
    /// The peak in robust standard deviations of its background, and whether that is a detection.
    pub detection: f64,
    pub detected: bool,
}

/// The fringe of one baseline in channels at `freq` [Hz], by the search that [`solve`] starts
/// from; `limit` as [`SolveOptions::limit`]. `None` where there is nothing to search.
pub fn peak(b: &Baseline, freq: &[f64], limit: f64) -> Result<Option<Peak>> {
    let nf = freq.len();
    if nf == 0 || b.vis.len() != b.time.len() * nf || b.weight.len() != b.vis.len() {
        return Err(Error::out_of_range("baseline", "rows x channels of visibilities and weights".to_string()));
    }
    let Some(found) = search(b, freq, limit)? else { return Ok(None) };
    let (mut weight, mut moment) = (0.0, 0.0);
    for (row, time) in b.time.iter().enumerate() {
        let w: f64 = b.weight[row * nf..(row + 1) * nf].iter().sum();
        (weight, moment) = (weight + w, moment + w * time);
    }
    if weight.is_nan() || weight <= 0.0 {
        return Ok(None);
    }
    let at = (moment / weight, (freq[0] + freq[nf - 1]) / 2.0);
    let d = [0.0, if nf >= MIN_CHANNELS { -found.delay } else { 0.0 }, -found.rate / at.1];
    let amplitude = coherent(b, freq, at, &d).0.norm() / weight;
    Ok(Some(Peak { amplitude, detection: found.detection, detected: found.detection >= found.limit }))
}

/// The fringe of one baseline fitted by itself: [`solve`] on that baseline alone.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fringe {
    /// The epoch [s] and the frequency [Hz] the phase is at.
    pub time: f64,
    pub freq: f64,
    /// Phase, delay and rate of the second station against the first, with their errors.
    pub station: Station,
    /// The amplitude of the visibilities added up with that phase, delay and rate taken out.
    pub amplitude: f64,
}

/// The fringe of one baseline in channels at `freq` [Hz], fitted by itself (`opt.reference` is
/// not used: the first station of the baseline is the reference). `None` where the baseline has
/// no solution: not detected, or with a rate that is not unique.
pub fn fringe(b: &Baseline, freq: &[f64], opt: &SolveOptions) -> Result<Option<Fringe>> {
    let nf = freq.len();
    if nf == 0 || b.vis.len() != b.time.len() * nf || b.weight.len() != b.vis.len() {
        return Err(Error::out_of_range("baseline", "rows x channels of visibilities and weights".to_string()));
    }
    let weight: f64 = b.weight.iter().sum();
    if weight.is_nan() || weight <= 0.0 {
        return Ok(None);
    }
    let alone = Baseline { stations: (0, 1), parts: Vec::new(), ..b.clone() };
    let scan = Scan { stations: 2, freq: freq.to_vec(), baselines: vec![alone] };
    let solution = solve(&scan, &SolveOptions { reference: 0, ..*opt })?;
    let Some(station) = solution.stations[1].solved().copied() else { return Ok(None) };
    let d = [station.phase, station.delay, station.rate];
    let amplitude = coherent(&scan.baselines[0], freq, (solution.time, solution.freq), &d).0.norm() / weight;
    Ok(Some(Fringe { time: solution.time, freq: solution.freq, station, amplitude }))
}

/// The inverse of a symmetric positive definite matrix (row-major `n x n`); if it is not one, the
/// row that shows it. The matrix is brought to a unit diagonal first: whether it can be inverted
/// does not depend on the units of the visibilities or of their weights.
fn invert(mut a: Vec<f64>, n: usize) -> std::result::Result<Vec<f64>, usize> {
    let diagonal: Vec<f64> = (0..n).map(|i| a[i * n + i].sqrt()).collect();
    if let Some(i) = diagonal.iter().position(|d| !(d.is_finite() && *d > 0.0)) {
        return Err(i);
    }
    (0..n).for_each(|i| (0..n).for_each(|j| a[i * n + j] /= diagonal[i] * diagonal[j]));
    let mut inv = invert_scaled(a, n)?;
    (0..n).for_each(|i| (0..n).for_each(|j| inv[i * n + j] /= diagonal[i] * diagonal[j]));
    Ok(inv)
}

fn invert_scaled(mut a: Vec<f64>, n: usize) -> std::result::Result<Vec<f64>, usize> {
    let mut inv = vec![0.0; n * n];
    (0..n).for_each(|i| inv[i * n + i] = 1.0);
    for col in 0..n {
        let pivot = (col..n).max_by(|i, j| a[i * n + col].abs().total_cmp(&a[j * n + col].abs())).ok_or(col)?;
        if a[pivot * n + col].abs() < 1e-12 || a[pivot * n + col].is_nan() {
            return Err(col);
        }
        for k in 0..n {
            a.swap(col * n + k, pivot * n + k);
            inv.swap(col * n + k, pivot * n + k);
        }
        let scale = 1.0 / a[col * n + col];
        for k in 0..n {
            a[col * n + k] *= scale;
            inv[col * n + k] *= scale;
        }
        for row in (0..n).filter(|r| *r != col) {
            let factor = a[row * n + col];
            if factor != 0.0 {
                for k in 0..n {
                    a[row * n + k] -= factor * a[col * n + k];
                    inv[row * n + k] -= factor * inv[col * n + k];
                }
            }
        }
    }
    Ok(inv)
}

/// A baseline with data: the sums its weights decide, and the peak of its own search.
struct Edge<'a> {
    b: &'a Baseline,
    m: Moments,
    peak: Option<Found>,
}

/// One piece of a baseline with the fit taken out ([`Problem::pieces`]).
struct Piece {
    amplitude: f64,
    weight: f64,
    rows: Vec<(Complex64, f64)>,
}

/// A baseline, or a piece of one, as [`Problem::level`] asks it.
struct Line {
    /// The amplitude of the fit, and the variance of `|sum w V|` times it.
    amplitude: f64,
    noise: f64,
    /// Of each row with data: its time, `sum w V` with the fit taken out (a station of the set
    /// second), and `sum w`.
    rows: Vec<(f64, Complex64, f64)>,
}

/// The peak of the search of one baseline.
#[derive(Clone, Copy)]
struct Found {
    /// Whether it is a detection ([`SolveOptions::limit`]).
    detected: bool,
    detection: f64,
    /// The peak as the difference of its stations' parameters, second minus first.
    d: [f64; P],
    /// `|sum w V exp(-i phase)|` there.
    sum: f64,
    /// What it is worth as a start: the variance [rad^2] of the phase it predicts at the corners
    /// of the scan in time and frequency.
    cost: f64,
}

/// Where the fit of a station starts.
#[derive(Clone, Copy)]
struct Start {
    /// The weakest detection on the way from the reference.
    weakest: f64,
    p: [f64; P],
    /// The station it was reached from.
    parent: usize,
    cost: f64,
}

/// The tree of starts: every station by the way from the reference whose detections leave the
/// least variance in the phase predicted over the scan (the variances of the links add). A
/// baseline with a few integrations at one end of the scan is a detection that determines no
/// rate: its cost keeps it out of the way to stations that have better.
fn tree(
    edges: &[Edge],
    unsure: &[Option<Why>],
    dropped: &[(usize, usize)],
    reference: usize,
    ns: usize,
) -> Vec<Option<Start>> {
    let mut start: Vec<Option<Start>> = vec![None; ns];
    start[reference] = Some(Start { weakest: f64::INFINITY, p: [0.0; P], parent: reference, cost: 0.0 });
    loop {
        let mut next: Option<(usize, Start)> = None;
        for e in edges {
            let (i, j) = e.b.stations;
            let Some(f) = e.peak.filter(|f| f.detected && !dropped.contains(&e.b.stations)) else { continue };
            let (from, to, sign) = match (start[i], start[j]) {
                (Some(_), None) => (i, j, 1.0),
                (None, Some(_)) => (j, i, -1.0),
                _ => continue,
            };
            if unsure[to].is_some() {
                continue;
            }
            let at = start[from].unwrap();
            let cost = at.cost + f.cost;
            if next.is_none_or(|(_, n)| cost < n.cost) {
                let p = std::array::from_fn(|k| at.p[k] + sign * f.d[k]);
                next = Some((to, Start { weakest: at.weakest.min(f.detection), p, parent: from, cost }));
            }
        }
        match next {
            Some((to, s)) => start[to] = Some(s),
            None => return start,
        }
    }
}

/// Why the least squares gave nothing: the station at fault.
enum Fail {
    Singular(usize),
    Unsettled(usize),
}

/// What the least squares ends with.
struct Refined {
    merit: f64,
    /// The inverse of the normal matrix, in the units of the fit.
    inverse: Vec<f64>,
    /// The variance of one part of a visibility of unit weight: what the fit leaves.
    variance: f64,
}

/// Another rate, or another delay, of a set of stations against the rest.
#[derive(Clone, Copy)]
struct Other {
    /// The change of rate [s/s], of delay [s] and of phase [rad] that leads there.
    rate: f64,
    delay: f64,
    phase: f64,
    /// `|sum A sum w V exp(-i phase)|` there, over the baselines between the set and the rest.
    height: f64,
}

/// The fringe rates to try for data at these epochs: the cell [Hz] and how many of them to
/// either side of zero, up to half a turn per integration with four cells to a turn over the
/// scan. `None` with fewer than three epochs: no other rate to tell.
fn rates(times: &mut Vec<f64>) -> Option<(f64, usize)> {
    times.sort_by(f64::total_cmp);
    times.dedup();
    if times.len() < 3 {
        return None;
    }
    let extent = times[times.len() - 1] - times[0];
    let mut steps: Vec<f64> = times.windows(2).map(|w| w[1] - w[0]).collect();
    steps.sort_by(f64::total_cmp);
    let (reach, cell) = (0.5 / steps[steps.len() / 2], 0.25 / extent);
    Some((cell, ((reach / cell).ceil() as usize).min(4096)))
}

/// What stays the same in every fit of a scan.
struct Problem<'a> {
    freq: &'a [f64],
    at: (f64, f64),
    unit: [f64; P],
    /// The parameters fitted, of phase, delay and rate.
    active: Vec<usize>,
    max_iterations: usize,
}

impl Problem<'_> {
    /// The merit, and the normal equations of a step.
    fn state(&self, tied: &[usize], used: &[&Edge], p: &[[f64; P]]) -> (f64, Vec<f64>, Vec<f64>) {
        let active = &self.active;
        let n = tied.len() * active.len();
        let slot = |s: usize| tied.iter().position(|t| *t == s);
        let (mut merit, mut normal, mut rhs) = (0.0, vec![0.0; n * n], vec![0.0; n]);
        for e in used {
            let (i, j) = e.b.stations;
            let d: [f64; P] = std::array::from_fn(|k| p[j][k] - p[i][k]);
            let (sum, y) = coherent(e.b, self.freq, self.at, &d);
            let amplitude = sum.re.max(0.0) / e.m.weight;
            merit += amplitude * sum.re.max(0.0);
            for (a, &pa) in active.iter().enumerate() {
                for (station, sign) in [(j, 1.0), (i, -1.0)] {
                    let Some(row) = slot(station).map(|s| s * active.len() + a) else { continue };
                    rhs[row] += sign * amplitude * y[pa] * self.unit[pa];
                    for (c, &pc) in active.iter().enumerate() {
                        for (other, other_sign) in [(j, 1.0), (i, -1.0)] {
                            if let Some(col) = slot(other).map(|s| s * active.len() + c) {
                                normal[row * n + col] += sign
                                    * other_sign
                                    * amplitude
                                    * amplitude
                                    * e.m.gg[pa][pc]
                                    * self.unit[pa]
                                    * self.unit[pc];
                            }
                        }
                    }
                }
            }
        }
        (merit, normal, rhs)
    }

    /// Gauss-Newton steps from `p` to the maximum of the merit next to it.
    fn refine(
        &self,
        tied: &[usize],
        used: &[&Edge],
        p: &mut Vec<[f64; P]>,
        iterations: &mut usize,
    ) -> std::result::Result<Refined, Fail> {
        let active = &self.active;
        let n = tied.len() * active.len();
        let (mut merit, mut normal, mut rhs) = self.state(tied, used, p);
        // the variance of a visibility of unit weight is what the fit leaves
        let samples: usize = used.iter().map(|e| e.m.samples).sum();
        let power: f64 = used.iter().map(|e| e.m.power).sum();
        let freedom = (2 * samples).saturating_sub(n + used.len()).max(1) as f64;
        let mut steps = 0;
        let inverse = loop {
            let inverse = if n == 0 {
                Vec::new()
            } else {
                invert(normal.clone(), n).map_err(|k| Fail::Singular(tied[k / active.len()]))?
            };
            let step: Vec<f64> = (0..n).map(|r| (0..n).map(|c| inverse[r * n + c] * rhs[c]).sum()).collect();
            // a step of a thousandth of the errors, or of nothing, ends the fit: noisy data do not
            // come to rest more finely than that
            let variance = ((power - merit) / freedom).max(0.0);
            let small = |(k, s): (usize, &f64)| s.abs() < 1e-10 || s * s < 1e-6 * variance * inverse[k * (n + 1)];
            if step.iter().enumerate().all(small) {
                break inverse;
            }
            if steps == self.max_iterations {
                // the station that is the furthest from rest, in its errors
                let size = |k: usize| step[k] * step[k] / inverse[k * (n + 1)].max(f64::MIN_POSITIVE);
                let worst = (0..n).max_by(|a, b| size(*a).total_cmp(&size(*b))).unwrap_or(0);
                return Err(Fail::Unsettled(tied[worst / active.len()]));
            }
            (steps, *iterations) = (steps + 1, *iterations + 1);
            // a step that lowers the merit is halved until it does not
            let mut scale = 1.0;
            let raised = loop {
                let mut q = p.clone();
                for (s, station) in tied.iter().enumerate() {
                    for (a, &pa) in active.iter().enumerate() {
                        q[*station][pa] += scale * step[s * active.len() + a] * self.unit[pa];
                    }
                }
                let next = self.state(tied, used, &q);
                if next.0 >= merit {
                    (*p, merit, normal, rhs) = (q, next.0, next.1, next.2);
                    break true;
                }
                if scale < 1e-3 {
                    break false;
                }
                scale /= 2.0;
            };
            // no step toward the maximum raises the merit: it is reached, to rounding
            if !raised {
                break inverse;
            }
        };
        Ok(Refined { merit, inverse, variance: ((power - merit) / freedom).max(0.0) })
    }

    /// Every baseline with the fit taken out and the channels summed: its amplitude, and
    /// `sum w V exp(-i phase)` of each row.
    fn series(&self, used: &[&Edge], p: &[[f64; P]]) -> Vec<(f64, Vec<Complex64>)> {
        let nf = self.freq.len();
        let one = |e: &&Edge| {
            let (i, j) = e.b.stations;
            let d: [f64; P] = std::array::from_fn(|k| p[j][k] - p[i][k]);
            let rows = e.b.time.iter().enumerate().map(|(row, time)| {
                let mut sum = Complex64::new(0.0, 0.0);
                for (chan, nu) in self.freq.iter().enumerate() {
                    let w = e.b.weight[row * nf + chan];
                    if w > 0.0 {
                        let g = partials(*nu, *time, self.at);
                        let phase = d[0] * g[0] + d[1] * g[1] + d[2] * g[2];
                        sum += e.b.vis[row * nf + chan] * Complex64::from_polar(w, -phase);
                    }
                }
                sum
            });
            let rows: Vec<Complex64> = rows.collect();
            (rows.iter().sum::<Complex64>().re.max(0.0) / e.m.weight, rows)
        };
        used.iter().map(one).collect()
    }

    /// The stations `inside` moved together to every other rate against the rest, at the
    /// amplitudes of the fit: the height where they are, and the highest other maximum. The
    /// chi-square that the other maximum loses is `2 (here - there) / variance`. `None` where
    /// there is no other rate to tell: fewer than three epochs, or no baseline to the rest.
    fn other_rate(&self, inside: &[bool], used: &[&Edge], series: &[(f64, Vec<Complex64>)]) -> Option<(f64, Other)> {
        // one series for the set: a station of the set as the second of every baseline
        let mut rows: Vec<(f64, Complex64)> = Vec::new();
        for (e, (amplitude, sums)) in used.iter().zip(series) {
            let (i, j) = e.b.stations;
            if inside[i] != inside[j] {
                let turned = |z: &Complex64| if inside[j] { *z } else { z.conj() };
                rows.extend(e.b.time.iter().zip(sums).map(|(t, z)| (t - self.at.0, turned(z) * amplitude)));
            }
        }
        rows.sort_by(|a, b| a.0.total_cmp(&b.0));
        rows.dedup_by(|next, kept| {
            let same = next.0 == kept.0;
            if same {
                kept.1 += next.1;
            }
            same
        });
        let (cell, half) = rates(&mut rows.iter().map(|r| r.0).collect())?;
        let at =
            |rate: f64| rows.iter().map(|(t, z)| z * Complex64::from_polar(1.0, TAU * rate * t)).sum::<Complex64>();
        let turn: Vec<Complex64> = rows.iter().map(|(t, _)| Complex64::from_polar(1.0, TAU * cell * t)).collect();
        let mut height = vec![0.0; 2 * half + 1];
        let mut up: Vec<Complex64> = rows.iter().map(|r| r.1).collect();
        let mut down = up.clone();
        height[half] = up.iter().sum::<Complex64>().norm();
        for k in 1..=half {
            for ((u, d), w) in up.iter_mut().zip(&mut down).zip(&turn) {
                (*u, *d) = (*u * w, *d * w.conj());
            }
            height[half + k] = up.iter().sum::<Complex64>().norm();
            height[half - k] = down.iter().sum::<Complex64>().norm();
        }
        // where the fit is: the maximum that zero is on
        let mut main = half;
        while main + 1 < height.len() && height[main + 1] > height[main] {
            main += 1;
        }
        while main > 0 && height[main - 1] > height[main] {
            main -= 1;
        }
        let other = (1..2 * half)
            .filter(|k| *k != main && height[*k] > height[k - 1] && height[*k] >= height[k + 1])
            .max_by(|a, b| height[*a].total_cmp(&height[*b]))?;
        // the top of that maximum, between the cells
        let curve = height[other - 1] + height[other + 1] - 2.0 * height[other];
        let shift = if curve < 0.0 { (height[other - 1] - height[other + 1]) / (2.0 * curve) } else { 0.0 };
        let rate = (other as f64 - half as f64 + shift) * cell;
        let top = at(rate);
        Some((height[main], Other { rate: rate / self.at.1, delay: 0.0, phase: top.arg(), height: top.norm() }))
    }

    /// Every baseline with the fit taken out and the rows summed: its amplitude, and
    /// `sum w V exp(-i phase)` of each channel.
    fn spectra(&self, used: &[&Edge], p: &[[f64; P]]) -> Vec<(f64, Vec<Complex64>)> {
        let nf = self.freq.len();
        let one = |e: &&Edge| {
            let (i, j) = e.b.stations;
            let d: [f64; P] = std::array::from_fn(|k| p[j][k] - p[i][k]);
            let mut channels = vec![Complex64::new(0.0, 0.0); nf];
            for (row, time) in e.b.time.iter().enumerate() {
                for (chan, nu) in self.freq.iter().enumerate() {
                    let w = e.b.weight[row * nf + chan];
                    if w > 0.0 {
                        let g = partials(*nu, *time, self.at);
                        let phase = d[0] * g[0] + d[1] * g[1] + d[2] * g[2];
                        channels[chan] += e.b.vis[row * nf + chan] * Complex64::from_polar(w, -phase);
                    }
                }
            }
            (channels.iter().sum::<Complex64>().re.max(0.0) / e.m.weight, channels)
        };
        used.iter().map(one).collect()
    }

    /// Every piece of every baseline ([`Baseline::parts`]) with the fit taken out and its
    /// channels summed: its amplitude, its weight, and `sum w V exp(-i phase)` and `sum w` of
    /// each row. `[baseline][piece]`.
    fn pieces(&self, used: &[&Edge], p: &[[f64; P]]) -> Vec<Vec<Piece>> {
        let one = |e: &&Edge| {
            let (i, j) = e.b.stations;
            let d: [f64; P] = std::array::from_fn(|k| p[j][k] - p[i][k]);
            let piece = |part: &Part| {
                let rows = e.b.time.iter().enumerate().map(|(row, time)| {
                    let (mut sum, mut weight) = (Complex64::new(0.0, 0.0), 0.0);
                    for chan in 0..part.channels {
                        let w = part.weight[row * part.channels + chan];
                        if w > 0.0 {
                            let g = partials(self.freq[part.first + chan], *time, self.at);
                            let phase = d[0] * g[0] + d[1] * g[1] + d[2] * g[2];
                            sum += part.vis[row * part.channels + chan] * Complex64::from_polar(w, -phase);
                            weight += w;
                        }
                    }
                    (sum, weight)
                });
                let rows: Vec<(Complex64, f64)> = rows.collect();
                let weight: f64 = rows.iter().map(|r| r.1).sum();
                let amplitude =
                    if weight > 0.0 { rows.iter().map(|r| r.0).sum::<Complex64>().re.max(0.0) / weight } else { 0.0 };
                Piece { amplitude, weight, rows }
            };
            e.b.parts.iter().map(piece).collect()
        };
        used.iter().map(one).collect()
    }

    /// The stations `inside` moved together to every other delay against the rest, at the
    /// amplitudes of the fit, as [`Problem::other_rate`] does in rate: the height where they are,
    /// and the highest other maximum, out to half a turn per channel with four cells to a turn
    /// over the channels. `None` without a baseline to the rest.
    fn other_delay(&self, inside: &[bool], used: &[&Edge], spectra: &[(f64, Vec<Complex64>)]) -> Option<(f64, Other)> {
        let nf = self.freq.len();
        let mut channels = vec![Complex64::new(0.0, 0.0); nf];
        let mut crossing = false;
        for (e, (amplitude, sums)) in used.iter().zip(spectra) {
            let (i, j) = e.b.stations;
            if inside[i] != inside[j] {
                crossing = true;
                for (sum, z) in channels.iter_mut().zip(sums) {
                    *sum += (if inside[j] { *z } else { z.conj() }) * amplitude;
                }
            }
        }
        if !crossing || nf < MIN_CHANNELS {
            return None;
        }
        let spacing = (self.freq[nf - 1] - self.freq[0]) / (nf - 1) as f64;
        let cell = 0.25 / (spacing * nf as f64);
        let half = (2 * nf).min(4096);
        let offset: Vec<f64> = self.freq.iter().map(|nu| nu - self.at.1).collect();
        let at = |delay: f64| {
            channels
                .iter()
                .zip(&offset)
                .map(|(z, x)| z * Complex64::from_polar(1.0, TAU * delay * x))
                .sum::<Complex64>()
        };
        let turn: Vec<Complex64> = offset.iter().map(|x| Complex64::from_polar(1.0, TAU * cell * x)).collect();
        let mut height = vec![0.0; 2 * half + 1];
        let mut up = channels.clone();
        let mut down = channels.clone();
        height[half] = up.iter().sum::<Complex64>().norm();
        for k in 1..=half {
            for ((u, d), w) in up.iter_mut().zip(&mut down).zip(&turn) {
                (*u, *d) = (*u * w, *d * w.conj());
            }
            height[half + k] = up.iter().sum::<Complex64>().norm();
            height[half - k] = down.iter().sum::<Complex64>().norm();
        }
        let mut main = half;
        while main + 1 < height.len() && height[main + 1] > height[main] {
            main += 1;
        }
        while main > 0 && height[main - 1] > height[main] {
            main -= 1;
        }
        // The maxima are as narrow as two cells and differ by a few percent (the bands agree
        // again one over their spacing away, less what a band loses over its own width): each is
        // taken at its top between the cells, the three highest are refined there, and the
        // highest of those counts.
        let vertex = |y: [f64; 3]| {
            let curve = y[0] + y[2] - 2.0 * y[1];
            let shift = if curve < 0.0 { ((y[0] - y[2]) / (2.0 * curve)).clamp(-1.0, 1.0) } else { 0.0 };
            (shift, y[1] - curve * shift * shift / 2.0)
        };
        let mut maxima: Vec<(f64, f64)> = (1..2 * half)
            .filter(|k| *k != main && height[*k] > height[k - 1] && height[*k] >= height[k + 1])
            .map(|k| {
                let (shift, top) = vertex([height[k - 1], height[k], height[k + 1]]);
                ((k as f64 - half as f64 + shift) * cell, top)
            })
            .collect();
        maxima.sort_by(|a, b| b.1.total_cmp(&a.1));
        let refined = maxima.iter().take(3).map(|&(delay, _)| {
            let step = cell / 4.0;
            let (shift, _) = vertex([at(delay - step).norm(), at(delay).norm(), at(delay + step).norm()]);
            let delay = delay + shift * step;
            (delay, at(delay))
        });
        let (delay, top) = refined.max_by(|a, b| a.1.norm().total_cmp(&b.1.norm()))?;
        Some((height[main], Other { rate: 0.0, delay, phase: top.arg(), height: top.norm() }))
    }

    /// Whether the stations `inside` have another rate that their detected baselines to the rest
    /// do not tell from the one of the fit, whatever the noise ([`SolveOptions::share`]).
    ///
    /// A baseline has a say at a rate where its sampling can tell that rate from the fit: where
    /// the sum of its row weights, turned at that rate, has dropped below `share` of itself. A
    /// strong station with a few integrations at one end of the scan has none at the rates next
    /// to the fit, and leaves them to the baselines that cover the scan. The set has another
    /// rate where no baseline has a say (data in two bursts), or where those that have one keep
    /// `share` of their `|sum w V|`, by three standard deviations of the noise (the data are not
    /// what the model says: a dish that sweeps across the source). The other rate is beyond
    /// those at which the baselines with a say keep less than half of that: the end of the
    /// maximum the fit is on.
    ///
    /// Where the data were put together from pieces (`pieces`, of [`Problem::pieces`]), every
    /// piece is asked by itself too, where it has the signal to answer ([`PART_SIGMAS`]): the
    /// noise of the other pieces lowers what the sum keeps at the other rate, and takes nothing
    /// from what the piece with the signal says. A piece is asked the other way around: it has
    /// another rate unless it keeps less than the share there by three standard deviations.
    fn level(
        &self,
        inside: &[bool],
        used: &[&Edge],
        series: &[(f64, Vec<Complex64>)],
        pieces: &[Vec<Piece>],
        variance: f64,
        share: f64,
    ) -> bool {
        let nf = self.freq.len();
        let crossing = |e: &&Edge| {
            let (i, j) = e.b.stations;
            inside[i] != inside[j] && e.peak.is_some_and(|f| f.detected)
        };
        let mut lines: Vec<Line> = Vec::new();
        for (e, (amplitude, sums)) in used.iter().zip(series).filter(|(e, _)| crossing(e)) {
            let second = inside[e.b.stations.1];
            let rows = e.b.time.iter().zip(sums).enumerate().filter_map(|(row, (t, z))| {
                let weight: f64 = e.b.weight[row * nf..(row + 1) * nf].iter().sum();
                (weight > 0.0).then(|| (t - self.at.0, if second { *z } else { z.conj() }, weight))
            });
            lines.push(Line {
                amplitude: *amplitude,
                noise: amplitude * amplitude * e.m.weight * variance,
                rows: rows.collect(),
            });
        }
        if another_rate(&lines, share, false) {
            return true;
        }
        let parts = pieces.iter().map(Vec::len).max().unwrap_or(0);
        (0..parts).any(|part| {
            let mut lines: Vec<Line> = Vec::new();
            for (e, of) in used.iter().zip(pieces).filter(|(e, _)| crossing(e)) {
                let Some(piece) = of.get(part) else { continue };
                let second = inside[e.b.stations.1];
                let rows = e.b.time.iter().zip(&piece.rows).filter(|(_, r)| r.1 > 0.0);
                lines.push(Line {
                    amplitude: piece.amplitude,
                    noise: piece.amplitude * piece.amplitude * piece.weight * variance,
                    rows: rows.map(|(t, (z, w))| (t - self.at.0, if second { *z } else { z.conj() }, *w)).collect(),
                });
            }
            another_rate(&lines, share, true)
        })
    }
}

/// Whether baselines that the fit was taken out of keep `share` of their coherence at another
/// rate ([`Problem::level`]); of a `piece` of them, whether the noise leaves that open at a rate
/// where the piece can answer ([`PART_SIGMAS`]).
fn another_rate(lines: &[Line], share: f64, piece: bool) -> bool {
    let mut times: Vec<f64> = lines.iter().flat_map(|l| l.rows.iter().map(|r| r.0)).collect();
    let Some((cell, half)) = rates(&mut times) else { return false };
    // what the baselines with a say keep at a rate, of what, the variance of the first, and
    // what a steady source would keep
    let kept = |rate: f64| {
        let (mut kept, mut whole, mut noise, mut steady) = (0.0, 0.0, 0.0, 0.0);
        for line in lines {
            let (mut data, mut sampling, mut here, mut weight) =
                (Complex64::new(0.0, 0.0), Complex64::new(0.0, 0.0), Complex64::new(0.0, 0.0), 0.0);
            for (t, z, w) in &line.rows {
                let turn = Complex64::from_polar(1.0, TAU * rate * t);
                (data, sampling, here, weight) = (data + z * turn, sampling + turn * *w, here + z, weight + w);
            }
            if sampling.norm() < share * weight {
                kept += line.amplitude * data.norm();
                whole += line.amplitude * here.norm();
                noise += line.noise;
                steady += line.amplitude * here.norm() * sampling.norm() / weight;
            }
        }
        (kept, whole, noise, steady)
    };
    let over = |rate: f64| {
        let (kept, whole, ..) = kept(rate);
        kept < 0.5 * share * whole
    };
    let level = |rate: f64| {
        let (kept, whole, noise, steady) = kept(rate);
        if piece {
            share * whole - steady >= PART_SIGMAS * noise.sqrt() && kept >= share * whole - SHARE_SIGMAS * noise.sqrt()
        } else {
            kept >= share * whole + SHARE_SIGMAS * noise.sqrt()
        }
    };
    [1.0, -1.0].iter().any(|side| {
        let mut cells = (1..=half).map(|k| side * k as f64 * cell);
        // to the end of the maximum the fit is on, then on from there
        cells.any(over) && cells.any(level)
    })
}

/// Fit the stations of a scan. An error where the scan cannot be fitted at all: no data, or
/// none of the reference station; a station that cannot be fitted is an [`Outcome`], not an error.
pub fn solve(scan: &Scan, opt: &SolveOptions) -> Result<Solution> {
    let (nf, ns) = (scan.freq.len(), scan.stations);
    let spacing = if nf > 1 { (scan.freq[nf - 1] - scan.freq[0]) / (nf - 1) as f64 } else { 0.0 };
    let even = scan.freq.windows(2).all(|w| ((w[1] - w[0]) - spacing).abs() <= 1e-6 * spacing.abs());
    if nf == 0 || (nf > 1 && !(spacing > 0.0 && even)) {
        return Err(Error::out_of_range("fringe fit", "channel frequencies that are not ascending and evenly spaced"));
    }
    if opt.reference >= ns {
        return Err(Error::out_of_range("fringe fit", format!("reference station {} of {ns}", opt.reference)));
    }
    for b in &scan.baselines {
        let (i, j) = b.stations;
        let whole = |part: &Part| {
            let size = b.time.len() * part.channels;
            part.first + part.channels <= nf && part.vis.len() == size && part.weight.len() == size
        };
        let sizes = b.vis.len() == b.time.len() * nf && b.weight.len() == b.vis.len() && b.parts.iter().all(whole);
        if i >= ns || j >= ns || i == j || !sizes || b.weight.iter().any(|w| w.is_nan() || *w < 0.0) {
            return Err(Error::out_of_range("fringe fit", format!("baseline {i}-{j}: stations, sizes or weights")));
        }
    }
    // the epoch and the frequency the phases are at
    let (mut weight, mut moment) = (0.0, 0.0);
    let mut seen = vec![false; ns];
    for b in &scan.baselines {
        for (row, time) in b.time.iter().enumerate() {
            let w: f64 = b.weight[row * nf..(row + 1) * nf].iter().sum();
            (weight, moment) = (weight + w, moment + w * time);
            if w > 0.0 {
                (seen[b.stations.0], seen[b.stations.1]) = (true, true);
            }
        }
    }
    if weight.is_nan() || weight <= 0.0 {
        return Err(Error::Missing("visibilities with weight in the scan".into()));
    }
    if !seen[opt.reference] {
        return Err(Error::Missing("visibilities of the reference station in the scan".into()));
    }
    let at = (moment / weight, (scan.freq[0] + scan.freq[nf - 1]) / 2.0);
    let delay_fitted = nf >= MIN_CHANNELS;
    // channels without data between channels with data: bands that are fitted together
    let filled: Vec<bool> = (0..nf)
        .map(|chan| scan.baselines.iter().any(|b| (0..b.time.len()).any(|row| b.weight[row * nf + chan] > 0.0)))
        .collect();
    let gapped = delay_fitted
        && match (filled.iter().position(|f| *f), filled.iter().rposition(|f| *f)) {
            (Some(first), Some(last)) => filled[first..last].iter().any(|f| !*f),
            _ => false,
        };

    // 1. the search of every baseline, as the difference of its stations (second minus first)
    let live = |b: &Baseline| b.weight.iter().any(|w| *w > 0.0);
    let mut edges: Vec<Edge> = Vec::new();
    let mut best = vec![0.0f64; ns];
    let mut detected = vec![false; ns];
    for b in scan.baselines.iter().filter(|b| live(b)) {
        let mut m = Moments { weight: 0.0, power: 0.0, samples: 0, gg: [[0.0; P]; P] };
        for (row, time) in b.time.iter().enumerate() {
            for (chan, nu) in scan.freq.iter().enumerate() {
                let w = b.weight[row * nf + chan];
                if w > 0.0 {
                    let g = partials(*nu, *time, at);
                    m.weight += w;
                    m.power += w * b.vis[row * nf + chan].norm_sqr();
                    m.samples += 1;
                    (0..P).for_each(|a| (0..P).for_each(|c| m.gg[a][c] += w * g[a] * g[c]));
                }
            }
        }
        let peak = search(b, &scan.freq, opt.limit)?.map(|peak| {
            best[b.stations.0] = best[b.stations.0].max(peak.detection);
            best[b.stations.1] = best[b.stations.1].max(peak.detection);
            if peak.detection >= peak.limit {
                detected[b.stations.0] = true;
                detected[b.stations.1] = true;
            }
            let mut d = [0.0, if delay_fitted { -peak.delay } else { 0.0 }, -peak.rate / at.1];
            let sum = coherent(b, &scan.freq, at, &d).0;
            d[0] = sum.arg();
            Found { detected: peak.detection >= peak.limit, detection: peak.detection, d, sum: sum.norm(), cost: 0.0 }
        });
        edges.push(Edge { b, m, peak });
    }
    // parameters are solved in units that make the partials of order one
    let span =
        |values: &mut dyn Iterator<Item = f64>| values.fold(0.0f64, |m, x| m.max(x.abs())).max(f64::MIN_POSITIVE);
    let times = edges.iter().flat_map(|e| e.b.time.iter().map(|t| t - at.0));
    let unit =
        [1.0, 1.0 / (TAU * span(&mut scan.freq.iter().map(|nu| nu - at.1))), 1.0 / (TAU * at.1 * span(&mut { times }))];
    let active: Vec<usize> = if delay_fitted { vec![0, 1, 2] } else { vec![0, 2] };
    // what a detection is worth as a start: the variance of the phase it predicts at the corners
    // of the scan. The noise is that of the scan: what the peaks of all baselines leave
    let (left, freedom) = edges.iter().fold((0.0, 0usize), |(left, freedom), e| match &e.peak {
        Some(f) => (left + e.m.power - f.sum * f.sum / e.m.weight, freedom + (2 * e.m.samples).saturating_sub(4)),
        None => (left + e.m.power, freedom + 2 * e.m.samples),
    });
    let noise = if freedom > 0 { (left / freedom as f64).max(0.0) } else { 0.0 };
    for e in &mut edges {
        let Some(f) = &mut e.peak else { continue };
        let n = active.len();
        let amplitude = f.sum / e.m.weight;
        let fisher =
            (0..n * n).map(|k| e.m.gg[active[k / n]][active[k % n]] * unit[active[k / n]] * unit[active[k % n]]);
        f.cost = match invert(fisher.collect(), n) {
            Ok(inverse) if amplitude > 0.0 => {
                let corner = |signs: usize| {
                    let g = |a: usize| if a > 0 && signs >> (a - 1) & 1 == 1 { -1.0 } else { 1.0 };
                    (0..n * n).map(|k| g(k / n) * inverse[k] * g(k % n)).sum::<f64>()
                };
                noise / (amplitude * amplitude) * (0..1usize << (n - 1)).map(corner).fold(0.0, f64::max)
            }
            _ => f64::INFINITY,
        };
    }
    let problem = Problem { freq: &scan.freq, at, unit, active, max_iterations: opt.max_iterations };

    // A station that has detections and cannot be trusted is taken out, and the rest are fitted
    // again without it: every round takes one out or ends.
    let mut unsure: Vec<Option<Why>> = vec![None; ns];
    let mut dropped: Vec<(usize, usize)> = Vec::new();
    let mut iterations = 0;
    let (start, tied, p, fit) = loop {
        // 2. a tree from the reference, along the detections that determine the most
        let start = tree(&edges, &unsure, &dropped, opt.reference, ns);
        let tied: Vec<usize> = (0..ns).filter(|s| *s != opt.reference && start[*s].is_some()).collect();
        let between = |e: &&Edge| start[e.b.stations.0].is_some() && start[e.b.stations.1].is_some();
        let used: Vec<&Edge> = edges.iter().filter(between).filter(|e| !dropped.contains(&e.b.stations)).collect();
        let mut p: Vec<[f64; P]> = start.iter().map(|s| s.map_or([0.0; P], |s| s.p)).collect();
        // 3. least squares on the visibilities of all baselines between the stations reached
        let mut fit = match problem.refine(&tied, &used, &mut p, &mut iterations) {
            Ok(fit) => fit,
            Err(Fail::Singular(s)) => {
                unsure[s] = Some(Why::Undetermined);
                continue;
            }
            Err(Fail::Unsettled(s)) => {
                unsure[s] = Some(Why::Unsettled);
                continue;
            }
        };
        // 4. the least squares ends on the maximum next to its start, and a start is wrong
        // together for all stations behind one link of the tree: every station, alone and with
        // those behind it, is tried at every other rate against the rest of the array
        let mut sets: Vec<(usize, Vec<bool>)> = Vec::new();
        for &s in &tied {
            let alone: Vec<bool> = (0..ns).map(|k| k == s).collect();
            let behind: Vec<bool> = (0..ns)
                .map(|mut k| {
                    while k != s && k != opt.reference && start[k].is_some() {
                        k = start[k].unwrap().parent;
                    }
                    k == s
                })
                .collect();
            if behind != alone {
                sets.push((s, behind));
            }
            sets.push((s, alone));
        }
        // and all of them against the reference: the reference alone, seen from the others
        if tied.len() > 1 {
            sets.push((opt.reference, (0..ns).map(|k| tied.contains(&k)).collect()));
        }
        // (held: the other rate, and the other delay, of a set that a refit did not confirm)
        let mut held = vec![[false; 2]; sets.len()];
        let mut rounds = 0;
        let (ambiguous, lobes) = loop {
            let series = problem.series(&used, &p);
            let pieces = problem.pieces(&used, &p);
            let spectra = if gapped { problem.spectra(&used, &p) } else { Vec::new() };
            let (mut ambiguous, mut lobes, mut jump) = (Vec::new(), Vec::new(), None::<(usize, usize, Other, f64)>);
            for (k, (s, inside)) in sets.iter().enumerate() {
                let found = problem.other_rate(inside, &used, &series);
                let near = |found: &Option<(f64, Other)>| {
                    found.is_some_and(|(main, other)| 2.0 * (main - other.height) <= opt.ambiguity * fit.variance)
                };
                if (near(&found) || problem.level(inside, &used, &series, &pieces, fit.variance, opt.share))
                    && !ambiguous.contains(s)
                {
                    ambiguous.push(*s);
                }
                // and at every other delay, where the channels leave room for one
                let apart = if gapped { problem.other_delay(inside, &used, &spectra) } else { None };
                if near(&apart) && !lobes.contains(s) {
                    lobes.push(*s);
                }
                for (kind, found) in [found, apart].into_iter().enumerate() {
                    let Some((main, other)) = found else { continue };
                    let gain = other.height / main;
                    if gain > 1.0 && !held[k][kind] && jump.is_none_or(|(_, _, _, best)| gain > best) {
                        jump = Some((k, kind, other, gain));
                    }
                }
            }
            rounds += 1;
            let Some((k, kind, other, _)) = jump.filter(|_| rounds <= 8 * sets.len()) else {
                break (ambiguous, lobes);
            };
            let mut q = p.clone();
            for station in (0..ns).filter(|station| sets[k].1[*station]) {
                q[station][0] += other.phase;
                q[station][1] += other.delay;
                q[station][2] += other.rate;
            }
            match problem.refine(&tied, &used, &mut q, &mut iterations) {
                Ok(next) if next.merit > fit.merit => (p, fit) = (q, next),
                _ => held[k][kind] = true,
            }
        };
        if ambiguous.contains(&opt.reference) || lobes.contains(&opt.reference) {
            tied.iter().for_each(|s| unsure[*s] = Some(Why::Reference));
            continue;
        }
        if !ambiguous.is_empty() || !lobes.is_empty() {
            lobes.into_iter().for_each(|s| unsure[s] = Some(Why::Delay));
            ambiguous.into_iter().for_each(|s| unsure[s] = Some(Why::Ambiguous));
            continue;
        }
        // 5. the fit against every detection: a baseline that loses half of its own peak in the
        // fit of all contradicts it
        let detected = |e: &&&Edge| e.peak.is_some_and(|f| f.detected);
        let against: Vec<(usize, usize)> = used
            .iter()
            .filter(detected)
            .filter(|e| {
                let (i, j) = e.b.stations;
                let d: [f64; P] = std::array::from_fn(|k| p[j][k] - p[i][k]);
                e.peak.is_some_and(|f| coherent(e.b, &scan.freq, at, &d).0.re < 0.5 * f.sum)
            })
            .map(|e| e.b.stations)
            .collect();
        if against.is_empty() {
            break (start, tied, p, fit);
        }
        // A station that more than half of its detections are against has no solution. Where
        // none is, the baselines are at fault (interference, two stations that hear each other):
        // they are left out.
        let of =
            |s: usize, pairs: &mut dyn Iterator<Item = (usize, usize)>| pairs.filter(|b| b.0 == s || b.1 == s).count();
        let all = || used.iter().filter(detected).map(|e| e.b.stations);
        let out: Vec<usize> = (0..ns)
            .filter(|s| *s != opt.reference && 2 * of(*s, &mut against.iter().copied()) > of(*s, &mut all()))
            .collect();
        if out.is_empty() {
            dropped.extend(against);
        } else {
            out.iter().for_each(|s| unsure[*s] = Some(Why::Contradicted));
        }
    };

    let slot = |s: usize| tied.iter().position(|t| *t == s);
    let n = tied.len() * problem.active.len();
    let stations = (0..ns).map(|s| match (start[s], slot(s), unsure[s]) {
        (_, _, Some(why)) => Outcome::Unsure(why),
        (Some(from), None, _) => Outcome::Solved(Station { detection: from.weakest, ..Default::default() }),
        (Some(from), Some(k), _) => {
            let sigma = |pa: usize| match problem.active.iter().position(|a| *a == pa) {
                Some(a) => (fit.variance * fit.inverse[(k * problem.active.len() + a) * (n + 1)]).sqrt() * unit[pa],
                None => 0.0,
            };
            Outcome::Solved(Station {
                phase: (p[s][0] + TAU / 2.0).rem_euclid(TAU) - TAU / 2.0,
                delay: p[s][1],
                rate: p[s][2],
                sigma_phase: sigma(0),
                sigma_delay: sigma(1),
                sigma_rate: sigma(2),
                detection: from.weakest,
            })
        }
        (None, _, _) if seen[s] && detected[s] => Outcome::Unsure(Why::Untied),
        (None, _, _) if seen[s] => Outcome::Weak(best[s]),
        (None, _, _) => Outcome::Absent,
    });
    let stations: Vec<Outcome> = stations.collect();
    let (side, na) = (P * ns, problem.active.len());
    let mut covariance = vec![0.0; side * side];
    let solved = |s: usize| slot(s).filter(|_| matches!(stations[s], Outcome::Solved(_)));
    for (s, k) in (0..ns).filter_map(|s| solved(s).map(|k| (s, k))) {
        for (t, l) in (0..ns).filter_map(|t| solved(t).map(|l| (t, l))) {
            for (a, pa) in problem.active.iter().enumerate() {
                for (b, pb) in problem.active.iter().enumerate() {
                    covariance[(P * s + pa) * side + P * t + pb] =
                        fit.variance * fit.inverse[(k * na + a) * n + l * na + b] * unit[*pa] * unit[*pb];
                }
            }
        }
    }
    Ok(Solution { time: at.0, freq: at.1, stations, delay_fitted, iterations, dropped, covariance })
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::fit::{RateSearch, fit_scan};

    /// Gaussian noise from a seed (xorshift and Box-Muller): tests need no more.
    pub(crate) struct Noise(pub u64);

    impl Noise {
        fn uniform(&mut self) -> f64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            ((self.0 >> 11) as f64 + 0.5) / (1u64 << 53) as f64
        }
        pub(crate) fn normal(&mut self) -> Complex64 {
            let (r, a) = ((-2.0 * self.uniform().ln()).sqrt(), TAU * self.uniform());
            Complex64::new(r * a.cos(), r * a.sin())
        }
    }

    /// What a station is given: phase [rad], delay [s], rate [s/s], and its amplitude.
    type Truth = [f64; 3];

    const NU: f64 = 8.4e9;

    /// A scan of `rows` integrations 2 s apart in 32 channels of 0.5 MHz about 8.4 GHz: every
    /// baseline of the stations, a point source of `flux` on each, noise of `sigma` per part.
    pub(crate) fn scan(
        truth: &[Truth],
        rows: usize,
        flux: &dyn Fn(usize, usize) -> f64,
        sigma: f64,
        seed: u64,
    ) -> Scan {
        let freq: Vec<f64> = (0..32).map(|c| NU + 0.5e6 * (c as f64 - 15.5)).collect();
        let time: Vec<f64> = (0..rows).map(|r| 100.0 + 2.0 * r as f64).collect();
        // the fit's own epoch: the mean time; the truth is given there
        let at = (time.iter().sum::<f64>() / rows as f64, NU);
        let mut noise = Noise(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1);
        let mut baselines = Vec::new();
        for i in 0..truth.len() {
            for j in i + 1..truth.len() {
                let d: [f64; P] = std::array::from_fn(|k| truth[j][k] - truth[i][k]);
                let mut vis = Vec::new();
                for t in &time {
                    for nu in &freq {
                        let g = partials(*nu, *t, at);
                        let phase = d[0] * g[0] + d[1] * g[1] + d[2] * g[2];
                        vis.push(Complex64::from_polar(flux(i, j), phase) + noise.normal() * sigma);
                    }
                }
                let weight = vec![1.0 / (sigma * sigma).max(1e-12); vis.len()];
                baselines.push(Baseline { stations: (i, j), time: time.clone(), vis, weight, parts: Vec::new() });
            }
        }
        Scan { stations: truth.len(), freq, baselines }
    }

    fn four() -> Vec<Truth> {
        vec![[0.0, 0.0, 0.0], [1.0, 12e-9, 2e-13], [-2.5, -30e-9, -1e-12], [0.4, 3e-9, 5e-13]]
    }

    /// Station phase, delay and rate come back within their errors, and over many noise
    /// realizations the errors are the scatter.
    #[test]
    fn stations_come_back_with_errors_that_are_their_scatter() {
        let truth = four();
        let clean = solve(&scan(&truth, 30, &|_, _| 1.0, 0.0, 1), &SolveOptions::default()).unwrap();
        assert!(clean.delay_fitted && clean.time == 129.0 && clean.freq == NU);
        for (station, given) in clean.stations.iter().zip(&truth) {
            let s = station.solved().unwrap();
            assert!((s.phase - given[0]).abs() < 1e-7, "{s:?}");
            assert!((s.delay - given[1]).abs() < 1e-15 && (s.rate - given[2]).abs() < 1e-19, "{s:?}");
        }
        assert_eq!(clean.stations[0], Outcome::Solved(Station { detection: f64::INFINITY, ..Default::default() }));

        // noise of 3 per part on a unit source: no single visibility shows the fringe
        let trials = 200;
        let mut squares = [0.0; 3];
        let mut sigma = Station::default();
        for seed in 0..trials {
            let noisy = solve(&scan(&truth, 30, &|_, _| 1.0, 3.0, seed + 1), &SolveOptions::default()).unwrap();
            for (station, given) in noisy.stations.iter().zip(&truth).skip(1) {
                let s = station.solved().unwrap();
                let wrapped = (s.phase - given[0] + TAU / 2.0).rem_euclid(TAU) - TAU / 2.0;
                squares[0] += (wrapped / s.sigma_phase).powi(2);
                squares[1] += ((s.delay - given[1]) / s.sigma_delay).powi(2);
                squares[2] += ((s.rate - given[2]) / s.sigma_rate).powi(2);
                sigma = *s;
            }
        }
        let scatter = squares.map(|s: f64| (s / (3 * trials) as f64).sqrt());
        assert!(scatter.iter().all(|s| (0.9..1.1).contains(s)), "normalized scatter {scatter:?}");
        // 30 x 32 visibilities of SNR 1/3 on each of three baselines: a few degrees, which is a
        // few ns over 16 MHz and 0.1 ps/s over a minute
        assert!((0.03..0.1).contains(&sigma.sigma_phase), "{sigma:?}");
        assert!((1e-9..5e-9).contains(&sigma.sigma_delay) && (3e-14..2e-13).contains(&sigma.sigma_rate), "{sigma:?}");
    }

    /// A station without fringes has no solution, and neither has one without data; the others
    /// are solved as before. With the station without fringes as the reference the others are
    /// detected and have no solution either, which is said, not passed off as no detection. A
    /// scan without the reference station is an error.
    #[test]
    fn a_station_without_fringes_is_flagged_not_guessed() {
        let truth = four();
        // station 3 sees no source
        let dead = scan(&truth, 30, &|_, j| if j == 3 { 0.0 } else { 1.0 }, 1.0, 5);
        let solution = solve(&dead, &SolveOptions::default()).unwrap();
        assert!(matches!(solution.stations[3], Outcome::Weak(d) if d < 9.0), "{:?}", solution.stations[3]);
        for (k, truth) in truth.iter().enumerate().take(3).skip(1) {
            let s = solution.stations[k].solved().unwrap();
            assert!((s.delay - truth[1]).abs() < 4.0 * s.sigma_delay && s.detection > 20.0, "{s:?}");
        }
        let against = solve(&dead, &SolveOptions { reference: 3, ..Default::default() }).unwrap();
        assert!(against.stations[..3].iter().all(|o| *o == Outcome::Unsure(Why::Untied)), "{:?}", against.stations);
        // station 2 has no data; station 1 is the reference
        let mut absent = scan(&truth, 30, &|_, _| 1.0, 1.0, 6);
        absent.baselines.retain(|b| b.stations.0 != 2 && b.stations.1 != 2);
        let solution = solve(&absent, &SolveOptions { reference: 1, ..Default::default() }).unwrap();
        assert_eq!(solution.stations[2], Outcome::Absent);
        let s = solution.stations[3].solved().unwrap();
        assert!((s.delay - (truth[3][1] - truth[1][1])).abs() < 4.0 * s.sigma_delay, "{s:?}");
        let s = solution.stations[0].solved().unwrap();
        assert!((s.rate + truth[1][2]).abs() < 4.0 * s.sigma_rate, "{s:?}");
        let no_reference = solve(&absent, &SolveOptions { reference: 2, ..Default::default() });
        assert!(matches!(no_reference, Err(Error::Missing(_))), "{no_reference:?}");
        let outside = solve(&absent, &SolveOptions { reference: 4, ..Default::default() });
        assert!(matches!(outside, Err(Error::OutOfRange { .. })));
    }

    /// A baseline too weak to be detected on its own still ties its station to the rest through
    /// the others, and a band of two channels is fitted without a delay.
    #[test]
    fn weak_baselines_and_narrow_bands() {
        let truth = four();
        // the baseline of stations 0 and 3 is ten times weaker than the others
        let flux = |i: usize, j: usize| if (i, j) == (0, 3) { 0.1 } else { 1.0 };
        let solution = solve(&scan(&truth, 30, &flux, 1.0, 9), &SolveOptions::default()).unwrap();
        let s = solution.stations[3].solved().unwrap();
        assert!((s.delay - truth[3][1]).abs() < 4.0 * s.sigma_delay, "{s:?}");

        // a baseline with every weight at zero is left out, and takes no other with it; nor do
        // the units matter: correlation coefficients of 1e-4 with weights of 1 are solved alike
        let mut flagged = scan(&truth, 30, &|_, _| 1.0, 1.0, 9);
        let whole = solve(&flagged, &SolveOptions::default()).unwrap();
        flagged.baselines[4].weight.fill(0.0);
        assert_eq!(flagged.baselines[4].stations, (1, 3));
        let without = solve(&flagged, &SolveOptions::default()).unwrap();
        for b in &mut flagged.baselines {
            b.vis.iter_mut().for_each(|v| *v *= 1e-4);
            b.weight.iter_mut().for_each(|w| *w = if *w > 0.0 { 1.0 } else { 0.0 });
        }
        let small = solve(&flagged, &SolveOptions::default()).unwrap();
        for (k, truth) in truth.iter().enumerate().skip(1) {
            let (all, s, t) = (
                whole.stations[k].solved().unwrap(),
                without.stations[k].solved().unwrap(),
                small.stations[k].solved().unwrap(),
            );
            // the errors grow at the two stations of the baseline (at the third they are scaled
            // by another chi-square, and stay within a percent)
            let grown = s.sigma_delay / all.sigma_delay;
            assert!((s.delay - truth[1]).abs() < 4.0 * s.sigma_delay, "{s:?}");
            assert!(if k == 2 { (grown - 1.0).abs() < 0.03 } else { grown > 1.05 }, "{k} {grown}");
            assert!(
                (t.delay - s.delay).abs() < 1e-3 * s.sigma_delay && (t.sigma_phase / s.sigma_phase - 1.0).abs() < 1e-6,
                "{t:?} {s:?}"
            );
        }

        let mut narrow = scan(&[[0.0; 3], [0.7, 0.0, 3e-13]], 30, &|_, _| 1.0, 0.5, 2);
        narrow.freq.truncate(2);
        for b in &mut narrow.baselines {
            let keep = |i: &usize| i % 32 < 2;
            b.vis = (0..b.vis.len()).filter(keep).map(|i| b.vis[i]).collect();
            b.weight.truncate(b.vis.len());
        }
        let solution = solve(&narrow, &SolveOptions::default()).unwrap();
        let s = solution.stations[1].solved().unwrap();
        assert!(!solution.delay_fitted && s.delay == 0.0 && s.sigma_delay == 0.0);
        assert!((s.rate - 3e-13).abs() < 4.0 * s.sigma_rate && s.sigma_rate > 0.0, "{s:?}");
    }

    /// The sign of a delay: a signal that is late at station 2 turns the visibility by
    /// `-2 pi nu tau`, the solution of station 2 is `+tau`, and the baseline fit of `doppio
    /// fringe` gives `-tau` for the same spectra.
    #[test]
    fn a_late_station_has_a_positive_delay() {
        let tau = 20e-9;
        let late = scan(&[[0.0; 3], [0.0, tau, 0.0]], 40, &|_, _| 1.0, 0.01, 3);
        let b = &late.baselines[0];
        // the phase falls with the frequency: -2 pi (nu - nu_ref) tau
        let slope = (b.vis[31] * b.vis[0].conj()).arg() / (late.freq[31] - late.freq[0]);
        assert!((slope / (-TAU * tau) - 1.0).abs() < 0.02, "{slope:e}");
        let s = *solve(&late, &SolveOptions::default()).unwrap().stations[1].solved().unwrap();
        assert!((s.delay - tau).abs() < 4.0 * s.sigma_delay && s.sigma_delay < 1e-11, "{s:?}");

        let spectra = Spectra {
            time_mjd: b.time.iter().map(|t| t / 86400.0).collect(),
            weight: vec![1.0; b.time.len()],
            nf: 32,
            data: b.vis.iter().map(|v| [v.re as f32, v.im as f32]).collect(),
        };
        let opt = FitOptions {
            bandwidth: 16e6,
            n_av: 20,
            edge_channels: 0,
            rate_search: RateSearch::Never,
            ..Default::default()
        };
        let fringe = fit_scan(&spectra, &opt).unwrap();
        assert!((fringe.delay[0] + tau).abs() < 1e-10, "doppio fringe: {:e} s", fringe.delay[0]);
    }
    /// Keep the rows `keep` of the baselines of `station`.
    fn rows_of(scan: &mut Scan, station: usize, keep: &dyn Fn(usize) -> bool) {
        for b in scan.baselines.iter_mut().filter(|b| b.stations.0 == station || b.stations.1 == station) {
            let rows: Vec<usize> = (0..b.time.len()).filter(|r| keep(*r)).collect();
            b.time = rows.iter().map(|r| b.time[*r]).collect();
            b.vis = rows.iter().flat_map(|r| b.vis[r * 32..(r + 1) * 32].to_vec()).collect();
            b.weight = rows.iter().flat_map(|r| b.weight[r * 32..(r + 1) * 32].to_vec()).collect();
        }
    }

    /// A strong station that comes on source for the last integrations of a scan is a detection
    /// on every baseline of its and determines no rate: the others must not be started through
    /// it. Four stations, 45 integrations, the baselines among three at a signal to noise of 10
    /// over the scan, the fourth in two integrations at 15: over 300 realizations every station
    /// is solved, none of the three is off by 6 of its errors (115 and 118 were with a start
    /// along the strongest detections), and the errors are the scatter.
    #[test]
    fn a_station_late_on_source_does_not_mislead_the_others() {
        let truth = four();
        let (rows, trials) = (45, 300);
        // noise per part that makes a baseline of unit flux 10 over 45 x 32 visibilities, and the
        // flux that makes one 15 over 2 x 32
        let sigma = ((rows * 32) as f64).sqrt() / 10.0;
        let strong = 15.0 * sigma / 8.0;
        let mean = 100.0 + (rows - 1) as f64;
        for late in [true, false] {
            let (mut squares, mut worst) = ([[0.0; 3]; 4], 0.0f64);
            for seed in 0..trials {
                let mut scan = scan(&truth, rows, &|_, j| if j == 3 { strong } else { 1.0 }, sigma, seed + 500);
                rows_of(&mut scan, 3, &|r| if late { r >= rows - 2 } else { r < 2 });
                let solution = solve(&scan, &SolveOptions::default()).unwrap();
                for (k, given) in truth.iter().enumerate().skip(1) {
                    let s = solution.stations[k].solved().unwrap_or_else(|| panic!("seed {seed}: {solution:?}"));
                    // the truth is given at the middle of the scan, the solution at its own epoch
                    let phase = given[0] - TAU * NU * (solution.time - mean) * given[2];
                    let z = [
                        ((s.phase - phase + TAU / 2.0).rem_euclid(TAU) - TAU / 2.0) / s.sigma_phase,
                        (s.delay - given[1]) / s.sigma_delay,
                        (s.rate - given[2]) / s.sigma_rate,
                    ];
                    (0..3).for_each(|n| squares[k][n] += z[n] * z[n]);
                    if k < 3 {
                        worst = z.iter().fold(worst, |w, z| w.max(z.abs()));
                    }
                }
            }
            let scatter = squares.map(|s| s.map(|x: f64| (x / trials as f64).sqrt()));
            assert!(worst < 5.0, "late {late}: off by {worst:.1} sigma");
            // the two full stations together, as the test above takes its three
            let both: [f64; 3] =
                std::array::from_fn(|n| ((squares[1][n] + squares[2][n]) / (2 * trials) as f64).sqrt());
            assert!(both.iter().all(|s| (0.9..1.1).contains(s)), "late {late}: {both:?} of {scatter:?}");
            // the late station: its delay and its rate (its phase at the epoch of the scan, 44 s
            // from its data, has an error of a radian and more, and no normal scatter)
            assert!(scatter[3][1..].iter().all(|s| (0.9..1.1).contains(s)), "late {late}: {scatter:?}");
        }
    }

    /// Nor may the strong station with a few integrations cost the others their solutions: its
    /// baselines keep their coherence at every rate near the fit, and in a sum over the baselines
    /// of a station they speak for all (at a signal to noise of 30 in 4 integrations beside 10
    /// over the scan, 84 % of the solutions of the full stations were refused as not unique).
    /// The baselines that cover the scan decide. Stations 1 and 2 have a solution wherever they
    /// have one with station 3 left out, and none is off by 5 of its errors.
    #[test]
    fn a_strong_short_station_costs_the_others_no_solution() {
        let truth = four();
        let (rows, trials) = (45, 100usize);
        let mean = 100.0 + (rows - 1) as f64;
        // signal to noise of the baselines among stations 0 to 2 over the scan and of those of
        // station 3 over its integrations, how many those are, and whether at the end
        let cases = [
            (10.0, 15.0, 4, true),
            (10.0, 20.0, 4, true),
            (10.0, 30.0, 4, true),
            (14.0, 30.0, 4, true),
            (20.0, 60.0, 4, true),
            (10.0, 30.0, 3, true),
            (10.0, 30.0, 6, true),
            (10.0, 30.0, 4, false),
        ];
        for (others, short, kept, late) in cases {
            let sigma = ((rows * 32) as f64).sqrt() / others;
            let strong = short * sigma / ((kept * 32) as f64).sqrt();
            let (mut with, mut without, mut worst) = (0, 0, 0.0f64);
            for seed in 0..trials {
                let mut all = scan(&truth, rows, &|_, j| if j == 3 { strong } else { 1.0 }, sigma, seed as u64 + 900);
                let mut three = all.clone();
                rows_of(&mut all, 3, &|r| if late { r >= rows - kept } else { r < kept });
                rows_of(&mut three, 3, &|_| false);
                let all = solve(&all, &SolveOptions::default()).unwrap();
                let three = solve(&three, &SolveOptions::default()).unwrap();
                for (k, given) in truth.iter().enumerate().take(3).skip(1) {
                    let alone = three.stations[k].solved().is_some();
                    without += usize::from(alone);
                    let Some(s) = all.stations[k].solved() else {
                        assert!(!alone, "{others} {short} {kept} {late}, seed {seed}: {:?}", all.stations);
                        continue;
                    };
                    with += 1;
                    let phase = given[0] - TAU * NU * (all.time - mean) * given[2];
                    let z = [
                        ((s.phase - phase + TAU / 2.0).rem_euclid(TAU) - TAU / 2.0) / s.sigma_phase,
                        (s.delay - given[1]) / s.sigma_delay,
                        (s.rate - given[2]) / s.sigma_rate,
                    ];
                    worst = z.iter().fold(worst, |w, z| w.max(z.abs()));
                }
            }
            println!(
                "others {others}, station 3 at {short} in {kept} (late: {late}): {with} solved, {without} without it, worst {worst:.1} sigma"
            );
            assert!(with >= without && without == 2 * trials && worst < 5.0, "{with} {without} {worst}");
        }
    }

    /// Data in two bursts leave the turns between them uncounted: a rate that differs by a turn
    /// from burst to burst fits nearly as well. A station like that has no solution where the
    /// noise cannot tell the rates apart, and the right one where it can; it does not take the
    /// others with it, and where it is the reference nothing is solved against it.
    #[test]
    fn a_rate_that_is_not_unique_is_not_a_solution() {
        let truth = four();
        let bursts = |r: usize| !(4..26).contains(&r);
        let mut hubs = 0;
        let unsure = |solution: &Solution, k: usize| match solution.stations[k] {
            Outcome::Unsure(why) => Some(why),
            _ => None,
        };
        let within = |solution: &Solution, k: usize, limit: f64| {
            let (s, mean) = (solution.stations[k].solved().unwrap(), 129.0);
            let phase = truth[k][0] - TAU * NU * (solution.time - mean) * truth[k][2];
            let turned = (s.phase - phase + TAU / 2.0).rem_euclid(TAU) - TAU / 2.0;
            let z = [
                turned / s.sigma_phase,
                (s.delay - truth[k][1]) / s.sigma_delay,
                (s.rate - truth[k][2]) / s.sigma_rate,
            ];
            assert!(z.iter().all(|z| z.abs() < limit), "station {k}: {z:?} {s:?}");
        };
        // bursts of 8 s, 52 s apart: the next rate is 19 mHz away and fits 96 % as well. At a signal
        // to noise of 8.4 on each of its baselines the chi-square between the two rates is 17
        let (mut ambiguous, mut solved, mut weak) = (0, 0, 0);
        for seed in 0..40 {
            let mut faint = scan(&truth, 30, &|_, _| 1.0, 1.9, seed + 1);
            rows_of(&mut faint, 3, &bursts);
            let solution = solve(&faint, &SolveOptions::default()).unwrap();
            match solution.stations[3] {
                Outcome::Unsure(Why::Ambiguous) => ambiguous += 1,
                Outcome::Weak(_) => weak += 1,
                Outcome::Solved(_) => {
                    solved += 1;
                    within(&solution, 3, 5.0)
                }
                other => panic!("seed {seed}: {other:?}"),
            }
            (1..3).for_each(|k| within(&solution, k, 5.0));

            // ten times the signal: the noise would tell the rates apart if the model were all
            // there is; a second rate at 96 % is no solution at any noise
            let mut clear = scan(&truth, 30, &|_, _| 1.0, 0.19, seed + 1);
            rows_of(&mut clear, 3, &bursts);
            let solution = solve(&clear, &SolveOptions::default()).unwrap();
            assert_eq!(unsure(&solution, 3), Some(Why::Ambiguous), "seed {seed}: {solution:?}");
            (1..3).for_each(|k| within(&solution, k, 5.0));

            // the middle third missing: the next rate is at 64 %, and the station is solved
            let mut gap = scan(&truth, 30, &|_, _| 1.0, 1.9, seed + 1);
            rows_of(&mut gap, 3, &|r| !(10..20).contains(&r));
            let solution = solve(&gap, &SolveOptions::default()).unwrap();
            (1..4).for_each(|k| within(&solution, k, 5.0));

            // the station in bursts as the reference: nothing against it, and with another
            // reference it alone is left out
            let mut hub = scan(&truth, 30, &|_, _| 1.0, 1.9, seed + 1);
            rows_of(&mut hub, 0, &bursts);
            let solution = solve(&hub, &SolveOptions::default()).unwrap();
            if (1..4).any(|k| unsure(&solution, k) == Some(Why::Reference)) {
                assert!((1..4).all(|k| unsure(&solution, k) == Some(Why::Reference)), "seed {seed}: {solution:?}");
                let other = solve(&hub, &SolveOptions { reference: 1, ..Default::default() }).unwrap();
                assert_eq!(unsure(&other, 0), Some(Why::Ambiguous), "seed {seed}: {other:?}");
                assert!(other.stations[2].solved().is_some() && other.stations[3].solved().is_some());
                hubs += 1;
            }
        }
        assert!(ambiguous >= 35 && hubs >= 35, "{ambiguous} ambiguous, {solved} solved, {weak} weak; {hubs} hubs");
    }

    /// Data that were put together must not make a rate look unique that a piece of them shows
    /// is not. Station 3 has fringes in two bursts in one hand (or one band) and nothing in the
    /// others: summed, the noise of the empty pieces lowers what the sum keeps at the next rate
    /// by less than the test asks for, and the station was solved, at whichever of the rates the
    /// noise preferred. With the pieces given ([`Baseline::parts`]) the piece with the fringes is
    /// asked by itself, and the station has no solution. Of 60 realizations, with two hands: 16
    /// were refused and 17 solved at the other rate before, 60 are refused now (43 in the hand
    /// with the fringes by itself); with fringes all through that hand all 60 are solved.
    #[test]
    fn a_piece_that_is_noise_does_not_hide_a_rate_that_is_not_unique() {
        // (delays of whole turns over the 16 MHz of a piece: bands side by side are then one band)
        let truth: Vec<Truth> =
            vec![[0.0, 0.0, 0.0], [1.0, 62.5e-9, 2e-13], [-2.5, -125e-9, -1e-12], [0.4, 62.5e-9, 5e-13]];
        let burst = |row: usize| !(4..26).contains(&row);
        let of = |i: usize, j: usize| i == 3 || j == 3;
        // (pieces, each of 32 channels; side by side as bands, or over each other as hands)
        for (pieces, bands, sigma) in [(2usize, false, 0.48), (4, true, 0.48), (8, true, 0.3)] {
            let (mut alone, mut together, mut asked, mut wrong, mut kept, mut steady) = (0, 0, 0, 0, 0, 0);
            let seeds = 60;
            for seed in 0..2 * seeds {
                // (the second half: fringes all through, in the first hand or in every band: solved)
                let (seed, bursts) = (seed % seeds, seed < seeds);
                // every piece by itself: the first has the bursts, the others nothing of station 3
                let piece = |k: usize| {
                    let empty = k > 0 && (bursts || !bands);
                    let flux = move |i: usize, j: usize| if of(i, j) && empty { 0.0 } else { 1.0 };
                    let mut one = scan(&truth, 30, &flux, sigma, 1 + seed * 16 + k as u64);
                    for b in one.baselines.iter_mut().filter(|b| of(b.stations.0, b.stations.1) && k == 0 && bursts) {
                        // between the bursts the first piece has its noise alone
                        let quiet = scan(&truth, 30, &|_, _| 0.0, sigma, 7919 + seed * 16);
                        let from = quiet.baselines.iter().find(|q| q.stations == b.stations).unwrap();
                        (0..30)
                            .filter(|r| !burst(*r))
                            .for_each(|r| b.vis[r * 32..(r + 1) * 32].copy_from_slice(&from.vis[r * 32..(r + 1) * 32]));
                    }
                    one
                };
                let parts: Vec<Scan> = (0..pieces).map(piece).collect();
                let first = solve(&parts[0], &SolveOptions::default()).unwrap();
                // put together: bands side by side on one grid, or hands averaged
                let nf = if bands { 32 * pieces } else { 32 };
                let freq: Vec<f64> = (0..nf).map(|c| NU + 0.5e6 * (c as f64 - 15.5)).collect();
                let baselines = (0..parts[0].baselines.len()).map(|b| {
                    let from: Vec<&Baseline> = parts.iter().map(|p| &p.baselines[b]).collect();
                    let mut joint =
                        Baseline { stations: from[0].stations, time: from[0].time.clone(), ..Default::default() };
                    for row in 0..30 {
                        if bands {
                            for one in &from {
                                joint.vis.extend_from_slice(&one.vis[row * 32..(row + 1) * 32]);
                                joint.weight.extend_from_slice(&one.weight[row * 32..(row + 1) * 32]);
                            }
                        } else {
                            for chan in 0..32 {
                                let at = row * 32 + chan;
                                joint.vis.push(from.iter().map(|one| one.vis[at]).sum::<Complex64>() / pieces as f64);
                                joint.weight.push(from.iter().map(|one| one.weight[at]).sum());
                            }
                        }
                    }
                    joint.parts = from
                        .iter()
                        .enumerate()
                        .map(|(k, one)| Part {
                            first: if bands { 32 * k } else { 0 },
                            channels: 32,
                            vis: one.vis.clone(),
                            weight: one.weight.clone(),
                        })
                        .collect();
                    joint
                });
                let mut joint = Scan { stations: 4, freq, baselines: baselines.collect() };
                let with = solve(&joint, &SolveOptions::default()).unwrap();
                let off =
                    |s: &Solution| s.stations[3].solved().is_some_and(|x| ((x.rate - truth[3][2]) * NU).abs() > 0.01);
                if !bursts {
                    steady += usize::from(with.stations[3].solved().is_some() && !off(&with));
                    continue;
                }
                joint.baselines.iter_mut().for_each(|b| b.parts.clear());
                let without = solve(&joint, &SolveOptions::default()).unwrap();
                let refused = |s: &Solution| s.stations[3].solved().is_none();
                (alone, together, asked) = (
                    alone + usize::from(refused(&first)),
                    together + usize::from(refused(&without)),
                    asked + usize::from(refused(&with)),
                );
                // what the piece with the fringes refuses, the whole refuses
                assert!(
                    !refused(&first) || refused(&with),
                    "{pieces} pieces, seed {seed}: {:?} {:?}",
                    first.stations[3],
                    with.stations[3]
                );
                (wrong, kept) = (wrong + usize::from(off(&without)), kept + usize::from(off(&with)));
                // and the others are solved all the same
                assert!((1..3).all(|k| with.stations[k].solved().is_some()), "{with:?}");
            }
            let kind = if bands { "bands" } else { "hands" };
            println!(
                "{pieces} {kind}: station 3 refused in {alone} of {seeds} in its piece alone, {together} summed, \
                 {asked} with the pieces asked; at another rate: {wrong} summed, {kept} with the pieces asked; with fringes all through, solved in {steady}"
            );
            assert!(
                asked == seeds as usize && wrong > 0 && kept == 0 && steady == seeds as usize,
                "{alone} {together} {asked} {wrong} {kept} {steady}"
            );
        }
    }

    /// A baseline whose phases do not close with the others (interference, an error of the
    /// baseline and of no station) is a detection that the fit of all cannot keep: it is left
    /// out, and its stations are solved from the baselines that agree.
    #[test]
    fn a_baseline_that_does_not_close_is_left_out() {
        let truth = four();
        let mut odd = scan(&truth, 30, &|_, _| 1.0, 1.0, 11);
        let at = odd.baselines.iter().position(|b| b.stations == (1, 2)).unwrap();
        // 150 ns more on the baseline of stations 1 and 2 alone: 2.4 turns over the band
        let freq = odd.freq.clone();
        for (k, v) in odd.baselines[at].vis.iter_mut().enumerate() {
            *v *= Complex64::from_polar(1.0, -TAU * (freq[k % 32] - NU) * 150e-9);
        }
        let solution = solve(&odd, &SolveOptions::default()).unwrap();
        assert_eq!(solution.dropped, [(1, 2)]);
        for (k, given) in truth.iter().enumerate().skip(1) {
            let s = solution.stations[k].solved().unwrap();
            assert!((s.delay - given[1]).abs() < 4.0 * s.sigma_delay && s.sigma_delay < 1e-9, "{k}: {s:?}");
        }
        // a station that all of its baselines are against is the one at fault
        let mut off = scan(&truth, 30, &|_, _| 1.0, 1.0, 11);
        for b in off.baselines.iter_mut().filter(|b| b.stations.1 == 3 && b.stations.0 != 0) {
            for (k, v) in b.vis.iter_mut().enumerate() {
                *v *= Complex64::from_polar(1.0, -TAU * (freq[k % 32] - NU) * 150e-9);
            }
        }
        let solution = solve(&off, &SolveOptions::default()).unwrap();
        assert_eq!(solution.stations[3], Outcome::Unsure(Why::Contradicted), "{solution:?}");
        assert!(solution.dropped.is_empty() && solution.stations[1].solved().is_some());
    }

    /// The stations of [`four`] in 64 channels of 0.5 MHz about 8.4 GHz of which only those that
    /// `keep` wants hold data: bands on one grid. A point source at a signal to noise of `snr`
    /// on every baseline over the scan of 30 integrations.
    fn banded(keep: &dyn Fn(usize) -> bool, snr: f64, seed: u64) -> Scan {
        let truth = four();
        let freq: Vec<f64> = (0..64).map(|c| NU + 0.5e6 * (c as f64 - 31.5)).collect();
        let time: Vec<f64> = (0..30).map(|r| 100.0 + 2.0 * r as f64).collect();
        let at = (129.0, NU);
        let sigma = ((30 * (0..64).filter(|c| keep(*c)).count()) as f64).sqrt() / snr;
        let mut noise = Noise(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1);
        let mut baselines = Vec::new();
        for i in 0..truth.len() {
            for j in i + 1..truth.len() {
                let d: [f64; P] = std::array::from_fn(|k| truth[j][k] - truth[i][k]);
                let (mut vis, mut weight) = (Vec::new(), Vec::new());
                for t in &time {
                    for (chan, nu) in freq.iter().enumerate() {
                        let g = partials(*nu, *t, at);
                        let phase = d[0] * g[0] + d[1] * g[1] + d[2] * g[2];
                        let value = Complex64::from_polar(1.0, phase) + noise.normal() * sigma;
                        vis.push(if keep(chan) { value } else { Complex64::new(0.0, 0.0) });
                        weight.push(if keep(chan) { 1.0 } else { 0.0 });
                    }
                }
                baselines.push(Baseline { stations: (i, j), time: time.clone(), vis, weight, parts: Vec::new() });
            }
        }
        Scan { stations: truth.len(), freq, baselines }
    }

    /// Bands that are fitted together agree again at every delay one over their spacing away.
    /// Two bands of 4 MHz that are 28 MHz apart lose 3 % at the next such delay, 36 ns off: the
    /// fit takes the highest, and where the noise does not tell them apart no station is
    /// solved. No solution is ever a delay of the wrong one, at any signal to noise.
    #[test]
    fn a_delay_that_the_bands_do_not_tell_apart_is_not_a_solution() {
        let truth = four();
        let two = |c: usize| !(8..56).contains(&c);
        // (channels, signal to noise, solved at least, refused at least) of 3 x 60 stations
        type Case<'a> = (&'a dyn Fn(usize) -> bool, f64, usize, usize);
        let cases: [Case; 5] = [
            (&two, 10.0, 0, 180),
            (&two, 30.0, 180, 0),
            (&two, 100.0, 180, 0),
            // three bands of four: the gap leaves no second delay that fits
            (&|c| !(32..48).contains(&c), 10.0, 180, 0),
            (&|c| [0, 1, 4, 7].contains(&(c / 8)), 10.0, 180, 0),
        ];
        for (k, (keep, snr, solved_min, refused_min)) in cases.into_iter().enumerate() {
            let (mut solved, mut refused, mut worst) = (0, 0, 0.0f64);
            for seed in 0..60 {
                let solution = solve(&banded(keep, snr, 4000 + seed), &SolveOptions::default()).unwrap();
                for (station, given) in solution.stations.iter().zip(&truth).skip(1) {
                    match station {
                        Outcome::Solved(s) => {
                            solved += 1;
                            worst = worst.max(((s.delay - given[1]) / s.sigma_delay).abs());
                            worst = worst.max(((s.rate - given[2]) / s.sigma_rate).abs());
                        }
                        Outcome::Unsure(Why::Delay | Why::Reference) => refused += 1,
                        other => panic!("case {k}, seed {seed}: {other:?}"),
                    }
                }
            }
            assert!(
                solved >= solved_min && refused >= refused_min && worst < 5.0,
                "case {k}: {solved} {refused} {worst}"
            );
        }
        // one band, a channel flagged in the middle: nothing changes
        let solution = solve(&banded(&|c| c != 20, 10.0, 1), &SolveOptions::default()).unwrap();
        assert!(solution.stations.iter().all(|s| s.solved().is_some()));
    }
    /// Sets of visibilities that share a delay and a rate and have phases of their own (the
    /// products of a baseline, in several bands), each too weak to be found: the search over
    /// their sum finds the fringe, and with it taken out each set has its phase, with an error
    /// that is the scatter of 300 realizations. Noise alone is not found.
    #[test]
    fn a_fringe_that_no_set_shows_is_found_in_their_sum() {
        let truth = [[0.0, 0.0, 0.0], [0.4, 12e-9, 0.3e-12]];
        let phases = [0.0, 1.1, -2.0, 2.6, 0.5, -0.9, 1.9, -2.7];
        let (mut found, mut alone, mut noise_found) = (0, 0, 0);
        let (mut z, mut n) = (0.0, 0.0f64);
        for seed in 0..300u64 {
            // 0.035 of the noise per visibility: 3.4 sigma over the 30 x 32 of one set
            let sets: Vec<Scan> = phases
                .iter()
                .enumerate()
                .map(|(k, phase)| {
                    let mut one = scan(&truth, 30, &|_, _| 0.11, 1.0, 1 + seed * 16 + k as u64);
                    one.baselines[0].vis.iter_mut().for_each(|v| *v *= Complex64::from_polar(1.0, *phase));
                    one
                })
                .collect();
            alone += usize::from(peak(&sets[0].baselines[0], &sets[0].freq, 6.0).unwrap().is_some_and(|p| p.detected));
            let together: Vec<(&Baseline, &[f64])> =
                sets.iter().map(|s| (&s.baselines[0], s.freq.as_slice())).collect();
            let at = search_together(&together).unwrap().unwrap();
            if at.detected {
                found += 1;
                assert!((at.delay - 12e-9).abs() < 30e-9 && (at.rate - 0.3e-12).abs() < 0.5e-12, "{at:?}");
                for (set, phase) in sets.iter().zip(&phases) {
                    let (value, sigma) = stopped(&set.baselines[0], &set.freq, &at, 0, 32).unwrap();
                    // against the first station's phase of 0.4 and this set's own
                    let off = (value * Complex64::from_polar(1.0, -0.4 - phase)).im;
                    (z, n) = (z + (off / sigma).powi(2), n + 1.0);
                    assert!((sigma - 1.0 / (960f64).sqrt()).abs() < 0.2 / (960f64).sqrt());
                }
            }
            let empty: Vec<Scan> = (0..8).map(|k| scan(&truth, 30, &|_, _| 0.0, 1.0, 9000 + seed * 16 + k)).collect();
            let together: Vec<(&Baseline, &[f64])> =
                empty.iter().map(|s| (&s.baselines[0], s.freq.as_slice())).collect();
            noise_found += usize::from(search_together(&together).unwrap().unwrap().detected);
        }
        let z = (z / n).sqrt();
        println!(
            "found together in {found} of 300, one set alone in {alone}; noise in {noise_found}; the part across the phase is {z:.2} of its error"
        );
        assert!(
            found >= 290 && alone <= 30 && noise_found <= 3 && (0.85..1.3).contains(&z),
            "{found} {alone} {noise_found} {z}"
        );
    }
}
