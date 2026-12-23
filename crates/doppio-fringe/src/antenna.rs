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
//! tree grown from the reference station, the strongest first: it gives every station it reaches a
//! start. 3. Those are refined by least squares on the visibilities of all baselines between the
//! stations reached, weak ones included: each baseline has an amplitude of its own (the source is
//! not assumed to be a point of known flux, only to have no phase), and the station parameters
//! minimize `sum w |V - A exp(i (Phi_2 - Phi_1))|^2` by Gauss-Newton steps.
//!
//! Errors are those of that least squares, with the variance of a visibility of unit weight taken
//! from the residuals: the weights need to be right relative to each other only. A station that no
//! detected baseline ties to the reference has no solution ([`Outcome::Weak`]); nothing is guessed
//! for it.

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
}

/// One scan on one source in one band.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Scan {
    /// How many stations the array has.
    pub stations: usize,
    /// Channel frequencies [Hz], ascending and evenly spaced.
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
}

impl Default for SolveOptions {
    fn default() -> SolveOptions {
        SolveOptions { reference: 0, limit: DETECTION_LIMIT, max_iterations: 50 }
    }
}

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
    /// The station has data, and no detected baseline ties it to the reference: the highest
    /// detection among its baselines.
    Weak(f64),
    /// No data of the station in the scan.
    Absent,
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
}

/// Parameters of a station: phase, delay, rate.
const P: usize = 3;

/// The sums of one baseline that the weights alone decide.
struct Moments {
    /// `sum w`, `sum w |V|^2`.
    weight: f64,
    power: f64,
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

/// The inverse of a symmetric positive definite matrix (row-major `n x n`); `None` if it is not.
/// The matrix is brought to a unit diagonal first: whether it can be inverted does not depend
/// on the units of the visibilities or of their weights.
fn invert(mut a: Vec<f64>, n: usize) -> Option<Vec<f64>> {
    let diagonal: Vec<f64> = (0..n).map(|i| a[i * n + i].sqrt()).collect();
    if diagonal.iter().any(|d| !(d.is_finite() && *d > 0.0)) {
        return None;
    }
    (0..n).for_each(|i| (0..n).for_each(|j| a[i * n + j] /= diagonal[i] * diagonal[j]));
    let mut inv = invert_scaled(a, n)?;
    (0..n).for_each(|i| (0..n).for_each(|j| inv[i * n + j] /= diagonal[i] * diagonal[j]));
    Some(inv)
}

fn invert_scaled(mut a: Vec<f64>, n: usize) -> Option<Vec<f64>> {
    let mut inv = vec![0.0; n * n];
    (0..n).for_each(|i| inv[i * n + i] = 1.0);
    for col in 0..n {
        let pivot = (col..n).max_by(|i, j| a[i * n + col].abs().total_cmp(&a[j * n + col].abs()))?;
        if a[pivot * n + col].abs() < 1e-12 {
            return None;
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
    Some(inv)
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
        let sizes = b.vis.len() == b.time.len() * nf && b.weight.len() == b.vis.len();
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

    // 1. the search of every baseline, as the difference of its stations (second minus first)
    let mut found: Vec<Option<(f64, [f64; P])>> = Vec::with_capacity(scan.baselines.len());
    let mut best = vec![0.0f64; ns];
    // a baseline whose data are all flagged is no baseline
    let live = |b: &Baseline| b.weight.iter().any(|w| *w > 0.0);
    for b in &scan.baselines {
        let peak = if live(b) { search(b, &scan.freq, opt.limit)? } else { None };
        if let Some(peak) = &peak {
            best[b.stations.0] = best[b.stations.0].max(peak.detection);
            best[b.stations.1] = best[b.stations.1].max(peak.detection);
        }
        found.push(peak.filter(|p| p.detection >= p.limit).map(|p| {
            let mut d = [0.0, if delay_fitted { -p.delay } else { 0.0 }, -p.rate / at.1];
            d[0] = coherent(b, &scan.freq, at, &d).0.arg();
            (p.detection, d)
        }));
    }
    // 2. a tree from the reference along the strongest detections
    let mut start: Vec<Option<(f64, [f64; P])>> = vec![None; ns];
    start[opt.reference] = Some((f64::INFINITY, [0.0; P]));
    loop {
        let reach = |k: usize| {
            let (i, j) = scan.baselines[k].stations;
            found[k].filter(|_| start[i].is_some() != start[j].is_some())
        };
        let Some(k) = (0..found.len()).filter(|k| reach(*k).is_some()).max_by(|a, b| {
            let detection = |k: &usize| found[*k].map_or(0.0, |f| f.0);
            detection(a).total_cmp(&detection(b))
        }) else {
            break;
        };
        let ((i, j), (detection, d)) = (scan.baselines[k].stations, found[k].unwrap());
        let (from, to, sign) = if start[i].is_some() { (i, j, 1.0) } else { (j, i, -1.0) };
        let (weakest, p) = start[from].unwrap();
        start[to] = Some((weakest.min(detection), std::array::from_fn(|n| p[n] + sign * d[n])));
    }

    // 3. least squares on the visibilities of all baselines between the stations reached
    let tied: Vec<usize> = (0..ns).filter(|s| *s != opt.reference && start[*s].is_some()).collect();
    let slot = |s: usize| tied.iter().position(|t| *t == s);
    let active: Vec<usize> = if delay_fitted { vec![0, 1, 2] } else { vec![0, 2] };
    let used: Vec<&Baseline> = scan
        .baselines
        .iter()
        .filter(|b| live(b) && start[b.stations.0].is_some() && start[b.stations.1].is_some())
        .collect();
    let moments: Vec<Moments> = used
        .iter()
        .map(|b| {
            let mut m = Moments { weight: 0.0, power: 0.0, gg: [[0.0; P]; P] };
            for (row, time) in b.time.iter().enumerate() {
                for (chan, nu) in scan.freq.iter().enumerate() {
                    let w = b.weight[row * nf + chan];
                    if w > 0.0 {
                        let g = partials(*nu, *time, at);
                        m.weight += w;
                        m.power += w * b.vis[row * nf + chan].norm_sqr();
                        (0..P).for_each(|a| (0..P).for_each(|c| m.gg[a][c] += w * g[a] * g[c]));
                    }
                }
            }
            m
        })
        .collect();
    // parameters are solved in units that make the partials of order one
    let span =
        |values: &mut dyn Iterator<Item = f64>| values.fold(0.0f64, |m, x| m.max(x.abs())).max(f64::MIN_POSITIVE);
    let times = used.iter().flat_map(|b| b.time.iter().map(|t| t - at.0));
    let unit =
        [1.0, 1.0 / (TAU * span(&mut scan.freq.iter().map(|nu| nu - at.1))), 1.0 / (TAU * at.1 * span(&mut { times }))];
    let mut p: Vec<[f64; P]> = start.iter().map(|s| s.map_or([0.0; P], |s| s.1)).collect();
    let n = tied.len() * active.len();
    // the merit, and the normal equations of a step
    let state = |p: &[[f64; P]]| {
        let (mut merit, mut normal, mut rhs) = (0.0, vec![0.0; n * n], vec![0.0; n]);
        for (b, m) in used.iter().zip(&moments) {
            let (i, j) = b.stations;
            let d: [f64; P] = std::array::from_fn(|k| p[j][k] - p[i][k]);
            let (sum, y) = coherent(b, &scan.freq, at, &d);
            let amplitude = sum.re.max(0.0) / m.weight;
            merit += amplitude * sum.re.max(0.0);
            for (a, &pa) in active.iter().enumerate() {
                for (station, sign) in [(j, 1.0), (i, -1.0)] {
                    let Some(row) = slot(station).map(|s| s * active.len() + a) else { continue };
                    rhs[row] += sign * amplitude * y[pa] * unit[pa];
                    for (c, &pc) in active.iter().enumerate() {
                        for (other, other_sign) in [(j, 1.0), (i, -1.0)] {
                            if let Some(col) = slot(other).map(|s| s * active.len() + c) {
                                normal[row * n + col] +=
                                    sign * other_sign * amplitude * amplitude * m.gg[pa][pc] * unit[pa] * unit[pc];
                            }
                        }
                    }
                }
            }
        }
        (merit, normal, rhs)
    };
    let (mut merit, mut normal, mut rhs) = state(&p);
    let mut iterations = 0;
    let singular = || Error::Convergence("fringe fit: the baselines of the scan do not determine its stations".into());
    // the variance of a visibility of unit weight is what the fit leaves
    let samples: usize = used.iter().map(|b| b.weight.iter().filter(|w| **w > 0.0).count()).sum();
    let power: f64 = moments.iter().map(|m| m.power).sum();
    let freedom = (2 * samples).saturating_sub(n + used.len()).max(1) as f64;
    let covariance = loop {
        let inverse = if n == 0 { Vec::new() } else { invert(normal.clone(), n).ok_or_else(singular)? };
        let step: Vec<f64> = (0..n).map(|r| (0..n).map(|c| inverse[r * n + c] * rhs[c]).sum()).collect();
        // a step of a thousandth of the errors, or of nothing, ends the fit: noisy data do not
        // come to rest more finely than that
        let variance = ((power - merit) / freedom).max(0.0);
        let small = |(k, s): (usize, &f64)| s.abs() < 1e-10 || s * s < 1e-6 * variance * inverse[k * (n + 1)];
        if step.iter().enumerate().all(small) {
            break inverse;
        }
        if iterations == opt.max_iterations {
            return Err(Error::Convergence(format!("fringe fit: no minimum in {iterations} iterations")));
        }
        iterations += 1;
        // a step that lowers the merit is halved until it does not
        let mut scale = 1.0;
        let raised = loop {
            let mut q = p.clone();
            for (s, station) in tied.iter().enumerate() {
                for (a, &pa) in active.iter().enumerate() {
                    q[*station][pa] += scale * step[s * active.len() + a] * unit[pa];
                }
            }
            let next = state(&q);
            if next.0 >= merit {
                (p, merit, normal, rhs) = (q, next.0, next.1, next.2);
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
    let variance = ((power - merit) / freedom).max(0.0);

    let stations = (0..ns).map(|s| match (start[s], slot(s)) {
        (Some((detection, _)), None) => Outcome::Solved(Station { detection, ..Default::default() }),
        (Some((detection, _)), Some(k)) => {
            let sigma = |pa: usize| match active.iter().position(|a| *a == pa) {
                Some(a) => (variance * covariance[(k * active.len() + a) * (n + 1)]).sqrt() * unit[pa],
                None => 0.0,
            };
            Outcome::Solved(Station {
                phase: (p[s][0] + TAU / 2.0).rem_euclid(TAU) - TAU / 2.0,
                delay: p[s][1],
                rate: p[s][2],
                sigma_phase: sigma(0),
                sigma_delay: sigma(1),
                sigma_rate: sigma(2),
                detection,
            })
        }
        (None, _) if seen[s] => Outcome::Weak(best[s]),
        (None, _) => Outcome::Absent,
    });
    Ok(Solution { time: at.0, freq: at.1, stations: stations.collect(), delay_fitted, iterations })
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
                baselines.push(Baseline { stations: (i, j), time: time.clone(), vis, weight });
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
    /// are solved as before. A scan without the reference station is an error.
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
}
