//! Fringe fitting of one scan on one baseline: group delay, phase and SNR per averaging interval.
//!
//! The algorithm is frifit's (`Fringe` and `FringeFit.fringing` of `frilib.py`, 2015-08-14):
//!
//! 1. Keep the spectra with weight `>= w_cut`; zero `edge_channels` at both ends of each.
//! 2. Average `n_av` consecutive spectra (a remainder is dropped) and take their time mean.
//! 3. Lag transform: multiply channel `k` by `(-1)^k`, pad with zeros to `2^padd` times the channel
//!    count, FFT. The fringe is the amplitude peak; zero residual delay is the central lag.
//! 4. First delay: the peak, refined by a parabola through it and its neighbors (or a quadratic fit
//!    to 9 points, `Peak::Poly`), in lags, then in seconds with the lag spacing `1 / (2^padd B)`.
//! 5. Rotate every spectrum by its first delay; the phase at the central lag, unwrapped within the
//!    scan, is the fringe phase.
//! 6. Second delay on the rotated spectra; the delay of the interval is the sum of the two.
//!
//! The rotation of step 5 is about channel 0, so the phase is that of channel 0 (the band edge the
//! spectra start at): the band-center phase carried there with the first delay, whose error enters at
//! `pi (nf - 1) / (2^padd nf)` = 1.57 rad per lag. On GR035 (T6-Zc, J1232-0224, 95 fringes) the scatter
//! of the phase about a line through each scan is 0.083 rad, correlated -0.78 with the first delay;
//! referred to the band center it would be 0.052 rad. For Mars Express it makes no difference (0.16 rad
//! either way).
//!
//! SNR: the peak height above, and in units of the scatter of, the lag amplitudes within `Nf/4` lags
//! of the peak with the `Nf/12` lags nearest to it left out, after a 6th-order Chebyshev fit to them.
//! The noise window wraps around the FFT boundary to retain both sides of an edge peak.
//!
//! Fringe rate. frifit averaged `n_av` spectra as they came, so a fringe that turns within the
//! averaging time is averaged away: after 26 s a rate of 0.04 Hz leaves nothing. [`RateSearch`]
//! finds the rate of the scan first: lag transform of every spectrum, Fourier transform of every lag
//! along time, the highest of all cells. The spectra are then turned back by that rate about the
//! mean epoch of the scan and fitted as above; [`ScanFit::rate`] is what was removed, and the
//! phases are those left. The search covers +-1 / (2 x the spacing of the spectra).
//!
//! That SNR is frifit's and says how sharp a fringe is. It is no detection test: the peak is the
//! highest of all lags and the scatter comes from the few around it, so noise alone has a median
//! near 4 and exceeds 7 once in twelve fringes and 12 now and then. [`ScanFit::detection`] is the
//! test: the height of the peak above the median lag amplitude, in robust standard deviations of
//! all lag amplitudes away from the peak. Noise alone gives about 3.5 and stays below 7.

use crate::num::{self, chebval};
use doppio_core::{Error, Result};
use rustfft::FftPlanner;
use rustfft::num_complex::Complex64;

/// Complex cross-spectra of one baseline and polarization: `time.len()` rows of `nf` channels.
#[derive(Clone, Debug)]
pub struct Spectra {
    /// Middle of each integration, UTC MJD.
    pub time_mjd: Vec<f64>,
    /// Correlator weight of each integration (fraction of valid data).
    pub weight: Vec<f32>,
    /// Channels per spectrum.
    pub nf: usize,
    /// Row-major `time.len() x nf`, lowest frequency first.
    pub data: Vec<[f32; 2]>,
}

impl Spectra {
    /// Rows at `idx`.
    pub fn select(&self, idx: &[usize]) -> Spectra {
        Spectra {
            time_mjd: idx.iter().map(|&i| self.time_mjd[i]).collect(),
            weight: idx.iter().map(|&i| self.weight[i]).collect(),
            nf: self.nf,
            data: idx.iter().flat_map(|&i| self.data[i * self.nf..(i + 1) * self.nf].iter().copied()).collect(),
        }
    }
}

/// How the lag of the fringe peak is refined.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Peak {
    /// Parabola through the peak and its two neighbors (frifit's `continuum`).
    Parabola,
    /// Quadratic least-squares fit to the 9 lags around the peak (frifit's `line`), for a spectrum
    /// that is a line (a spacecraft tone), whose lag peak is wide. On a flat spectrum, whose lag peak
    /// is narrower than the 9 points, it is off by up to 0.10 lag (3.1 ns at 16 MHz, noise-free,
    /// delays within a lag of zero). Not run through frifit: the oracle used `continuum`.
    Poly9,
}

/// Whether [`fit_scan`] looks for the fringe rate of the scan before it averages.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RateSearch {
    /// Average the spectra as they are (frifit).
    Never,
    /// Search when an interval of the scan is below [`FitOptions::rate_limit`] (or the scan cannot
    /// be fitted), and keep the rate if the search peak is significant and more intervals are
    /// detected with it. A scan whose fringes are all detected is left as it is.
    Auto,
    /// Search every scan and remove the rate found, significant or not.
    Always,
}

/// Parameters of [`fit_scan`]. `Default` is what frifit ran with for GR035 (`frifipy.py`).
#[derive(Clone, Debug)]
pub struct FitOptions {
    /// Bandwidth of the sub-band [Hz].
    pub bandwidth: f64,
    /// Spectra averaged into one fringe [count].
    pub n_av: usize,
    /// Zero padding: the lag spectrum has `2^padd` times as many points as there are channels.
    pub padd: u32,
    /// Spectra with a weight below this are dropped.
    pub w_cut: f32,
    /// Channels zeroed at each band edge.
    pub edge_channels: usize,
    pub peak: Peak,
    /// frifit, in `numpy`: a fringe peak in the very first lag reads its left neighbor from the last
    /// lag (index -1). Off: such a fringe is an error.
    pub legacy_peak_wrap: bool,
    pub rate_search: RateSearch,
    /// The [`ScanFit::detection`] that counts as detected for [`RateSearch::Auto`]. 0: never search.
    pub rate_limit: f64,
}

impl Default for FitOptions {
    fn default() -> Self {
        FitOptions {
            bandwidth: 16e6,
            n_av: 20,
            padd: 1,
            w_cut: 0.1,
            edge_channels: 25,
            peak: Peak::Parabola,
            legacy_peak_wrap: false,
            rate_search: RateSearch::Never,
            rate_limit: DETECTION_LIMIT,
        }
    }
}

/// Fringe solution of one scan, one entry per averaging interval.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ScanFit {
    /// Middle of the averaging interval, UTC MJD.
    pub time_mjd: Vec<f64>,
    /// Residual group delay [s]: first plus second delay.
    pub delay: Vec<f64>,
    /// Fringe phase [rad] at channel 0 (see the module documentation), unwrapped within the scan.
    pub phase: Vec<f64>,
    /// SNR of the second (final) fringe.
    pub snr: Vec<f64>,
    /// Height of the final fringe peak above the median lag amplitude, in robust standard deviations
    /// (1.4826 MAD) of the lag amplitudes more than two lags from the peak. See the module
    /// documentation; [`DETECTION_LIMIT`] is the default limit.
    pub detection: Vec<f64>,
    /// First delay [lag] and its SNR.
    pub delay1_lag: Vec<f64>,
    pub snr1: Vec<f64>,
    /// Second delay [lag].
    pub delay2_lag: Vec<f64>,
    /// Spacing of the averaged spectra [s], rounded to 1 ms.
    pub interval: f64,
    /// Fringe rate removed from the spectra before averaging [Hz], about the mean epoch of the
    /// spectra used; 0 when none was (see [`RateSearch`]). The phases are those left after it.
    pub rate: f64,
    /// Height of the rate-search peak above its background, in robust standard deviations of all
    /// cells; 0 when no rate was removed.
    pub rate_detection: f64,
}

/// Peak of `s`: (index, refined position, value).
fn find_peak(s: &[f64], peak: Peak, legacy_wrap: bool) -> Result<(usize, f64, f64)> {
    let n = s.len();
    let (j, &mx) =
        s.iter().enumerate().fold((0, &f64::NEG_INFINITY), |best, (i, v)| if *v > *best.1 { (i, v) } else { best });
    if !(mx.is_finite() && mx > 0.0) {
        return Err(Error::out_of_range("fringe peak", "the lag spectrum is zero or not finite"));
    }
    let at = |i: isize| -> Result<f64> {
        if i >= 0 && (i as usize) < n {
            Ok(s[i as usize])
        } else if i == -1 && legacy_wrap {
            Ok(s[n - 1])
        } else {
            Err(Error::out_of_range("fringe peak", format!("lag {j} of {n} is at the edge of the lag window")))
        }
    };
    let ji = j as isize;
    let pos = match peak {
        Peak::Parabola => {
            let (l, r) = (at(ji - 1)?, at(ji + 1)?);
            let c = l + r - 2.0 * mx;
            j as f64 + (l - r) / (2.0 * c)
        }
        Peak::Poly9 => {
            // FindMaxPoly(nPoints=9, polyOrder=2): normalized values, x = -4..4, vertex of the parabola
            if j < 4 || j + 4 >= n {
                return Err(Error::out_of_range("fringe peak", format!("lag {j} of {n}: fewer than 4 lags on a side")));
            }
            let x: Vec<f64> = (-4..=4).map(f64::from).collect();
            let ymax = s[j - 4..=j + 4].iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let y: Vec<f64> = s[j - 4..=j + 4].iter().map(|v| v / ymax).collect();
            let p = num::polyfit(&x, &y, 2)?;
            j as f64 - p[1] / (2.0 * p[0])
        }
    };
    Ok((j, pos, mx))
}

/// Below this [`ScanFit::detection`] a lag peak is taken for noise. With 512 lags noise alone
/// reaches 7 in fewer than one fringe in ten thousand.
pub const DETECTION_LIMIT: f64 = 7.0;

/// Peak `s[lmax]` above the median of the lags more than `guard` from it (the lag axis is periodic),
/// in units of 1.4826 times their median absolute deviation. A background without scatter (a
/// noise-free line) gives 0 for a peak that does not stand out and `f64::MAX` for one that does.
fn detection(s: &[f64], lmax: usize, guard: usize) -> f64 {
    let n = s.len();
    let far: Vec<f64> = (0..n).filter(|&i| i.abs_diff(lmax).min(n - i.abs_diff(lmax)) > guard).map(|i| s[i]).collect();
    if far.len() < 8 {
        return 0.0;
    }
    let med = num::median(&far);
    let mad = num::median(&far.iter().map(|v| (v - med).abs()).collect::<Vec<_>>());
    let height = s[lmax] - med;
    if height <= 0.0 { 0.0 } else { (height / (1.4826 * mad)).min(f64::MAX) }
}

/// `Fringe.GetSNR(data, lmax, spread, void)`.
fn snr(s: &[f64], lmax: usize, spread: usize, void: usize) -> Result<f64> {
    // With seven or fewer background lags the degree-six polynomial can
    // interpolate the noise. Its residual scatter would measure roundoff.
    const DEGREE: usize = 6;
    let background = 2 * (spread - void);
    if background <= DEGREE + 1 {
        return Err(Error::Missing(format!(
            "at least {} background lags for fringe SNR, got {background}",
            DEGREE + 2
        )));
    }
    // The FFT lag axis is periodic. Clipping a window at either edge can
    // leave all the noise on one side and extrapolate a spurious peak.
    let first = lmax + s.len() - spread;
    let y: Vec<_> = (0..=2 * spread).map(|i| s[(first + i) % s.len()]).collect();
    let w: Vec<_> = (0..y.len()).map(|i| if i.abs_diff(spread) > void { 1.0 } else { 0.0 }).collect();
    let wsum = background as f64;
    // numpy Chebyshev.fit maps the window onto [-1, 1].
    let xm: Vec<_> = (0..y.len()).map(|i| i as f64 / spread as f64 - 1.0).collect();
    let c = num::chebfit(&xm, &y, DEGREE, Some(&w))?;
    let dx: Vec<_> = y.iter().zip(&xm).map(|(v, x)| v - chebval(*x, &c)).collect();
    let avg = dx.iter().zip(&w).map(|(d, w)| d * w).sum::<f64>() / wsum;
    let var = dx.iter().zip(&w).map(|(d, w)| (d - avg) * (d - avg) * w).sum::<f64>() / wsum;
    let pa = dx.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !var.is_finite() || var <= 0. {
        return Err(Error::Missing("positive background variance for fringe SNR".into()));
    }
    Ok(pa / var.sqrt())
}

struct Lags {
    nf: usize,
    nl: usize,
    fft: std::sync::Arc<dyn rustfft::Fft<f64>>,
}

impl Lags {
    fn new(nf: usize, padd: u32) -> Lags {
        let nl = nf << padd;
        Lags { nf, nl, fft: FftPlanner::new().plan_fft_forward(nl) }
    }
    /// `Fringe.Sp2Lag`: amplitudes |FFT((-1)^k s_k, zero-padded)|, and the complex value at the center lag.
    fn transform(&self, spec: &[Complex64]) -> (Vec<f64>, Complex64) {
        let mut buf = vec![Complex64::new(0.0, 0.0); self.nl];
        for (k, (b, s)) in buf.iter_mut().zip(spec).enumerate() {
            *b = if k % 2 == 0 { *s } else { -*s };
        }
        self.fft.process(&mut buf);
        (buf.iter().map(|c| c.norm()).collect(), buf[self.nl / 2])
    }
    /// `Fringe.rotateSpec`: multiply channel `k` by `exp(-2 pi i delay k / NL)`.
    fn rotate(&self, spec: &mut [Complex64], delay_lag: f64) {
        for (k, s) in spec.iter_mut().enumerate().take(self.nf) {
            let arg = -2.0 * std::f64::consts::PI * delay_lag * k as f64 / self.nl as f64;
            *s *= Complex64::new(arg.cos(), arg.sin());
        }
    }
}

/// Fit the fringes of one scan (frifit `FringeFit.fringing`), after a fringe-rate search where
/// [`FitOptions::rate_search`] asks for one.
pub fn fit_scan(spec: &Spectra, opt: &FitOptions) -> Result<ScanFit> {
    let plain = fit_at_rate(spec, opt, 0.0);
    let detected = |f: &ScanFit| f.detection.iter().filter(|d| **d >= opt.rate_limit).count();
    let search = match opt.rate_search {
        RateSearch::Never => false,
        RateSearch::Always => true,
        RateSearch::Auto => {
            opt.rate_limit > 0.0
                && match &plain {
                    Ok(f) => detected(f) < f.detection.len(),
                    // nothing to average, or arrays that disagree: a rate cannot help
                    Err(Error::Missing(_)) => false,
                    Err(_) => {
                        spec.weight.len() == spec.time_mjd.len() && spec.data.len() == spec.nf * spec.time_mjd.len()
                    }
                }
        }
    };
    if !search {
        return plain;
    }
    let Some(found) = search_rate(spec, opt)? else { return plain };
    if opt.rate_search == RateSearch::Auto && found.detection < found.limit {
        return plain;
    }
    let stopped = fit_at_rate(spec, opt, found.rate).map(|mut f| {
        (f.rate, f.rate_detection) = (found.rate, found.detection);
        f
    });
    match (opt.rate_search, plain, stopped) {
        (RateSearch::Always, _, stopped) => stopped,
        (_, Ok(plain), Ok(stopped)) => Ok(if detected(&stopped) > detected(&plain) { stopped } else { plain }),
        (_, Err(_), Ok(stopped)) if detected(&stopped) > 0 => Ok(stopped),
        (_, plain, _) => plain,
    }
}

/// The highest cell of a search over delay and fringe rate ([`search_delay_rate`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RateFound {
    /// Fringe rate of the highest cell [Hz]: the phase advances by `2 pi rate` a second.
    pub rate: f64,
    /// Delay of the highest cell [s], to the lag: the phase advances by `2 pi delay` per Hz.
    pub delay: f64,
    /// Its height above the median cell, in robust standard deviations of the cells.
    pub detection: f64,
    /// The height noise alone reaches as rarely as one lag spectrum reaches [`FitOptions::rate_limit`].
    pub limit: f64,
}

/// Fringe rate of a scan: the highest cell of the lag transform of every usable spectrum, Fourier
/// transformed along time. `None` where there is nothing to search: fewer than 8 spectra, epochs
/// that do not advance, or gaps that make the time grid 16 times longer than the spectra.
fn search_rate(spec: &Spectra, opt: &FitOptions) -> Result<Option<RateFound>> {
    search_delay_rate(spec, opt, 8)
}

/// The search of [`RateSearch`] for whoever needs its delay too (the antenna-based fit starts from
/// it): the highest cell over delay and rate of spectra with `min_spectra` usable ones or more.
pub fn search_delay_rate(spec: &Spectra, opt: &FitOptions, min_spectra: usize) -> Result<Option<RateFound>> {
    let (nf, nt) = (spec.nf, spec.time_mjd.len());
    if spec.weight.len() != nt || spec.data.len() != nt * nf || nf <= 2 * opt.edge_channels {
        return Ok(None);
    }
    let keep: Vec<usize> = (0..nt).filter(|&i| spec.weight[i] >= opt.w_cut).collect();
    if keep.len() < min_spectra.max(2) {
        return Ok(None);
    }
    let steps: Vec<f64> = keep.windows(2).map(|w| (spec.time_mjd[w[1]] - spec.time_mjd[w[0]]) * 86400.0).collect();
    let dt = num::median(&steps);
    if !(dt.is_finite() && dt > 0.0) {
        return Ok(None);
    }
    let t0 = spec.time_mjd[keep[0]];
    let row: Vec<usize> = keep.iter().map(|&i| ((spec.time_mjd[i] - t0) * 86400.0 / dt).round() as usize).collect();
    let ng = row[row.len() - 1] + 1;
    if ng > 16 * keep.len() || row.windows(2).any(|w| w[1] <= w[0]) {
        return Ok(None);
    }
    // ponytail: every lag of every spectrum is held at once. Past 2^24 cells the lag axis is
    // not padded, past 2^26 there is no search; a search in blocks of time when scans get that long.
    let padd = if (ng * nf) << opt.padd > 1 << 24 { 0 } else { opt.padd };
    if ng * nf > 1 << 26 {
        return Ok(None);
    }
    let nl = nf << padd;
    let nr = (4 * ng).next_power_of_two();
    let mut planner = FftPlanner::new();
    let (to_lag, to_rate) = (planner.plan_fft_forward(nl), planner.plan_fft_forward(nr));
    let mut lagged = vec![Complex64::new(0.0, 0.0); ng * nl];
    for (&i, &g) in keep.iter().zip(&row) {
        let buf = &mut lagged[g * nl..(g + 1) * nl];
        for (k, v) in spec.data[i * nf..(i + 1) * nf].iter().enumerate() {
            if k >= opt.edge_channels && k < nf - opt.edge_channels {
                let c = Complex64::new(f64::from(v[0]), f64::from(v[1]));
                buf[k] = if k % 2 == 0 { c } else { -c };
            }
        }
        to_lag.process(buf);
    }
    let stride = (nl * nr).div_ceil(1 << 20);
    let mut sample = Vec::with_capacity(nl * nr / stride + 1);
    let (mut best, mut at, mut at_lag, mut sides) = (0.0f64, 0usize, 0usize, (0.0, 0.0));
    let mut column = vec![Complex64::new(0.0, 0.0); nr];
    for l in 0..nl {
        column.fill(Complex64::new(0.0, 0.0));
        for g in 0..ng {
            column[g] = lagged[g * nl + l];
        }
        to_rate.process(&mut column);
        for (k, c) in column.iter().enumerate() {
            let a = c.norm();
            if (l * nr + k).is_multiple_of(stride) {
                sample.push(a);
            }
            if a > best {
                (best, at, at_lag) = (a, k, l);
                sides = (column[(k + nr - 1) % nr].norm(), column[(k + 1) % nr].norm());
            }
        }
    }
    if !(best.is_finite() && best > 0.0) {
        return Ok(None);
    }
    let med = num::median(&sample);
    let mad = num::median(&sample.iter().map(|v| (v - med).abs()).collect::<Vec<_>>());
    let curve = sides.0 + sides.1 - 2.0 * best;
    let bin = at as f64 + if curve < 0.0 { (sides.0 - sides.1) / (2.0 * curve) } else { 0.0 };
    let cycles = if bin > (nr / 2) as f64 { bin - nr as f64 } else { bin };
    // Lag amplitudes of noise are Rayleigh distributed: the median is 1.177 sigma and 1.4826 MAD
    // is 0.664 sigma. The search has ng x nf independent cells where one lag spectrum has nf, and
    // its limit is raised to the amplitude that noise reaches equally rarely.
    let one = 1.177 + 0.664 * opt.rate_limit;
    let limit = ((one * one + 2.0 * (ng as f64).ln()).sqrt() - 1.177) / 0.664;
    Ok(Some(RateFound {
        rate: cycles / (nr as f64 * dt),
        // zero delay is the central lag; a lag is 1 / (padding x bandwidth)
        delay: (at_lag as f64 - (nl / 2) as f64) / (f64::from(1u32 << padd) * opt.bandwidth),
        detection: if mad > 0.0 { (best - med) / (1.4826 * mad) } else { 0.0 },
        limit,
    }))
}

/// The highest cell of [`search_delay_rate_sum`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SumFound {
    /// Fringe rate [Hz] and delay [s] of the highest cell, each refined by a parabola through
    /// its neighbors; signs as in [`RateFound`].
    pub rate: f64,
    pub delay: f64,
    /// The sum of the powers there, each in units of the noise of its spectra (the median cell
    /// over ln 2): noise alone gives a sum of that many exponentials.
    pub power: f64,
    /// The sum that noise alone passes in one search in a thousand.
    pub limit: f64,
}

/// The upper tail of a sum of `n` unit exponentials at `x`.
fn tail(n: usize, x: f64) -> f64 {
    let (mut term, mut sum) = (1.0, 1.0);
    for k in 1..n {
        term *= x / k as f64;
        sum += term;
    }
    (-x).exp() * sum
}

/// Several sets of spectra on one grid of times and channels that share a delay and a fringe
/// rate and not a phase (the four products of a baseline, its bands): the powers of their
/// searches ([`search_delay_rate`]) are added cell by cell, each in units of its noise, and the
/// highest cell of the sum is the fringe of all. What no set shows alone is found so: 16 sets
/// at 3 sigma each stand 8 sigma above the sum of their noise. `None` where there is nothing
/// to search.
pub fn search_delay_rate_sum(sets: &[Spectra], opt: &FitOptions) -> Result<Option<SumFound>> {
    let Some(first) = sets.first() else { return Ok(None) };
    let (nf, nt) = (first.nf, first.time_mjd.len());
    let alike = |s: &Spectra| s.nf == nf && s.time_mjd.len() == nt && s.data.len() == nt * nf && s.weight.len() == nt;
    if nf < 2 || nt < 2 || !sets.iter().all(alike) {
        return Ok(None);
    }
    let steps: Vec<f64> = first.time_mjd.windows(2).map(|w| (w[1] - w[0]) * 86400.0).collect();
    let dt = num::median(&steps);
    if !(dt.is_finite() && dt > 0.0) {
        return Ok(None);
    }
    let t0 = first.time_mjd[0];
    let row: Vec<usize> = first.time_mjd.iter().map(|t| ((t - t0) * 86400.0 / dt).round() as usize).collect();
    let ng = row[nt - 1] + 1;
    let (nl, nr) = (nf << opt.padd, (4 * ng).next_power_of_two());
    if ng > 16 * nt || row.windows(2).any(|w| w[1] <= w[0]) || nl * nr > 1 << 24 {
        return Ok(None);
    }
    let mut planner = FftPlanner::new();
    let (to_lag, to_rate) = (planner.plan_fft_forward(nl), planner.plan_fft_forward(nr));
    let mut sum = vec![0.0f64; nl * nr];
    let mut used = 0usize;
    let mut lagged = vec![Complex64::new(0.0, 0.0); ng * nl];
    let mut column = vec![Complex64::new(0.0, 0.0); nr];
    let mut power = vec![0.0f64; nl * nr];
    for set in sets {
        lagged.fill(Complex64::new(0.0, 0.0));
        for (i, &g) in row.iter().enumerate().filter(|(i, _)| set.weight[*i] >= opt.w_cut) {
            let buf = &mut lagged[g * nl..(g + 1) * nl];
            for (k, v) in set.data[i * nf..(i + 1) * nf].iter().enumerate() {
                let c = Complex64::new(f64::from(v[0]), f64::from(v[1]));
                buf[k] = if k % 2 == 0 { c } else { -c };
            }
            to_lag.process(buf);
        }
        for l in 0..nl {
            column.fill(Complex64::new(0.0, 0.0));
            (0..ng).for_each(|g| column[g] = lagged[g * nl + l]);
            to_rate.process(&mut column);
            column.iter().enumerate().for_each(|(k, c)| power[l * nr + k] = c.norm_sqr());
        }
        let stride = (nl * nr).div_ceil(1 << 16);
        let noise = num::median(&power.iter().step_by(stride).copied().collect::<Vec<_>>()) / std::f64::consts::LN_2;
        if noise.is_finite() && noise > 0.0 {
            sum.iter_mut().zip(&power).for_each(|(s, p)| *s += p / noise);
            used += 1;
        }
    }
    if used == 0 {
        return Ok(None);
    }
    let at = (0..nl * nr).max_by(|a, b| sum[*a].total_cmp(&sum[*b])).unwrap_or(0);
    let (l, k) = (at / nr, at % nr);
    // a parabola through the neighbors, along each axis (both wrap)
    let refine = |low: f64, mid: f64, high: f64| {
        let curve = low + high - 2.0 * mid;
        if curve < 0.0 { ((low - high) / (2.0 * curve)).clamp(-0.5, 0.5) } else { 0.0 }
    };
    let bin = k as f64 + refine(sum[l * nr + (k + nr - 1) % nr], sum[at], sum[l * nr + (k + 1) % nr]);
    let lag = l as f64 + refine(sum[(l + nl - 1) % nl * nr + k], sum[at], sum[(l + 1) % nl * nr + k]);
    let cycles = if bin > (nr / 2) as f64 { bin - nr as f64 } else { bin };
    // the limit: the sum that the highest of the independent cells (ng x nf) passes once in a
    // thousand searches of noise
    let cells = (ng * nf) as f64;
    let (mut low, mut high) = (used as f64, used as f64 + 100.0);
    for _ in 0..60 {
        let mid = (low + high) / 2.0;
        if cells * tail(used, mid) > 1e-3 { low = mid } else { high = mid }
    }
    Ok(Some(SumFound {
        rate: cycles / (nr as f64 * dt),
        delay: (lag - (nl / 2) as f64) / (f64::from(1u32 << opt.padd) * opt.bandwidth),
        power: sum[at],
        limit: high,
    }))
}

/// [`fit_scan`] with the spectra turned back by `rate` [Hz] about their mean epoch (0: as they are).
fn fit_at_rate(spec: &Spectra, opt: &FitOptions, rate: f64) -> Result<ScanFit> {
    let (nf, nt) = (spec.nf, spec.time_mjd.len());
    if spec.weight.len() != nt || spec.data.len() != nt * nf {
        let (nw, nd) = (spec.weight.len(), spec.data.len());
        return Err(Error::out_of_range("spectra", format!("{nt} times, {nw} weights, {nd} values of {nf} channels")));
    }
    if !(opt.bandwidth.is_finite() && opt.bandwidth > 0.0) || opt.n_av == 0 {
        return Err(Error::out_of_range(
            "fringe fit",
            format!("bandwidth {} Hz, averaging by {}", opt.bandwidth, opt.n_av),
        ));
    }
    let keep: Vec<usize> = (0..nt).filter(|&i| spec.weight[i] >= opt.w_cut).collect();
    if keep.is_empty() {
        return Err(Error::Missing(format!("spectra with weight >= {}", opt.w_cut)));
    }
    let nav = opt.n_av;
    let nta = keep.len() / nav;
    if nta < 2 {
        return Err(Error::Missing(format!(
            "two averaging intervals: {} usable spectra for averaging by {nav}",
            keep.len()
        )));
    }
    if nf <= 2 * opt.edge_channels {
        return Err(Error::out_of_range("spectra", format!("{nf} channels and {} edge channels", opt.edge_channels)));
    }
    let epoch = keep.iter().map(|&i| spec.time_mjd[i]).sum::<f64>() / keep.len() as f64;
    // average (complex64 values summed in f64 in time order, then divided), as specav does
    let mut csp = vec![Complex64::new(0.0, 0.0); nta * nf];
    let mut t = vec![0.0; nta];
    for a in 0..nta {
        let row = &mut csp[a * nf..(a + 1) * nf];
        for &i in &keep[a * nav..(a + 1) * nav] {
            let src = &spec.data[i * nf..(i + 1) * nf];
            let turn = (rate != 0.0).then(|| {
                let arg = -2.0 * std::f64::consts::PI * rate * (spec.time_mjd[i] - epoch) * 86400.0;
                Complex64::new(arg.cos(), arg.sin())
            });
            for (k, (acc, v)) in row.iter_mut().zip(src).enumerate() {
                if k >= opt.edge_channels && k < nf - opt.edge_channels {
                    let c = Complex64::new(f64::from(v[0]), f64::from(v[1]));
                    *acc += turn.map_or(c, |turn| c * turn);
                }
            }
            t[a] += spec.time_mjd[i];
        }
        for v in row.iter_mut() {
            *v /= nav as f64;
        }
        t[a] /= nav as f64;
    }
    let interval = num::round_to((t[1] - t[0]) * 86400.0, 3);
    let lags = Lags::new(nf, opt.padd);
    let lag_rate = f64::from(1u32 << opt.padd) * opt.bandwidth; // lags per second of delay
    let (spread, void) = (nf / 4, nf / 12);
    let center = (lags.nl / 2) as f64;

    let mut out = ScanFit { time_mjd: t, interval, ..Default::default() };
    let mut phase_wrapped = Vec::with_capacity(nta);
    for a in 0..nta {
        let row = &mut csp[a * nf..(a + 1) * nf];
        let (amp, _) = lags.transform(row);
        let (j, pos, _) = find_peak(&amp, opt.peak, opt.legacy_peak_wrap)?;
        let d1 = pos - center;
        out.snr1.push(snr(&amp, j, spread, void)?);
        out.delay1_lag.push(d1);
        lags.rotate(row, d1);
        let (amp2, c) = lags.transform(row);
        phase_wrapped.push(c.im.atan2(c.re));
        let (j2, pos2, _) = find_peak(&amp2, opt.peak, opt.legacy_peak_wrap)?;
        let d2 = pos2 - center;
        out.delay2_lag.push(d2);
        out.snr.push(snr(&amp2, j2, spread, void)?);
        out.detection.push(detection(&amp2, j2, 2 << opt.padd));
        // frifit adds the two delays in nanoseconds, each as lag * 1e9 / (2^padd B)
        out.delay.push((d1 * 1e9 / lag_rate + d2 * 1e9 / lag_rate) * 1e-9);
    }
    out.phase = num::unwrap(&phase_wrapped);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fringe_snr_needs_background_on_both_sides() {
        let mut amp: Vec<_> = (0..128).map(|i| (i as f64).cos().abs()).collect();
        amp[64] = 10.;
        // Six background lags for seven coefficients at 16 channels.
        assert!(snr(&amp, 64, 4, 1).is_err());
        let central = snr(&amp, 64, 16, 5).unwrap();
        amp.rotate_left(62);
        assert_eq!(snr(&amp, 2, 16, 5).unwrap(), central);
        amp.rotate_left(4);
        assert_eq!(snr(&amp, 126, 16, 5).unwrap(), central);
    }

    /// A tone of known delay and phase in white noise: the fit returns both.
    #[test]
    fn synthetic_fringe() {
        let (nf, nt, bw) = (256usize, 40usize, 16e6);
        let (tau, phi) = (37.3e-9, 0.7);
        let mut data = Vec::with_capacity(nf * nt);
        let mut seed = 1u64;
        let mut noise = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 33) as f64 / (1u64 << 31) as f64 - 0.5) * 0.3
        };
        for _ in 0..nt {
            for k in 0..nf {
                let f = k as f64 * bw / nf as f64;
                let arg = 2.0 * std::f64::consts::PI * f * tau + phi;
                data.push([(arg.cos() + noise()) as f32, (arg.sin() + noise()) as f32]);
            }
        }
        let spec = Spectra {
            time_mjd: (0..nt).map(|i| 56654.0 + (i as f64 + 0.5) / 86400.0).collect(),
            weight: vec![1.0; nt],
            nf,
            data,
        };
        let fit = fit_scan(&spec, &FitOptions::default()).unwrap();
        assert_eq!(fit.time_mjd.len(), 2);
        assert_eq!(fit.interval, 20.0);
        for (d, p) in fit.delay.iter().zip(&fit.phase) {
            assert!((d - tau).abs() < 0.3e-9, "delay {d}");
            // the phase at the center lag after rotation: the tone's phase at channel 0
            let dp = (p - phi).rem_euclid(2.0 * std::f64::consts::PI);
            assert!(dp.min(2.0 * std::f64::consts::PI - dp) < 0.1, "phase {p}");
        }
    }

    /// Noise alone: frifit's SNR passes 7 in some intervals, the detection measure in none. A fringe
    /// half the noise per channel and integration is detected in every interval, at its delay.
    #[test]
    fn detection_tells_noise_from_a_fringe() {
        let (nf, nt, bw, tau) = (256usize, 4000usize, 16e6, 37.3e-9);
        let spectra = |amplitude: f64| {
            let mut seed = 7u64;
            let mut uniform = move || {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ((seed >> 11) as f64 + 0.5) / (1u64 << 53) as f64
            };
            let mut data = Vec::with_capacity(nf * nt);
            for _ in 0..nt {
                for k in 0..nf {
                    let (r, a) = ((-2.0 * uniform().ln()).sqrt(), 2.0 * std::f64::consts::PI * uniform());
                    let arg = 2.0 * std::f64::consts::PI * (k as f64 * bw / nf as f64) * tau + 0.7;
                    data.push([
                        (amplitude * arg.cos() + r * a.cos()) as f32,
                        (amplitude * arg.sin() + r * a.sin()) as f32,
                    ]);
                }
            }
            let time_mjd = (0..nt).map(|i| 56654.0 + (i as f64 + 0.5) / 86400.0).collect();
            fit_scan(&Spectra { time_mjd, weight: vec![1.0; nt], nf, data }, &FitOptions::default()).unwrap()
        };
        let noise = spectra(0.0);
        assert_eq!(noise.detection.len(), 200);
        let highest = |v: &[f64]| v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        assert!(highest(&noise.detection) < DETECTION_LIMIT, "{}", highest(&noise.detection));
        assert!(noise.snr.iter().filter(|s| **s > DETECTION_LIMIT).count() >= 5, "{}", highest(&noise.snr));
        let fringe = spectra(0.5);
        for (d, s) in fringe.delay.iter().zip(&fringe.detection) {
            assert!(*s > DETECTION_LIMIT && (d - tau).abs() < 8e-9, "detection {s}, delay {d}");
        }
        let mean = fringe.delay.iter().sum::<f64>() / fringe.delay.len() as f64;
        assert!((mean - tau).abs() < 0.3e-9, "{mean}");
        // a line without noise: the lag amplitudes are level, no peak stands out, and nothing is detected
        let level = vec![1.0; 512];
        assert_eq!(detection(&level, 256, 4), 0.0);
    }

    /// A fringe that turns 0.3 times a second, in spectra a second apart and averaged by 20: lost
    /// without the rate search, found with it at its rate and delay. Noise gets no rate, and a
    /// fringe that is detected as it stands is not touched.
    #[test]
    fn rate_search_finds_a_fringe_that_turns() {
        let (nf, nt, bw, tau) = (256usize, 200usize, 16e6, 37.3e-9);
        let spectra = |amplitude: f64, rate: f64| {
            let mut seed = 11u64;
            let mut uniform = move || {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ((seed >> 11) as f64 + 0.5) / (1u64 << 53) as f64
            };
            let mut data = Vec::with_capacity(nf * nt);
            for i in 0..nt {
                for k in 0..nf {
                    let (r, a) = ((-2.0 * uniform().ln()).sqrt(), 2.0 * std::f64::consts::PI * uniform());
                    let arg = 2.0 * std::f64::consts::PI * ((k as f64 * bw / nf as f64) * tau + rate * i as f64) + 0.7;
                    data.push([
                        (amplitude * arg.cos() + r * a.cos()) as f32,
                        (amplitude * arg.sin() + r * a.sin()) as f32,
                    ]);
                }
            }
            let time_mjd = (0..nt).map(|i| 56654.0 + (i as f64 + 0.5) / 86400.0).collect();
            Spectra { time_mjd, weight: vec![1.0; nt], nf, data }
        };
        let with = |rate_search| FitOptions { rate_search, ..Default::default() };
        let turning = spectra(0.5, 0.3);
        let lost = fit_scan(&turning, &with(RateSearch::Never)).unwrap();
        assert!(lost.detection.iter().all(|d| *d < DETECTION_LIMIT) && lost.rate == 0.0, "{:?}", lost.detection);
        for search in [RateSearch::Auto, RateSearch::Always] {
            let found = fit_scan(&turning, &with(search)).unwrap();
            assert!(
                (found.rate - 0.3).abs() < 2e-4 && found.rate_detection > 20.0,
                "{} {}",
                found.rate,
                found.rate_detection
            );
            assert_eq!(found.delay.len(), 10);
            assert!(found.detection.iter().all(|d| *d > DETECTION_LIMIT), "{:?}", found.detection);
            let mean = found.delay.iter().sum::<f64>() / 10.0;
            assert!((mean - tau).abs() < 1.5e-9, "{mean}");
        }
        // the other way around, and beyond half a turn per spectrum the rate comes back aliased
        assert!((fit_scan(&spectra(0.5, -0.12), &with(RateSearch::Auto)).unwrap().rate + 0.12).abs() < 2e-4);
        assert!((fit_scan(&spectra(0.5, 0.7), &with(RateSearch::Auto)).unwrap().rate + 0.3).abs() < 2e-4);
        let noise = fit_scan(&spectra(0.0, 0.0), &with(RateSearch::Auto)).unwrap();
        assert!(noise.rate == 0.0 && noise.detection.iter().all(|d| *d < DETECTION_LIMIT));
        let still = spectra(0.5, 0.0);
        assert_eq!(
            fit_scan(&still, &with(RateSearch::Auto)).unwrap(),
            fit_scan(&still, &with(RateSearch::Never)).unwrap()
        );
        assert!(fit_scan(&still, &with(RateSearch::Always)).unwrap().rate.abs() < 2e-4);
    }

    /// Largest error [lag] of the fitted delay over noise-free spectra delayed by -1 to 1 lag.
    fn worst(peak: Peak, line: bool) -> f64 {
        let (nf, nt) = (256usize, 40usize);
        let opt = FitOptions { peak, ..Default::default() };
        let mut worst = 0.0f64;
        for i in 0..=40 {
            let lag = -1.0 + 0.05 * f64::from(i);
            let mut data = Vec::with_capacity(nf * nt);
            for _ in 0..nt {
                for k in 0..nf {
                    let arg = 2.0 * std::f64::consts::PI * lag * k as f64 / (2 * nf) as f64 + 0.7;
                    // a Gaussian line 6 channels wide in the middle of the band, or a flat spectrum
                    let a = if line { (-((k as f64 - 127.5) / 6.0).powi(2) / 2.0).exp() } else { 1.0 };
                    data.push([(a * arg.cos()) as f32, (a * arg.sin()) as f32]);
                }
            }
            let time_mjd = (0..nt).map(|i| 56654.0 + (i as f64 + 0.5) / 86400.0).collect();
            let fit = fit_scan(&Spectra { time_mjd, weight: vec![1.0; nt], nf, data }, &opt).unwrap();
            worst = worst.max((fit.delay[0] * 2.0 * opt.bandwidth - lag).abs());
        }
        worst
    }

    /// Each peak refinement on the spectrum it is for, and `Poly9` on the one it is not for: the lag
    /// peak of a flat spectrum is narrower than its 9 points.
    #[test]
    fn peak_refinements_on_flat_and_line_spectra() {
        assert!(worst(Peak::Parabola, false) < 0.005);
        assert!(worst(Peak::Poly9, true) < 0.001);
        let biased = worst(Peak::Poly9, false);
        assert!((0.05..0.12).contains(&biased), "{biased}");
    }

    /// Spectra whose arrays disagree, or with nothing in them, are errors, not panics or NaN.
    #[test]
    fn refuses_inconsistent_and_empty_spectra() {
        let (nf, nt) = (64usize, 40usize);
        let spec = |weights: usize, value: f32| Spectra {
            time_mjd: (0..nt).map(|i| 56654.0 + i as f64 / 86400.0).collect(),
            weight: vec![1.0; weights],
            nf,
            data: vec![[value, 0.0]; nt * nf],
        };
        let opt = FitOptions { edge_channels: 4, legacy_peak_wrap: true, ..Default::default() };
        assert!(fit_scan(&spec(nt, 1.0), &opt).is_ok());
        assert!(fit_scan(&spec(10, 1.0), &opt).is_err());
        assert!(fit_scan(&spec(nt, 0.0), &opt).is_err());
        assert!(fit_scan(&spec(nt, f32::NAN), &opt).is_err());
        assert!(fit_scan(&spec(nt, 1.0), &FitOptions { bandwidth: 0.0, ..opt.clone() }).is_err());
        assert!(fit_scan(&spec(nt, 1.0), &FitOptions { n_av: 0, ..opt }).is_err());
    }

    #[test]
    fn a_line_has_no_distinct_delay_peak() {
        // Four products of a single fully polarized emitter. All four noiseless
        // amplitudes are the same. Draw independent unit noise per quadrature.
        let (nf, nt, bin) = (256, 128, 107);
        let mut seed = 3_u64;
        let mut uniform = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((seed >> 32) as f64 + 0.5) / 4294967296.0
        };
        let mut lag = vec![];
        let mut line = vec![];
        for angle in [0.0_f64, 1.2, -0.7, 0.5] {
            let data: Vec<_> = (0..nf * nt)
                .map(|i| {
                    let z = Complex64::from_polar((-2. * uniform().ln()).sqrt(), std::f64::consts::TAU * uniform())
                        + Complex64::from_polar(if i % nf == bin { 100. } else { 0. }, angle);
                    [z.re as f32, z.im as f32]
                })
                .collect();
            for row in data.chunks_exact(nf) {
                let power = |z: &[f32; 2]| (z[0] as f64).powi(2) + (z[1] as f64).powi(2);
                let noise = row.iter().enumerate().filter(|(i, _)| *i != bin).map(|(_, z)| power(z)).sum::<f64>()
                    / (2 * (nf - 1)) as f64;
                line.push((power(&row[bin]) / noise).sqrt());
            }
            let spec = Spectra {
                time_mjd: (0..nt).map(|i| 60000.0 + 10.0 * i as f64 / 86400.).collect(),
                weight: vec![1.; nt],
                nf,
                data,
            };
            // No true maximum. Some intervals put the largest lag right on
            // the boundary, where the fitter correctly declines the pair.
            for i in (0..nt).step_by(2) {
                match fit_scan(&spec.select(&[i, i + 1]), &FitOptions { n_av: 1, ..Default::default() }) {
                    Ok(fit) => lag.extend(fit.snr),
                    Err(e) if e.to_string().contains("edge of the lag window") => (),
                    Err(e) => panic!("{e}"),
                }
            }
        }
        assert!(lag.len() > 480);
        lag.sort_by(f64::total_cmp);
        line.sort_by(f64::total_cmp);
        println!(
            "512 independent spectra, {} lag SNR min/median/max {:.2}/{:.2}/{:.2}, channel {:.2}/{:.2}/{:.2}",
            lag.len(),
            lag[0],
            lag[lag.len() / 2],
            lag[lag.len() - 1],
            line[0],
            line[256],
            line[511]
        );
        assert!(lag[lag.len() / 2] < 10. && line[0] > 75. && line[511] < 130.);
    }
}
