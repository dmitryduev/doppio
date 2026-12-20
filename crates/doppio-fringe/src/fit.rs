//! Fringe fitting of one scan on one baseline: group delay, phase and SNR per averaging interval.
//!
//! The algorithm is frifit's (`Fringe` and `FringeFit.fringing` of `frilib.py`, 2015-08-14):
//!
//! 1. Keep the spectra with weight `>= w_cut`; zero `edge_channels` at both ends of each.
//! 2. Average `n_av` consecutive spectra (a remainder is dropped) and take their time mean.
//! 3. Lag transform: multiply channel `k` by `(-1)^k`, pad with zeros to `2^padd` times the channel
//!    count, FFT. The fringe is the amplitude peak; zero residual delay is the central lag.
//! 4. First delay: the peak, refined by a parabola through it and its neighbours (or a quadratic fit
//!    to 9 points, `Peak::Poly`), in lags, then in seconds with the lag spacing `1 / (2^padd B)`.
//! 5. Rotate every spectrum by its first delay; the phase at the central lag, unwrapped within the
//!    scan, is the fringe phase.
//! 6. Second delay on the rotated spectra; the delay of the interval is the sum of the two.
//!
//! The rotation of step 5 is about channel 0, so the phase is that of channel 0 (the band edge the
//! spectra start at): the band-centre phase carried there with the first delay, whose error enters at
//! `pi (nf - 1) / (2^padd nf)` = 1.57 rad per lag. On GR035 (T6-Zc, J1232-0224, 95 fringes) the scatter
//! of the phase about a line through each scan is 0.083 rad, correlated -0.78 with the first delay;
//! referred to the band centre it would be 0.052 rad. For Mars Express it makes no difference (0.16 rad
//! either way).
//!
//! SNR: the peak height above, and in units of the scatter of, the lag amplitudes within `Nf/4` lags
//! of the peak with the `Nf/12` lags nearest to it left out, after a 6th-order Chebyshev fit to them.
//! The noise window wraps around the FFT boundary to retain both sides of an edge peak.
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

/// Complex cross-spectra of one baseline and polarisation: `time.len()` rows of `nf` channels.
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
    /// Parabola through the peak and its two neighbours (frifit's `continuum`).
    Parabola,
    /// Quadratic least-squares fit to the 9 lags around the peak (frifit's `line`), for a spectrum
    /// that is a line (a spacecraft tone), whose lag peak is wide. On a flat spectrum, whose lag peak
    /// is narrower than the 9 points, it is off by up to 0.10 lag (3.1 ns at 16 MHz, noise-free,
    /// delays within a lag of zero). Not run through frifit: the oracle used `continuum`.
    Poly9,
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
    /// frifit, in `numpy`: a fringe peak in the very first lag reads its left neighbour from the last
    /// lag (index -1). Off: such a fringe is an error.
    pub legacy_peak_wrap: bool,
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
            // FindMaxPoly(nPoints=9, polyOrder=2): normalised values, x = -4..4, vertex of the parabola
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
    /// `Fringe.Sp2Lag`: amplitudes |FFT((-1)^k s_k, zero-padded)|, and the complex value at the centre lag.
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

/// Fit the fringes of one scan (frifit `FringeFit.fringing`).
pub fn fit_scan(spec: &Spectra, opt: &FitOptions) -> Result<ScanFit> {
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
    // average (complex64 values summed in f64 in time order, then divided), as specav does
    let mut csp = vec![Complex64::new(0.0, 0.0); nta * nf];
    let mut t = vec![0.0; nta];
    for a in 0..nta {
        let row = &mut csp[a * nf..(a + 1) * nf];
        for &i in &keep[a * nav..(a + 1) * nav] {
            let src = &spec.data[i * nf..(i + 1) * nf];
            for (k, (acc, v)) in row.iter_mut().zip(src).enumerate() {
                if k >= opt.edge_channels && k < nf - opt.edge_channels {
                    *acc += Complex64::new(f64::from(v[0]), f64::from(v[1]));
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
    let centre = (lags.nl / 2) as f64;

    let mut out = ScanFit { time_mjd: t, interval, ..Default::default() };
    let mut phase_wrapped = Vec::with_capacity(nta);
    for a in 0..nta {
        let row = &mut csp[a * nf..(a + 1) * nf];
        let (amp, _) = lags.transform(row);
        let (j, pos, _) = find_peak(&amp, opt.peak, opt.legacy_peak_wrap)?;
        let d1 = pos - centre;
        out.snr1.push(snr(&amp, j, spread, void)?);
        out.delay1_lag.push(d1);
        lags.rotate(row, d1);
        let (amp2, c) = lags.transform(row);
        phase_wrapped.push(c.im.atan2(c.re));
        let (j2, pos2, _) = find_peak(&amp2, opt.peak, opt.legacy_peak_wrap)?;
        let d2 = pos2 - centre;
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
            // the phase at the centre lag after rotation: the tone's phase at channel 0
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
}
