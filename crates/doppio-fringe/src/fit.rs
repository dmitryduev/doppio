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
//! SNR: the peak height above, and in units of the scatter of, the lag amplitudes within `Nf/4` lags
//! of the peak with the `Nf/12` lags nearest to it left out, after a 6th-order Chebyshev fit to them.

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
    /// Rows `range` of these spectra.
    pub fn rows(&self, range: std::ops::Range<usize>) -> Spectra {
        Spectra {
            time_mjd: self.time_mjd[range.clone()].to_vec(),
            weight: self.weight[range.clone()].to_vec(),
            nf: self.nf,
            data: self.data[range.start * self.nf..range.end * self.nf].to_vec(),
        }
    }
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
    /// Quadratic least-squares fit to the 9 lags around the peak (frifit's `line`).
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
    /// Fringe phase [rad], unwrapped within the scan.
    pub phase: Vec<f64>,
    /// SNR of the second (final) fringe.
    pub snr: Vec<f64>,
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
            let p = num::polyfit(&x, &y, 2, None)?;
            j as f64 - p[1] / (2.0 * p[0])
        }
    };
    Ok((j, pos, mx))
}

/// `Fringe.GetSNR(data, lmax, spread, void)`.
fn snr(s: &[f64], lmax: usize, spread: usize, void: usize) -> Result<f64> {
    let left = lmax.saturating_sub(spread);
    let right = (lmax + spread + 1).min(s.len());
    let kx: Vec<f64> = (left..right).map(|k| k as f64).collect();
    let w: Vec<f64> = (left..right).map(|k| if k.abs_diff(lmax) > void { 1.0 } else { 0.0 }).collect();
    // numpy Chebyshev.fit: x mapped from [min, max] onto [-1, 1]
    let (a, b) = (kx[0], kx[kx.len() - 1]);
    let off = (-b - a) / (b - a);
    let scl = 2.0 / (b - a);
    let xm: Vec<f64> = kx.iter().map(|x| off + scl * x).collect();
    let c = num::chebfit(&xm, &s[left..right], 6, Some(&w))?;
    let dx: Vec<f64> = s[left..right].iter().zip(&xm).map(|(v, x)| v - chebval(*x, &c)).collect();
    let wsum: f64 = w.iter().sum();
    let avg = dx.iter().zip(&w).map(|(d, w)| d * w).sum::<f64>() / wsum;
    let var = dx.iter().zip(&w).map(|(d, w)| (d - avg) * (d - avg) * w).sum::<f64>() / wsum;
    let pa = dx.iter().copied().fold(f64::NEG_INFINITY, f64::max);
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
    let nf = spec.nf;
    let keep: Vec<usize> = (0..spec.time_mjd.len()).filter(|&i| spec.weight[i] >= opt.w_cut).collect();
    if keep.is_empty() {
        return Err(Error::Missing(format!("spectra with weight >= {}", opt.w_cut)));
    }
    let nav = opt.n_av.max(1);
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
        // frifit adds the two delays in nanoseconds, each as lag * 1e9 / (2^padd B)
        out.delay.push((d1 * 1e9 / lag_rate + d2 * 1e9 / lag_rate) * 1e-9);
    }
    out.phase = num::unwrap(&phase_wrapped);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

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
            // the phase at the centre lag after rotation: the tone's phase, sign of the lag transform
            let dp = (p - phi).rem_euclid(2.0 * std::f64::consts::PI);
            assert!(dp.min(2.0 * std::f64::consts::PI - dp) < 0.1, "phase {p}");
        }
    }
}
