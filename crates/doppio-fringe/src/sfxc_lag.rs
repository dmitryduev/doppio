//! The real-lag diagnostic used by SFXC's `print_corfile.py`. It is useful for a
//! one-integration comparison, but does not account for the number of cells searched.

use doppio_core::{Error, Result};
use rustfft::{FftPlanner, num_complex::Complex64};

/// Peak of the absolute real cross-correlation, on the integer lag grid.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Peak {
    /// Sample offset in [-N, N), on the **output** sub-band's sample grid.
    pub lag: i32,
    /// Peak above the mean absolute background, in population standard deviations.
    pub snr: f64,
    /// Absolute correlation, with the inverse transform divided by 2N.
    pub amplitude: f64,
}

fn real_lags(data: &[[f32; 2]]) -> Result<Vec<Complex64>> {
    let bad = |s| Error::parse("SFXC lag spectrum", s);
    if data.len() < 4 || data.len() > (i32::MAX as usize / 2) + 1 {
        return Err(bad("expected N+1 bins including DC and Nyquist, N >= 3"));
    }
    if data.iter().flatten().any(|x| !x.is_finite()) {
        return Err(bad("non-finite visibility"));
    }

    let n = data.len() - 1;
    let len = 2 * n;
    let mut spectrum = vec![Complex64::default(); len];
    spectrum[0].re = data[0][0] as f64;
    spectrum[n].re = data[n][0] as f64;
    for k in 1..n {
        let [re, im] = data[k];
        spectrum[k] = Complex64::new(re.into(), im.into());
        spectrum[len - k] = spectrum[k].conj();
    }
    FftPlanner::new().plan_fft_inverse(len).process(&mut spectrum);
    Ok(spectrum)
}

/// Absolute real cross-correlation in signed lag order [-N, N).
/// The same normalization and baseband convention as [`peak`].
pub fn profile(data: &[[f32; 2]]) -> Result<Vec<f64>> {
    let mut lags = real_lags(data)?;
    let len = lags.len();
    lags.rotate_left(len / 2);
    Ok(lags.into_iter().map(|z| z.re.abs() / len as f64).collect())
}

/// Given N+1 complex bins [real, imaginary], including DC and Nyquist, recover 2N
/// real lags. Keep the order of the output sideband, including for lower sidebands.
/// The diagnostic uses the absolute **real** peak and a circular 5% guard on either
/// side. It isn't the analytic peak or the detection statistic of the fringe fitter.
pub fn peak(data: &[[f32; 2]]) -> Result<Peak> {
    let spectrum = real_lags(data)?;
    let len = spectrum.len();
    let n = len / 2;
    let value = |i: usize| spectrum[i].re.abs() / len as f64;
    // Visit negative lags first to break ties the same way as fftshift followed by argmax.
    let mut best = n;
    for i in (n + 1..len).chain(0..n) {
        if value(i) > value(best) {
            best = i;
        }
    }
    let amplitude = value(best);
    let guard = ((len as f64 * 0.05).round() as usize).max(1);
    // Welford's recurrence, in one pass over the noise region.
    let (mut count, mut mean, mut m2) = (0.0, 0.0, 0.0);
    for i in 0..len {
        let distance = best.abs_diff(i);
        if distance.min(len - distance) > guard {
            count += 1.0;
            let delta = value(i) - mean;
            mean += delta / count;
            m2 += delta * (value(i) - mean);
        }
    }
    let snr = (amplitude - mean) * (count / m2.max(1e-12)).sqrt();
    let lag = if best < n { best as i32 } else { best as i32 - len as i32 };
    Ok(Peak { lag, amplitude, snr })
}

/// Independent continuum estimate for checking agreement below one lag.
/// The angle is the phase at band centre, in the input's baseband convention.
/// A positive delay is a positive phase slope (opposite the real-lag peak).
#[derive(Clone, Copy, Debug)]
pub struct Continuum {
    /// One lag is 1/(2 bandwidth) seconds. Ambiguous modulo 2N lags.
    pub delay_lags: f64,
    pub phase: f64,
}

/// N+1 bins, four points per output lag. Callers validate lengths and finiteness.
pub(crate) fn analytic_fft(data: &[[f32; 2]], planner: &mut FftPlanner<f64>) -> Vec<Complex64> {
    let mut buf = vec![Complex64::default(); 8 * (data.len() - 1)];
    for (z, &[r, i]) in buf.iter_mut().zip(data) {
        *z = Complex64::new(r.into(), i.into());
    }
    planner.plan_fft_forward(buf.len()).process(&mut buf);
    buf
}

/// Locate the maximum of the complex, positive-frequency-only fringe.
/// Use 4 points per lag, a quadratic refinement and direct evaluation of the
/// complex amplitude at that delay. A lone tone cannot constrain a delay.
pub fn continuum(data: &[[f32; 2]]) -> Result<Continuum> {
    let bad = |s| Error::parse("SFXC continuum", s);
    if !(4..=1_048_577).contains(&data.len()) || data.iter().flatten().any(|x| !x.is_finite()) {
        return Err(bad("expected 4 to 1048577 finite complex bins"));
    }
    let n = data.len() - 1;
    let buf = analytic_fft(data, &mut FftPlanner::new());
    let len = buf.len();
    let (j, _) = buf.iter().enumerate().max_by(|(_, a), (_, b)| a.norm_sqr().total_cmp(&b.norm_sqr())).unwrap();
    let left = buf[(j + len - 1) % len].norm();
    let right = buf[(j + 1) % len].norm();
    let curvature = left + right - 2. * buf[j].norm();
    if curvature >= -1e-12 * buf[j].norm() {
        return Err(bad("undefined continuum delay"));
    }
    let x = j as f64 + 0.5 * (left - right) / curvature;
    let delay_lags = (if x >= len as f64 / 2. { x - len as f64 } else { x }) / 4.;
    let phase_step = -std::f64::consts::PI * delay_lags / n as f64;
    let value: Complex64 = data
        .iter()
        .enumerate()
        .map(|(k, &[r, i])| {
            Complex64::new(r.into(), i.into()) * Complex64::from_polar(1., (k as f64 - n as f64 / 2.) * phase_step)
        })
        .sum();
    Ok(Continuum { delay_lags, phase: value.arg() })
}

#[cfg(test)]
mod tests {
    use super::*;

    // Independent inverse transform in NumPy, after rounding the inputs to complex64.
    // These offsets also exercise the guard across lag ±N and the unshifted FFT wrap.
    #[test]
    fn signed_offsets_and_noise() {
        for (lag, amplitude, snr) in [
            (-31, 0.9935574404977066, 26.03661716573014),
            (-1, 1.02174731526747, 26.676872677812554),
            (7, 1.057844512335394, 32.996144831156585),
            (31, 0.9929354153488166, 26.010545732104838),
        ] {
            let data = (0..=32)
                .map(|i| {
                    let f = i as f64;
                    let (s, c) = (-std::f64::consts::TAU * f * lag as f64 / 64.).sin_cos();
                    [(c + 0.43 * f.sin()) as f32, (s + 0.17 * f.cos()) as f32]
                })
                .collect::<Vec<_>>();
            let p = peak(&data).unwrap();
            assert_eq!(p.lag, lag);
            let curve = profile(&data).unwrap();
            assert_eq!(curve[(lag + 32) as usize], p.amplitude);
            assert!(curve.iter().all(|&v| v <= p.amplitude));
            assert!((p.amplitude - amplitude).abs() < 1e-10, "{p:?}");
            assert!((p.snr - snr).abs() < 1e-8, "{p:?}");
        }
    }

    #[test]
    fn sub_lag_continuum_phase_and_delay() {
        for delay in [-1023.95, -0.17, 0., 3.882, 1023.97] {
            let data: Vec<_> = (0..=1024)
                .map(|i| {
                    let angle = 0.7 + (i as f64 - 512.) * std::f64::consts::PI * delay / 1024.;
                    [angle.cos() as f32, angle.sin() as f32]
                })
                .collect();
            let p = continuum(&data).unwrap();
            assert!((p.phase - 0.7).abs() < 1e-7);
            assert!((p.delay_lags - delay).abs() < 0.001, "{p:?}");
        }
        let mut single = [[0., 0.]; 33];
        single[10] = [1., 0.];
        assert!(continuum(&single).is_err());
    }

    #[test]
    fn empty_or_bad_data() {
        assert!(peak(&[]).is_err());
        assert!(peak(&[[0., f32::NAN]; 32]).is_err());
        assert_eq!(peak(&[[0., 0.]; 1025]).unwrap().snr, 0.);
    }
}
