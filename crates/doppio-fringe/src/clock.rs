//! Constant residual group delay on one reference baseline. Coherent within
//! each spectrum, incoherent between hands, subbands and integration times.
use crate::{num::median, sfxc_lag::analytic_fft};
use doppio_core::{Error, Result};
use rustfft::FftPlanner;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Status {
    Candidate,
    Weak,
    Ambiguous,
    Wrap,
    Disagreement,
}

#[derive(Clone, Debug)]
pub struct Peak {
    /// Station minus reference in output lags (1 / twice the bandwidth).
    pub delay_lags: f64,
    /// Sum of per-spectrum powers, each divided by its full-grid mean.
    pub power: f64,
    /// Strongest alternative at least one resolution element away.
    pub alternative_power: f64,
    pub alternative_lags: f64,
    /// Screening threshold on the grid, a heuristic for tapered FX spectra.
    pub threshold: f64,
    pub status: Status,
}

fn peak(p: &[f64], count: usize) -> Peak {
    let len = p.len();
    let indices = 0..len;
    let by_power = |&a: &usize, &b: &usize| p[a].total_cmp(&p[b]);
    let best = indices.clone().max_by(by_power).unwrap();
    let other = indices
        .filter(|&i| {
            let d = i.abs_diff(best);
            d.min(len - d) >= 8
        })
        .max_by(by_power)
        .unwrap();
    let left = p[(best + len - 1) % len];
    let right = p[(best + 1) % len];
    let curvature = left + right - 2. * p[best];
    let step = if curvature < 0. { 0.5 * (left - right) / curvature } else { 0. };
    let n = len as f64 / 8.;
    let lag = |x: f64| (x / 4. + n).rem_euclid(2. * n) - n;
    let delay_lags = lag(best as f64 + step);
    // Under independent white complex noise the sum is approximately Gamma(K,1).
    // Use its upper-tail bound across the grid with a factor of two margin for
    // correlated bins. A Hann taper and real bandpasses preclude calibrated odds.
    let k = count as f64;
    let t = (1000. * len as f64).ln();
    let threshold = 2. * (k + (2. * k * t).sqrt() + t);
    let status = if p[best] < threshold {
        Status::Weak
    } else if p[other] * 2. >= p[best] {
        Status::Ambiguous
    } else if n - delay_lags.abs() < 2. {
        Status::Wrap
    } else {
        Status::Candidate
    };
    Peak {
        delay_lags,
        power: p[best],
        alternative_power: p[other],
        alternative_lags: lag(other as f64),
        threshold,
        status,
    }
}

/// Search the full unaliased interval, returning the joint and individual
/// peaks in input order. Each row is reference × conjugate(station), N+1 bins
/// in ascending sky frequency, with common N and bandwidth. The band centres
/// can differ. An arbitrary constant phase per spectrum drops out.
pub fn search<'a>(rows: impl IntoIterator<Item = &'a [[f32; 2]]>) -> Result<(Peak, Vec<Peak>)> {
    let bad = |s| Error::parse("clock search", s);
    let mut planner = FftPlanner::new();
    let mut sum = Vec::new();
    let mut peaks = Vec::new();
    for row in rows {
        if !(65..=131073).contains(&row.len()) || row.iter().flatten().any(|x| !x.is_finite()) {
            return Err(bad("need 64..131072 channels and finite complex visibilities"));
        }
        let n = row.len() - 1;
        if sum.is_empty() {
            sum.resize(8 * n, 0.);
        } else if sum.len() != 8 * n {
            return Err(bad("inconsistent channel counts"));
        }
        // Drop DC/Nyquist and shared subband edges. Limit narrow spikes without
        // changing phases. A lone carrier has no useful broadband delay.
        let mut bins = row.to_vec();
        bins[0] = [0., 0.];
        bins[n] = [0., 0.];
        let amps: Vec<_> = bins[1..n].iter().map(|&[r, i]| f64::from(r).hypot(f64::from(i))).collect();
        let limit = 6. * median(&amps);
        if limit == 0. {
            return Err(bad("no broadband signal or noise floor"));
        }
        let mut energy = 0.;
        for (bin, amp) in bins[1..n].iter_mut().zip(amps) {
            if amp > limit {
                *bin = bin.map(|v| (f64::from(v) * limit / amp) as f32);
            }
            energy += bin.iter().map(|&x| f64::from(x).powi(2)).sum::<f64>();
        }
        let power: Vec<_> = analytic_fft(&bins, &mut planner).iter().map(|z| z.norm_sqr() / energy).collect();
        for (s, v) in sum.iter_mut().zip(&power) {
            *s += v;
        }
        peaks.push(peak(&power, 1));
    }
    if peaks.is_empty() {
        return Err(bad("no spectra"));
    }
    let mut joint = peak(&sum, peaks.len());
    // Even a convincing joint peak can hide instrumental R/L offsets.
    let (mut lo, mut hi) = (joint.delay_lags, joint.delay_lags);
    for p in peaks.iter().filter(|p| p.status == Status::Candidate) {
        lo = lo.min(p.delay_lags);
        hi = hi.max(p.delay_lags);
    }
    if joint.status == Status::Candidate && hi - lo > 0.5 {
        joint.status = Status::Disagreement;
    }
    Ok((joint, peaks))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{PI, TAU};
    const N: usize = 256;
    fn signal(delay: f64, phase: f64) -> Vec<[f32; 2]> {
        (0..=N)
            .map(|k| {
                let x = phase + PI * k as f64 * delay / N as f64;
                [x.cos() as f32, x.sin() as f32]
            })
            .collect()
    }
    fn noise(seed: &mut u32) -> Vec<[f32; 2]> {
        (0..=N)
            .map(|_| {
                *seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                let x = TAU * f64::from(*seed) / f64::from(u32::MAX);
                [x.cos() as f32, x.sin() as f32]
            })
            .collect()
    }
    #[test]
    fn fractional_peak_survives_opposite_phases_and_interference() {
        for delay in [-240.12, -0.17, 0.08, 177.91] {
            let a = signal(delay, 0.);
            let mut b = signal(delay, PI);
            b[34] = [1e30, -1e30];
            b[N] = [-1e30, 1e30];
            let (joint, peaks) = search([&a[..], &b[..]]).unwrap();
            assert_eq!(joint.status, Status::Candidate);
            assert!((joint.delay_lags - delay).abs() < 0.02, "{joint:?}");
            assert!(peaks.iter().all(|p| p.status == Status::Candidate));
        }
    }
    #[test]
    fn weak_products_gain_from_combining_power() {
        let mut seed = 3;
        let rows: Vec<_> = (0..16)
            .map(|i| {
                let mut row = noise(&mut seed);
                for (z, s) in row.iter_mut().zip(signal(-2.375, i as f64)) {
                    z[0] += 0.22 * s[0];
                    z[1] += 0.22 * s[1];
                }
                row
            })
            .collect();
        let (joint, peaks) = search(rows.iter().map(Vec::as_slice)).unwrap();
        assert!(peaks.iter().all(|p| p.status == Status::Weak));
        assert_eq!(joint.status, Status::Candidate);
        assert!((joint.delay_lags + 2.375).abs() < 0.1, "{joint:?}");
    }
    #[test]
    fn reject_noise_tone_ambiguity_wrap_and_hand_split() {
        let mut seed = 20;
        for _ in 0..64 {
            assert_eq!(search([noise(&mut seed).as_slice()]).unwrap().0.status, Status::Weak);
        }
        let mut tone = vec![[0., 0.]; N + 1];
        tone[34] = [1., 0.];
        assert!(search([&tone[..]]).is_err());
        let status = |a, b| search([signal(a, 0.).as_slice(), signal(b, 1.).as_slice()]).unwrap().0.status;
        assert_eq!(status(5., 17.), Status::Ambiguous);
        assert_eq!(status(-255.8, -255.8), Status::Wrap);
        assert_eq!(status(-1., -2.), Status::Disagreement);
    }
}
