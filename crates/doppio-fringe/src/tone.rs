//! Coherent narrow-band detection. Signed baseband (sky minus LO) produces
//! sky-sense complex voltages for either sideband. All oscillator epochs are
//! local to one integration, with phase referred to its geocentric midpoint.
use crate::fx::Input;
use doppio_core::{Error, Result};
use rustfft::{FftPlanner, num_complex::Complex64 as C};
use std::f64::consts::{LN_2, TAU};
fn bad(x: &str) -> Error {
    Error::parse("carrier", x)
}

pub const DECIMATED: u32 = 2000;
/// Integrate-and-dump a second time to 20 complex samples per second.
const SECOND: usize = 100;

#[derive(Clone, Copy)]
pub struct Band {
    pub edge: f64,
    pub rate: u32,
    pub sign: i8,
}
/// Mean sky frequencies for equal count intervals on the station time grid.
pub struct Track {
    dt: f64,
    edge: f64,
    drift: Vec<f64>,
    base: Vec<f64>,
    integral: Vec<f64>,
}
impl Track {
    pub fn new(band: Band, seconds: f64, means: &[f64]) -> Result<Self> {
        let valid = seconds > 0.
            && seconds <= 600.
            && matches!(band.sign, -1 | 1)
            && band.rate.is_multiple_of(DECIMATED)
            && band.rate >= 2 * DECIMATED
            && band.edge.is_finite()
            && band.edge > 0.;
        if !valid || means.is_empty() {
            return Err(bad("invalid band, duration or empty Doppler track"));
        }
        let dt = seconds / means.len() as f64;
        let base: Vec<_> = means.iter().map(|f| f - band.edge).collect();
        let mut drift = Vec::new();
        let mut integral = vec![0.];
        let mut sum = 0.;
        for (i, &f) in base.iter().enumerate() {
            let a = i.saturating_sub(1);
            let b = (i + 1).min(base.len() - 1);
            let slope = if a == b { 0. } else { (base[b] - base[a]) / ((b - a) as f64 * dt) };
            // Guard against the conjugate image crossing the low-pass band.
            for x in [-0.5, 0.5] {
                let hz = (f + x * dt * slope) * band.sign as f64;
                if !(hz > 1000. && hz < 0.5 * band.rate as f64 - 1000.) {
                    return Err(bad("predicted carrier outside usable recorded band"));
                }
            }
            sum = (sum + f * dt).fract();
            integral.push(sum);
            drift.push(slope);
        }
        Ok(Self { dt, edge: band.edge, drift, base, integral })
    }
    // A linear frequency in each count, with the measured mean preserved
    // exactly. At a boundary the accumulated oscillator phase is continuous.
    fn at(&self, t: f64) -> (f64, f64) {
        let i = ((t / self.dt) as usize).min(self.base.len() - 1);
        let u = t - self.dt * i as f64;
        let f = self.base[i];
        let d = self.drift[i];
        ((self.integral[i] + u * (f + 0.5 * (u - self.dt) * d)).fract(), f + (u - 0.5 * self.dt) * d)
    }
}

#[derive(Debug, Clone)]
pub struct Detection {
    pub hz: f64,
    pub phase: f64,
    pub snr: f64,
    pub corrected_snr: f64,
    pub trials: usize,
    pub valid: usize,
}
/// Estimate a coherent line using a Hann taper and fourfold interpolated DFT.
/// SNR assumes circular complex Gaussian background with locally white power.
/// The reported radius after a Bonferroni correction is a diagnostic, not a
/// calibrated false-alarm probability for RFI, coloured noise or small samples.
fn detect(x: &[Option<C>], rate: f64) -> Result<Detection> {
    let n = x.len();
    let valid = x.iter().flatten().count();
    if n < 20 || valid < n.div_ceil(2) {
        return Err(bad("need >=20 samples and >=50% valid coverage"));
    }
    let trials = 4 * n;
    let mut y = vec![C::default(); trials];
    for (i, s) in x.iter().enumerate() {
        let w = 0.5 - 0.5 * (TAU * (i as f64 + 0.5) / n as f64).cos();
        y[i] = s.unwrap_or_default() * w;
    }
    FftPlanner::new().plan_fft_forward(trials).process(&mut y);
    let k = (0..trials).max_by(|&a, &b| y[a].norm_sqr().total_cmp(&y[b].norm_sqr())).unwrap();
    let mut off: Vec<_> = (0..trials)
        .step_by(4)
        .filter(|j| {
            let delta = k.abs_diff(*j);
            delta.min(trials - delta) > 12
        })
        .map(|i| y[i].norm_sqr())
        .collect();
    let mid = off.len() / 2;
    let noise = *off.select_nth_unstable_by(mid, f64::total_cmp).1 / LN_2;
    if !(noise.is_finite() && noise > 0.) {
        return Err(bad("no noise estimate for carrier search"));
    }
    let (l, c, r) = (y[(k + trials - 1) % trials].norm(), y[k].norm(), y[(k + 1) % trials].norm());
    let eps = if l + r < 2. * c { (0.5 * (l - r) / (l + r - 2. * c)).clamp(-0.5, 0.5) } else { 0. };
    let bin = (k as f64 + eps + 0.5 * trials as f64).rem_euclid(trials as f64) - 0.5 * trials as f64;
    let freq = bin * rate / trials as f64;
    let mut peak = C::default();
    for (i, s) in x.iter().enumerate() {
        let center = i as f64 + 0.5;
        let w = 0.5 - 0.5 * (TAU * center / n as f64).cos();
        peak += s.unwrap_or_default() * C::from_polar(w, -TAU * freq * ((center - 0.5 * n as f64) / rate));
    }
    let snr = (2. * peak.norm_sqr() / noise).sqrt();
    let corrected_snr = (snr * snr - 2. * (trials as f64).ln()).max(0.).sqrt();
    Ok(Detection { hz: freq, phase: peak.arg(), snr, corrected_snr, trials, valid })
}

pub struct Line {
    pub sky_hz: f64,
    pub peak: Detection,
    volts: Vec<Option<C>>,
}
impl Line {
    /// Cross-multiply simultaneous narrow-band samples, preserving the time
    /// grid even if the two stations lost different frames.
    pub fn cross(&self, b: &Self) -> Result<Detection> {
        if self.volts.len() != b.volts.len() {
            return Err(bad("incompatible station intervals"));
        }
        let products: Vec<_> =
            self.volts.iter().zip(&b.volts).map(|(&x, &y)| x.zip(y).map(|(u, v)| u * v.conj())).collect();
        detect(&products, DECIMATED as f64 / SECOND as f64)
    }
}
/// The track covers the station interval starting at geocentric start + D(mid).
/// Keep a fixed sample shift over this interval: the 2 kHz stream is used
/// only for station spectra. Baselines use the much narrower second filter.
pub fn extract(
    input: &mut impl Input,
    station: usize,
    band: Band,
    start: i64,
    count: usize,
    means: &[f64],
) -> Result<Line> {
    let fs = band.rate as f64;
    let seconds = count as f64 / fs;
    let track = Track::new(band, seconds, means)?;
    let q = (band.rate / DECIMATED) as usize;
    if !count.is_multiple_of(q * SECOND) || seconds < 1. {
        return Err(bad("need 1–600 s in multiples of 50 ms"));
    }
    let delay = input.delay(station, start as f64 / fs + seconds / 2.)?;
    if !delay.is_finite() || delay.abs() >= 2. {
        return Err(bad("invalid station delay"));
    }
    let shift = (delay * fs).round() as i64;
    let first = start.checked_add(shift).ok_or_else(|| bad("shift overflow"))?;
    let offset = shift as f64 / fs - delay;
    let (middle, base) = track.at(seconds / 2.);
    let reference = (middle + track.edge * delay).fract();
    let blocks = count / q;
    let mut samples = Vec::with_capacity(blocks);
    let batch = (524288 / q).max(1);
    for block in (0..blocks).step_by(batch) {
        let n = (blocks - block).min(batch) * q;
        let pos = first.checked_add((block * q) as i64).ok_or_else(|| bad("sample overflow"))?;
        let (x, mask) = input.read(station, pos, n)?;
        if x.len() != n || mask.len() != n {
            return Err(bad("short carrier block"));
        }
        for (j, (data, bits)) in x.chunks_exact(q).zip(mask.chunks_exact(q)).enumerate() {
            if bits.contains(&false) {
                samples.push(None);
                continue;
            }
            // Tangent oscillator at the centre of each 0.5 ms boxcar.
            // Re-anchor in f64 every block to limit phase error.
            let half = (q - 1) as f64 / 2.;
            let t = (((block + j) * q) as f64 + half) / fs + offset;
            let (cycles, hz) = track.at(t);
            let step = C::from_polar(1., -TAU * hz / fs);
            let mut rot = C::from_polar(1., TAU * (reference - cycles + half * hz / fs).fract());
            let mut sum = C::default();
            for &v in data {
                sum += rot * v as f64;
                rot *= step;
            }
            samples.push(Some(sum / q as f64));
        }
    }
    let peak = detect(&samples, DECIMATED as f64)?;
    let volts = samples
        .chunks_exact(SECOND)
        .map(|part| {
            let n = part.iter().flatten().count();
            // Cross only complete boxes. Two stations can otherwise have valid
            // averages covering disjoint parts of one 50 ms interval.
            (n == SECOND).then(|| part.iter().flatten().sum::<C>() / n as f64)
        })
        .collect();
    Ok(Line { sky_hz: base + band.edge, peak, volts })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn phase_is_continuous_across_counts() {
        let b = Band { edge: 8.4e9, rate: 32000000, sign: 1 };
        let means = [8401000000.25, 8401000000.75, 8401000001.25, 8401000001.75];
        let t = Track::new(b, 1., &means).unwrap();
        for u in [0., 0.2499999999, 0.25, 0.75, 1.] {
            let (cycles, f) = t.at(u);
            let error = cycles - (1e6 * u + u * u);
            assert!((error - error.round()).abs() < 1e-8 && (f - 1e6 - 2. * u).abs() < 1e-8);
        }
        for f in [b.edge, b.edge - 4000., f64::NAN, b.edge + 16e6] {
            assert!(Track::new(b, 1., &[f]).is_err());
        }
        assert!(Track::new(Band { rate: 32001, ..b }, 1., &means).is_err());
    }
    #[test]
    fn reject_missing_or_null_signal() {
        assert!(detect(&[None; 40], 20.).is_err());
        assert!(detect(&[Some(C::default()); 40], 20.).is_err());
    }
}
