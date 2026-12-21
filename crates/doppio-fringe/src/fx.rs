//! Streaming FX correlation. One real Nyquist channel per station. Delay is
//! station arrival minus geocenter, including clock early, in seconds. Spectra
//! follow SFXC: first station times conjugate of second, ordered away from the LO.
use doppio_core::{Error, Result};
use rustfft::{Fft, FftPlanner, num_complex::Complex32};
use std::{f64::consts::TAU, sync::Arc};

fn bad(s: &str) -> Error {
    Error::parse("FX", s)
}

/// One integration on a sample grid common to all stations.
#[derive(Clone, Copy, Debug)]
pub struct Setup {
    pub rate: u32,
    pub edge: f64,
    /// +1 for recorded upper sideband, -1 for recorded lower.
    pub sign: i8,
    pub fft: usize,
    /// First RFFT bin to include. Request channels+1 bins, including both edges.
    pub first: usize,
    pub channels: usize,
    /// Produce the conjugate, reversed spectrum for an opposite-sideband output.
    pub reverse: bool,
}

#[derive(Debug, Clone)]
pub struct Visibility {
    pub pair: [usize; 2],
    pub spectrum: Vec<[f32; 2]>,
    pub windows: usize,
    pub total_windows: usize,
    /// Accepted windows times output channels, the weight SFXC reports. It
    /// counts FFT windows and does not count recorded samples.
    pub valid_samples: u64,
}
impl Visibility {
    /// Convert one solution into a lower-to-higher sky-frequency row, omitting
    /// the high edge. Negative-frequency baseband requires conjugation.
    pub fn spectra(&self, mid_mjd: f64, lower: bool) -> crate::Spectra {
        let nf = self.spectrum.len() - 1;
        let data = if lower {
            self.spectrum.iter().rev().take(nf).map(|x| [x[0], -x[1]]).collect()
        } else {
            self.spectrum[..nf].to_vec()
        };
        crate::Spectra {
            time_mjd: vec![mid_mjd],
            weight: vec![self.windows as f32 / self.total_windows as f32],
            nf,
            data,
        }
    }
}

/// A reader only has to provide a contiguous span on the common grid.
/// Negative offsets allow for stations ahead of the geocenter. The mask must
/// distinguish missing data from a valid sample with value zero.
/// Delays may include a whole-second clock step (e.g. GR035) plus
/// the geometric delay. Both paths require a magnitude below 2 s.
pub trait Input {
    fn read(&mut self, station: usize, first: i64, n: usize) -> Result<(Vec<f32>, Vec<bool>)>;
    fn delay(&self, station: usize, seconds: f64) -> Result<f64>;
}

/// The backend sees a batch of windowed, integer-aligned voltages. Phase and
/// phase slope are cycles and cycles/bin. Accumulation is in f64, including
/// autocorrelations over exactly the same valid transforms as each baseline.
pub trait Backend {
    fn shape(&self) -> (usize, usize);
    fn process(
        &mut self,
        samples: &[f32],
        phase: &[[f64; 2]],
        valid: &[bool],
        pairs: &[[usize; 2]],
        output: &mut [[f64; 4]],
    ) -> Result<()>;
    /// Stop the sky fringe inside a transform, referred to its center.
    fn process_with_rates(
        &mut self,
        samples: &[f32],
        phase: &[[f64; 2]],
        rates: &[f64],
        valid: &[bool],
        pairs: &[[usize; 2]],
        output: &mut [[f64; 4]],
    ) -> Result<()> {
        if rates.len() != phase.len() || rates.iter().any(|&v| v != 0.) {
            return Err(bad("backend does not support time-domain fringe rotation"));
        }
        self.process(samples, phase, valid, pairs, output)
    }
}

pub struct Cpu {
    fft: Arc<dyn Fft<f32>>,
    stations: usize,
}
impl Cpu {
    pub fn new(fft: usize, stations: usize) -> Result<Self> {
        validate(fft, stations)?;
        Ok(Self { fft: FftPlanner::new().plan_fft_forward(fft), stations })
    }
}
pub(crate) fn validate(fft: usize, stations: usize) -> Result<()> {
    if !fft.is_power_of_two()
        || !(16..=262144).contains(&fft)
        || !(2..=64).contains(&stations)
        || stations * (stations - 1) / 2 * (fft / 2 + 1) > 8_000_000
    {
        return Err(bad("expected 2–64 stations, FFT power of two in 16..262144 and at most 8 million baseline bins"));
    }
    Ok(())
}
pub(crate) fn validate_batch(
    fft: usize,
    stations: usize,
    samples: &[f32],
    phase: &[[f64; 2]],
    valid: &[bool],
    pairs: &[[usize; 2]],
    output: &[[f64; 4]],
) -> Result<usize> {
    let k = fft / 2 + 1;
    let m = phase.len() / stations;
    if m == 0
        || m > 128
        || phase.len() != m * stations
        || valid.len() != phase.len()
        || phase.iter().flatten().any(|x| !x.is_finite())
        || samples.len() != phase.len() * fft
        || pairs.iter().flatten().any(|&i| i >= stations)
        || pairs.len().checked_mul(k) != Some(output.len())
    {
        return Err(bad("inconsistent transform batch"));
    }
    Ok(m)
}
impl Backend for Cpu {
    fn shape(&self) -> (usize, usize) {
        (self.fft.len(), self.stations)
    }
    fn process(
        &mut self,
        samples: &[f32],
        phase: &[[f64; 2]],
        valid: &[bool],
        pairs: &[[usize; 2]],
        output: &mut [[f64; 4]],
    ) -> Result<()> {
        self.process_with_rates(samples, phase, &vec![0.; phase.len()], valid, pairs, output)
    }
    fn process_with_rates(
        &mut self,
        samples: &[f32],
        phase: &[[f64; 2]],
        rates: &[f64],
        valid: &[bool],
        pairs: &[[usize; 2]],
        output: &mut [[f64; 4]],
    ) -> Result<()> {
        if rates.len() != phase.len() || !rates.iter().all(|v| v.is_finite()) {
            return Err(bad("invalid rate vector"));
        }
        let n = self.fft.len();
        let k = n / 2 + 1;
        let m = validate_batch(n, self.stations, samples, phase, valid, pairs, output)?;
        let mut buf = vec![Complex32::default(); n * self.stations];
        let mut scratch = vec![Complex32::default(); self.fft.get_inplace_scratch_len()];
        for b in 0..m {
            for (a, volts) in buf.chunks_exact_mut(n).enumerate() {
                let row = a * m + b;
                if !valid[row] {
                    continue;
                }
                for (v, &x) in volts.iter_mut().zip(&samples[row * n..][..n]) {
                    *v = Complex32::new(x, 0.)
                }
                if rates[row] != 0. {
                    let angle = TAU * rates[row];
                    let step = Complex32::from_polar(1., angle as f32);
                    for (i, part) in volts.chunks_mut(32).enumerate() {
                        let offset = (i * 32) as f64 - 0.5 * (n - 1) as f64;
                        let mut rot = Complex32::from_polar(1., (angle * offset % TAU) as f32);
                        for x in part {
                            *x *= rot;
                            rot *= step;
                        }
                    }
                }
                self.fft.process_with_scratch(volts, &mut scratch);
                let [zero, slope] = phase[row];
                // Reset the oscillator frequently so no long f32 recurrence
                // contributes measurable phase drift at the top of the band.
                let step = Complex32::from_polar(1., (TAU * slope) as f32);
                for (i, part) in volts[..k].chunks_mut(32).enumerate() {
                    let mut rot = Complex32::from_polar(1., (TAU * (zero + (i * 32) as f64 * slope)) as f32);
                    for x in part {
                        *x *= rot;
                        rot *= step;
                    }
                }
            }
            for (&[a, d], acc) in pairs.iter().zip(output.chunks_exact_mut(k)) {
                if !(valid[a * m + b] && valid[d * m + b]) {
                    continue;
                }
                for (i, s) in acc.iter_mut().enumerate() {
                    let (x, y) = (buf[a * n + i], buf[d * n + i]);
                    let v = x * y.conj();
                    s[0] += v.re as f64;
                    s[1] += v.im as f64;
                    s[2] += x.norm_sqr() as f64;
                    s[3] += y.norm_sqr() as f64;
                }
            }
        }
        Ok(())
    }
}

#[cfg(feature = "cuda")]
impl Backend for crate::cuda::Cuda {
    fn shape(&self) -> (usize, usize) {
        self.dimensions()
    }
    fn process(
        &mut self,
        samples: &[f32],
        phase: &[[f64; 2]],
        valid: &[bool],
        pairs: &[[usize; 2]],
        output: &mut [[f64; 4]],
    ) -> Result<()> {
        crate::cuda::Cuda::process(self, samples, phase, valid, pairs, output)
    }

    fn process_with_rates(
        &mut self,
        samples: &[f32],
        phase: &[[f64; 2]],
        rates: &[f64],
        valid: &[bool],
        pairs: &[[usize; 2]],
        output: &mut [[f64; 4]],
    ) -> Result<()> {
        crate::cuda::Cuda::process_with_rates(self, samples, phase, rates, valid, pairs, output)
    }
}

struct Windows {
    samples: Vec<f32>,
    phases: Vec<[f64; 2]>,
    rates: Vec<f64>,
    valid: Vec<bool>,
}

fn run_batches(
    windows: usize,
    batch: usize,
    width: usize,
    mut prepare: impl FnMut(usize, Vec<f32>) -> Result<Windows> + Send,
    mut process: impl FnMut(&Windows) -> Result<()>,
) -> Result<()> {
    use std::sync::mpsc::sync_channel;

    if windows <= batch {
        return process(&prepare(0, vec![0.; windows * width])?);
    }
    // The producer prepares one batch ahead. Only the calling thread uses
    // the backend and sums batches, always in their original order.
    std::thread::scope(|scope| -> Result<()> {
        let (send, ready) = sync_channel(0);
        let (recycle, free) = sync_channel(2);
        let producer = std::thread::Builder::new().spawn_scoped(scope, move || -> Result<()> {
            let buffers = (0..2).map(|_| vec![0.; batch * width]).chain(free);
            for (base, buffer) in (0..windows).step_by(batch).zip(buffers) {
                if send.send(prepare(base, buffer)?).is_err() {
                    break;
                }
            }
            Ok(())
        })?;
        for w in ready {
            process(&w)?;
            // The producer can already be done when we return the last two buffers.
            let _ = recycle.send(w.samples);
        }
        producer.join().map_err(|_| bad("input thread panicked"))?
    })
}

/// Correlate all baselines over one interval, independently excluding bad
/// windows. Multi-batch integrations prepare the next batch on a scoped
/// input thread, with at most two voltage buffers. If the backend fails,
/// the call waits for any in-flight read to finish.
/// Hann analysis with half-overlap, no samples borrowed across integrations.
pub fn integrate(
    input: &mut (impl Input + Send),
    backend: &mut dyn Backend,
    setup: Setup,
    stations: usize,
    start: i64,
    count: usize,
) -> Result<Vec<Visibility>> {
    integrate_with_progress(input, backend, setup, stations, start, count, |_| Ok(()))
}

/// Like [integrate], reporting the processed fraction after each backend batch on the calling thread.
pub fn integrate_with_progress(
    input: &mut (impl Input + Send),
    backend: &mut dyn Backend,
    setup: Setup,
    stations: usize,
    start: i64,
    count: usize,
    mut progress: impl FnMut(f64) -> Result<()>,
) -> Result<Vec<Visibility>> {
    let Setup { rate, edge, sign, fft: n, first, channels, reverse } = setup;
    validate(n, stations)?;
    if backend.shape() != (n, stations)
        || start.checked_add_unsigned(count as u64).is_none()
        || !matches!(sign, 1 | -1)
        || rate == 0
        || !edge.is_finite()
        || edge <= 0.
        || channels < 8
        || first > n / 2
        || channels > n / 2 - first
        || count < n
        || count > i64::MAX as usize / 2
    {
        return Err(bad("invalid sample rate, frequency, sub-band or integration length"));
    }
    let (hop, k, fs) = (n / 2, n / 2 + 1, rate as f64);
    let pairs: Vec<_> = (0..stations).flat_map(|a| (a + 1..stations).map(move |b| [a, b])).collect();
    let win: Vec<_> = (0..n).map(|i| (0.5 - 0.5 * (TAU * i as f64 / (n - 1) as f64).cos()) as f32).collect();
    // Keep the mean window center within half a sample of the requested
    // midpoint even when the exposure ends on a partial hop.
    let margin = ((count - n) % hop) / 2;
    let nw = 1 + (count - n) / hop;
    let mut sums = vec![[0.; 4]; k * pairs.len()];
    let mut good = vec![0usize; pairs.len()];
    // Limit host staging even for long, high-resolution integrations.
    let batch = (8_388_608 / (stations * n)).clamp(1, 128);
    let all_valid = vec![true; n];
    let prepare = |base: usize, mut samples: Vec<f32>| -> Result<Windows> {
        let m = batch.min(nw - base);
        samples.truncate(stations * m * n);
        let mut offsets = vec![0i64; m];
        let mut phases = vec![[0.; 2]; stations * m];
        let mut valid = vec![false; stations * m];
        let mut rates = vec![0.; stations * m];
        for a in 0..stations {
            for (b, off) in offsets.iter_mut().enumerate() {
                let idx = start
                    .checked_add((margin + (base + b) * hop) as i64)
                    .ok_or_else(|| bad("sample index overflow"))?;
                let t = (idx as f64 + 0.5 * (n - 1) as f64) / fs;
                let delay = input.delay(a, t)?;
                if !delay.is_finite() || delay.abs() >= 2. {
                    return Err(bad("invalid station delay"));
                }
                // Differentiate arrival time w.r.t. station time. Mixing at
                // the selected passband center bounds differential smearing.
                let d0 = input.delay(a, idx as f64 / fs)?;
                let d1 = input.delay(a, (idx as f64 + (n - 1) as f64) / fs)?;
                let drift = (d1 - d0) * fs / (n - 1) as f64;
                let center = sign as f64 * edge + fs * (first as f64 + 0.5 * channels as f64) / n as f64;
                rates[a * m + b] = center / fs * drift / (1. + drift);
                if !drift.is_finite() || drift.abs() * channels as f64 > 0.2 || rates[a * m + b].abs() >= 0.25 {
                    return Err(bad("delay changes too fast across an FFT, use fewer channels"));
                }
                let shift = (delay * fs).round();
                // Center of the actual integer-shifted sample window.
                let delay = delay + (shift / fs - delay) * drift / (1. + drift);
                *off = idx.checked_add(shift as i64).ok_or_else(|| bad("shift overflow"))?;
                phases[a * m + b] = [(sign as f64 * edge * delay).fract(), (delay * fs - shift) / n as f64];
            }
            let first_sample = offsets[0];
            let span = offsets[m - 1]
                .checked_sub(first_sample)
                .and_then(|s| usize::try_from(s).ok())
                .and_then(|s| s.checked_add(n))
                .filter(|&s| s <= 2 * m * n)
                .ok_or_else(|| bad("discontinuous delay model"))?;
            let (x, mask) = input.read(a, first_sample, span)?;
            if x.len() != span || mask.len() != span {
                return Err(bad("short input block"));
            }
            for (b, &off) in offsets.iter().enumerate() {
                let i = usize::try_from(off.checked_sub(first_sample).ok_or_else(|| bad("offset overflow"))?)
                    .ok()
                    .filter(|&v| v <= span - n)
                    .ok_or_else(|| bad("nonmonotone delay"))?;
                let row = a * m + b;
                let dst = &mut samples[row * n..][..n];
                // A slice comparison checks the whole mask a word at a time.
                if mask[i..i + n] != all_valid[..] {
                    dst.fill(0.);
                    continue;
                }
                valid[row] = true;
                for ((v, &raw), &w) in dst.iter_mut().zip(&x[i..i + n]).zip(&win) {
                    *v = raw * w;
                }
            }
        }
        Ok(Windows { samples, phases, rates, valid })
    };
    let mut completed = 0;
    let process = |w: &Windows| {
        let valid = &w.valid;
        let m = valid.len() / stations;
        for (g, &[a, b]) in good.iter_mut().zip(&pairs) {
            *g += (0..m).filter(|&i| valid[a * m + i] && valid[b * m + i]).count();
        }
        backend.process_with_rates(&w.samples, &w.phases, &w.rates, valid, &pairs, &mut sums)?;
        completed += m;
        progress(completed as f64 / nw as f64)
    };
    run_batches(nw, batch, stations * n, prepare, process)?;
    let mut out = Vec::new();
    for ((pair, windows), acc) in pairs.into_iter().zip(good).zip(sums.chunks_exact(k)) {
        let pass = &acc[first..=first + channels];
        let norm =
            (pass.iter().map(|x| x[2]).sum::<f64>() * pass.iter().map(|x| x[3]).sum::<f64>()).sqrt() / channels as f64;
        if !norm.is_finite() || norm <= 0. {
            return Err(Error::Missing(format!("no common usable signal for station indices {pair:?}")));
        }
        let spectrum = (0..=channels)
            .map(|j| {
                let s = pass[if reverse { channels - j } else { j }];
                [(s[0] / norm) as f32, ((if reverse { -s[1] } else { s[1] }) / norm) as f32]
            })
            .collect();
        out.push(Visibility {
            pair,
            spectrum,
            windows,
            total_windows: nw,
            valid_samples: windows as u64 * channels as u64,
        });
    }
    Ok(out)
}
