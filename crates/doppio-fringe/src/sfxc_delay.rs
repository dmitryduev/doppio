//! CPU reference for SFXC's 256-sample delay correction on a real USB recording.
//! Correct short blocks before the overlapping Hann transforms. The ordinary
//! FX integrator still selects the output band, forms baselines and normalizes.
use crate::fx::{self, Backend, Input, Setup, Visibility};
use doppio_core::{Error, Result};
use rustfft::{
    Fft, FftPlanner,
    num_complex::{Complex32, Complex64},
};
use std::{collections::VecDeque, f64::consts::TAU, sync::Arc};

const N: usize = 256;

fn bad(reason: &str) -> Error {
    Error::parse("SFXC delay correction", reason)
}

/// Like [fx::integrate], for contiguous data and integrations spanning whole
/// hops. A recorded USB may be reported as LSB via [Setup::reverse].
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
    progress: impl FnMut(f64) -> Result<()>,
) -> Result<Vec<Visibility>> {
    if setup.sign != 1 || setup.fft < 2 * N || !count.is_multiple_of(setup.fft / 2) {
        return Err(bad("need recorded USB, FFT ≥ 512 and a whole number of half-FFT hops"));
    }
    fx::validate(setup.fft, stations)?;
    let mut plan = FftPlanner::new();
    let mut corrected = Corrected {
        input,
        start,
        count: count as i64,
        slips: (0..stations).map(|_| Slips::default()).collect(),
        fs: setup.rate as f64,
        center: setup.edge + setup.rate as f64 / 4.,
        forward: plan.plan_fft_forward(N),
        inverse: plan.plan_fft_inverse(N),
    };
    fx::integrate_with_progress(&mut corrected, backend, setup, stations, start, count, progress)
}

struct Corrected<'a, I> {
    input: &'a mut I,
    start: i64,
    count: i64,
    slips: Vec<Slips>,
    fs: f64,
    center: f64,
    forward: Arc<dyn Fft<f32>>,
    inverse: Arc<dyn Fft<f32>>,
}

// Rotate by a linear phase in cycles. Accumulate in double precision so
// oscillator roundoff stays below one f32 ulp across the block.
fn rotate(x: &mut [Complex32], first: f64, step: f64) {
    let mut phase = Complex64::from_polar(1., TAU * first.fract());
    let delta = Complex64::from_polar(1., TAU * step);
    for z in x {
        *z *= Complex32::new(phase.re as f32, phase.im as f32);
        phase *= delta;
    }
}

// Integer slips travel between bytes of the dechannelized two-bit stream.
// Its clock advances by four samples per byte, even after a slip. Keep just
// the events needed for this batch and the hop shared with the next one.
#[derive(Default)]
struct Slips {
    initial: i64,
    current: i64,
    incoming: i64,
    cursor: i64,
    events: VecDeque<(i64, i64)>,
}

impl Slips {
    fn advance(&mut self, first: i64, end: i64, count: i64, shift: impl Fn(i64) -> Result<i64>) -> Result<()> {
        if self.cursor == 0 {
            // The initial byte already incorporates any slip in the first four samples.
            self.cursor = 4;
            self.initial = shift(self.cursor)?;
            self.current = self.initial;
            self.incoming = self.initial;
        }
        while self.cursor < count && self.cursor + self.initial - self.current < end + 4 {
            let stop = (self.cursor + N as i64 / 2).min(count);
            let next = shift(stop)?;
            if next != self.current {
                if (next - self.current).abs() != 1 {
                    return Err(bad("discontinuous delay"));
                }
                let (mut lo, mut hi) = (self.cursor, stop);
                while hi - lo > 1 {
                    let mid = (lo + hi) / 2;
                    if shift(mid)? == self.current {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                // Locate the containing byte on the original input grid,
                // then convert its start to a corrected output index.
                let byte_start = (hi + self.initial).div_euclid(4) * 4;
                self.events.push_back((byte_start - self.current, next));
                self.current = next;
            }
            self.cursor = stop;
        }
        while let Some(&(at, shift)) = self.events.front() {
            if at >= first {
                break;
            }
            self.incoming = shift;
            self.events.pop_front();
        }
        Ok(())
    }
}

impl<I: Input> Input for Corrected<'_, I> {
    fn delay(&self, _: usize, _: f64) -> Result<f64> {
        Ok(0.) // read() returns geocentric voltages, already fringe stopped.
    }

    fn read(&mut self, station: usize, first: i64, n: usize) -> Result<(Vec<f32>, Vec<bool>)> {
        let delay = |input: &I, i: i64| -> Result<f64> {
            let d = input.delay(station, (first as f64 + i as f64) / self.fs)?;
            if !d.is_finite() || d.abs() >= 2. {
                return Err(bad("invalid station delay"));
            }
            Ok(d)
        };
        let nearest = |d: f64| (d * self.fs + 0.5).floor() as i64;
        let mut d0 = delay(self.input, 0)?;
        let begin = first - self.start;
        let end = begin + n as i64;
        let slips = &mut self.slips[station];
        slips.advance(begin, end, self.count, |i| Ok(nearest(delay(self.input, i - begin)?)))?;
        let mut shift = slips.incoming;
        let mut changes = slips.events.iter().take_while(|&&(at, _)| at < end).peekable();
        let offset = changes.peek().filter(|p| p.0 == begin).map_or(shift, |p| p.1);
        let last = changes.clone().last().map_or(shift, |&(_, d)| d);
        let start = first.checked_add(offset).ok_or_else(|| bad("shift overflow"))?;
        let span = usize::try_from(n as i64 + last - offset)
            .ok()
            .filter(|&m| m <= 2 * n)
            .ok_or_else(|| bad("discontinuous delay"))?;
        let (x, mask) = self.input.read(station, start, span)?;
        if x.len() != span || mask.len() != span || mask.contains(&false) {
            return Err(bad("requires a continuous, valid recording"));
        }
        let mut out = vec![0.; n];
        let mut buf = [Complex32::default(); N];
        let mut scratch = vec![
            Complex32::default();
            self.forward.get_inplace_scratch_len().max(self.inverse.get_inplace_scratch_len())
        ];
        for (block, dst) in out.chunks_exact_mut(N).enumerate() {
            let i = block * N;
            let mid = delay(self.input, (i + N / 2) as i64)?;
            let d1 = delay(self.input, (i + N) as i64)?;
            let rate = (d1 - d0) * self.center / N as f64;
            if (d1 - d0).abs() * self.fs > 0.2 || !rate.is_finite() || rate.abs() >= 0.25 {
                return Err(bad("delay changes too fast across a block"));
            }
            for (j, z) in buf.iter_mut().enumerate() {
                let previous = shift;
                if let Some(&(_, next)) = changes.next_if(|p| p.0 == begin + (i + j) as i64) {
                    shift = next;
                }
                let index = ((i + j) as i64 + shift - offset) as usize;
                let v = *x.get(index).ok_or_else(|| bad("discontinuous delay"))?;
                // An increasing shift skips one voltage. A decreasing one
                // inserts zero instead of counting the same voltage twice.
                *z = Complex32::new(if shift < previous { 0. } else { v }, 0.);
            }
            self.forward.process_with_scratch(&mut buf, &mut scratch);
            // Analytic signal. DC and Nyquist have no mirrored partner.
            buf[0] *= 0.5;
            buf[N / 2] *= 0.5;
            buf[N / 2 + 1..].fill(Complex32::default());
            // Reference the fractional shift to band centre (fs/4), undoing
            // the centre phase of the full sample delay before mixing.
            let samples = mid * self.fs;
            let fraction = samples - nearest(mid) as f64;
            rotate(&mut buf[..=N / 2], -samples / 4., fraction / N as f64);
            self.inverse.process_with_scratch(&mut buf, &mut scratch);
            rotate(&mut buf, d0 * self.center, rate);
            d0 = d1;
            for (v, z) in dst.iter_mut().zip(&buf) {
                *v = z.re * (2. / N as f32);
            }
        }
        Ok((out, vec![true; n]))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn byte_positions_include_previous_slips_and_survive_overlap() {
        let shift = |i| {
            Ok(match i {
                ..1030 => -11,
                1030..3041 => -10,
                3041..5005 => -9,
                _ => -10,
            })
        };
        let mut s = Slips::default();
        s.advance(0, 2048, 6144, shift).unwrap();
        assert_eq!(s.events, [(1027, -10)]);
        s.advance(1024, 4096, 6144, shift).unwrap();
        assert_eq!(s.events, [(1027, -10), (3038, -9)]);
        s.advance(3072, 6144, 6144, shift).unwrap();
        assert_eq!(s.incoming, -9);
        assert_eq!(s.events, [(5001, -10)]);
    }

    #[test]
    fn falling_shift_on_the_first_sample_of_a_repeated_hop() {
        struct Slip;
        impl Input for Slip {
            fn delay(&self, _: usize, t: f64) -> Result<f64> {
                // fs = 1, nearest shift goes from zero to −1 at sample N.
                Ok(-0.5 + (N as f64 - 0.5 - t) * 1e-5)
            }
            fn read(&mut self, _: usize, _: i64, n: usize) -> Result<(Vec<f32>, Vec<bool>)> {
                Ok((vec![1.; n], vec![true; n]))
            }
        }
        let mut plan = FftPlanner::new();
        let mut x = Corrected {
            input: &mut Slip,
            start: 0,
            count: 3 * N as i64,
            slips: vec![Slips::default()],
            fs: 1.,
            center: 2.,
            forward: plan.plan_fft_forward(N),
            inverse: plan.plan_fft_inverse(N),
        };
        let (a, _) = x.read(0, 0, 2 * N).unwrap();
        let (b, _) = x.read(0, N as i64, 2 * N).unwrap();
        assert_eq!(a[N..], b[..N]);
    }
}
