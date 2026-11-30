//! Transmitter (uplink) frequency history: piecewise-linear ramps tagged in station UTC.

use crate::time::{Epoch, Utc};
use crate::{Error, Result};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RampSegment {
    pub start: Epoch<Utc>,
    pub end: Epoch<Utc>,
    /// Frequency at `start` [Hz].
    pub f0: f64,
    /// Ramp rate [Hz/s].
    pub rate: f64,
}

/// `f(t) = f0 + rate * (t - start)` on each segment; segments ascending and non-overlapping.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Ramp {
    segments: Vec<RampSegment>,
}

impl Ramp {
    pub fn new(segments: Vec<RampSegment>) -> Result<Self> {
        let ordered = segments.iter().all(|s| s.start < s.end) && segments.windows(2).all(|w| w[0].end <= w[1].start);
        if segments.is_empty() || !ordered {
            return Err(Error::parse("ramp table", "empty, unordered or overlapping segments"));
        }
        Ok(Ramp { segments })
    }
    /// An unramped carrier, valid at all epochs.
    pub fn constant(f: f64) -> Self {
        Ramp {
            segments: vec![RampSegment { start: Epoch::new(0, 0.0), end: Epoch::new(200_000, 0.0), f0: f, rate: 0.0 }],
        }
    }
    pub fn segments(&self) -> &[RampSegment] {
        &self.segments
    }
    fn segment(&self, t: Epoch<Utc>) -> Result<&RampSegment> {
        let i = self.segments.partition_point(|s| s.start <= t);
        match i.checked_sub(1).map(|i| &self.segments[i]) {
            Some(s) if t <= s.end => Ok(s),
            _ => Err(Error::out_of_range("ramp table", format!("no uplink frequency at {t}"))),
        }
    }
    /// Transmitted frequency [Hz] at station UTC `t`.
    pub fn freq(&self, t: Epoch<Utc>) -> Result<f64> {
        let s = self.segment(t)?;
        Ok(s.f0 + s.rate * t.since(s.start))
    }
    /// Transmitted cycles between `a` and `b` (exact integral of the piecewise-linear frequency).
    pub fn cycles(&self, a: Epoch<Utc>, b: Epoch<Utc>) -> Result<f64> {
        if b < a {
            return Ok(-self.cycles(b, a)?);
        }
        let (mut t, mut n) = (a, 0.0);
        loop {
            let s = self.segment(t)?;
            let stop = if b <= s.end { b } else { s.end };
            let (x0, x1) = (t.since(s.start), stop.since(s.start));
            n += s.f0 * (x1 - x0) + 0.5 * s.rate * (x1 * x1 - x0 * x0);
            if stop == b {
                return Ok(n);
            }
            // step into the next segment (segments must be contiguous over [a, b])
            let i = self.segments.partition_point(|x| x.start <= s.end);
            t = match self.segments.get(i.max(1) - 1) {
                Some(next) if next.start == s.end && next.start > s.start => next.start,
                _ => return Err(Error::out_of_range("ramp table", format!("gap after {}", s.end))),
            };
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ramp_integral() {
        let t0 = Epoch::<Utc>::from_ymd(2013, 12, 29, 0.0);
        let seg = |a: f64, b: f64, f0, rate| RampSegment { start: t0.shift(a), end: t0.shift(b), f0, rate };
        let r = Ramp::new(vec![seg(0.0, 100.0, 7.0e9, 2.0), seg(100.0, 300.0, 7.0e9 + 200.0, -1.0)]).unwrap();
        assert_eq!(r.freq(t0.shift(50.0)).unwrap(), 7.0e9 + 100.0);
        assert_eq!(r.freq(t0.shift(200.0)).unwrap(), 7.0e9 + 100.0);
        // integral over [50, 200]: 7e9*150 + int of the offsets
        let offs = (100.0 + 200.0) / 2.0 * 50.0 + (200.0 + 100.0) / 2.0 * 100.0;
        assert_eq!(r.cycles(t0.shift(50.0), t0.shift(200.0)).unwrap(), 7.0e9 * 150.0 + offs);
        assert!(r.freq(t0.shift(301.0)).is_err());
        assert_eq!(Ramp::constant(8.4e9).cycles(t0, t0.shift(2.0)).unwrap(), 16.8e9);
    }
}
