//! Station recordings and the delay model on the geocentric UTC grid.
use crate::{Context, Target, observer_of};
use doppio_core::{Epoch, Error, Result, Utc};
use doppio_fringe::fx::Input;
use doppio_io::{
    DelTable,
    baseband::Reader,
    experiment::{ClockEntry, Station},
    recording::Recording,
};
use std::fs::File;

fn bad(s: impl Into<String>) -> Error {
    Error::parse("station model", s)
}

/// A short uniformly sampled delay grid in seconds relative to the start of a run.
/// Only the geometric/media terms are interpolated. Clocks remain separate.
pub struct Model {
    first: f64,
    step: f64,
    knots: Vec<f64>,
}
impl Model {
    pub fn compute(ctx: &Context, station: &Station, target: &Target, start: Epoch<Utc>, seconds: f64) -> Result<Self> {
        if !(seconds > 0. && seconds <= 86400.) {
            return Err(bad("invalid model length"));
        }
        let obs = observer_of(ctx, station)?;
        let origin = ctx.geocenter();
        let knots = (-1..=seconds.ceil() as i32 + 1)
            .map(|i| {
                let d = ctx.delay(&origin, &obs, target, start.shift(i as f64), None)?;
                Ok(d.total)
            })
            .collect::<Result<_>>()?;
        Ok(Self { first: -1., step: 1., knots })
    }
    pub fn from_table(
        table: &DelTable,
        station: &str,
        scan: &str,
        source: &str,
        start: Epoch<Utc>,
        seconds: f64,
    ) -> Result<Self> {
        if !(seconds > 0. && seconds <= 86400.) {
            return Err(bad("invalid model length"));
        }
        if table.station != station {
            return Err(bad(format!("wrong station for {station} table")));
        }
        let mut blocks = table.scans.iter().filter(|b| {
            (b.scan.is_empty() || b.scan == scan)
                && b.source == source
                && b.len() >= 4
                && b.epoch(0) <= start
                && b.epoch(b.len() - 1) >= start.shift(seconds)
        });
        let b = blocks.next().ok_or_else(|| {
            bad(format!("{station}: no {scan}/{source} delay block covering interval with at least four rows"))
        })?;
        if blocks.next().is_some() {
            return Err(bad("ambiguous delay table"));
        }
        b.validate_rows()?;
        let step = b.time[1] - b.time[0];
        if step > 1.000001 || b.time.windows(2).any(|w| (w[1] - w[0] - step).abs() > 1e-8) {
            return Err(bad("need uniform delay rows at most one second apart"));
        }
        if b.phase.iter().any(|&p| p != 0.) || b.amplitude.iter().any(|&a| a != 1.) {
            return Err(bad("use plain delays without extra phase or amplitude correction"));
        }
        Ok(Self { first: b.epoch(0).since(start), step, knots: b.delay.clone() })
    }
    /// Four-point Lagrange interpolation, with one-sided stencils at scan edges.
    pub fn at(&self, seconds: f64) -> Result<f64> {
        let x = (seconds - self.first) / self.step;
        if !(0.0..=(self.knots.len() - 1) as f64).contains(&x) {
            return Err(bad("outside delay table"));
        }
        let j = (x as usize).saturating_sub(1).min(self.knots.len() - 4);
        let t = x - j as f64;
        let v = &self.knots[j..];
        // Newton forward differences keep the common delay out of high-order terms.
        let (a, b, c) = (v[1] - v[0], v[2] - v[1], v[3] - v[2]);
        Ok(v[0] + t * (a + (t - 1.) * 0.5 * ((b - a) + (t - 2.) / 3. * ((c - b) - (b - a)))))
    }
}
pub struct Stream {
    pub code: String,
    pub reader: Reader<File>,
    pub layout: Recording,
    pub model: Model,
    pub clock: Option<ClockEntry>,
    pub control_shift: i64,
}
pub struct Run {
    pub start: Epoch<Utc>,
    pub stations: Vec<Stream>,
}
impl Input for Run {
    fn read(&mut self, station: usize, first: i64, n: usize) -> Result<(Vec<f32>, Vec<bool>)> {
        let st = self.stations.get_mut(station).ok_or_else(|| bad("missing station"))?;
        let sample = first.checked_add(st.control_shift).ok_or_else(|| bad("time overflow"))?;
        let t = self.start.shift(sample as f64 / st.layout.rate as f64);
        let x = st.reader.read(st.layout.channel, t, n)?;
        Ok((x.values, x.valid))
    }
    fn delay(&self, station: usize, seconds: f64) -> Result<f64> {
        let st = self.stations.get(station).ok_or_else(|| bad("missing station"))?;
        Ok(st.model.at(seconds)? + st.clock.as_ref().map_or(0., |c| c.at(self.start.shift(seconds))))
    }
}

// A coherent integration needs a continuous transmitting clock even when a
// jump falls between two of the short Doppler counts. A reissued entry can
// describe exactly the same clock.
fn transmit_clock(station: &Station, start: Epoch<Utc>, end: Epoch<Utc>) -> Result<Option<ClockEntry>> {
    let initial = station.clock(start);
    for t in station.clocks.iter().filter_map(|c| c.valid_from).filter(|&t| start < t && t < end) {
        let value = |c: &ClockEntry| (c.at(t), c.rate);
        if initial.map_or((0., 0.), value) != station.clock(t).map_or((0., 0.), value) {
            return Err(bad(format!("{}: VEX clock change during transmission at {t}", station.code)));
        }
    }
    Ok(initial.copied())
}

/// Station-clock mean sky frequencies for equal contiguous Doppler counts.
/// Each interval is centered on its own receive epoch. Refuse any uncovered
/// interval rather than interpolating a carrier across a gap in the uplink.
/// For a two-way link, pass the station's VEX entry at reception to look up
/// its clock at transmission too. A custom clock applies to both legs and
/// `None` disables the station clock on both.
pub fn carrier(
    ctx: &Context,
    target: &Target,
    station: &Station,
    link: &crate::DopplerLink,
    clock: Option<&ClockEntry>,
    start: Epoch<Utc>,
    seconds: f64,
) -> Result<Vec<f64>> {
    if !(seconds > 0. && seconds <= 600.) {
        return Err(bad("invalid carrier interval"));
    }
    let mut rx = observer_of(ctx, station)?;
    if let Some(c) = clock {
        rx = rx.with_clock(c.offset, c.rate, c.epoch.unwrap_or(start));
    }
    let tx = crate::products::uplink_observers(ctx, link)?;
    let down = ctx.pointing(&rx, target, start, false)?.light_time.ok_or_else(|| bad("Doppler needs a body"))?;
    let counts = (seconds * 4.).ceil() as usize;
    let dt = seconds / counts as f64;
    let mut prev = None;
    let mut earlier = None;
    let vex = clock.filter(|c| station.clocks.contains(c) && station.clocks.iter().any(|e| e.valid_from.is_some()));
    (0..counts)
        .map(|i| {
            let t = start.shift((i as f64 + 0.5) * dt);
            let (sender, d) = crate::products::predict(ctx, link, &tx, &rx, target, down, t, Some(dt))?
                .ok_or_else(|| bad(format!("uplink gap at {t}")))?;
            if prev.replace(sender).is_some_and(|p| p != sender) {
                return Err(bad("split at uplink station change"));
            }
            // The sender is fixed throughout this integration. Solve both
            // boundaries once because light time varies across the exposure.
            if i == 0
                && sender != 0
                && tx[sender - 1].2.name == rx.name
                && let Some(clock) = vex
                && let Target::Body { worldline, .. } = target
            {
                let site = ctx.terrestrial(&rx);
                let sent = |utc: Epoch<Utc>| {
                    doppio_model::three_way(&site, worldline.as_ref(), &site, utc.to_tt()).map(|s| s.utc_tx())
                };
                let from = sent(start)?;
                let old = transmit_clock(station, from, sent(start.shift(seconds))?)?;
                if old.map_or(0., |c| c.rate) != clock.rate {
                    let mut emitter = rx.clone();
                    emitter.clock = old.map(|c| (c.offset, c.rate, c.epoch.unwrap_or(from)));
                    earlier = Some(emitter);
                }
            }
            if let (Some(emitter), crate::DopplerLink::Uplink { turnaround, .. }) = (&earlier, link) {
                let physical = crate::Link::ThreeWay { tx: emitter, uplink: tx[sender - 1].1, turnaround: *turnaround };
                return Ok(ctx.doppler(&rx, target, &physical, t, Some(dt))?.frequency);
            }
            Ok(d.frequency)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn cubic_and_no_extrapolation() {
        let f = |x: f64| 0.01 + 3e-7 * x - 2e-11 * x * x + 4e-13 * x * x * x;
        let m = Model { first: 0., step: 0.5, knots: (0..8).map(|i| f(i as f64 / 2.)).collect() };
        for t in [0., 0.125, 1.9, 3.49, 3.5] {
            assert!((m.at(t).unwrap() - f(t)).abs() < 1e-17)
        }
        assert!(m.at(-0.1).is_err() && m.at(3.51).is_err());
    }
}
