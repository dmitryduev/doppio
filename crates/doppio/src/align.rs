//! What [`crate::phaseref`] needs to fit the bands and the hands of a station together: the
//! grid that holds the channels of several bands, the alignment of bands and hands on a bright
//! source, and the figure that says whether they then add up.
//!
//! A correlator's file has every band and hand of a station at a phase and a delay of its own:
//! local oscillators, filters, cables. These are properties of the electronics, the same
//! whatever the station looks at, and a scan on a source that is detected in every band and hand
//! measures them ([`Alignment`]). What is left after they are taken out is common to all: one
//! phase at one frequency, one delay across everything, one rate ([`doppio_fringe::antenna`]
//! on a [`Group`]).

use std::f64::consts::{PI, TAU};

use doppio_core::{Error, Result};
use doppio_fringe::antenna::{Outcome, Solution};
use doppio_image::Complex;
use doppio_io::idi::Band;

/// What is fitted together.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Combine {
    /// Every band on its own, in one hand.
    #[default]
    None,
    /// RR and LL of each band.
    Hands,
    /// All bands of one hand.
    Bands,
    /// All bands of both hands.
    All,
}

impl Combine {
    pub const ALL: [Combine; 4] = [Combine::None, Combine::Hands, Combine::Bands, Combine::All];

    pub fn name(self) -> &'static str {
        match self {
            Combine::None => "none",
            Combine::Hands => "hands",
            Combine::Bands => "bands",
            Combine::All => "all",
        }
    }

    pub fn parse(text: &str) -> Option<Combine> {
        Combine::ALL.into_iter().find(|c| c.name().eq_ignore_ascii_case(text.trim()))
    }

    pub fn hands(self) -> bool {
        matches!(self, Combine::Hands | Combine::All)
    }

    pub fn bands(self) -> bool {
        matches!(self, Combine::Bands | Combine::All)
    }
}

/// The most cells a grid of bands may have.
const MAX_CELLS: usize = 1 << 16;

/// A channel may sit this far from the grid, in channels: 2 deg of phase at the largest delay
/// the channels can hold.
const OFF_GRID: f64 = 0.01;

/// Bands that are fitted together: their channels on one grid of evenly spaced frequencies.
#[derive(Clone, Debug, PartialEq)]
pub struct Group {
    /// The bands, as indexes into the bands that were read.
    pub bands: Vec<usize>,
    /// The frequencies of the grid [Hz], ascending.
    pub freq: Vec<f64>,
    /// For each of `bands`, the cell of the grid that each stored channel falls in.
    pub cell: Vec<Vec<usize>>,
}

impl Group {
    /// The grid of the bands `which` of `bands`, each of `n_chan` channels. An error where their
    /// channels differ in width or do not fall on one grid.
    pub fn new(bands: &[Band], which: &[usize], n_chan: usize) -> Result<Group> {
        let refuse = |detail: String| Err(Error::out_of_range("bands fitted together", detail));
        let Some(&first) = which.first() else { return refuse("no band".into()) };
        let step = bands[first].ch_width;
        if step.is_nan() || step <= 0.0 || n_chan == 0 {
            return refuse("channels without a width".into());
        }
        let lowest = which
            .iter()
            .flat_map(|b| [bands[*b].channel(0), bands[*b].channel(n_chan - 1)])
            .fold(f64::INFINITY, f64::min);
        let mut cell = Vec::new();
        let mut cells = 0;
        for &b in which {
            if (bands[b].ch_width - step).abs() > 1e-6 * step {
                return refuse(format!(
                    "channels of {:.6} and of {:.6} MHz: bands are fitted together on one grid of channels; \
                     --band takes those of one width",
                    step / 1e6,
                    bands[b].ch_width / 1e6
                ));
            }
            let mut of_band = Vec::with_capacity(n_chan);
            for chan in 0..n_chan {
                let at = (bands[b].channel(chan) - lowest) / step;
                if (at - at.round()).abs() > OFF_GRID {
                    return refuse(format!(
                        "the band at {:.6} MHz is {:.3} of a channel off the grid of the band at {:.6} MHz: \
                         bands are fitted together on one grid of channels; --band takes those that fall on one",
                        bands[b].freq / 1e6,
                        (at - at.round()).abs(),
                        bands[first].freq / 1e6
                    ));
                }
                of_band.push(at.round() as usize);
                cells = cells.max(at.round() as usize + 1);
            }
            cell.push(of_band);
        }
        if cells > MAX_CELLS {
            return refuse(format!(
                "{cells} channels of {:.3} kHz from the lowest band to the highest, more than {MAX_CELLS}: \
                 --band takes bands that are closer together",
                step / 1e3
            ));
        }
        Ok(Group { bands: which.to_vec(), freq: (0..cells).map(|k| lowest + step * k as f64).collect(), cell })
    }

    /// The frequency the phases of the group are at [Hz]: the middle of its grid.
    pub fn reference_frequency(&self) -> f64 {
        (self.freq[0] + self.freq[self.freq.len() - 1]) / 2.0
    }

    /// Whether the grid has cells that no band fills between cells that one does: a delay is then
    /// ambiguous by one over the spacing of the bands until each band's own delay settles it.
    pub fn gapped(&self) -> bool {
        let mut filled = vec![false; self.freq.len()];
        self.cell.iter().flatten().for_each(|c| filled[*c] = true);
        filled.iter().any(|f| !*f)
    }
}

/// The groups that `combine` makes of `bands`: one of all, or one of each.
pub fn groups(bands: &[Band], n_chan: usize, combine: Combine) -> Result<Vec<Group>> {
    if combine.bands() {
        Ok(vec![Group::new(bands, &(0..bands.len()).collect::<Vec<_>>(), n_chan)?])
    } else {
        (0..bands.len()).map(|b| Group::new(bands, &[b], n_chan)).collect()
    }
}

/// The largest phase [rad] that the ionosphere leaves across a span of `span` Hz about `freq`
/// Hz once a phase and a delay are fitted, per TEC unit of electrons along the line of sight
/// that the calibrator sees and the alignment scan did not. The phase of the ionosphere goes as
/// `1 / nu`; a phase and a delay take its value and its slope, and its curvature stays:
/// `(K / nu) (span / nu)^2 / 6` at the edges, with `K / nu` = 8.45e9 / nu rad per TEC unit.
pub fn dispersive_residual(freq: f64, span: f64) -> f64 {
    8.447e9 / freq * (span / freq).powi(2) / 6.0
}

/// One measurement of a station in one band and hand on the bright source: what its electronics
/// add there, against the reference station and apart from what all bands and hands share.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Offset {
    /// The epoch [s] and the scan (an index into [`Alignment::scans`]).
    pub time: f64,
    pub scan: usize,
    /// Phase [rad] at the middle of the band, within `-pi..pi`, and delay [s].
    pub phase: f64,
    pub delay: f64,
    pub sigma_phase: f64,
    pub sigma_delay: f64,
}

/// A change of an alignment between two scans that is more than their errors allow.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Moved {
    pub station: usize,
    /// Hand (an index into the hands read) and band (into the bands read).
    pub hand: usize,
    pub band: usize,
    /// The two epochs [s].
    pub from: f64,
    pub to: f64,
    /// The change of phase [rad] and of delay [s], and the larger of the two in their errors.
    pub phase: f64,
    pub delay: f64,
    pub sigmas: f64,
}

/// The alignment of the bands and hands of every station against the reference station.
#[derive(Clone, Debug, PartialEq)]
pub struct Alignment {
    /// The source it was measured on, and whether it was chosen (not named).
    pub source: String,
    pub chosen: bool,
    pub reference: usize,
    /// First and last time [s] of the scans that gave a measurement.
    pub scans: Vec<(f64, f64)>,
    pub hands: usize,
    pub bands: usize,
    /// `offsets[(station * hands + hand) * bands + band]`, in time order.
    pub offsets: Vec<Vec<Offset>>,
    /// Scans that a station is solved in and that were not used for it: a station, and the first
    /// and last time [s] of a scan that has none of the bands and hands of its scans before, so
    /// that nothing ties the two together.
    pub left_out: Vec<(usize, (f64, f64))>,
}

/// The change of one band and hand from a scan to the next, for [`line`]: where it is in
/// frequency (`2 pi` times its distance from the middle of the bands), the changes of its phase
/// [rad] and delay [s], and the weights of the two (one over the variances).
#[derive(Clone, Copy, Debug)]
struct Change {
    x: f64,
    phase: f64,
    delay: f64,
    weight: f64,
    weight_delay: f64,
}

/// The slope of the line is looked for this many of its standard deviations to either side of
/// what the delays give.
const SLOPE_SIGMAS: f64 = 6.0;

/// The level [rad] and the slope [s] of the line that the phase changes are on, as
/// [`Alignment::settle`] says; `None` without changes.
fn line(changes: &[Change]) -> Option<(f64, f64)> {
    let total: f64 = changes.iter().map(|c| c.weight).sum();
    let total_delay: f64 = changes.iter().map(|c| c.weight_delay).sum();
    if changes.is_empty() || total.is_nan() || total <= 0.0 || total_delay.is_nan() || total_delay <= 0.0 {
        return None;
    }
    // what the delays say of the slope: they change by its opposite
    let expected = -changes.iter().map(|c| c.weight_delay * c.delay).sum::<f64>() / total_delay;
    let sigma = (1.0 / total_delay).sqrt();
    let mean = changes.iter().map(|c| c.weight * c.x).sum::<f64>() / total;
    let reach = changes.iter().map(|c| (c.x - mean).abs()).fold(0.0, f64::max);
    let sum = |slope: f64| -> Complex<f64> {
        changes.iter().map(|c| Complex::from_polar(c.weight, c.phase - slope * (c.x - mean))).sum()
    };
    let merit = |slope: f64| sum(slope).norm() - 0.5 * ((slope - expected) / sigma).powi(2);
    // steps of a twentieth of a turn at the outermost band
    let mut slope = expected;
    if reach > 0.0 {
        let step = TAU / 20.0 / reach;
        let half = ((SLOPE_SIGMAS * sigma / step).ceil() as usize).min(100_000);
        let tried = (0..=2 * half).map(|k| expected + (k as f64 - half as f64) * step);
        slope = tried.max_by(|a, b| merit(*a).total_cmp(&merit(*b))).unwrap_or(expected);
    }
    // from there, least squares on what is left, with the slope of the delays as one more point
    let mut level = sum(slope).arg();
    for _ in 0..3 {
        let (mut n, mut sx, mut sxx, mut sy, mut sxy) = (0.0, 0.0, 1.0 / (sigma * sigma), 0.0, 0.0);
        sxy += (expected - slope) / (sigma * sigma);
        for c in changes {
            let (x, y) = (c.x - mean, wrap(c.phase - level - slope * (c.x - mean)));
            (n, sx, sxx, sy, sxy) =
                (n + c.weight, sx + c.weight * x, sxx + c.weight * x * x, sy + c.weight * y, sxy + c.weight * x * y);
        }
        let more = (sxy - sx * sy / n) / (sxx - sx * sx / n);
        (level, slope) = (level + (sy - more * sx) / n, slope + more);
    }
    Some((level - slope * mean, slope))
}

/// A station, a scan of the alignment, and the bands and hands `(hand, band)` that the station has
/// no measurement of in it: [`Alignment::missed`].
pub type Missed = (usize, usize, Vec<(usize, usize)>);

/// Bring an angle to `-pi..pi`.
pub fn wrap(x: f64) -> f64 {
    (x + PI).rem_euclid(TAU) - PI
}

/// The error of an alignment phase [rad] at which a band and hand counts half in
/// [`Alignment::worth`]: 6 deg, which costs half a percent of the amplitude of a sum.
pub const WORTH_SIGMA: f64 = 0.1;

/// The calibrator itself is aligned on only where it is worth this much more than any other
/// source: on it the alignment is fitted to the data that [`coherence`] is then measured on,
/// which is 1 whatever the alignment is worth on another source.
pub const CALIBRATOR_HANDICAP: f64 = 0.9;

/// A change of an alignment is reported from this many of its standard deviations.
pub const MOVED_SIGMAS: f64 = 3.0;

impl Alignment {
    pub fn index(&self, station: usize, hand: usize, band: usize) -> usize {
        (station * self.hands + hand) * self.bands + band
    }

    /// The measurements of a station in a band and hand.
    pub fn of(&self, station: usize, hand: usize, band: usize) -> &[Offset] {
        &self.offsets[self.index(station, hand, band)]
    }

    /// Phase [rad], delay [s] and their errors of a station in a band and hand at `time`: between
    /// two measurements a line from one to the other (the phase by the shorter way round),
    /// before the first and after the last what that one gave. The reference station is zero.
    /// `None` for a station that was never measured there.
    pub fn at(&self, station: usize, hand: usize, band: usize, time: f64) -> Option<[f64; 4]> {
        if station == self.reference {
            return Some([0.0; 4]);
        }
        let points = self.of(station, hand, band);
        let (first, last) = (points.first()?, points.last()?);
        let one = |p: &Offset| [p.phase, p.delay, p.sigma_phase, p.sigma_delay];
        if time <= first.time {
            return Some(one(first));
        }
        if time >= last.time {
            return Some(one(last));
        }
        let k = points.partition_point(|p| p.time <= time);
        let (a, b) = (&points[k - 1], &points[k]);
        let x = (time - a.time) / (b.time - a.time);
        Some([
            a.phase + x * wrap(b.phase - a.phase),
            a.delay + x * (b.delay - a.delay),
            ((1.0 - x) * a.sigma_phase).hypot(x * b.sigma_phase),
            ((1.0 - x) * a.sigma_delay).hypot(x * b.sigma_delay),
        ])
    }

    /// What [`Alignment::at`] is made of: for each of up to two measurements its index into
    /// [`Alignment::of`] and its share.
    pub fn shares(&self, station: usize, hand: usize, band: usize, time: f64) -> Option<[(usize, f64); 2]> {
        if station == self.reference {
            return None;
        }
        let points = self.of(station, hand, band);
        let (first, last) = (points.first()?, points.last()?);
        if time <= first.time {
            return Some([(0, 1.0), (0, 0.0)]);
        }
        if time >= last.time {
            return Some([(points.len() - 1, 1.0), (0, 0.0)]);
        }
        let k = points.partition_point(|p| p.time <= time);
        let x = (time - points[k - 1].time) / (points[k].time - points[k - 1].time);
        Some([(k - 1, 1.0 - x), (k, x)])
    }

    /// The stations that have a measurement in a band and hand of `bands`, the reference among
    /// them.
    pub fn aligned(&self, stations: usize, bands: &[usize]) -> Vec<usize> {
        (0..stations).filter(|s| *s == self.reference || self.windows(*s, bands) > 0).collect()
    }

    /// In how many of the bands and hands of `bands` a station has a measurement.
    pub fn windows(&self, station: usize, bands: &[usize]) -> usize {
        let has = |hand: usize, band: &usize| !self.of(station, hand, *band).is_empty();
        (0..self.hands).map(|hand| bands.iter().filter(|band| has(hand, band)).count()).sum()
    }

    /// The bands and hands of `bands` in which a station that is aligned in others has no
    /// measurement: `(hand, band)`.
    pub fn lacking(&self, station: usize, bands: &[usize]) -> Vec<(usize, usize)> {
        let all = (0..self.hands).flat_map(|hand| bands.iter().map(move |band| (hand, *band)));
        all.filter(|(hand, band)| self.of(station, *hand, *band).is_empty()).collect()
    }

    /// Make the common part of every scan of a station the one of its scan with the most bands
    /// and hands: what a scan took out as common to the bands and hands of a group (one phase,
    /// and one delay across the bands) is its own choice, and two scans are compared, and joined
    /// by a line, only once it is the same choice in both. `frequency`: the middle of each band
    /// [Hz].
    ///
    /// Between two scans of electronics that did not move, the phases of the bands and hands
    /// change by a line in frequency: a level, and a slope that is the difference of the two
    /// common delays, each the mean of noisy delays of single bands (and of other bands, where a
    /// scan lacks some). Over bands that are far apart that slope turns the outer ones by more
    /// than half a turn, so the changes cannot be wrapped and fitted by a line. The slope is
    /// known from the delays themselves, which change by its opposite, to their errors: the line
    /// is the one that the phases add up best on among those the delays allow (the sum of the
    /// cosines of what is left, less half the square of the slope's distance from that of the
    /// delays in its error).
    pub fn settle(&mut self, groups: &[Vec<usize>], frequency: &[f64]) {
        let stations = self.offsets.len() / (self.hands * self.bands).max(1);
        for station in 0..stations {
            for group in groups {
                let windows: Vec<usize> = (0..self.hands)
                    .flat_map(|hand| group.iter().map(move |band| (hand, *band)))
                    .map(|(h, b)| self.index(station, h, b))
                    .filter(|w| !self.offsets[*w].is_empty())
                    .collect();
                let center = group.iter().map(|b| frequency[*b]).sum::<f64>() / group.len().max(1) as f64;
                let x = |w: usize| TAU * (frequency[w % self.bands] - center);
                // from the scan with the most bands and hands (the first of those) to both sides:
                // each against the measurements nearest in time that are settled already
                // (where each band and hand has its measurement of each scan)
                let scans = self.scans.len();
                let place: Vec<Vec<Option<usize>>> = windows
                    .iter()
                    .map(|w| (0..scans).map(|scan| self.offsets[*w].iter().position(|o| o.scan == scan)).collect())
                    .collect();
                let size = |scan: usize| place.iter().filter(|of| of[scan].is_some()).count();
                let Some(root) = (0..scans).rev().max_by_key(|k| size(*k)).filter(|k| size(*k) > 0) else { continue };
                let mut settled: Vec<Vec<bool>> = self.offsets.iter().map(|of| vec![false; of.len()]).collect();
                for scan in (root..scans).chain((0..root).rev()) {
                    let here: Vec<(usize, usize)> =
                        windows.iter().zip(&place).filter_map(|(w, of)| of[scan].map(|k| (*w, k))).collect();
                    let changes: Vec<Change> = here
                        .iter()
                        .filter_map(|&(w, k)| {
                            let now = self.offsets[w][k];
                            let near = (0..self.offsets[w].len()).filter(|j| settled[w][*j]);
                            let near = near.min_by(|a, b| {
                                let apart = |j: &usize| (self.offsets[w][*j].time - now.time).abs();
                                apart(a).total_cmp(&apart(b))
                            })?;
                            let before = self.offsets[w][near];
                            Some(Change {
                                x: x(w),
                                phase: now.phase - before.phase,
                                delay: now.delay - before.delay,
                                weight: 1.0
                                    / (now.sigma_phase.powi(2) + before.sigma_phase.powi(2)).max(f64::MIN_POSITIVE),
                                weight_delay: 1.0
                                    / (now.sigma_delay.powi(2) + before.sigma_delay.powi(2)).max(f64::MIN_POSITIVE),
                            })
                        })
                        .collect();
                    let found = line(&changes);
                    for &(w, k) in &here {
                        if let Some((level, slope)) = found {
                            let x = x(w);
                            let o = &mut self.offsets[w][k];
                            o.phase = wrap(o.phase - level - slope * x);
                            o.delay += slope;
                        }
                        // (the first scan is settled as it is)
                        settled[w][k] = found.is_some() || scan == root;
                    }
                }
            }
        }
    }

    /// The bands and hands that a station is aligned in and that a scan of the alignment has no
    /// measurement of, of `bands`: `(station, scan, (hand, band))`, a scan being an index into
    /// [`Alignment::scans`]. There the alignment is what the scans around it gave.
    pub fn missed(&self, stations: usize, bands: &[usize]) -> Vec<Missed> {
        let mut missed = Vec::new();
        for station in (0..stations).filter(|s| *s != self.reference) {
            let windows = (0..self.hands).flat_map(|hand| bands.iter().map(move |band| (hand, *band)));
            let windows: Vec<(usize, usize)> = windows.filter(|(h, b)| !self.of(station, *h, *b).is_empty()).collect();
            for scan in 0..self.scans.len() {
                let lacks = |(h, b): &(usize, usize)| self.of(station, *h, *b).iter().all(|o| o.scan != scan);
                let without: Vec<(usize, usize)> = windows.iter().filter(|w| lacks(w)).copied().collect();
                if !without.is_empty() {
                    missed.push((station, scan, without));
                }
            }
        }
        missed
    }

    /// How many measurements there are, over all stations, bands and hands.
    pub fn measurements(&self) -> usize {
        self.offsets.iter().map(Vec::len).sum()
    }

    /// The changes between consecutive measurements that are more than [`MOVED_SIGMAS`] of their
    /// errors, the largest first.
    pub fn moved(&self) -> Vec<Moved> {
        let mut moved = Vec::new();
        for (k, points) in self.offsets.iter().enumerate() {
            for pair in points.windows(2) {
                let (phase, delay) = (wrap(pair[1].phase - pair[0].phase), pair[1].delay - pair[0].delay);
                let in_errors =
                    |change: f64, a: f64, b: f64| if a.hypot(b) > 0.0 { change.abs() / a.hypot(b) } else { 0.0 };
                let sigmas = in_errors(phase, pair[0].sigma_phase, pair[1].sigma_phase).max(in_errors(
                    delay,
                    pair[0].sigma_delay,
                    pair[1].sigma_delay,
                ));
                if sigmas > MOVED_SIGMAS {
                    moved.push(Moved {
                        station: k / (self.hands * self.bands),
                        hand: k / self.bands % self.hands,
                        band: k % self.bands,
                        from: pair[0].time,
                        to: pair[1].time,
                        phase,
                        delay,
                        sigmas,
                    });
                }
            }
        }
        moved.sort_by(|a, b| b.sigmas.total_cmp(&a.sigmas));
        moved
    }

    /// What the alignment is worth, to choose among sources: every band and hand of `bands` of
    /// every station but the reference counts by the error of its phase, as
    /// `1 / (1 + (sigma / WORTH_SIGMA)^2)` with the rms of its measurements: 1 where the error is
    /// far below [`WORTH_SIGMA`], a half at it, nothing where there is no measurement. A source
    /// that gives one station a band at a poor error does not outweigh one that gives another
    /// station all of its bands at a good one, as a count of stations would have it.
    pub fn worth(&self, stations: usize, bands: &[usize]) -> f64 {
        let of = |points: &[Offset]| {
            let variance = points.iter().map(|p| p.sigma_phase.powi(2)).sum::<f64>() / points.len().max(1) as f64;
            if points.is_empty() { 0.0 } else { 1.0 / (1.0 + variance / (WORTH_SIGMA * WORTH_SIGMA)) }
        };
        let windows =
            |station: usize| (0..self.hands).flat_map(move |hand| bands.iter().map(move |band| (station, hand, *band)));
        let all = (0..stations).filter(|s| *s != self.reference).flat_map(windows);
        all.map(|(station, hand, band)| of(self.of(station, hand, band))).sum()
    }

    /// Median one-sigma error of the phases [rad].
    pub fn typical_sigma(&self) -> f64 {
        let mut sigmas: Vec<f64> = self.offsets.iter().flatten().map(|p| p.sigma_phase).collect();
        sigmas.sort_by(f64::total_cmp);
        sigmas.get(sigmas.len() / 2).copied().unwrap_or(0.0)
    }
}

/// The fits of one scan of the bright source, one per band and hand (`fits[hand * bands + band]`,
/// each with the frequency its phases are at), as the alignment of every station in the bands
/// and hands of each group in which it is solved: what is common to them is taken out, the rest
/// is what each band and hand has of its own. `frequency`: the frequency of each group's common
/// phase. A station with a band or hand that is dead is aligned in the others.
///
/// The common part is one phase at that frequency, the mean of the phases, and one delay, the
/// mean of the delays of the bands and hands. Its choice changes nothing in what the alignment does to the data: another
/// common delay is a delay that the fit after the alignment finds. To compare two scans it has
/// to be the same choice in both, to the precision of the phases: [`Alignment::settle`].
pub fn offsets_of(
    fits: &[Option<Solution>],
    hands: usize,
    bands: usize,
    groups: &[(Vec<usize>, f64)],
    stations: usize,
    reference: usize,
    scan: usize,
) -> Vec<(usize, usize, usize, Offset)> {
    let mut found = Vec::new();
    for (of_group, frequency) in groups {
        let windows: Vec<(usize, usize)> =
            (0..hands).flat_map(|hand| of_group.iter().map(move |band| (hand, *band))).collect();
        let fit = |(hand, band): &(usize, usize)| fits[hand * bands + band].as_ref();
        let fitted: Vec<f64> = windows.iter().filter_map(|w| fit(w).map(|f| f.time)).collect();
        if fitted.is_empty() {
            continue;
        }
        // the epoch of the scan: the mean of those of the fits
        let epoch = fitted.iter().sum::<f64>() / fitted.len() as f64;
        for station in (0..stations).filter(|s| *s != reference) {
            let (windows, solved): (Vec<(usize, usize)>, Vec<_>) = windows
                .iter()
                .filter_map(|w| {
                    let fit = fit(w)?;
                    match fit.stations[station] {
                        Outcome::Solved(s) if s.sigma_phase.is_finite() && s.sigma_phase > 0.0 => {
                            // carried to the epoch of the scan by its own rate
                            let dt = epoch - fit.time;
                            Some((*w, (fit.freq, s.phase - TAU * fit.freq * dt * s.rate, s.delay + dt * s.rate, s)))
                        }
                        _ => None,
                    }
                })
                .unzip();
            if solved.is_empty() {
                continue;
            }
            let delay = solved.iter().map(|w| w.2).sum::<f64>() / solved.len() as f64;
            let left: Vec<f64> = solved.iter().map(|w| w.1 + TAU * (w.0 - frequency) * delay).collect();
            // The common phase: that which leaves phases that sum to zero. They are counted from the
            // direction of the sum of their unit vectors, which alone would do for phases that
            // are close and is at the mercy of the noise for phases all round the circle.
            let toward = left.iter().map(|x| Complex::from_polar(1.0, *x)).sum::<Complex<f64>>().arg();
            let common = toward + left.iter().map(|x| wrap(x - toward)).sum::<f64>() / left.len() as f64;
            for ((window, w), left) in windows.iter().zip(&solved).zip(&left) {
                let offset = Offset {
                    time: epoch,
                    scan,
                    phase: wrap(left - common),
                    delay: w.2 - delay,
                    sigma_phase: w.3.sigma_phase,
                    sigma_delay: w.3.sigma_delay,
                };
                found.push((station, window.0, window.1, offset));
            }
        }
    }
    found
}

/// What a station's bands and hands add up to in the fits of the calibrator.
#[derive(Clone, Debug, PartialEq)]
pub struct Coherence {
    pub station: usize,
    /// The bands that were fitted together: an index into the groups of the fit.
    pub group: usize,
    /// The amplitude of all bands and hands added in phase, over the sum of their amplitudes
    /// one by one: both the rms over the calibrator's intervals of what is left with the fit
    /// taken out, the noise they hold subtracted. 1 where the alignment holds for the
    /// calibrator; a band or hand that is off by an angle `e` among `n` alike gives
    /// `|n - 1 + exp(i e)| / n`.
    pub figure: f64,
    /// The phase [rad] that each band and hand is left at over the run, against all of them
    /// together: `offsets[hand * bands + band]`; `None` for one without data.
    pub offsets: Vec<Option<f64>>,
}

/// A station is reported when its bands and hands add up to less than this.
pub const COHERENCE_LIMIT: f64 = 0.9;

/// The sums of one station in one band and hand over one interval of the calibrator, with the
/// fit taken out: `sum w V` over its baselines (the station second), and the variance of that.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Residual {
    pub sum: Complex<f64>,
    pub variance: f64,
}

/// The figure of a station in a group of bands from its residuals: `intervals[k][window]`.
pub fn coherence(station: usize, group: usize, intervals: &[Vec<Residual>]) -> Option<Coherence> {
    let windows = intervals.first()?.len();
    // powers over the run, the noise taken off: the square root of a sum is biased by little
    let (mut together, mut apart) = (0.0, vec![0.0; windows]);
    let mut run = vec![Complex::new(0.0, 0.0); windows];
    for interval in intervals {
        let all: Complex<f64> = interval.iter().map(|r| r.sum).sum();
        together += all.norm_sqr() - interval.iter().map(|r| r.variance).sum::<f64>();
        apart.iter_mut().zip(interval).for_each(|(power, r)| *power += r.sum.norm_sqr() - r.variance);
        // each against all of the interval: what is common to them is the fit's to take
        let common = if all.norm() > 0.0 { all.conj() / all.norm() } else { Complex::new(1.0, 0.0) };
        run.iter_mut().zip(interval).for_each(|(sum, r)| *sum += r.sum * common);
    }
    let apart: f64 = apart.iter().map(|power| power.max(0.0).sqrt()).sum();
    (apart > 0.0).then(|| Coherence {
        station,
        group,
        figure: together.max(0.0).sqrt() / apart,
        offsets: run.iter().map(|z| (z.norm() > 0.0).then(|| z.arg())).collect(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use doppio_fringe::antenna::Station;

    fn band(freq: f64, sideband: i32) -> Band {
        Band { freq, ch_width: 0.5e6, bandwidth: 4e6, sideband }
    }

    /// Bands on one grid: overlapping, apart, lower sideband; and what does not fit one.
    #[test]
    fn bands_share_a_grid_or_are_refused() {
        // the second band is stored downward from 12 MHz, the third leaves a gap
        let bands = [band(8.4e9, 1), band(8.4e9 + 11.5e6, -1), band(8.4e9 + 20e6, 1)];
        let one = Group::new(&bands, &[1], 8).unwrap();
        assert_eq!((one.freq[0], one.freq.len(), &one.cell[0][..3]), (8.4e9 + 8e6, 8, &[7, 6, 5][..]));
        assert!(!one.gapped() && one.reference_frequency() == 8.4e9 + 9.75e6);
        let all = Group::new(&bands, &[0, 1, 2], 8).unwrap();
        assert_eq!((all.freq.len(), all.cell[1][0], all.cell[2][7]), (48, 23, 47));
        assert!(all.gapped() && (all.reference_frequency() - (8.4e9 + 11.75e6)).abs() < 1e-3);
        let near = [band(8.4e9, 1), band(8.4e9 + 7.5e6, -1), band(8.4e9 + 7.5e6, 1)];
        assert!(
            Group::new(&bands, &[0, 1], 8).unwrap().gapped() && !Group::new(&near, &[0, 1, 2], 8).unwrap().gapped()
        );
        assert_eq!(groups(&bands, 8, Combine::Hands).unwrap().len(), 3);
        assert_eq!(groups(&bands, 8, Combine::All).unwrap().len(), 1);
        // a band a quarter of a channel off, a band of other channels, a span too wide
        let off = [band(8.4e9, 1), band(8.4e9 + 8.125e6, 1)];
        assert!(Group::new(&off, &[0, 1], 8).unwrap_err().to_string().contains("off the grid"));
        let wide = [band(8.4e9, 1), Band { ch_width: 1e6, ..band(8.41e9, 1) }];
        assert!(Group::new(&wide, &[0, 1], 8).unwrap_err().to_string().contains("one grid of channels"));
        let far = [band(8.4e9, 1), band(48.4e9, 1)];
        assert!(Group::new(&far, &[0, 1], 8).unwrap_err().to_string().contains("closer together"));
        assert_eq!(Combine::parse("ALL"), Some(Combine::All));
        assert!(Combine::parse("some").is_none() && Combine::Bands.bands() && !Combine::Bands.hands());
    }

    /// The numbers the documentation quotes: 128 MHz at 8.4 GHz and at 5 GHz.
    #[test]
    fn the_ionosphere_bends_a_span_by_little() {
        assert!((dispersive_residual(8.4e9, 128e6) - 3.9e-5).abs() < 1e-6);
        assert!((dispersive_residual(5e9, 128e6) - 1.85e-4).abs() < 3e-6);
        assert!((dispersive_residual(8.6e9, 720e6) - 1.15e-3).abs() < 3e-5);
    }

    fn fit(freq: f64, time: f64, stations: &[[f64; 3]]) -> Option<Solution> {
        let solved = |p: &[f64; 3]| {
            Outcome::Solved(Station {
                phase: p[0],
                delay: p[1],
                rate: p[2],
                sigma_phase: 0.01,
                sigma_delay: 1e-11,
                ..Default::default()
            })
        };
        let stations = stations.iter().map(solved).collect();
        Some(Solution { time, freq, stations, delay_fitted: true, iterations: 0, dropped: vec![], covariance: vec![] })
    }

    /// Electronics that stay as they are give the same alignment from two scans between which
    /// the clock moved; and the alignment takes them out of a third.
    #[test]
    fn an_alignment_is_what_is_not_common() {
        // two bands 32 MHz apart, two hands: electronics of station 1 (phase, delay)
        let (nu, own) = ([8.4e9, 8.432e9], [[0.3, 2e-9], [-1.1, -1e-9], [2.0, 0.5e-9], [0.7, 3e-9]]);
        let scan = |clock: f64, phase: f64, time: f64| -> Vec<Option<Solution>> {
            (0..4)
                .map(|w| {
                    let freq = nu[w % 2];
                    let station = [wrap(own[w][0] + phase - TAU * freq * clock), own[w][1] + clock, 0.0];
                    fit(freq, time, &[[0.0; 3], station])
                })
                .collect()
        };
        let groups = [(vec![0, 1], 8.416e9)];
        let first = offsets_of(&scan(12e-9, 0.4, 100.0), 2, 2, &groups, 2, 0, 0);
        let second = offsets_of(&scan(-7.3e-9, -2.0, 3000.0), 2, 2, &groups, 2, 0, 1);
        assert_eq!((first.len(), second.len()), (4, 4));
        for (a, b) in first.iter().zip(&second) {
            assert!(wrap(a.3.phase - b.3.phase).abs() < 1e-6 && (a.3.delay - b.3.delay).abs() < 1e-15, "{a:?} {b:?}");
        }
        // what is left of each band and hand after the alignment is one phase and one delay
        let left: Vec<(f64, f64)> = first
            .iter()
            .map(|(_, hand, band, o)| {
                let w = hand * 2 + band;
                let (phase, delay) = (own[w][0] + 0.4 - TAU * nu[*band] * 12e-9 - o.phase, own[w][1] + 12e-9 - o.delay);
                // carried to the common frequency with its own delay
                (wrap(phase + TAU * (nu[*band] - 8.416e9) * delay), delay)
            })
            .collect();
        assert!(left.iter().all(|x| wrap(x.0 - left[0].0).abs() < 1e-6 && (x.1 - left[0].1).abs() < 1e-15), "{left:?}");
        // the common part of the second scan, made that of the first: nothing moved
        let mut both = Alignment {
            source: "BRIGHT".into(),
            chosen: false,
            reference: 0,
            scans: vec![(10.0, 190.0), (2910.0, 3090.0)],
            hands: 2,
            bands: 2,
            offsets: vec![Vec::new(); 8],
            left_out: Vec::new(),
        };
        let noise = [0.004, -0.003, 0.001, -0.002];
        for (station, hand, band, mut o) in first.iter().chain(&second).copied() {
            // the delays of the second scan are off by their noise, and its phases with their mean
            if o.scan == 1 {
                o.delay -= 1e-9;
                o.phase += noise[hand * 2 + band] + TAU * (nu[band] - 8.416e9) * 1e-9;
            }
            let at = both.index(station, hand, band);
            both.offsets[at].push(o);
        }
        assert_eq!(both.moved().len(), 4, "{:?}", both.moved());
        both.settle(&[vec![0, 1]], &nu);
        assert!(both.moved().is_empty(), "{:?}", both.moved());
        for w in 4..8 {
            let (a, b) = (both.offsets[w][0], both.offsets[w][1]);
            assert!(wrap(b.phase - a.phase).abs() < 0.004 && (b.delay - a.delay).abs() < 5e-11, "{a:?} {b:?}");
        }
        // a station that one band lacks is aligned in the others
        let mut lacking = scan(0.0, 0.0, 100.0);
        lacking[1] = None;
        let three = offsets_of(&lacking, 2, 2, &groups, 2, 0, 0);
        assert_eq!(three.iter().map(|o| (o.1, o.2)).collect::<Vec<_>>(), [(0, 0), (1, 0), (1, 1)]);
        assert!(three.iter().map(|o| o.3.phase).sum::<f64>().abs() < 1e-9);
        let per_band = [(vec![0], nu[0]), (vec![1], nu[1])];
        assert_eq!(offsets_of(&lacking, 2, 2, &per_band, 2, 0, 0).len(), 3);
        both.offsets[4].clear();
        assert_eq!(
            (both.windows(1, &[0, 1]), both.lacking(1, &[0, 1]), both.aligned(2, &[0, 1])),
            (3, vec![(0, 0)], vec![0, 1])
        );
    }

    /// Two scans of electronics that did not move give the same alignment, however far apart the
    /// bands are and however noisy the delays of the single bands. The common delay of a scan is
    /// the mean of those delays, and the difference of two such means, times the distance of the
    /// outer bands from the middle, passes half a turn: wrapped before a line was fitted, the
    /// changes came out as moves of about 145 deg, most often with narrow bands at low signal.
    /// Also with a band missing from the second scan, where the two means are of different
    /// bands; and electronics that did move are still seen to.
    #[test]
    fn scans_of_far_bands_are_compared_without_a_turn_too_many() {
        // (bands [Hz], their width [Hz], signal to noise of a band and hand in the two scans)
        let narrow = [8.40e9, 8.44e9, 8.48e9, 8.60e9];
        let wide = [8.2e9, 8.4e9, 8.6e9, 8.9e9];
        let cases =
            [(narrow, 8e6, 58.0, 20.0), (narrow, 8e6, 23.0, 8.0), (wide, 32e6, 23.0, 8.0), (wide, 32e6, 12.0, 8.0)];
        for (nu, width, strong, weak) in cases {
            let center = nu.iter().sum::<f64>() / 4.0;
            let (mut false_moves, mut reported, mut largest, mut seen) = (0, 0, 0.0f64, 0);
            for seed in 0..300u64 {
                let mut state = (seed + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
                let mut normal = || {
                    let mut uniform = || {
                        state ^= state << 13;
                        state ^= state >> 7;
                        state ^= state << 17;
                        ((state >> 11) as f64 + 0.5) / (1u64 << 53) as f64
                    };
                    (-2.0 * uniform().ln()).sqrt() * (TAU * uniform()).cos()
                };
                // the electronics of station 1 in the 8 bands and hands: a phase and a delay
                let own: Vec<[f64; 2]> =
                    (0..8).map(|w| [3.0 * (2.4 * w as f64).sin(), 4e-9 * (1.3 * w as f64).cos()]).collect();
                // (what moved by the second scan [rad], which of its bands and hands are there)
                let mut scan = |snr: f64, clock: f64, time: f64, moved: [f64; 8], there: [bool; 8]| {
                    let (sigma_phase, sigma_delay) = (1.0 / snr, 12f64.sqrt() / (TAU * width * snr));
                    let one = |w: usize, noise: [f64; 2]| {
                        let freq = nu[w % 4];
                        let phase = own[w][0] + moved[w] + 0.7 - TAU * freq * clock + sigma_phase * noise[0];
                        let station = Station {
                            phase: wrap(phase),
                            delay: own[w][1] + clock + sigma_delay * noise[1],
                            sigma_phase,
                            sigma_delay,
                            sigma_rate: 1e-14,
                            ..Default::default()
                        };
                        let stations = vec![Outcome::Solved(Station::default()), Outcome::Solved(station)];
                        Solution {
                            time,
                            freq,
                            stations,
                            delay_fitted: true,
                            iterations: 0,
                            dropped: vec![],
                            covariance: vec![],
                        }
                    };
                    let fits: Vec<Option<Solution>> = (0..8)
                        .map(|w| (w, [normal(), normal()]))
                        .map(|(w, noise)| there[w].then(|| one(w, noise)))
                        .collect();
                    fits
                };
                let all = [true; 8];
                let mut lacks = all;
                lacks[2] = false;
                let mut drift = [0.0; 8];
                drift[4..].iter_mut().for_each(|x| *x = 1.2);
                // (the second scan: what moved, what is there)
                for (kind, (moved, there)) in
                    [([0.0; 8], all), ([0.0; 8], lacks), (drift, lacks)].into_iter().enumerate()
                {
                    let first = offsets_of(
                        &scan(strong, 12e-9, 100.0, [0.0; 8], all),
                        2,
                        4,
                        &[((0..4).collect(), center)],
                        2,
                        0,
                        0,
                    );
                    let second = offsets_of(
                        &scan(weak, -7.3e-9, 3400.0, moved, there),
                        2,
                        4,
                        &[((0..4).collect(), center)],
                        2,
                        0,
                        1,
                    );
                    let mut both = Alignment {
                        source: "BRIGHT".into(),
                        chosen: false,
                        reference: 0,
                        scans: vec![(10.0, 190.0), (3310.0, 3490.0)],
                        hands: 2,
                        bands: 4,
                        offsets: vec![Vec::new(); 16],
                        left_out: Vec::new(),
                    };
                    for (station, hand, band, o) in first.iter().chain(&second).copied() {
                        let at = both.index(station, hand, band);
                        both.offsets[at].push(o);
                    }
                    both.settle(&[(0..4).collect()], &nu);
                    let changes = (8..16).filter(|w| both.offsets[*w].len() == 2);
                    let changes: Vec<f64> =
                        changes.map(|w| wrap(both.offsets[w][1].phase - both.offsets[w][0].phase)).collect();
                    assert_eq!(changes.len(), there.iter().filter(|t| **t).count());
                    if kind == 2 {
                        // RR is seen to have gone one way and LL the other, by 1.2 rad between them
                        let (rr, ll) = (changes[..3].iter().sum::<f64>() / 3.0, changes[3..].iter().sum::<f64>() / 4.0);
                        seen += usize::from((ll - rr - 1.2).abs() < 0.3 && !both.moved().is_empty());
                        continue;
                    }
                    let most = changes.iter().fold(0.0f64, |m, x| m.max(x.abs()));
                    (false_moves, largest) = (false_moves + usize::from(most > 0.5), largest.max(most));
                    reported += usize::from(!both.moved().is_empty());
                    if kind == 1 {
                        assert_eq!(both.missed(2, &[0, 1, 2, 3]), vec![(1, 1, vec![(0, 2)])]);
                    }
                }
            }
            println!(
                "bands from {:.2} GHz of {:.0} MHz at {strong}/{weak}: {false_moves} of 600 with a change above 0.5 rad \
                 (largest {largest:.2}), {reported} reported as moved; a move of 1.2 rad seen in {seen} of 300",
                nu[0] / 1e9,
                width / 1e6
            );
            assert!(false_moves == 0 && reported < 60 && seen >= 295, "{false_moves} {reported} {seen}");
        }
    }

    /// Between two measurements the alignment goes from one to the other, and says when they
    /// differ by more than their errors.
    #[test]
    fn two_scans_are_joined_by_a_line() {
        let point = |time: f64, scan: usize, phase: f64, delay: f64| Offset {
            time,
            scan,
            phase,
            delay,
            sigma_phase: 0.02,
            sigma_delay: 2e-11,
        };
        let mut alignment = Alignment {
            source: "BRIGHT".into(),
            chosen: true,
            reference: 0,
            scans: vec![(0.0, 180.0), (3000.0, 3180.0)],
            hands: 2,
            bands: 1,
            offsets: vec![Vec::new(); 6],
            left_out: Vec::new(),
        };
        // across the cut at half a turn, by the shorter way; the other hand does not move
        alignment.offsets[2] = vec![point(90.0, 0, 3.0, 1e-9), point(3090.0, 1, -3.0, 2e-9)];
        alignment.offsets[3] = vec![point(90.0, 0, 0.5, 0.0), point(3090.0, 1, 0.51, 1e-11)];
        let middle = alignment.at(1, 0, 0, 1590.0).unwrap();
        assert!((middle[0] - (3.0 + (TAU - 6.0) / 2.0)).abs() < 1e-12 && (middle[1] - 1.5e-9).abs() < 1e-20);
        assert!((middle[2] - 0.02 / 2f64.sqrt()).abs() < 1e-12);
        assert_eq!(alignment.at(1, 0, 0, 0.0).unwrap()[0], 3.0);
        assert_eq!(alignment.at(1, 0, 0, 9000.0).unwrap()[1], 2e-9);
        assert_eq!(alignment.at(0, 1, 0, 50.0), Some([0.0; 4]));
        assert_eq!(alignment.shares(1, 0, 0, 1590.0), Some([(0, 0.5), (1, 0.5)]));
        assert_eq!(alignment.shares(1, 0, 0, 9000.0), Some([(1, 1.0), (0, 0.0)]));
        assert!(alignment.shares(0, 0, 0, 50.0).is_none() && alignment.shares(2, 0, 0, 50.0).is_none());
        assert!(alignment.at(2, 0, 0, 50.0).is_none());
        let moved = alignment.moved();
        assert_eq!(moved.len(), 1);
        assert!((moved[0].phase - (TAU - 6.0)).abs() < 1e-12 && moved[0].sigmas > 30.0 && moved[0].hand == 0);
        assert_eq!((alignment.aligned(3, &[0]), alignment.measurements()), (vec![0, 1], 4));
    }

    /// One band or hand that is off lowers the figure by what the angle says.
    #[test]
    fn a_band_that_is_off_shows_in_the_figure() {
        for angle in [0.0f64, 0.5, 1.5, PI] {
            let intervals: Vec<Vec<Residual>> = (0..5)
                .map(|k| {
                    (0..8)
                        .map(|w| Residual {
                            sum: Complex::from_polar(3.0 + k as f64, if w == 5 { angle } else { 0.0 } + 0.3 * k as f64),
                            variance: 0.0,
                        })
                        .collect()
                })
                .collect();
            let c = coherence(4, 0, &intervals).unwrap();
            let expected = (Complex::new(7.0, 0.0) + Complex::from_polar(1.0, angle)).norm() / 8.0;
            assert!((c.figure - expected).abs() < 1e-9, "{angle}: {}", c.figure);
            // the band that is off is seen against the mean of all eight
            let common = (Complex::new(7.0, 0.0) + Complex::from_polar(1.0, angle)).arg();
            assert!(wrap(c.offsets[5].unwrap() - (angle - common)).abs() < 1e-9 && c.station == 4);
        }
        // the noise in the sums is not counted as amplitude
        let noisy = vec![vec![Residual { sum: Complex::new(5.0, 0.0), variance: 9.0 }; 4]];
        assert!((coherence(0, 0, &noisy).unwrap().figure - (400.0f64 - 36.0).sqrt() / 16.0).abs() < 1e-12);
        assert!(coherence(0, 0, &[]).is_none());
    }
}
