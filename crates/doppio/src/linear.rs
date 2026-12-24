//! Linear feeds: the four products of a file made into the two circular hands that the rest of
//! [`crate::phaseref`] works with.
//!
//! A station with linear feeds does not see one hand of the sky in each of its feeds: the X feed
//! of one station and the X feed of another see a source by the cosine of the angle between them,
//! and the rest is in the cross products ([`crate::feed`]). One product alone loses that, and
//! changes its sign where the feeds cross. The four together hold everything: with
//!
//! `R = (X + i exp(-i d) Y) / sqrt 2`, `L = (X - i exp(-i d) Y) / sqrt 2`
//!
//! at every linear station, `d` being the phase by which the electronics of its Y feed are ahead
//! of those of its X feed, the products of a baseline become those of circular feeds
//! ([`convert`]): `V'[p'][q'] = sum conj(C1[p'][p]) C2[q'][q] V[p][q]` with the matrix `C` of each
//! station ([`feed::circular_from_linear`]; the identity for a circular one). A baseline of a
//! linear and a circular station is made the same way. RR and LL then turn with the feed angle,
//! are aligned and are fitted together as those of circular feeds are, and their mean is the
//! total intensity at the noise of all four products.
//!
//! What it takes:
//!
//! * the kind of every station's feeds: as named ([`Options::feeds`]); as the file says where it
//!   says linear (Stokes codes XX to YX, or `POLTYA` of X or Y); else from the four products. A
//!   file that labels its products RR to LR is believed only as far as its cross hands go: where
//!   they are above [`CROSS_LIMIT`] of the parallel hands the kinds are those that leave the
//!   least in the cross hands after the conversion, on the fringes that are detected
//!   ([`STRONG`]). Kinds that the products do not tell are not chosen: where a set of other kinds
//!   fits about as well ([`ABOUT_AS_WELL`]) the run is refused and asks for them, since on one
//!   scan a linear and a circular station change places, parallel linear feeds look circular and
//!   linear feeds 45 deg apart look like one of each;
//! * the phase and the delay between X and Y of every linear station in every band, measured on
//!   a bright source in each of its scans ([`Feeds::xy`]). In a product (conjugate of the first
//!   station times the second) the Y feed of the second station adds `+d_2` and that of the first
//!   `-d_1`, so two products of a baseline that differ in the feed of one station differ in
//!   phase by its `d`, and by the sign that the feed angles give the two (`XX = YY = cos a`,
//!   `XY = sin a`, `YX = -sin a` of the flux of an unpolarized source, `a` the feed angle of the
//!   first station minus that of the second). A baseline whose feeds are neither parallel nor
//!   crossed, or one to a circular station, gives the `d` of a station by itself; parallel feeds
//!   give the difference of two, crossed feeds their sum. All baselines of a scan in a band are
//!   solved together;
//! * that phase in time. It is no constant of a run: it drifts, and it steps where a sampler or
//!   a delay is set anew, so the scans of a bright source an hour apart do not say what it is
//!   between them. It is followed on whatever shows it ([`Feeds::track`], [`crate::xy`]): those
//!   scans; the scans of the calibrator, of which no product is detected by itself (the four
//!   products of a baseline in all bands are searched together for the delay and the rate they
//!   share, and with those taken out the product with the Y feed of a station times the
//!   conjugate of the one with its X feed holds `exp(i d)` whatever the fringe is: `pairs`);
//!   and a target that is a circularly polarized tone ([`Options::target_circular`]), which
//!   linear feeds have in all four products at one strength, `XY = -i exp(i d_2) XX` and
//!   `YX = i exp(-i d_1) XX` for the hand R whatever the feed angles (the two `i` change sign
//!   for L), every few integrations, in the data or in another file of the run
//!   ([`Options::tone_file`]). Steps are found and not smoothed over, and a time without a
//!   phase leaves its visibilities out ([`Feeds::left_out`]);
//! * the feed angle of every station, by its mount, for those signs and for the rotation of the
//!   hands afterwards. A linear feed is taken to lie along the axis that [`crate::feed`] gives
//!   its mount, or a quarter turn from it where that fits the cross hands better (which feed is
//!   called X is a matter of the station). Any other constant angle between the feed and that
//!   axis only adds a phase between R and L, which the alignment takes out, as long as it leaves
//!   the signs as they are.
//!
//! What it cannot do is refused: linear feeds in a file without cross products; a tone taken for
//! the hand it is not (every phase is then half a turn off, which the scans of a source that is
//! not polarized show in the band of the tone; where none measures it there, a warning says
//! that the hand is not checked); phases that step with nothing between the steps to say what
//! they are, so that no visibility of the calibrator has one at both stations; a linear station
//! whose phase between X and Y is not determined in any band (no baseline of the scan has feeds
//! between `asin` [`XY_PART`] and `acos` [`XY_PART`] of each other or goes to a circular station,
//! so that sums and differences are all there is and every phase could be half a turn off at
//! once; or the source is too weak; or the baselines contradict each other); a station with a
//! dead feed; and cross hands that are still above [`CROSS_LIMIT`] of the parallel hands in any
//! scan of a station after the conversion, which is what a source polarized by that much, a
//! phase between X and Y that changed since it was measured, feeds of another kind or mounts
//! other than those taken leave.
//!
//! What is tolerated, and why the limit is where it is. A source polarized by the fraction `m`
//! leaves `m` in the cross hands after the conversion. It leaves the products of two linear
//! stations real, and their phases as they were, as long as it does not turn the sign of one: no
//! product with less than [`XY_PART`] of the flux is used, and `m` below [`CROSS_LIMIT`], the same
//! number, cannot do that. Against a circular station it moves the phase by up to `2 atan m` in
//! each hand of that station, by opposite amounts in the two: the two are taken as one measurement,
//! in which nothing is left of it (with one hand flagged it stays, and shows as a change between
//! the scans). A phase between X and Y that is off by `e` leaves `cos(e / 2)` of the amplitude of
//! that station: 0.5 % less at [`XY_SIGMA`], beyond which a scan is not used.
//!
//! What is not modeled. Leakage: what leaks has the phase of the other feed, and a leakage `D`
//! in each feed moves a product with the share `a` of the flux by up to about `asin(2 D / a)`,
//! which for a tenth is 16 deg where the feeds are 45 deg apart and 53 deg at `a` = [`XY_PART`].
//! In the simulated runs of `tests/linear.rs` a tenth per feed moves the worst phase of a run by
//! 10 deg in the median and 17 deg at the most; arrays with products near the limit lose more.
//! Stations left with [`LEFT_OVER`] of the parallel hands or more in the cross hands after the
//! conversion are named in a warning. X and Y feeds of unequal gains: the amplitude is theirs
//! (0.8 costs a tenth), and a ratio of a half is refused by the limit on the cross hands. A feed
//! at a fixed angle that is not a quarter turn can turn the sign of a product, and the phase
//! between X and Y with it by half a turn.

use std::collections::BTreeMap;
use std::path::Path;

use doppio_core::{Error, Result};
use doppio_fringe::antenna::{self, SolveOptions};
use doppio_image::Complex;
use doppio_io::idi::Source;
use rayon::prelude::*;

use crate::align::{self, Alignment, Combine, Offset, wrap};
use crate::feed::{self, Feed, Hand, Jones, Kind, Mount, Sky};
use crate::phaseref::{CROSS_LIMIT, Data, Options, Reading};
use crate::xy::{self, At, Point, Track, Why};

/// A product is used for the phase between X and Y where a source that is not polarized leaves
/// this fraction of its flux in it or more: the feeds of two linear stations between 14.5 and
/// 75.5 deg of each other. Below, the polarization and the leakage that are tolerated
/// ([`CROSS_LIMIT`]) could turn its sign.
pub const XY_PART: f64 = 0.25;

/// The phase between X and Y of a station in a band is determined where its error is below this
/// [rad]: 0.2 rad costs 0.5 % of the amplitude.
pub const XY_SIGMA: f64 = 0.2;

/// The phase between X and Y of a station at a time of its data is used where the measurements
/// around that time give it to this [rad] ([`crate::xy`]): 0.35 rad costs 1.5 % of the amplitude
/// of the station, and its visibilities are left out beyond.
pub const XY_POOR: f64 = 0.35;

/// A baseline in a band of a scan says what the feeds are where two of its products are
/// detected to this [rad], 20 times their noise: a cross hand of [`CROSS_LIMIT`] of that is seen
/// then, and one that is not seen is not there. A scan of noise says nothing either way.
pub const STRONG: f64 = 0.05;

/// A source that is said to be a tone has a line where a channel holds this many times the
/// median power of its band; one that nobody said anything of, where it holds [`LINE_SURE`]
/// times that (interference in a channel of a source with a spectrum is not a line source).
pub const LINE_STANDS: f64 = 4.0;
pub const LINE_SURE: f64 = 10.0;

/// The level of a tone at a station is taken from the scans of sources that are not polarized
/// where they give what the two differ by to this [rad] ([`ToneLevel`]).
pub const TONE_LEVEL: f64 = 0.35;

/// Two sets of feeds fit the four products about as well where what one leaves is within this
/// factor of what the other leaves, plus this much of the parallel hands: which of the two the
/// feeds are is then not told, and it is asked ([`Options::feeds`]). In 2300 simulated runs of
/// three and four stations a wrong set left less than the right one in 14, by a factor of 1.27
/// at the most.
pub const ABOUT_AS_WELL: (f64, f64) = (1.5, 0.01);

/// Cross hands of this fraction of the parallel hands or more at a linear station after the
/// conversion are a warning: feeds that leak that much move the phase between X and Y.
pub const LEFT_OVER: f64 = 0.1;

/// A feed is taken to be dead where no product with it is detected and this many with the other
/// feed of its station are.
const DEAD_FEED: usize = 4;

/// Up to this many sets of feeds every one is tried (eight stations with three states each);
/// beyond, one station at a time is changed from every station linear and from every station
/// circular.
const EVERY_SET: f64 = 6561.0;
/// How the kind of a station's feeds is known.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Known {
    /// Named ([`Options::feeds`]).
    Named,
    /// The file says so: its Stokes codes or its `POLTYA` column.
    File,
    /// From the cross hands.
    CrossHands,
    /// The labels of the file, which its cross hands do not contradict.
    Labels,
}

impl Known {
    pub fn name(self) -> &'static str {
        match self {
            Known::Named => "named",
            Known::File => "file",
            Known::CrossHands => "cross hands",
            Known::Labels => "labels",
        }
    }
}

/// The feeds of one station.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StationFeeds {
    pub kind: Kind,
    pub known: Known,
    /// Linear feeds that are taken a quarter turn from the axis of the mount.
    pub turned: bool,
}

/// A measured X-Y phase before leveling a tone or fitting a track.
#[derive(Clone, Debug, PartialEq)]
pub struct Measurement {
    pub station: usize,
    pub band: usize,
    /// Products separately, all together, or a polarized line.
    pub method: &'static str,
    /// The source index refers to the names in the track.
    pub point: Point,
    pub center_hz: f64,
    /// Angle of the X receptor on the sky, including any quarter turn [rad].
    pub angle: f64,
    pub elevation: f64,
}

/// What was made of a file with linear feeds.
#[derive(Clone, Debug, PartialEq)]
pub struct Feeds {
    /// Per station of the run.
    pub stations: Vec<StationFeeds>,
    /// The source the phases between X and Y were measured on, and whether it was chosen (not
    /// named).
    pub source: String,
    pub chosen: bool,
    /// The phase [rad] at the middle of each band and the delay [s] by which the Y feed of a
    /// station is ahead of its X feed, per scan of the source: an [`Alignment`] of one hand
    /// without a reference station, `xy.of(station, 0, band)`.
    pub xy: Alignment,
    /// Everything that was measured of the phases between X and Y, with its steps: what the
    /// products were made into circular hands with ([`crate::xy`]). The scans of every source
    /// that was looked at (those of `xy` among them), the scans of weak sources by all their
    /// products together, and the tone of the target where it is one.
    pub track: Track,
    /// Native phase and geometry of each input measurement.
    pub raw: Vec<Measurement>,
    /// The tone of the target that the phases were followed on, where it was.
    pub tone: Option<Tone>,
    /// The cross hands over the parallel hands (the root of the ratio of their powers) over
    /// the `cross_of` fringes: a baseline in a band of a scan in which two products or more
    /// are detected to [`STRONG`] and whose linear stations have a phase between X and Y at
    /// its time. With the products as the file labels them, and after each was converted with
    /// the phases of its time.
    pub cross_as_labeled: f64,
    pub cross_converted: f64,
    pub cross_of: usize,
    /// Bands in which a linear station has no phase between X and Y at any time, and is left
    /// out: `(station, band)`.
    pub undetermined: Vec<(usize, usize)>,
    /// What of the data of each linear station has no phase between X and Y, and why.
    pub left_out: Vec<Without>,
    pub notes: Vec<String>,
    pub warnings: Vec<String>,
}

/// The tone that the phases between X and Y were followed on.
#[derive(Clone, Debug, PartialEq)]
pub struct Tone {
    pub source: String,
    /// Every source that has the tone: the target, and the sources of the file with a line where
    /// the target has its own (a spacecraft under one name per pointing).
    pub sources: Vec<String>,
    /// The hand it was taken for.
    pub hand: Hand,
    /// Whether the scans of sources that are not polarized bear that hand out: `Some(true)`
    /// where every station that they say it of has the tone within an eighth of a turn of
    /// them, `None` where nothing in a band of the tone says.
    pub confirmed: Option<bool>,
    /// What the tone is from the scans of sources that are not polarized, per station and band
    /// of the tone: the tone says how the phase changes in time, and those scans what it is.
    pub levels: Vec<ToneLevel>,
    /// The file it was read from, where that is another one than the data.
    pub file: Option<String>,
    /// Per band it is in: the band, its channels in the file it was read from (first and one
    /// past the last), its frequency [Hz], and how many integrations one measurement is of
    /// (`usize::MAX`: a scan).
    pub bands: Vec<(usize, (usize, usize), f64, usize)>,
}

/// What the tone gives for the phase between X and Y of a station less what the scans of
/// sources that are not polarized give at the same times, in a band of the tone. A tone in the
/// hand it is taken for, seen on the axis of ideal feeds, is at zero; in the other hand it is
/// half a turn off at every station; a tone that is not all in one hand, or one that a station
/// sees away from the axis of a beam whose X and Y differ there, is off by an amount of its
/// own at each station, which stays as long as the tone and the pointing do.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ToneLevel {
    pub station: usize,
    pub band: usize,
    /// The difference [rad] at `time` [s of the day the data count from] and its error, over
    /// `measurements` scans (those within a scan of the tone in time, and not across a step of
    /// it; scans far from the rest are left out).
    pub offset: f64,
    pub sigma: f64,
    pub measurements: usize,
    pub time: f64,
    /// How it changes [rad/s], where the scans show that to [`xy::SLOPE_SIGMAS`] times its error
    /// (a tone that is not all in one hand, as the feeds turn); zero where they do not.
    pub rate: f64,
    /// Whether it is taken out of the tone: where it is known to [`TONE_LEVEL`].
    pub taken: bool,
}

/// How much of the data of a linear station has no phase between X and Y: counted in rows of
/// its baselines times bands.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Without {
    pub station: usize,
    pub of: usize,
    /// Between two measurements across which the phase stepped.
    pub stepped: usize,
    /// In a band that nothing measures between two steps, or at all.
    pub unmeasured: usize,
    /// Where the measurements leave an error above [`XY_POOR`].
    pub poor: usize,
}

/// Whether a station of `data` is said to have linear feeds: named so, or by the file.
pub fn stated(data: &Data, opt: &Options) -> bool {
    opt.feeds.iter().any(|f| f.1 == Kind::Linear) || data.feeds.iter().any(|f| f.1 == Kind::Linear)
}

/// The fringes of the four products of one baseline in one band of one scan.
#[derive(Clone, Debug)]
struct Quad {
    /// The source (an index into the candidates), its scan, the band.
    source: usize,
    scan: usize,
    band: usize,
    stations: (usize, usize),
    time: f64,
    /// The feed angles of the two stations, by their mounts.
    chi: (f64, f64),
    /// `[p][q]`, the hand `p` of the first station and `q` of the second: the fringe as a complex
    /// number (zero where there is none), its delay, and the errors of its phase and delay.
    fringe: Jones,
    solved: [[bool; 2]; 2],
    delay: [[f64; 2]; 2],
    sigma_phase: [[f64; 2]; 2],
    sigma_delay: [[f64; 2]; 2],
}

/// One measurement of the phase between X and Y of a station.
#[derive(Clone, Copy, Debug)]
struct Measured {
    time: f64,
    phase: f64,
    delay: f64,
    sigma_phase: f64,
    sigma_delay: f64,
}

/// The stations of a hypothesis: 0 circular, 1 linear, 2 linear and a quarter turn on.
type States = Vec<u8>;

fn kind_of(state: u8) -> Kind {
    if state == 0 { Kind::Circular } else { Kind::Linear }
}

/// What the source `sky` leaves in the four products of a baseline of `stations` at the feed
/// angles `chi`, with the feeds of `states`.
fn model(states: &[u8], stations: (usize, usize), chi: (f64, f64), sky: &Jones) -> Jones {
    let of = |station: usize, chi: f64| {
        let turn = if states[station] == 2 { std::f64::consts::FRAC_PI_2 } else { 0.0 };
        feed::response(kind_of(states[station]), chi + turn)
    };
    feed::products(&of(stations.0, chi.0), sky, &of(stations.1, chi.1))
}

/// What an unpolarized source leaves in the four products of a quad with the feeds of `states`.
fn expected(quad: &Quad, states: &[u8]) -> Jones {
    model(states, quad.stations, quad.chi, &feed::UNPOLARIZED)
}

/// Whether two products of the quad are detected to [`STRONG`].
fn strong(quad: &Quad) -> bool {
    let good = |p: usize, q: usize| quad.solved[p][q] && quad.sigma_phase[p][q] <= STRONG;
    [(0, 0), (0, 1), (1, 0), (1, 1)].into_iter().filter(|(p, q)| good(*p, *q)).count() >= 2
}

/// What the four products `a` of a baseline hold of the phases between X and Y of its two
/// stations, without their fringes being fitted: two products that differ in the feed of one
/// station alone have everything else in common, and the one with its Y feed times the
/// conjugate of the one with its X feed is `exp(i d)` of the second station (`exp(-i d)` of the
/// first, whose feed is conjugated in a product) times what `model` says the source leaves in
/// the two. Each such pair is turned by the model and the two pairs of a station are added:
/// the sum that holds `exp(i d)` and the variance of one of its components, per station that
/// is `linear`. `sigma`: the errors of a component of each product, not finite where there is
/// none. Pairs in which the model has less than [`XY_PART`] of the flux are not used, as in
/// [`relations`]; against a circular station its two hands are added, and what a polarized
/// source moves in one it moves back in the other.
fn pairs(a: &Jones, sigma: &[[f64; 2]; 2], model: &Jones, linear: (bool, bool)) -> [Option<(Complex<f64>, f64)>; 2] {
    let there = |p: usize, q: usize| sigma[p][q].is_finite() && model[p][q].norm() >= XY_PART;
    let power = |p: usize, q: usize| (a[p][q].norm_sqr() - 2.0 * sigma[p][q].powi(2)).max(0.0);
    // `y` has the Y feed of the station and `x` its X feed
    let pair = |y: (usize, usize), x: (usize, usize)| -> Option<(Complex<f64>, f64)> {
        if !(there(y.0, y.1) && there(x.0, x.1)) {
            return None;
        }
        let m = model[y.0][y.1] * model[x.0][x.1].conj();
        let (sy, sx) = (sigma[y.0][y.1].powi(2), sigma[x.0][x.1].powi(2));
        let variance = m.norm_sqr() * (power(y.0, y.1) * sx + power(x.0, x.1) * sy + 2.0 * sx * sy);
        Some((a[y.0][y.1] * a[x.0][x.1].conj() * m.conj(), variance))
    };
    type Sum = Option<(Complex<f64>, f64)>;
    let both = |one: Sum, other: Sum| match (one, other) {
        (Some(a), Some(b)) => Some((a.0 + b.0, a.1 + b.1)),
        (a, b) => a.or(b),
    };
    let first = both(pair((1, 0), (0, 0)), pair((1, 1), (0, 1))).map(|(z, v)| (z.conj(), v));
    let second = both(pair((0, 1), (0, 0)), pair((1, 1), (1, 0)));
    [first.filter(|_| linear.0), second.filter(|_| linear.1)]
}

/// What the baselines of a station show of its phase between X and Y in one band over one
/// piece of time ([`pairs`]), added up.
#[derive(Clone, Debug)]
struct Seen {
    /// The source (an index into the sources of the track).
    source: usize,
    time: f64,
    span: (f64, f64),
    /// Per part of the band: where its middle is from the middle of the band [Hz], the sum that
    /// holds `exp(i d)` there, and the variance of one of its components.
    parts: Vec<(f64, Complex<f64>, f64)>,
}

impl Seen {
    /// The parts added up with the delay `tau` [s] between X and Y taken out about the middle
    /// of the band, and the variance of a component of the sum.
    fn sum(&self, tau: f64) -> (Complex<f64>, f64) {
        let turn = |x: f64| Complex::from_polar(1.0, std::f64::consts::TAU * x * tau);
        self.parts.iter().fold((Complex::new(0.0, 0.0), 0.0), |(s, v), (x, z, var)| (s + z * turn(*x), v + var))
    }

    /// The measurement this is, with the delay `prior` to start from: the phase at the middle
    /// of the band; and the delay where the parts of the band are detected well enough to say
    /// (the sum at 4 times its error or more), by the slope of their phases about `prior`.
    fn point(&self, prior: f64) -> Option<Point> {
        let tau = std::f64::consts::TAU;
        let (sum, variance) = self.sum(prior);
        if variance.is_nan() || variance <= 0.0 || sum.norm() == 0.0 {
            return None;
        }
        let snr = sum.norm() / variance.sqrt();
        // the error of the phase, from what the sum has above its noise: the noise adds twice
        // its variance to the square of the sum, and a sum that is picked because it came out
        // large would have an error that is too small; and at a few times the noise the phase
        // has an rms error of (1 + 1 / 2 r^2) / r for a signal of r times the noise
        let above = snr * snr - 2.0;
        if above.is_nan() || above <= 0.0 {
            return None;
        }
        let error = (1.0 + 0.5 / above) / above.sqrt();
        let (mut delay, mut sigma_delay, mut phase) = (prior, f64::INFINITY, sum.arg());
        if self.parts.len() >= 2 && snr >= 4.0 {
            // the phases of the parts against that of the sum, by their signal
            let rows: Vec<(f64, f64, f64)> = self
                .parts
                .iter()
                .filter(|(_, z, var)| *var > 0.0 && z.norm_sqr() > *var)
                .map(|(x, z, var)| {
                    (*x, (z * Complex::from_polar(1.0, tau * x * prior) * sum.conj()).arg(), z.norm_sqr() / var)
                })
                .collect();
            let w: f64 = rows.iter().map(|r| r.2).sum();
            if rows.len() >= 2 && w > 0.0 {
                let mid = rows.iter().map(|r| r.2 * r.0).sum::<f64>() / w;
                let sxx: f64 = rows.iter().map(|r| r.2 * (r.0 - mid).powi(2)).sum();
                if sxx > 0.0 {
                    let slope = rows.iter().map(|r| r.2 * (r.0 - mid) * r.1).sum::<f64>() / sxx;
                    (delay, sigma_delay) = (prior - slope / tau, 1.0 / (tau * sxx.sqrt()));
                    phase = self.sum(delay).0.arg();
                }
            }
        }
        Some(Point {
            time: self.time,
            span: self.span,
            phase,
            sigma: error,
            delay,
            sigma_delay,
            offset: 0.0,
            source: self.source,
        })
    }
}

/// The delay between X and Y that the pieces of one station in one band have in common, where
/// nothing else says it: the one at which their parts add up best, each piece by its own noise
/// (their phases need not agree, only the slope across the band). `None` where the band is in
/// one part.
fn common_delay(seen: &[&Seen]) -> Option<f64> {
    let mut offsets: Vec<f64> = seen.iter().flat_map(|s| s.parts.iter().map(|p| p.0)).collect();
    offsets.sort_by(f64::total_cmp);
    offsets.dedup();
    let spacing = offsets.windows(2).map(|w| w[1] - w[0]).fold(f64::INFINITY, f64::min);
    if offsets.len() < 2 || spacing.is_nan() || spacing <= 0.0 {
        return None;
    }
    // delays up to half a turn between two parts next to each other, in steps of a hundredth
    // of a turn over the band
    let (reach, step) = (0.5 / spacing, 0.01 / (offsets[offsets.len() - 1] - offsets[0]));
    let merit = |tau: f64| -> f64 {
        seen.iter().map(|s| s.sum(tau)).filter(|(_, v)| *v > 0.0).map(|(sum, v)| sum.norm_sqr() / v).sum()
    };
    let n = (reach / step).ceil() as i64;
    (-n..=n).map(|k| k as f64 * step).max_by(|a, b| merit(*a).total_cmp(&merit(*b)))
}

/// One thing a quad says of the phases between X and Y: `first` times that of its first station
/// plus `second` times that of its second is `phase` [rad], and the same of the delays.
#[derive(Clone, Copy, Debug)]
struct Relation {
    stations: (usize, usize),
    first: f64,
    second: f64,
    phase: f64,
    variance: f64,
    delay: f64,
    variance_delay: f64,
    time: f64,
}

/// The least errors a relation is given [rad, s]: a fit of a band of a few channels states none
/// for its delay, and weights have to be finite to be summed.
const LEAST_PHASE: f64 = 1e-6;
const LEAST_DELAY: f64 = 1e-15;

/// What the quad says: the phase of a product is that of the hand of its second station minus
/// that of the hand of its first, plus what the feeds give it. Every product that is detected,
/// and in which an unpolarized source leaves [`XY_PART`] or more, is held against the strongest
/// of them; hands of circular stations are not compared (their phases are the alignment's).
fn relations(quad: &Quad, states: &[u8]) -> Vec<Relation> {
    let (a, b) = quad.stations;
    if states[a] == 0 && states[b] == 0 {
        return Vec::new();
    }
    let model = expected(quad, states);
    let usable = |p: usize, q: usize| quad.solved[p][q] && model[p][q].norm() >= XY_PART;
    let products = [(0, 0), (0, 1), (1, 0), (1, 1)];
    let mut out = Vec::new();
    // the pairs of products that differ only in hands of linear stations, strongest pivot first
    let mut order: Vec<(usize, usize)> = products.into_iter().filter(|(p, q)| usable(*p, *q)).collect();
    order.sort_by(|x, y| quad.sigma_phase[x.0][x.1].total_cmp(&quad.sigma_phase[y.0][y.1]));
    let mut tied: Vec<(usize, usize)> = Vec::new();
    for one in order {
        // against the first product before it that it may be compared with
        let allowed =
            |other: &&(usize, usize)| (states[a] != 0 || other.0 == one.0) && (states[b] != 0 || other.1 == one.1);
        if let Some(other) = tied.iter().find(allowed) {
            let apart = |x: &Jones| (x[one.0][one.1] * x[other.0][other.1].conj()).arg();
            let variance = |s: &[[f64; 2]; 2]| s[one.0][one.1].powi(2) + s[other.0][other.1].powi(2);
            out.push(Relation {
                stations: (a, b),
                first: -(one.0 as f64 - other.0 as f64),
                second: one.1 as f64 - other.1 as f64,
                phase: wrap(apart(&quad.fringe) - apart(&model)),
                variance: variance(&quad.sigma_phase).max(LEAST_PHASE * LEAST_PHASE),
                delay: quad.delay[one.0][one.1] - quad.delay[other.0][other.1],
                variance_delay: variance(&quad.sigma_delay).max(LEAST_DELAY * LEAST_DELAY),
                time: quad.time,
            });
        }
        tied.push(one);
    }
    // against a circular station each of its hands gives the phase of the linear one, and a
    // polarized source moves the two by opposite amounts: taken as one, nothing is left of it
    if (states[a] == 0) != (states[b] == 0) && out.len() == 2 {
        let toward = |r: &Relation| if r.first + r.second < 0.0 { -1.0 } else { 1.0 };
        let (one, other) = (out[0], out[1]);
        let (s, t) = (toward(&one), toward(&other));
        let phase = s * one.phase;
        out = vec![Relation {
            first: s * one.first,
            second: s * one.second,
            phase: wrap(phase + wrap(t * other.phase - phase) / 2.0),
            variance: (one.variance + other.variance) / 4.0,
            delay: (s * one.delay + t * other.delay) / 2.0,
            variance_delay: (one.variance_delay + other.variance_delay) / 4.0,
            ..one
        }];
    }
    out
}

/// The middle of angles [rad] at times [s] with their errors, that a few of them far from the
/// rest do not move: about the one that the others are nearest to, the mean of those within
/// three times their error of it. For both the cut and the weights, floor each error at
/// the spread of the scans or [`xy::XY_SURE`], whichever is larger; its error, no less than their
/// scatter says; how many they are; the time it is of; and their rate [rad/s] where six or
/// more show one to [`xy::SLOPE_SIGMAS`] times its error, else zero. A scan of a bright source
/// that was made in another state of the electronics than the scans around it is measured ten
/// times better than they are, and is one such.
fn middle_of(rows: &[(f64, f64, f64)]) -> Option<(f64, f64, usize, f64, f64)> {
    let far = |center: f64| rows.iter().map(|r| wrap(r.1 - center).abs()).sum::<f64>();
    let center = rows.iter().map(|r| r.1).min_by(|a, b| far(*a).total_cmp(&far(*b)))?;
    let mut apart: Vec<f64> = rows.iter().map(|r| wrap(r.1 - center).abs()).collect();
    apart.sort_by(f64::total_cmp);
    let spread = 1.4826 * apart[apart.len() / 2];
    // Use the same error floor for the weights and the outlier cut. A bright scan
    // just inside the cut cannot then outweigh all the weaker ones together.
    let kept: Vec<_> = rows
        .iter()
        .map(|&(time, phase, sigma)| (time, wrap(phase - center), sigma.max(xy::XY_SURE)))
        .filter(|r| r.1.abs() <= 3.0 * r.2.max(spread))
        .map(|(t, y, sigma)| (t, y, sigma.max(spread).powi(-2), sigma))
        .collect();
    let weight: f64 = kept.iter().map(|r| r.2).sum();
    if kept.is_empty() || weight.is_nan() || weight <= 0.0 {
        return None;
    }
    let time = kept.iter().map(|r| r.2 * r.0).sum::<f64>() / weight;
    let mean = kept.iter().map(|r| r.2 * r.1).sum::<f64>() / weight;
    // The spread includes any real drift. For errors propagate the scan uncertainties
    // through the weighted fit, or take the scatter about that fit if larger.
    let scatter = |rate: f64, free: usize| -> f64 {
        let chi2: f64 = kept.iter().map(|r| r.2 * (r.1 - mean - rate * (r.0 - time)).powi(2)).sum();
        if kept.len() > free { chi2 / (kept.len() - free) as f64 } else { 0.0 }
    };
    let sxx = kept.iter().map(|r| r.2 * (r.0 - time).powi(2)).sum::<f64>();
    let mut rate = 0.0;
    if kept.len() >= 6 && sxx > 0.0 {
        let slope = kept.iter().map(|r| r.2 * (r.0 - time) * r.1).sum::<f64>() / sxx;
        let variance = kept.iter().map(|r| (r.2 * (r.0 - time) * r.3 / sxx).powi(2)).sum::<f64>();
        if slope.abs() >= xy::SLOPE_SIGMAS * variance.max(scatter(slope, 2) / sxx).sqrt() {
            rate = slope;
        }
    }
    let free = if rate == 0.0 { 1 } else { 2 };
    let variance = kept.iter().map(|r| (r.2 * r.3 / weight).powi(2)).sum::<f64>();
    let sigma = variance.max(scatter(rate, free) / weight).sqrt();
    Some((wrap(center + mean), sigma, kept.len(), time, rate))
}

/// The inverse of a small symmetric positive definite matrix (row-major `n x n`), by elimination;
/// `None` where it is not one.
fn inverse(mut a: Vec<f64>, n: usize) -> Option<Vec<f64>> {
    let mut inv: Vec<f64> = (0..n * n).map(|k| if k / n == k % n { 1.0 } else { 0.0 }).collect();
    for col in 0..n {
        let pivot = (col..n).max_by(|x, y| a[x * n + col].abs().total_cmp(&a[y * n + col].abs()))?;
        if a[pivot * n + col].abs() < 1e-12 * (1.0 + a[col * n + col].abs()) {
            return None;
        }
        for k in 0..n {
            a.swap(col * n + k, pivot * n + k);
            inv.swap(col * n + k, pivot * n + k);
        }
        let d = a[col * n + col];
        for k in 0..n {
            a[col * n + k] /= d;
            inv[col * n + k] /= d;
        }
        for row in (0..n).filter(|r| *r != col) {
            let f = a[row * n + col];
            for k in 0..n {
                a[row * n + k] -= f * a[col * n + k];
                inv[row * n + k] -= f * inv[col * n + k];
            }
        }
    }
    Some(inv)
}

/// The phase between X and Y of every linear station of `states` in every scan and band that the
/// quads determine it in: keyed by `(source, scan, band, station)`.
///
/// The relations of all baselines of a scan in a band are solved together. A baseline of feeds
/// that are neither parallel nor crossed, or one to a circular station, gives the phase of a
/// station by itself; one of parallel feeds gives the difference of its two stations, one of
/// crossed feeds their sum. Sums and differences alone leave every phase half a turn uncertain
/// together (R and L changing places at every linear station at once): a station is solved
/// where a chain of relations ties it to a phase that is known by itself.
fn measure(quads: &[Quad], states: &[u8]) -> BTreeMap<(usize, usize, usize, usize), Measured> {
    let mut by_scan: BTreeMap<(usize, usize, usize), Vec<Relation>> = BTreeMap::new();
    for quad in quads {
        let found = relations(quad, states);
        if !found.is_empty() {
            by_scan.entry((quad.source, quad.scan, quad.band)).or_default().extend(found);
        }
    }
    let mut out = BTreeMap::new();
    for (key, list) in by_scan {
        // a start: every station from a relation in which all else is known
        let ns = states.len();
        let mut start: Vec<Option<f64>> = vec![None; ns];
        loop {
            let unknown = |r: &Relation| {
                let open = |station: usize, c: f64| c != 0.0 && start[station].is_none();
                (open(r.stations.0, r.first), open(r.stations.1, r.second))
            };
            let next = list
                .iter()
                .filter(|r| matches!(unknown(r), (true, false) | (false, true)))
                .min_by(|x, y| x.variance.total_cmp(&y.variance));
            let Some(r) = next else { break };
            let known = |station: usize, c: f64| if c == 0.0 { 0.0 } else { c * start[station].unwrap_or(0.0) };
            if unknown(r).0 {
                start[r.stations.0] = Some(wrap((r.phase - known(r.stations.1, r.second)) / r.first));
            } else {
                start[r.stations.1] = Some(wrap((r.phase - known(r.stations.0, r.first)) / r.second));
            }
        }
        let solved: Vec<usize> = (0..ns).filter(|s| start[*s].is_some()).collect();
        let n = solved.len();
        if n == 0 {
            continue;
        }
        let at = |station: usize| solved.iter().position(|s| *s == station);
        // the relations among the stations that have a start
        let used: Vec<(&Relation, [Option<usize>; 2])> = list
            .iter()
            .map(|r| (r, [at(r.stations.0).filter(|_| r.first != 0.0), at(r.stations.1).filter(|_| r.second != 0.0)]))
            .filter(|(r, places)| (r.first == 0.0 || places[0].is_some()) && (r.second == 0.0 || places[1].is_some()))
            .collect();
        let mut x: Vec<f64> = solved.iter().map(|s| start[*s].unwrap_or(0.0)).collect();
        let mut delays = vec![0.0; n];
        let (mut covariance, mut covariance_delay) = (vec![0.0; n * n], vec![0.0; n * n]);
        let mut failed = false;
        for kind in 0..2 {
            // phases: a few steps on what is left within half a turn; delays: one step from zero,
            // and one more for what is left after it
            for _ in 0..if kind == 0 { 4 } else { 2 } {
                let (mut normal, mut rhs, mut chi2) = (vec![0.0; n * n], vec![0.0; n], 0.0);
                for (r, places) in &used {
                    let c = [r.first, r.second];
                    let value = |x: &[f64]| (0..2).map(|k| places[k].map_or(0.0, |i| c[k] * x[i])).sum::<f64>();
                    let (left, w) = if kind == 0 {
                        (wrap(r.phase - value(&x)), 1.0 / r.variance)
                    } else {
                        (r.delay - value(&delays), 1.0 / r.variance_delay)
                    };
                    chi2 += w * left * left;
                    for k in 0..2 {
                        let Some(i) = places[k] else { continue };
                        rhs[i] += w * c[k] * left;
                        for l in 0..2 {
                            if let Some(j) = places[l] {
                                normal[i * n + j] += w * c[k] * c[l];
                            }
                        }
                    }
                }
                let Some(inv) = inverse(normal, n) else {
                    failed = true;
                    break;
                };
                let step: Vec<f64> = (0..n).map(|i| (0..n).map(|j| inv[i * n + j] * rhs[j]).sum()).collect();
                let target = if kind == 0 { &mut x } else { &mut delays };
                (0..n).for_each(|i| target[i] += step[i]);
                // relations that disagree by more than their errors (leakage, polarization) say
                // what the errors are worth
                let spare = used.len().saturating_sub(n);
                let scale = if spare > 0 { (chi2 / spare as f64).max(1.0) } else { 1.0 };
                let scaled: Vec<f64> = inv.iter().map(|v| v * scale).collect();
                if kind == 0 {
                    covariance = scaled;
                } else {
                    covariance_delay = scaled;
                }
            }
        }
        if failed {
            continue;
        }
        let time = list.iter().map(|r| r.time).sum::<f64>() / list.len() as f64;
        for (i, station) in solved.iter().enumerate() {
            out.insert(
                (key.0, key.1, key.2, *station),
                Measured {
                    time,
                    phase: wrap(x[i]),
                    delay: delays[i],
                    sigma_phase: covariance[i * n + i].max(0.0).sqrt(),
                    sigma_delay: covariance_delay[i * n + i].max(0.0).sqrt(),
                },
            );
        }
    }
    out
}

/// How far the amplitudes of the products are from what an unpolarized source leaves in them with
/// the feeds of `states`, each quad with a flux of its own: the root of the squares that are left
/// over the squares of the amplitudes. Feeds that are taken a quarter turn off have the parallel
/// and the cross products change places, and a circular station taken for a linear one has four
/// products alike where two are empty.
fn pattern_left(quads: &[Quad], states: &[u8]) -> f64 {
    let (mut left, mut all) = (0.0, 0.0);
    for quad in quads {
        let model = expected(quad, states);
        let cells = [(0, 0), (0, 1), (1, 0), (1, 1)].map(|(p, q)| (quad.fringe[p][q].norm(), model[p][q].norm()));
        let flux = cells.iter().map(|(a, m)| a * m).sum::<f64>() / cells.iter().map(|(_, m)| m * m).sum::<f64>();
        left += cells.iter().map(|(a, m)| (a - flux * m).powi(2)).sum::<f64>();
        all += cells.iter().map(|(a, _)| a * a).sum::<f64>();
    }
    if all > 0.0 { (left / all).sqrt() } else { f64::INFINITY }
}

/// The matrix of a station for [`convert`]: the identity for a circular one.
fn matrix(kind: Kind, xy: f64) -> Jones {
    match kind {
        Kind::Linear => feed::circular_from_linear(xy),
        Kind::Circular => feed::UNPOLARIZED,
    }
}

/// The products of circular hands from those of a baseline whose stations have the matrices
/// `first` and `second`.
fn converted(first: &Jones, products: &Jones, second: &Jones) -> Jones {
    let mut out = [[Complex::new(0.0, 0.0); 2]; 2];
    for (p2, row) in out.iter_mut().enumerate() {
        for (q2, cell) in row.iter_mut().enumerate() {
            for p in 0..2 {
                for q in 0..2 {
                    *cell += first[p2][p].conj() * second[q2][q] * products[p][q];
                }
            }
        }
    }
    out
}

/// The cross hands over the parallel hands of the quads once they are converted with the feeds
/// of `states` and the phases `measured` (the root of the ratio of the powers), and how many
/// quads that is of. Every quad of a linear station is converted with the phase of that station
/// in its band, the mean of all its measurements there: what belongs to the station and not to
/// the scan. A quad of a linear station without any is left out.
fn cross_left(
    quads: &[Quad],
    states: &[u8],
    measured: &BTreeMap<(usize, usize, usize, usize), Measured>,
) -> (f64, usize) {
    let mut sums: BTreeMap<(usize, usize), Complex<f64>> = BTreeMap::new();
    for (key, m) in measured {
        let weight = 1.0 / (m.sigma_phase * m.sigma_phase).max(f64::MIN_POSITIVE);
        *sums.entry((key.3, key.2)).or_insert(Complex::new(0.0, 0.0)) += Complex::from_polar(weight, m.phase);
    }
    let (mut cross, mut parallel, mut used) = (0.0, 0.0, 0usize);
    for quad in quads {
        let of = |station: usize| match states[station] {
            0 => Some(matrix(Kind::Circular, 0.0)),
            _ => sums.get(&(station, quad.band)).map(|sum| matrix(Kind::Linear, sum.arg())),
        };
        let (Some(first), Some(second)) = (of(quad.stations.0), of(quad.stations.1)) else { continue };
        let made = converted(&first, &quad.fringe, &second);
        cross += made[0][1].norm_sqr() + made[1][0].norm_sqr();
        parallel += made[0][0].norm_sqr() + made[1][1].norm_sqr();
        used += 1;
    }
    (if parallel > 0.0 { (cross / parallel).sqrt() } else { f64::INFINITY }, used)
}

/// [`cross_left`] with every quad converted with the phases that were measured on its own scan:
/// what the feeds of `states` leave in the cross hands whatever the phases do between scans. A
/// quad of a linear station that its scan does not measure is left out.
fn cross_left_each(
    quads: &[Quad],
    states: &[u8],
    measured: &BTreeMap<(usize, usize, usize, usize), Measured>,
) -> (f64, usize) {
    let (mut cross, mut parallel, mut used) = (0.0, 0.0, 0usize);
    for quad in quads {
        let of = |station: usize| match states[station] {
            0 => Some(matrix(Kind::Circular, 0.0)),
            _ => measured.get(&(quad.source, quad.scan, quad.band, station)).map(|m| matrix(Kind::Linear, m.phase)),
        };
        let (Some(first), Some(second)) = (of(quad.stations.0), of(quad.stations.1)) else { continue };
        let made = converted(&first, &quad.fringe, &second);
        cross += made[0][1].norm_sqr() + made[1][0].norm_sqr();
        parallel += made[0][0].norm_sqr() + made[1][1].norm_sqr();
        used += 1;
    }
    (if parallel > 0.0 { (cross / parallel).sqrt() } else { f64::INFINITY }, used)
}

/// What the conversion leaves in the cross hands of the quads, per station and scan
/// (`(source, scan, station)`), and how many quads that is of: every quad converted with the
/// phase that `phase` gives for a linear station in its band at its time, as the conversion
/// has it. A quad of a station without one is left out.
fn cross_left_own(
    quads: &[Quad],
    states: &[u8],
    phase: &dyn Fn(usize, &Quad) -> Option<f64>,
) -> BTreeMap<(usize, usize, usize), (f64, usize)> {
    let mut powers: BTreeMap<(usize, usize, usize), (f64, f64, usize)> = BTreeMap::new();
    for quad in quads {
        let of = |station: usize| match states[station] {
            0 => Some(matrix(Kind::Circular, 0.0)),
            _ => phase(station, quad).map(|phase| matrix(Kind::Linear, phase)),
        };
        let (Some(first), Some(second)) = (of(quad.stations.0), of(quad.stations.1)) else { continue };
        let made = converted(&first, &quad.fringe, &second);
        for station in [quad.stations.0, quad.stations.1] {
            let at = powers.entry((quad.source, quad.scan, station)).or_insert((0.0, 0.0, 0));
            at.0 += made[0][1].norm_sqr() + made[1][0].norm_sqr();
            at.1 += made[0][0].norm_sqr() + made[1][1].norm_sqr();
            at.2 += 1;
        }
    }
    let ratio = |cross: f64, parallel: f64| if parallel > 0.0 { (cross / parallel).sqrt() } else { f64::INFINITY };
    powers.into_iter().map(|(key, (cross, parallel, used))| (key, (ratio(cross, parallel), used))).collect()
}

/// The feed of every station by its mount, and the mounts by name.
type ByMount = (Vec<Feed>, Vec<(String, Mount)>);

/// The visibilities and the weights of one row, to be written.
type Cells<'a> = (&'a mut [Complex<f32>], &'a mut [f32]);

/// What [`prepare`] needs of the stations of a file: their numbers in order, their names, and the
/// feed of each by its mount.
pub(crate) struct Array {
    pub numbers: Vec<i32>,
    pub names: Vec<String>,
}

impl Array {
    pub(crate) fn of(data: &Data) -> Array {
        let mut numbers: Vec<i32> = data.baseline.iter().flat_map(|b| [b.0, b.1]).collect();
        numbers.sort_unstable();
        numbers.dedup();
        let name = |no: &i32| data.antennas.iter().find(|a| a.0 == *no).map_or_else(|| no.to_string(), |a| a.1.clone());
        Array { names: numbers.iter().map(name).collect(), numbers }
    }

    pub(crate) fn station(&self, no: i32) -> usize {
        self.numbers.binary_search(&no).unwrap_or(0)
    }

    /// The feed of every station by its mount, as named or as the file says; or why not, for a
    /// message that goes on with `without`.
    pub(crate) fn feeds(
        &self,
        data: &Data,
        named: &[(String, Mount)],
        without: &str,
    ) -> std::result::Result<ByMount, String> {
        let (mut feeds, mut mounts) = (Vec::new(), Vec::new());
        for (no, name) in self.numbers.iter().zip(&self.names) {
            let antenna = data.geometry.iter().find(|a| a.no == *no);
            let named = named.iter().find(|m| m.0.eq_ignore_ascii_case(name)).map(|m| m.1);
            let Some(mount) = named.or_else(|| antenna.and_then(|a| Mount::of_code(a.mount))) else {
                let said =
                    antenna.map_or("no antenna table".to_string(), |a| format!("mount {}", feed::code_name(a.mount)));
                return Err(format!(
                    "station {name} has {said} in the file: its feed angle is not computed, and {without}. A mount can \
                     be named ({})",
                    Mount::ALL.map(Mount::name).join(", ")
                ));
            };
            let Some(feed) = antenna.and_then(|a| Feed::new(mount, a.xyz)) else {
                return Err(format!(
                    "station {name} has no coordinates in the file: its feed angle is not computed, and {without}"
                ));
            };
            feeds.push(feed);
            mounts.push((name.clone(), mount));
        }
        Ok((feeds, mounts))
    }
}

/// The feed angles of the stations by their mounts: what linear feeds would show on a source.
pub(crate) struct Angles {
    feeds: Vec<Feed>,
    sky: Sky,
}

impl Angles {
    /// Of the stations of `data`, in the order of their numbers; or why not.
    pub(crate) fn of(data: &Data, opt: &Options) -> std::result::Result<Angles, String> {
        let array = Array::of(data);
        let (feeds, _) = array.feeds(data, &opt.mounts, "what linear feeds would show there is not known")?;
        let (first, last) =
            data.time.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), t| (a.min(*t), b.max(*t)));
        Ok(Angles { feeds, sky: Sky::new(data.day0, (first + last) / 2.0) })
    }

    /// The angle of the feed of station `b` from that of station `a` on a source at a time [rad].
    pub(crate) fn between(&self, a: usize, b: usize, source: &Source, time: f64) -> f64 {
        let toward = self.sky.toward(source.ra, source.dec, time);
        self.feeds[b].angle(toward) - self.feeds[a].angle(toward)
    }
}

/// Every combination of one state per station from `allowed`, or, where those are more than
/// [`EVERY_SET`], a search that changes one station at a time: from every station linear where
/// it may be, and from every station circular where it may be (the two ends that a set of
/// stations and the set of all the others are reached from).
fn search(allowed: &[Vec<u8>], merit: &(dyn Fn(&[u8]) -> f64 + Sync)) -> Vec<(States, f64)> {
    let combinations: f64 = allowed.iter().map(|a| a.len() as f64).product();
    if combinations <= EVERY_SET {
        let mut all: Vec<States> = vec![Vec::new()];
        for options in allowed {
            all = all.iter().flat_map(|head| options.iter().map(move |o| [head.as_slice(), &[*o]].concat())).collect();
        }
        return all.into_par_iter().map(|states| (merit(&states), states)).map(|(m, s)| (s, m)).collect();
    }
    let mut tried: Vec<(States, f64)> = Vec::new();
    for from in [1u8, 0] {
        let mut states: States = allowed.iter().map(|a| *a.iter().find(|s| **s == from).unwrap_or(&a[0])).collect();
        let mut least = merit(&states);
        tried.push((states.clone(), least));
        for _ in 0..4 {
            let before = states.clone();
            for station in 0..allowed.len() {
                for &option in &allowed[station] {
                    if option == states[station] {
                        continue;
                    }
                    let mut other = states.clone();
                    other[station] = option;
                    let value = merit(&other);
                    tried.push((other.clone(), value));
                    if value <= least {
                        (states, least) = (other, value);
                    }
                }
            }
            if states == before {
                break;
            }
        }
    }
    tried
}

/// What a station shows of a tone in a band: the sums of its pairs of products in time, with
/// their variances.
type Series = Vec<(f64, Complex<f64>)>;

/// The data made of linear feeds, or why they were not taken for linear feeds (a sentence).
pub(crate) type Prepared = std::result::Result<Box<(Data, Feeds)>, String>;

/// The data of a file with linear feeds as data of circular hands, and what was found on the
/// way; or why not, where no station is taken to have linear feeds: none is named or said by
/// the file to have them, and the cross hands, where the file has them, do not show any. An
/// error where the feeds are linear and are not converted, or where the four products do not
/// tell what the feeds are.
pub(crate) fn prepare(data: &Data, opt: &Options) -> Result<Prepared> {
    let path = Path::new(&data.input.path);
    let mistake = |detail: String| Error::out_of_range("linear feeds", detail);
    let array = Array::of(data);
    let ns = array.names.len();
    if let Some((unknown, _)) = opt.feeds.iter().find(|f| !array.names.iter().any(|s| s.eq_ignore_ascii_case(&f.0))) {
        return Err(Error::Missing(format!(
            "station {unknown}, whose feeds are named: the data have {}",
            array.names.join(", ")
        )));
    }
    // what is known of every station before the data are asked
    let stated: Vec<Option<(Kind, Known)>> = (0..ns)
        .map(|s| {
            let named = opt.feeds.iter().find(|f| f.0.eq_ignore_ascii_case(&array.names[s]));
            let file = data.feeds.iter().find(|f| f.0 == array.numbers[s] && f.1 == Kind::Linear);
            named.map(|f| (f.1, Known::Named)).or(file.map(|f| (f.1, Known::File)))
        })
        .collect();
    let any_linear = stated.iter().flatten().any(|s| s.0 == Kind::Linear);
    if data.hands.len() != 2 || data.cross.is_empty() {
        if !any_linear {
            return Ok(Err("the data hold no cross products beside the parallel ones".into()));
        }
        let linear: Vec<&str> = (0..ns)
            .filter(|s| stated[*s].is_some_and(|x| x.0 == Kind::Linear))
            .map(|s| array.names[s].as_str())
            .collect();
        return Err(mistake(format!(
            "{} {} linear feeds, and {} has no cross products (XY and YX, or RL and LR under the labels of \
             circular feeds) beside the parallel ones: one product of linear feeds holds the source by the cosine \
             of the angle between the feeds of its two stations, and the rest is in the cross products",
            linear.join(", "),
            if linear.len() == 1 { "has" } else { "have" },
            path.display()
        )));
    }
    let (n_band, n_chan) = (data.bands.len(), data.n_chan);
    let pair = |row: usize| (array.station(data.baseline[row].0), array.station(data.baseline[row].1));

    // the sources to look at: the one that is named (the target apart, which the alignment
    // refuses), or all but the target and the check source
    let by_name = |name: &str| data.sources.iter().find(|s| s.name.eq_ignore_ascii_case(name));
    let target = by_name(&opt.target).map(|s| s.id);
    let others: Vec<i32> =
        [target, opt.check.as_deref().and_then(by_name).map(|s| s.id)].into_iter().flatten().collect();
    let seen: std::collections::BTreeSet<i32> = data.source.iter().copied().collect();
    let mut candidates: Vec<&Source> = match &opt.align {
        Some(name) => by_name(name).filter(|s| Some(s.id) != target).into_iter().collect(),
        None => data.sources.iter().filter(|s| seen.contains(&s.id) && !others.contains(&s.id)).collect(),
    };
    if candidates.is_empty() {
        return Ok(Err("there is no source to look at: the one named to align on is the target, or not there".into()));
    }
    // A polarized tone has all four products at one strength whatever the feed angles. Test
    // automatic candidates on their continuum alone: a channel of interference need not cost
    // the rest of a bright source. Sources named explicitly are the observer's choice.
    let rows_of = |of: &Data, id: i32| -> Vec<usize> { (0..of.rows()).filter(|r| of.source[*r] == id).collect() };
    let mut peaks = BTreeMap::new();
    if opt.align.is_none() {
        for s in candidates.iter().filter(|s| !s.name.eq_ignore_ascii_case(&opt.calibrator)) {
            for line in lines(data, &rows_of(data, s.id), None, LINE_SURE) {
                peaks.insert((s.id, line.band), line.channels);
            }
        }
    }
    // the sources that the kinds of the feeds and the table of phases are taken from; the scans
    // of the calibrator say what the phases do between those of a named source besides
    let named = candidates.len();
    let calibrator = by_name(&opt.calibrator).filter(|s| !candidates.iter().any(|c| c.id == s.id));
    if let Some(calibrator) = calibrator.filter(|_| opt.xy_calibrator) {
        candidates.push(calibrator);
    }

    let without = "the four products of linear feeds are not put together without it";
    let (feeds, _) = match array.feeds(data, &opt.mounts, without) {
        Ok(feeds) => feeds,
        Err(why) if !any_linear => return Ok(Err(why)),
        Err(why) => return Err(mistake(why)),
    };
    let (first, last) = data.time.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), t| (a.min(*t), b.max(*t)));
    let sky = Sky::new(data.day0, (first + last) / 2.0);

    // the scans of every candidate, and the fringe of every product of every baseline and band
    let scan = data.scans(opt.scan_gap);
    let scans: Vec<Vec<Vec<usize>>> = candidates
        .iter()
        .map(|on| {
            let mut by_scan: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
            (0..data.rows())
                .filter(|r| data.source[*r] == on.id)
                .for_each(|r| by_scan.entry(scan[r]).or_default().push(r));
            let mut scans: Vec<Vec<usize>> = by_scan.into_values().collect();
            scans.iter_mut().for_each(|rows| rows.sort_by(|a, b| data.time[*a].total_cmp(&data.time[*b])));
            scans.sort_by(|a, b| data.time[a[0]].total_cmp(&data.time[b[0]]));
            scans
        })
        .collect();
    let single = align::groups(&data.bands, n_chan, Combine::None)?;
    let middle: Vec<f64> = single.iter().map(|g| (g.freq[0] + g.freq[g.freq.len() - 1]) / 2.0).collect();
    let solve_options = SolveOptions { limit: opt.limit, ..Default::default() };
    // one product of one band of a scan: `which` 0 and 1 the parallel ones, 2 and 3 the cross ones
    let product = |rows: &[usize], band: usize, which: usize| -> Vec<antenna::Baseline> {
        let group = &single[band];
        let nf = group.freq.len();
        let mut baselines: BTreeMap<(usize, usize), antenna::Baseline> = BTreeMap::new();
        for &row in rows {
            let b = baselines
                .entry(pair(row))
                .or_insert_with(|| antenna::Baseline { stations: pair(row), ..Default::default() });
            b.time.push(data.time[row]);
            let base = b.vis.len();
            b.vis.resize(base + nf, Complex::new(0.0, 0.0));
            b.weight.resize(base + nf, 0.0);
            let peak = peaks.get(&(data.source[row], band));
            for chan in 0..n_chan {
                if peak.is_some_and(|&(from, to)| (from..to).contains(&chan)) {
                    continue;
                }
                let at = ((row * 2 + which % 2) * n_band + band) * n_chan + chan;
                let (vis, w) =
                    if which < 2 { (data.vis[at], data.weight[at]) } else { (data.cross[at], data.cross_weight[at]) };
                let to = base + group.cell[0][chan];
                (b.vis[to], b.weight[to]) = (Complex::new(f64::from(vis.re), f64::from(vis.im)), f64::from(w));
            }
        }
        baselines.into_values().collect()
    };
    let jobs: Vec<(usize, usize, usize)> = (0..candidates.len())
        .flat_map(|c| (0..scans[c].len()).flat_map(move |k| (0..n_band).map(move |band| (c, k, band))))
        .collect();
    let mut quads: Vec<Quad> = jobs
        .par_iter()
        .flat_map_iter(|&(c, k, band)| {
            let rows = &scans[c][k];
            let freq = &single[band].freq;
            let all: Vec<Vec<antenna::Baseline>> = (0..4).map(|which| product(rows, band, which)).collect();
            let mut out = Vec::new();
            for (at, b) in all[0].iter().enumerate() {
                // [p][q] of the products: 0 is (0, 0), 1 is (1, 1), 2 is (0, 1), 3 is (1, 0)
                let fringe = |which: usize| {
                    let of = all[which].get(at).filter(|other| other.stations == b.stations)?;
                    antenna::fringe(of, freq, &solve_options).ok().flatten()
                };
                let found = [[fringe(0), fringe(2)], [fringe(3), fringe(1)]];
                let Some(time) = found.iter().flatten().flatten().map(|f| f.time).next() else { continue };
                let (ra, dec) = (candidates[c].ra, candidates[c].dec);
                let toward = sky.toward(ra, dec, time);
                let mut quad = Quad {
                    source: c,
                    scan: k,
                    band,
                    stations: b.stations,
                    time,
                    chi: (feeds[b.stations.0].angle(toward), feeds[b.stations.1].angle(toward)),
                    fringe: [[Complex::new(0.0, 0.0); 2]; 2],
                    solved: [[false; 2]; 2],
                    delay: [[0.0; 2]; 2],
                    sigma_phase: [[0.0; 2]; 2],
                    sigma_delay: [[0.0; 2]; 2],
                };
                for (p, row) in found.iter().enumerate() {
                    for (q, f) in row.iter().enumerate() {
                        let Some(f) = f else { continue };
                        // the phase at the epoch of the quad
                        let phase = f.station.phase - std::f64::consts::TAU * f.freq * (time - f.time) * f.station.rate;
                        quad.fringe[p][q] = Complex::from_polar(f.amplitude, phase);
                        quad.solved[p][q] = true;
                        quad.delay[p][q] = f.station.delay;
                        quad.sigma_phase[p][q] = f.station.sigma_phase;
                        quad.sigma_delay[p][q] = f.station.sigma_delay;
                    }
                }
                out.push(quad);
            }
            out
        })
        .collect();

    // A line without a detected continuum is no reference for the feeds. Remove it from
    // the weak scan search too. Keep the source indices stable for the other scans.
    let mut with_line = Vec::new();
    let mut excluded = vec![false; candidates.len()];
    for (c, source) in candidates.iter().enumerate() {
        if (0..n_band).any(|band| peaks.contains_key(&(source.id, band)))
            && !quads.iter().any(|q| q.source == c && strong(q))
        {
            excluded[c] = true;
            with_line.push(source.name.clone());
        }
    }
    quads.retain(|q| !excluded[q.source]);
    let omitted = if with_line.is_empty() {
        String::new()
    } else {
        format!(" ({} left out: line without a detected continuum)", with_line.join(", "))
    };

    // what says something of the kinds of the feeds: the fringes of the sources that were named
    // or found in which two products are well detected. A weak source has most of its fringes
    // without a cross hand that is seen, and that is not a cross hand that is not there
    let decisive: Vec<Quad> = quads.iter().filter(|q| q.source < named && strong(q)).cloned().collect();
    let listed = |list: &[&Source]| -> String {
        let names: Vec<&str> = list.iter().map(|s| s.name.as_str()).collect();
        if names.len() > 6 { format!("{} sources", names.len()) } else { names.join(", ") }
    };
    // how many of them every station has, and in how many the cross hands are above the limit
    let mut above = vec![(0usize, 0usize); ns];
    for quad in &decisive {
        // (parallel hands that are not detected beside cross hands that are: above any limit)
        let ratio = (quad.fringe[0][1].norm() + quad.fringe[1][0].norm())
            / (quad.fringe[0][0].norm() + quad.fringe[1][1].norm());
        for station in [quad.stations.0, quad.stations.1] {
            above[station] = (above[station].0 + usize::from(ratio > CROSS_LIMIT), above[station].1 + 1);
        }
    }
    if stated.iter().all(|s| s.is_some_and(|x| x.0 == Kind::Circular)) {
        return Ok(Err("every station is named as one with circular feeds (--feeds)".into()));
    }
    if decisive.is_empty() && !any_linear {
        return Ok(Err(format!(
            "no fringe says what the feeds are: it takes a baseline in a band of a scan of {} in which two products \
             are detected to {STRONG} rad of phase{omitted}; --align names a source",
            listed(&candidates[..named])
        )));
    }
    // a feed that is detected in no product: half of a linear station is not made into circular
    // hands, and whether the station is linear is not told by the half that is left
    let mut detected = vec![[0usize; 2]; ns];
    for quad in &quads {
        for (p, q) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
            if quad.solved[p][q] {
                detected[quad.stations.0][p] += 1;
                detected[quad.stations.1][q] += 1;
            }
        }
    }
    let dead = |s: usize| (0..2).find(|f| detected[s][*f] == 0 && detected[s][1 - *f] >= DEAD_FEED);
    if let Some((s, feed)) = (0..ns)
        .filter(|s| !stated[*s].is_some_and(|x| x.0 == Kind::Circular))
        .find_map(|s| dead(s).map(|feed| (s, feed)))
    {
        let which = ["first (X, or R as the file labels it)", "second (Y, or L as the file labels it)"][feed];
        let name = &array.names[s];
        return Err(mistake(format!(
            "{name} has no product with its {which} feed detected on {}, and {} with its other feed: {}. A station \
             with one feed has one product per baseline, and it is not fitted with the two hands of the others: \
             --combine bands fits the bands of one product (or the station is left out of the file)",
            listed(&candidates),
            detected[s][1 - feed],
            match stated[s] {
                Some(_) => "it is said to have linear feeds, and one linear feed is not made into a circular hand, \
                            which takes both"
                    .to_string(),
                None => format!(
                    "whether its feeds are linear is not told by one of them, and one linear feed is not made into \
                     a circular hand, which takes both. If they are circular, --feeds says so ({name}=circular)"
                ),
            }
        )));
    }
    // which stations may be what: as stated; every other station that a fringe says something
    // of may be anything, since a station whose feeds are parallel to those of the others shows
    // nothing in its cross hands and may still be linear
    let allowed: Vec<Vec<u8>> = (0..ns)
        .map(|s| match stated[s] {
            Some((Kind::Circular, _)) => vec![0],
            Some((Kind::Linear, _)) => vec![1, 2],
            None if above[s].1 > 0 => vec![0, 1, 2],
            None => vec![0],
        })
        .collect();
    let measured_all = |states: &[u8], measured: &BTreeMap<(usize, usize, usize, usize), Measured>| {
        (0..ns).all(|s| states[s] == 0 || above[s].1 == 0 || measured.keys().any(|key| key.3 == s))
    };
    // what a set of feeds leaves: in the cross hands once the products are converted with its
    // phases, and in the pattern of the amplitudes. A set whose phases are not measured leaves
    // what the amplitudes say alone: it is no way to convert, and it is a way for the feeds to be
    let merit = |states: &[u8]| {
        let measured = measure(&decisive, states);
        // each scan with its own phases: they may move between two scans. What the mean phase
        // of a station leaves counts a little besides, so that of two sets of feeds that leave
        // as little the one whose phases stay where they are is taken
        let (left, used) = cross_left_each(&decisive, states, &measured);
        let steady = cross_left(&decisive, states, &measured).0;
        let pattern = pattern_left(&decisive, states);
        if used == 0 || !left.is_finite() {
            pattern
        } else {
            left.hypot(pattern) + 0.1 * if steady.is_finite() { steady } else { 1.0 }
        }
    };
    let convertible = |states: &[u8]| measured_all(states, &measure(&decisive, states));
    let tried = search(&allowed, &merit);
    let as_labeled = cross_left(&decisive, &vec![0; ns], &BTreeMap::new()).0;
    let Some(best) = tried.iter().min_by(|a, b| a.1.total_cmp(&b.1)).filter(|t| t.1.is_finite()) else {
        if !any_linear {
            return Ok(Err(format!("no fringe of {} says what the feeds are{omitted}", listed(&candidates[..named]))));
        }
        return Err(undetermined(&array, &stated, &candidates, &omitted, None));
    };
    let kinds = |states: &[u8]| states.iter().map(|s| kind_of(*s)).collect::<Vec<_>>();
    let said = |states: &[u8]| -> String {
        let of = |kind: Kind| -> Vec<&str> {
            (0..ns).filter(|s| kind_of(states[*s]) == kind).map(|s| array.names[s].as_str()).collect()
        };
        match (of(Kind::Linear), of(Kind::Circular)) {
            (linear, _) if linear.is_empty() => "circular feeds at every station".to_string(),
            (linear, circular) if circular.is_empty() => format!("linear feeds at {}", linear.join(", ")),
            (linear, circular) => {
                format!("linear feeds at {} and circular at {}", linear.join(", "), circular.join(", "))
            }
        }
    };
    // the sets of other kinds that fit about as well, the best of each
    let near = |t: &&(States, f64)| t.1 <= ABOUT_AS_WELL.0 * best.1 + ABOUT_AS_WELL.1;
    let mut rivals: Vec<&(States, f64)> = Vec::new();
    let mut others: Vec<&(States, f64)> = tried.iter().filter(near).filter(|t| kinds(&t.0) != kinds(&best.0)).collect();
    others.sort_by(|a, b| a.1.total_cmp(&b.1));
    for other in others {
        if !rivals.iter().any(|r| kinds(&r.0) == kinds(&other.0)) {
            rivals.push(other);
        }
    }
    // two sets that fit every scan about as well may differ in what they ask of the phases
    // between X and Y from one scan to the next: a linear and a circular station that change
    // places have them turn by twice the angle between their feeds. Where one set leaves clearly
    // less with one phase per station and band for all scans, that set is taken, and said
    let steady = |states: &[u8]| {
        let measured = measure(&decisive, states);
        let (left, used) = cross_left(&decisive, states, &measured);
        let pattern = pattern_left(&decisive, states);
        if used == 0 || !left.is_finite() { pattern } else { left.hypot(pattern) }
    };
    let mut by_steadiness: Option<String> = None;
    let (best, rivals) = if rivals.is_empty() {
        (best, rivals)
    } else {
        let all: Vec<(&(States, f64), f64)> = tried.iter().filter(near).map(|t| (t, steady(&t.0))).collect();
        let first = all.iter().min_by(|a, b| a.1.total_cmp(&b.1)).map_or((best, f64::INFINITY), |x| *x);
        let other =
            all.iter().filter(|x| kinds(&x.0.0) != kinds(&first.0.0)).min_by(|a, b| a.1.total_cmp(&b.1)).copied();
        match other {
            Some(other) if other.1 > ABOUT_AS_WELL.0 * first.1 + ABOUT_AS_WELL.1 => {
                by_steadiness = Some(format!(
                    "the kinds of the feeds ({}) are told by the phases between X and Y staying where they are from \
                     one scan to the next: {} fit every scan by itself about as well ({:.2} of the parallel hands \
                     left, against {:.2}), and with one phase per station and band for all scans they leave {:.2} \
                     against {:.2}. A phase that did change between the scans would undo that: --feeds names the \
                     kinds",
                    said(&first.0.0),
                    said(&other.0.0),
                    other.0.1,
                    first.0.1,
                    other.1,
                    first.1
                ));
                (first.0, Vec::new())
            }
            _ => (best, rivals),
        }
    };
    if best.0.iter().all(|s| *s == 0) {
        let rival = tried.iter().filter(|t| t.1.is_finite() && t.0.iter().any(|s| *s != 0));
        let rival = rival.min_by(|a, b| a.1.total_cmp(&b.1)).map_or_else(
            || "no set of linear feeds is there to try".to_string(),
            |t| format!("the best set with linear feeds ({}) leaves {:.2}", said(&t.0), t.1),
        );
        return Ok(Err(format!(
            "circular feeds at every station fit the four products best: what they leave in the cross hands and in \
             the pattern of the amplitudes over the feed angles is {:.2} of the parallel hands, and {rival} (on {}, \
             {} fringes)",
            best.1,
            listed(&candidates[..named]),
            decisive.len()
        )));
    }
    // sets of other kinds that fit about as well: the kinds are not told, and they are asked
    let not_told = || {
        let asked = |states: &[u8]| -> String {
            let each: Vec<String> = (0..ns)
                .filter(|s| stated[*s].is_none())
                .map(|s| format!("{}={}", array.names[s], if states[s] == 0 { "circular" } else { "linear" }))
                .collect();
            format!("--feeds {}", each.join(","))
        };
        let more = rivals.len().saturating_sub(2);
        let list: Vec<String> =
            rivals.iter().take(2).map(|r| format!("{} ({:.2}; {})", said(&r.0), r.1, asked(&r.0))).collect();
        mistake(format!(
            "the four products do not tell what the feeds are: on {} ({} fringes) {} leave {:.2} of the parallel \
             hands in the cross hands and in the pattern of the amplitudes over the feed angles ({}), and about as \
             little is left by {}{}. On one scan a linear and a circular station change places, linear feeds that \
             are parallel look like circular ones, and linear feeds half a quarter turn apart look like one linear \
             and one circular station. The kinds are not chosen for you: name them (--feeds), or give a bright \
             source at more feed angles",
            listed(&candidates[..named]),
            decisive.len(),
            said(&best.0),
            best.1,
            asked(&best.0),
            list.join(", and by "),
            if more > 0 { format!(" (and by {more} more sets)") } else { String::new() }
        ))
    };
    if !convertible(&best.0) {
        // (a set that is no way to convert: the amplitudes fit it, and nothing measures its phases)
        return Err(if rivals.is_empty() {
            undetermined(&array, &stated, &candidates, &omitted, Some(&best.0))
        } else {
            not_told()
        });
    }
    // among those of the same kinds that leave about as little, the one with the fewest feeds
    // turned: on one source at one time a quarter turn is not always told
    let turns = |states: &[u8]| states.iter().filter(|s| **s == 2).count();
    let close =
        tried.iter().filter(|t| kinds(&t.0) == kinds(&best.0) && t.1 <= 1.2 * best.1 + 0.01 && convertible(&t.0));
    let (states, _) = close.min_by(|a, b| (turns(&a.0), a.1).partial_cmp(&(turns(&b.0), b.1)).unwrap()).unwrap();
    // feeds turned at every linear station are the feeds as they are with other names: what
    // counts is which are turned against the first
    let turned = |of: &[u8]| -> Vec<bool> {
        let linear: Vec<bool> = of.iter().filter(|s| **s != 0).map(|s| *s == 2).collect();
        linear.iter().map(|t| *t != linear[0]).collect()
    };
    let rival = tried
        .iter()
        .filter(|t| kinds(&t.0) == kinds(states) && t.1 <= 1.2 * best.1 + 0.01 && turned(&t.0) != turned(states))
        .min_by(|a, b| a.1.total_cmp(&b.1));
    let untold = rival.map(|rival| {
        let which: Vec<&str> =
            (0..ns).filter(|s| (rival.0[*s] == 2) != (states[*s] == 2)).map(|s| array.names[s].as_str()).collect();
        format!(
            "whether the feeds of {} are a quarter turn from where their mount puts them is not told: both leave \
             about as little in the cross hands and fit the amplitudes about as well (feeds near 45 deg apart on \
             every scan that counts do that), and they are taken as not turned. If they are turned, R and L of the \
             linear stations are exchanged and the hands do not add up (the coherence line). A bright source at \
             more feed angles tells",
            which.join(" and ")
        )
    });
    // (where nothing fits, that is said further on rather than that two sets fit alike)
    if !rivals.is_empty() && best.1 <= CROSS_LIMIT {
        return Err(not_told());
    }
    let measured = measure(&decisive, states);

    // the source the phases are taken from: the one that is worth the most to the linear stations
    let all_bands: Vec<usize> = (0..n_band).collect();
    let table = |c: usize| -> Alignment {
        let mut xy = Alignment {
            source: candidates[c].name.clone(),
            chosen: opt.align.is_none(),
            reference: usize::MAX,
            scans: Vec::new(),
            hands: 1,
            bands: n_band,
            offsets: vec![Vec::new(); ns * n_band],
            left_out: Vec::new(),
        };
        let used: Vec<usize> =
            (0..scans[c].len()).filter(|k| measured.keys().any(|key| key.0 == c && key.1 == *k)).collect();
        for k in &used {
            let rows = &scans[c][*k];
            xy.scans.push((data.time[rows[0]], data.time[rows[rows.len() - 1]]));
        }
        for (key, m) in measured.iter().filter(|(key, _)| key.0 == c) {
            let at = xy.index(key.3, 0, key.2);
            xy.offsets[at].push(Offset {
                time: m.time,
                scan: used.iter().position(|k| *k == key.1).unwrap_or(0),
                phase: m.phase,
                delay: m.delay,
                sigma_phase: m.sigma_phase,
                sigma_delay: m.sigma_delay,
            });
        }
        xy.offsets.iter_mut().for_each(|of| of.sort_by(|a, b| a.time.total_cmp(&b.time)));
        xy
    };
    let tables: Vec<Alignment> = (0..named).map(table).collect();
    let worth = |xy: &Alignment| xy.worth(ns, &all_bands);
    let Some(mut xy) = tables.into_iter().filter(|xy| worth(xy) > 0.0).max_by(|a, b| worth(a).total_cmp(&worth(b)))
    else {
        return Err(undetermined(&array, &stated, &candidates, &omitted, Some(states)));
    };
    // (in the table of the source: a scan that is not determined is not there)
    for station in (0..ns).filter(|s| states[*s] != 0) {
        for band in 0..n_band {
            let at = xy.index(station, 0, band);
            xy.offsets[at].retain(|p| p.sigma_phase <= XY_SIGMA);
        }
    }

    // everything that shows the phases, in time: the scans that are measured product by
    // product, as they are
    let span = |c: usize, k: usize| (data.time[scans[c][k][0]], data.time[scans[c][k][scans[c][k].len() - 1]]);
    let mut points: Vec<Vec<Point>> = vec![Vec::new(); ns * n_band];
    // (to the limit below which the search of all products together is not asked: a scan is
    // one measurement, by the one or by the other)
    for (key, m) in measured.iter().filter(|(_, m)| m.sigma_phase <= XY_SIGMA) {
        let known = m.sigma_delay.is_finite() && m.sigma_delay > 0.0;
        points[key.3 * n_band + key.2].push(Point {
            time: m.time,
            span: span(key.0, key.1),
            phase: m.phase,
            sigma: m.sigma_phase.max(LEAST_PHASE),
            delay: m.delay,
            sigma_delay: if known { m.sigma_delay.max(LEAST_DELAY) } else { f64::INFINITY },
            offset: 0.0,
            source: key.0,
        });
    }
    let separate: Vec<_> = points.iter().map(Vec::len).collect();
    // the scans that are not (a weak source, of which no product is detected by itself): all
    // products and bands of a baseline are searched together for the delay and the rate they
    // share, and the pairs of products that hold the phase of a station are added up over its
    // baselines, in a few parts of each band
    let lacking = |c: usize, k: usize, station: usize, band: usize| {
        states[station] != 0 && !measured.get(&(c, k, band, station)).is_some_and(|m| m.sigma_phase <= XY_SIGMA)
    };
    let asked =
        |c: usize| !excluded[c] && (opt.xy_calibrator || !candidates[c].name.eq_ignore_ascii_case(&opt.calibrator));
    let scan_jobs: Vec<(usize, usize)> =
        (0..candidates.len()).filter(|c| asked(*c)).flat_map(|c| (0..scans[c].len()).map(move |k| (c, k))).collect();
    let seen: Vec<((usize, usize), Seen)> = scan_jobs
        .par_iter()
        .flat_map_iter(|&(c, k)| {
            let mut sums: BTreeMap<(usize, usize), Seen> = BTreeMap::new();
            if !(0..ns).any(|s| (0..n_band).any(|band| lacking(c, k, s, band))) {
                return sums.into_iter().collect::<Vec<_>>();
            }
            let rows = &scans[c][k];
            let all: Vec<Vec<Vec<antenna::Baseline>>> =
                (0..n_band).map(|band| (0..4).map(|which| product(rows, band, which)).collect()).collect();
            for (at, b) in all[0][0].iter().enumerate() {
                let (first, second) = b.stations;
                if states[first] == 0 && states[second] == 0 {
                    continue;
                }
                // (the same rows of the same baseline in every product and band)
                let same = |list: &Vec<antenna::Baseline>| {
                    list.get(at).is_some_and(|other| other.stations == b.stations && other.time == b.time)
                };
                if !all.iter().all(|band| band.iter().all(same)) {
                    continue;
                }
                let sets: Vec<(&antenna::Baseline, &[f64])> = (0..n_band)
                    .flat_map(|band| (0..4).map(move |which| (band, which)))
                    .map(|(band, which)| (&all[band][which][at], single[band].freq.as_slice()))
                    .collect();
                let Ok(Some(found)) = antenna::search_together(&sets) else { continue };
                if !found.detected {
                    continue;
                }
                let toward = sky.toward(candidates[c].ra, candidates[c].dec, found.time);
                let chi = (feeds[first].angle(toward), feeds[second].angle(toward));
                let expected = model(states, b.stations, chi, &feed::UNPOLARIZED);
                for (band, group) in single.iter().enumerate() {
                    let freq = &group.freq;
                    let nf = freq.len();
                    let pieces = if nf >= 8 {
                        4
                    } else if nf >= 4 {
                        2
                    } else {
                        1
                    };
                    for piece in 0..pieces {
                        let (from, to) = (piece * nf / pieces, (piece + 1) * nf / pieces);
                        let mut values = [[Complex::new(0.0, 0.0); 2]; 2];
                        let mut sigma = [[f64::INFINITY; 2]; 2];
                        for (which, (p, q)) in [(0, 0), (1, 1), (0, 1), (1, 0)].into_iter().enumerate() {
                            if let Some((value, error)) =
                                antenna::stopped(&all[band][which][at], freq, &found, from, to)
                            {
                                (values[p][q], sigma[p][q]) = (value, error.max(1e-9 * value.norm()));
                            }
                        }
                        let offset = (freq[from] + freq[to - 1]) / 2.0 - middle[band];
                        let held = pairs(&values, &sigma, &expected, (states[first] != 0, states[second] != 0));
                        for (station, pair) in [first, second].into_iter().zip(held) {
                            let Some((z, variance)) = pair.filter(|_| lacking(c, k, station, band)) else { continue };
                            let (start, stop) = span(c, k);
                            let entry = sums.entry((station, band)).or_insert_with(|| Seen {
                                source: c,
                                time: (start + stop) / 2.0,
                                span: (start, stop),
                                parts: Vec::new(),
                            });
                            match entry.parts.iter_mut().find(|part| part.0 == offset) {
                                Some(part) => (part.1, part.2) = (part.1 + z, part.2 + variance),
                                None => entry.parts.push((offset, z, variance)),
                            }
                        }
                    }
                }
            }
            sums.into_iter().collect::<Vec<_>>()
        })
        .collect();
    for station in (0..ns).filter(|s| states[*s] != 0) {
        for band in 0..n_band {
            let of: Vec<&Seen> = seen.iter().filter(|(key, _)| *key == (station, band)).map(|(_, s)| s).collect();
            if of.is_empty() {
                continue;
            }
            // the delay to start from: that of the scan nearest in time that has one, or the
            // one that these scans have in common
            let with_delay = |p: &&Point| p.sigma_delay.is_finite();
            let own: Vec<Point> = points[station * n_band + band].iter().filter(with_delay).copied().collect();
            let common = if own.is_empty() { common_delay(&of).unwrap_or(0.0) } else { 0.0 };
            for one in of {
                let nearest = own.iter().min_by(|a, b| (a.time - one.time).abs().total_cmp(&(b.time - one.time).abs()));
                points[station * n_band + band].extend(one.point(nearest.map_or(common, |p| p.delay)));
            }
        }
    }

    let mut raw = Vec::new();
    let record = |raw: &mut Vec<Measurement>, at: usize, point: Point, method, source: &Source| {
        let (station, band) = (at / n_band, at % n_band);
        let toward = sky.toward(source.ra, source.dec, point.time);
        let turn = if states[station] == 2 { std::f64::consts::FRAC_PI_2 } else { 0.0 };
        raw.push(Measurement {
            station,
            band,
            method,
            point,
            center_hz: middle[band],
            angle: feeds[station].angle(toward) + turn,
            elevation: feeds[station].elevation(toward),
        });
    };
    for (at, samples) in points.iter().enumerate() {
        for (i, &sample) in samples.iter().enumerate() {
            let method = if i < separate[at] { "products" } else { "joint" };
            record(&mut raw, at, sample, method, candidates[sample.source]);
        }
    }

    // a target that is a circularly polarized tone shows the phases at every integration: in
    // these data, or in another file of the run that has it (a zoom band)
    let mut names: Vec<String> = candidates.iter().map(|s| s.name.clone()).collect();
    let mut warnings = Vec::new();
    let mut tone = None;
    let mut level = vec![0.0; ns * n_band];
    let other = match (opt.target_circular, &opt.tone_file) {
        (Some(_), Some(path)) => {
            // (every source of it: the tone may be there under more names than the target's)
            let reading = Reading { polarization: None, bands: &[], sources: None, apart: true };
            let read = Data::read_with(path, &reading)?;
            if read.hands.len() != 2 || read.cross.is_empty() {
                return Err(mistake(format!(
                    "{} is to show the tone of {} in the four products of linear feeds, and it has no cross products \
                     beside the parallel ones",
                    path.display(),
                    opt.target
                )));
            }
            Some(read)
        }
        _ => None,
    };
    let held = other.as_ref().unwrap_or(data);
    // (its times on the clock of these data, its stations among those of these data)
    let later = f64::from(held.day0 - data.day0) * 86400.0;
    let here = |number: i32| -> Option<usize> {
        let name = &held.antennas.iter().find(|a| a.0 == number)?.1;
        array.names.iter().position(|s| s.eq_ignore_ascii_case(name))
    };
    let on = held.sources.iter().find(|s| s.name.eq_ignore_ascii_case(&opt.target));
    if let (Some(hand), Some(on)) = (opt.target_circular, on) {
        let wanted = if other.is_some() { None } else { opt.target_channels };
        let own = lines(held, &rows_of(held, on.id), wanted, LINE_STANDS);
        // the same tone under other names (a spacecraft has one per pointing): every other
        // source with a line where the target has its own, to two channels. Not the sources
        // that are named for something else
        let apart =
            |a: &Line, b: &Line| a.band != b.band || a.channels.0 > b.channels.1 + 2 || b.channels.0 > a.channels.1 + 2;
        let named_for = [Some(opt.calibrator.as_str()), opt.check.as_deref(), opt.align.as_deref()];
        let free =
            |s: &&Source| s.id != on.id && !named_for.iter().flatten().any(|name| s.name.eq_ignore_ascii_case(name));
        let mut same: Vec<&Source> = vec![on];
        for source in held.sources.iter().filter(free) {
            if other.is_none() && peaks.keys().any(|(id, _)| *id == source.id) && !with_line.contains(&source.name) {
                continue;
            }
            let theirs = lines(held, &rows_of(held, source.id), None, LINE_SURE);
            if theirs.iter().any(|line| own.iter().any(|o| !apart(line, o))) {
                same.push(source);
            }
        }
        let whose = |id: i32| same.iter().position(|s| s.id == id);
        // (a source that is the tone is none to have been measured as one that is not polarized,
        // where its line stands out in the other file and not in these data)
        let tones: Vec<usize> = (0..candidates.len())
            .filter(|c| same.iter().any(|s| s.name.eq_ignore_ascii_case(&candidates[*c].name)))
            .collect();
        points.iter_mut().for_each(|of| of.retain(|p| !tones.contains(&p.source)));
        raw.retain(|m| !tones.contains(&m.point.source));
        let rows: Vec<usize> = (0..held.rows()).filter(|r| whose(held.source[*r]).is_some()).collect();
        let mut lines = if same.len() == 1 { own } else { lines(held, &rows, wanted, LINE_STANDS) };
        // the band of these data that a line is in
        let (found, mut outside) = (lines.len(), Vec::new());
        lines.retain_mut(|line| {
            let inside = |band: &usize| {
                let (b, last) = (&data.bands[*band], data.n_chan.saturating_sub(1));
                let (low, high) = (b.channel(0).min(b.channel(last)), b.channel(0).max(b.channel(last)));
                line.freq >= low - b.ch_width / 2.0 && line.freq <= high + b.ch_width / 2.0
            };
            match (0..n_band).find(inside) {
                Some(band) => line.into = band,
                None => outside.push(format!("{:.3} MHz", line.freq / 1e6)),
            }
            line.into != usize::MAX
        });
        if found == 0 {
            warnings.push(format!(
                "{} is said to be a circularly polarized tone, and no band of it{} has a line that stands out of its \
                 channels: the phase between X and Y is not followed on it{}",
                on.name,
                opt.tone_file.as_ref().map_or_else(String::new, |path| format!(" in {}", path.display())),
                if other.is_some() { "" } else { " (--target-channels names the channels)" }
            ));
        } else if lines.is_empty() {
            warnings.push(format!(
                "the tone of {} is at {}, in no band of the data that are calibrated: the phase between X and Y is \
                 not followed on it (it is another phase in every band)",
                on.name,
                outside.join(", ")
            ));
        } else {
            // per station and line: the pairs of every integration, over its baselines; and
            // which of the sources each time is of
            let mut sums: BTreeMap<(usize, usize), Series> = BTreeMap::new();
            let mut at_time: Vec<(f64, usize)> = Vec::new();
            let mut ordered = rows.clone();
            ordered.sort_by(|a, b| held.time[*a].total_cmp(&held.time[*b]));
            for &row in &ordered {
                let (Some(first), Some(second)) = (here(held.baseline[row].0), here(held.baseline[row].1)) else {
                    continue;
                };
                if first == second || (states[first] == 0 && states[second] == 0) {
                    continue;
                }
                let Some(which) = whose(held.source[row]) else { continue };
                let time = held.time[row] + later;
                if at_time.last().is_none_or(|last| last.0 != time) {
                    at_time.push((time, which));
                }
                let toward = sky.toward(same[which].ra, same[which].dec, time);
                let chi = (feeds[first].angle(toward), feeds[second].angle(toward));
                let expected = model(states, (first, second), chi, &hand.sky());
                for (l, line) in lines.iter().enumerate() {
                    let Some(values) = line.products(held, row) else { continue };
                    let held = pairs(&values, &[[0.0; 2]; 2], &expected, (states[first] != 0, states[second] != 0));
                    for (station, pair) in [first, second].into_iter().zip(held) {
                        let Some((z, _)) = pair else { continue };
                        let series = sums.entry((station, l)).or_default();
                        match series.last_mut() {
                            Some(last) if last.0 == time => last.1 += z,
                            _ => series.push((time, z)),
                        }
                    }
                }
            }
            let indices: Vec<usize> = same
                .iter()
                .map(|s| {
                    names.iter().position(|n| *n == s.name).unwrap_or_else(|| {
                        names.push(s.name.clone());
                        names.len() - 1
                    })
                })
                .collect();
            let source_at = |time: f64| -> usize {
                let k = at_time.partition_point(|x| x.0 < time).min(at_time.len().saturating_sub(1));
                indices[at_time.get(k).map_or(0, |x| x.1)]
            };
            // as many integrations to a measurement as it takes to know the phase to 0.1 rad,
            // within a scan: a gap of more than five integrations ends one
            let mut used = vec![0usize; lines.len()];
            let mut of_tone: Vec<Vec<Point>> = vec![Vec::new(); ns * n_band];
            for ((station, l), all) in &sums {
                let line = &lines[*l];
                let mut steps: Vec<f64> = all.windows(2).map(|w| w[1].0 - w[0].0).collect();
                steps.sort_by(f64::total_cmp);
                let gap = 5.0 * steps.get(steps.len() / 2).copied().unwrap_or(0.0);
                let mut series: Vec<&[(f64, Complex<f64>)]> = Vec::new();
                let mut from = 0;
                for k in 1..=all.len() {
                    if k == all.len() || all[k].0 - all[k - 1].0 > gap || source_at(all[k].0) != source_at(all[k - 1].0)
                    {
                        series.push(&all[from..k]);
                        from = k;
                    }
                }
                let offset = line.freq - middle[line.into];
                let with = |n: usize| -> Vec<Point> {
                    series.iter().flat_map(|s| chunks(s, n, offset, source_at(s[0].0))).collect()
                };
                let good = |points: &[Point]| {
                    let mut sigmas: Vec<f64> = points.iter().map(|p| p.sigma).collect();
                    sigmas.sort_by(f64::total_cmp);
                    sigmas.get(sigmas.len() / 2).is_some_and(|s| *s <= 0.1)
                };
                let n = [4, 8, 16, 32, 64].into_iter().find(|n| good(&with(*n))).unwrap_or(usize::MAX);
                let found = with(n);
                if !found.is_empty() {
                    used[*l] = used[*l].max(n);
                    of_tone[station * n_band + line.into].extend(found);
                }
            }
            // what the tone is: the scans of sources that are not polarized say, in the bands of
            // the tone, station by station. The tone says how the phase changes in time, and
            // those scans what it is: a tone in the other hand is half a turn from them at
            // every station, and one that is not all in one hand (or that a station sees away
            // from the axis of a beam whose X and Y differ there) is off by an amount of its
            // own at each
            for (at, samples) in of_tone.iter().enumerate() {
                for &sample in samples {
                    record(&mut raw, at, sample, "tone", same[sample.source - candidates.len()]);
                }
            }
            let alone = Track::new(ns, n_band, names.clone(), of_tone.clone());
            let scans = Track::new(ns, n_band, names.clone(), points.clone());
            let mut levels: Vec<ToneLevel> = Vec::new();
            for station in (0..ns).filter(|s| states[*s] != 0) {
                for line in &lines {
                    let band = line.into;
                    let offset = line.freq - middle[band];
                    let of = alone.of(station, band);
                    // how far apart the scans of the tone are: of the gaps between its
                    // measurements, the middle one of those that are no gaps within a scan
                    let mut gaps: Vec<f64> = of.windows(2).map(|w| w[1].span.0 - w[0].span.1).collect();
                    gaps.sort_by(f64::total_cmp);
                    let usual = gaps.get(gaps.len() / 2).copied().unwrap_or(0.0);
                    let long: Vec<f64> = gaps.iter().copied().filter(|g| *g > 5.0 * usual).collect();
                    let within = long.get(long.len() / 2).copied().unwrap_or(usual);
                    let mut rows: Vec<(f64, f64, f64)> = Vec::new();
                    for p in &points[station * n_band + band] {
                        // (a scan next to the tone in time, with no step on either track between)
                        if !alone.beside(&scans, station, band, p.span, within) {
                            continue;
                        }
                        let Ok(at) = alone.at(station, band, p.time) else { continue };
                        // (what the scan says the phase is at the frequency of the tone, with
                        // the delay of its time)
                        let known = scans.at(station, band, p.time).ok().filter(|x| !x.delay_carried);
                        let (delay, sigma_delay) = known.map_or((p.delay, p.sigma_delay), |x| (x.delay, x.sigma_delay));
                        let there = p.phase - std::f64::consts::TAU * offset * delay;
                        let of_delay = if sigma_delay.is_finite() { sigma_delay } else { 0.0 };
                        let error = [p.sigma, at.sigma, std::f64::consts::TAU * offset * of_delay];
                        rows.push((p.time, wrap(at.phase - there), error.iter().map(|e| e * e).sum::<f64>().sqrt()));
                    }
                    if let Some((offset, sigma, measurements, time, rate)) = middle_of(&rows) {
                        let taken = sigma <= TONE_LEVEL;
                        levels.push(ToneLevel { station, band, offset, sigma, measurements, time, rate, taken });
                    }
                }
            }
            let quarter = std::f64::consts::FRAC_PI_4;
            let said: Vec<ToneLevel> = levels.iter().filter(|l| l.taken).copied().collect();
            let half = std::f64::consts::PI;
            let other_hand = !said.is_empty() && said.iter().all(|l| wrap(l.offset - half).abs() < quarter);
            let silent: Vec<&str> = (0..ns)
                .filter(|s| (0..n_band).any(|band| !of_tone[s * n_band + band].is_empty()))
                .filter(|s| !said.iter().any(|l| l.station == *s))
                .map(|s| array.names[s].as_str())
                .collect();
            for (at, found) in of_tone.iter_mut().enumerate() {
                let own = said.iter().find(|l| (l.station, l.band) == (at / n_band, at % n_band));
                let shift = |time: f64| match own {
                    Some(l) => -l.offset - l.rate * (time - l.time),
                    None if other_hand => half,
                    None => 0.0,
                };
                found.iter_mut().for_each(|p| p.phase = wrap(p.phase + shift(p.time)));
                level[at] = own.map_or(0.0, |l| l.sigma);
            }
            let listed = |of: &[ToneLevel]| -> String {
                let each = |l: &ToneLevel| {
                    format!(
                        "{:+.0} +- {:.0} deg at {}{} ({} scan{}{})",
                        l.offset.to_degrees(),
                        l.sigma.to_degrees(),
                        array.names[l.station],
                        if lines.len() > 1 { format!(" in band {}", data.band_numbers[l.band]) } else { String::new() },
                        l.measurements,
                        if l.measurements == 1 { "" } else { "s" },
                        if l.rate == 0.0 {
                            String::new()
                        } else {
                            format!(", and {:+.0} deg an hour", l.rate.to_degrees() * 3600.0)
                        }
                    )
                };
                of.iter().map(each).collect::<Vec<_>>().join(", ")
            };
            let confirmed = if said.is_empty() {
                warnings.push(format!(
                    "whether the tone of {} has the hand {} (--target-circular) is not checked: no scan of a source \
                     that is not polarized measures the phase between X and Y next to the tone in time, in a band of \
                     it, to {TONE_LEVEL} rad. With the other hand R and L of every linear station change places",
                    on.name,
                    hand.name()
                ));
                None
            } else if said.iter().all(|l| l.offset.abs() < quarter) {
                Some(true)
            } else if other_hand {
                warnings.push(format!(
                    "the tone of {} is taken for the hand {} (--target-circular), and it is the other one: the phases \
                     between X and Y that it gives are half a turn from what the scans of sources that are not \
                     polarized give at the same times ({}). That is taken out, and nothing else changes; \
                     --target-circular {} says it",
                    on.name,
                    hand.name(),
                    listed(&said),
                    hand.other().name()
                ));
                Some(false)
            } else {
                warnings.push(format!(
                    "the tone of {} is not seen as the hand {} (--target-circular) at every station, nor as the \
                     other: the phases between X and Y that it gives are {} from what the scans of sources that are \
                     not polarized give at the same times. A tone that is not all in one hand does that (and changes \
                     it as the feeds turn), and so does one that a station sees away from the axis of a beam whose X \
                     and Y differ there. What each station has of it is taken out: the tone says how the phase \
                     changes in time, and those scans what it is",
                    on.name,
                    hand.name(),
                    listed(&said)
                ));
                Some(false)
            };
            if !(said.is_empty() || silent.is_empty()) {
                warnings.push(format!(
                    "at {} no scan of a source that is not polarized says what the tone of {} is from the phase \
                     between X and Y (next to the tone in time, to {TONE_LEVEL} rad): it is taken as the hand {} gives \
                     it, which the other stations {}",
                    silent.join(", "),
                    on.name,
                    if other_hand { hand.other().name() } else { hand.name() },
                    if confirmed == Some(true) || other_hand { "bear out" } else { "do not bear out" }
                ));
            }
            for (at, found) in of_tone.into_iter().enumerate() {
                points[at].extend(found);
            }
            tone = Some(Tone {
                source: on.name.clone(),
                sources: same.iter().map(|s| s.name.clone()).collect(),
                hand,
                confirmed,
                levels,
                file: opt.tone_file.as_ref().map(|path| path.display().to_string()),
                bands: lines
                    .iter()
                    .zip(&used)
                    .filter(|(_, n)| **n > 0)
                    .map(|(line, n)| (line.into, line.channels, line.freq, *n))
                    .collect(),
            });
        }
    }
    let track = Track::new(ns, n_band, names, points).leveled(level);

    let stations: Vec<StationFeeds> = (0..ns)
        .map(|s| StationFeeds {
            kind: kind_of(states[s]),
            known: match stated[s] {
                Some((_, known)) => known,
                None if states[s] != 0 => Known::CrossHands,
                None => Known::Labels,
            },
            turned: states[s] == 2,
        })
        .collect();
    let kinds: Vec<Kind> = stations.iter().map(|s| s.kind).collect();
    let phases = Phases::new(&track, &kinds, data);
    // what has no phase, and why
    let mut left_out: Vec<Without> =
        (0..ns).map(|station| Without { station, of: 0, stepped: 0, unmeasured: 0, poor: 0 }).collect();
    let mut any = vec![false; ns * n_band];
    for row in 0..data.rows() {
        let (first, second) = pair(row);
        for station in [first, second].into_iter().filter(|s| states[*s] != 0) {
            for band in 0..n_band {
                let w = &mut left_out[station];
                w.of += 1;
                match phases.of(data.time[row], station, band) {
                    Ok(_) => any[station * n_band + band] = true,
                    Err(Why::Stepped { .. }) => w.stepped += 1,
                    Err(Why::Never | Why::Unmeasured { .. }) => w.unmeasured += 1,
                    Err(Why::Poor { .. }) => w.poor += 1,
                }
            }
        }
    }
    left_out.retain(|w| states[w.station] != 0 && w.of > 0);
    // a calibrator of which nothing is left is no calibration
    let calibrator = by_name(&opt.calibrator).map(|s| s.id);
    let left = (0..data.rows()).filter(|row| Some(data.source[*row]) == calibrator).any(|row| {
        let (first, second) = pair(row);
        (0..n_band).any(|band| {
            [first, second].into_iter().all(|s| states[s] == 0 || phases.of(data.time[row], s, band).is_ok())
        })
    });
    if !left && calibrator.is_some() {
        let day = doppio_core::Epoch::<doppio_core::Utc>::new(data.day0, 0.0);
        let clock = |t: f64| {
            let stamp = day.shift(t).to_string();
            stamp.split('T').nth(1).map_or_else(String::new, |x| x.chars().take(8).collect())
        };
        let steps: Vec<String> = track
            .steps
            .iter()
            .take(6)
            .map(|s| {
                format!(
                    "{} by {:+.0} deg in band {} between {}",
                    array.names[s.station],
                    s.phase.to_degrees(),
                    data.band_numbers[s.band],
                    track.sides(s, &clock)
                )
            })
            .collect();
        return Err(mistake(format!(
            "no visibility of {} has a phase between X and Y at both of its stations: {}. A phase that differs \
             between two measurements by more than {:.0} deg is a step unless measurements between them show a drift \
             (the electronics set anew between the two, or two sources that show the feeds differently: the data do \
             not say which), and nothing between the two times of a step is calibrated with a phase that nothing \
             measures. What \
             measures it between the scans of the bright sources: the scans of the calibrator where all its products \
             together are detected, and a target that is a circularly polarized tone (--target-circular). --combine \
             bands fits the bands of one labeled product without any of this",
            opt.calibrator,
            if steps.is_empty() {
                "none is measured to 0.35 rad at any time of its scans".to_string()
            } else {
                format!("the phases step, {}", steps.join("; "))
            },
            xy::XY_STEP.to_degrees()
        )));
    }
    let mut undetermined_bands = Vec::new();
    for station in (0..ns).filter(|s| states[*s] != 0 && pair_has(data, &array, *s)) {
        undetermined_bands.extend((0..n_band).filter(|band| !any[station * n_band + band]).map(|band| (station, band)));
        if (0..n_band).all(|band| !any[station * n_band + band]) {
            return Err(mistake(format!(
                "the phase between X and Y of {} is not determined on {} in any band (to {XY_POOR} rad at any time of \
                 its data): its cross products are measured against its parallel ones where an unpolarized source \
                 leaves {XY_PART} of its flux or more in both, which takes feeds between {:.1} and {:.1} deg of those \
                 of another linear station, or a baseline to a circular one, and a source that is detected in each \
                 product of a band. Baselines that say different things of it leave it undetermined too: feeds of \
                 another kind than was taken (--feeds), or a mount other than the one taken (--mount). --align names \
                 another source",
                array.names[station],
                xy.source,
                XY_PART.asin().to_degrees(),
                XY_PART.acos().to_degrees()
            )));
        }
    }
    // the cross hands of the quads that say something, each converted as the data of its time are
    // (and as labeled, over the same ones)
    let (mut cross, mut parallel, mut cross_of) = (0.0, 0.0, 0usize);
    let mut labeled = (0.0, 0.0);
    for quad in &decisive {
        let of = |station: usize| match states[station] {
            0 => Some(matrix(Kind::Circular, 0.0)),
            _ => phases.near(&track, quad.time, station, quad.band).map(|at| matrix(Kind::Linear, at.phase)),
        };
        let (Some(first), Some(second)) = (of(quad.stations.0), of(quad.stations.1)) else { continue };
        let made = converted(&first, &quad.fringe, &second);
        cross += made[0][1].norm_sqr() + made[1][0].norm_sqr();
        parallel += made[0][0].norm_sqr() + made[1][1].norm_sqr();
        labeled.0 += quad.fringe[0][1].norm_sqr() + quad.fringe[1][0].norm_sqr();
        labeled.1 += quad.fringe[0][0].norm_sqr() + quad.fringe[1][1].norm_sqr();
        cross_of += 1;
    }
    let as_labeled = if labeled.1 > 0.0 { (labeled.0 / labeled.1).sqrt() } else { as_labeled };
    // what the conversion leaves is held to the limit of circular feeds, in every scan of every
    // station that says something, each fringe made with the phase of its time: a source
    // polarized by more, feeds that are not what their mount says
    let left = if parallel > 0.0 { (cross / parallel).sqrt() } else { f64::INFINITY };
    let table = |station: usize, quad: &Quad| phases.near(&track, quad.time, station, quad.band).map(|at| at.phase);
    let own = cross_left_own(&decisive, states, &table);
    let day = doppio_core::Epoch::<doppio_core::Utc>::new(data.day0, 0.0);
    let clock = |t: f64| {
        let stamp = day.shift(t).to_string();
        stamp.split('T').nth(1).map_or_else(String::new, |x| x.chars().take(8).collect())
    };
    let scan_of = |c: usize, k: usize| {
        let rows = &scans[c][k];
        format!("{} of {} to {}", candidates[c].name, clock(data.time[rows[0]]), clock(data.time[rows[rows.len() - 1]]))
    };
    let over: Vec<String> = own
        .iter()
        .filter(|(key, (ratio, _))| *ratio > CROSS_LIMIT && states[key.2] != 0)
        .map(|(key, (ratio, _))| format!("{} {ratio:.2} in the scan on {}", array.names[key.2], scan_of(key.0, key.1)))
        .collect();
    if !over.is_empty() {
        let more = over.len().saturating_sub(4);
        return Err(mistake(format!(
            "with {} the cross hands are still above {CROSS_LIMIT} of the parallel hands once the products are made \
             into circular hands with the phases between X and Y of their times (delays first from {}): {}{} (over \
             the baselines of the station in the fringes with two products detected to {STRONG} rad; \
             {as_labeled:.2} over all of them as labeled, {left:.2} after). That is what a phase between X and Y \
             that changed where nothing measured it leaves (a scan in which the feeds of a station are \
             parallel or crossed to the others measures none, and has the phase of the measurements around it), or \
             a source polarized by that much, or feeds of \
             another kind than was taken (--feeds), or mounts other than those taken (--mount), or X and Y feeds \
             whose gains differ by much, or feeds turned in their dish by an angle that is not a quarter turn; \
             --align names another source",
            said(states),
            xy.source,
            over.iter().take(4).cloned().collect::<Vec<_>>().join(", "),
            if more > 0 { format!(" (and {more} more)") } else { String::new() }
        )));
    }
    if !rivals.is_empty() {
        return Err(not_told());
    }
    // what is left below the limit and well above the noise is said: leakage is not told from
    // polarization here, and leakage costs
    let mut most: BTreeMap<usize, f64> = BTreeMap::new();
    for (key, (ratio, _)) in own.iter().filter(|(key, (ratio, _))| states[key.2] != 0 && *ratio >= LEFT_OVER) {
        let at = most.entry(key.2).or_insert(0.0);
        *at = at.max(*ratio);
    }
    let leftover = (!most.is_empty()).then(|| {
        let list: Vec<String> = most.iter().map(|(s, ratio)| format!("{} {ratio:.2}", array.names[*s])).collect();
        format!(
            "once the products are made into circular hands the cross hands are still this fraction of the \
             parallel hands in a scan: {}. A source polarized by that much leaves it and costs nothing below \
             {CROSS_LIMIT}. Feeds that leak that much leave it too, and leakage is not taken out: it moves the \
             phase between X and Y by up to the leakage over the share of the flux in the weakest product used \
             ({XY_PART} at the least), tens of degrees for a tenth, and the amplitudes with it. X and Y feeds \
             of unequal gains leave it as well, and the amplitude is theirs",
            list.join(", ")
        )
    });
    // a scan of that source that says something of a station and does not measure its phase:
    // said, since a change there goes unseen
    let chosen = candidates.iter().position(|c| c.name == xy.source).unwrap_or(0);
    let mut unseen_in: BTreeMap<Vec<usize>, Vec<usize>> = BTreeMap::new();
    for station in (0..ns).filter(|s| states[*s] != 0) {
        let scans_with: std::collections::BTreeSet<usize> = decisive
            .iter()
            .filter(|q| q.source == chosen && (q.stations.0 == station || q.stations.1 == station))
            .map(|q| q.scan)
            .collect();
        let has = |k: &usize| {
            measured
                .iter()
                .any(|(key, m)| key.0 == chosen && key.1 == *k && key.3 == station && m.sigma_phase <= XY_SIGMA)
        };
        let without: Vec<usize> = scans_with.iter().filter(|k| !has(k)).copied().collect();
        if !without.is_empty() && without.len() < scans_with.len() {
            unseen_in.entry(without).or_default().push(station);
        }
    }
    let unseen: Vec<String> = unseen_in
        .iter()
        .map(|(without, of)| {
            let names: Vec<&str> = of.iter().map(|s| array.names[*s].as_str()).collect();
            let list: Vec<String> = without.iter().map(|k| scan_of(chosen, *k)).collect();
            let after: Vec<String> = of
                .iter()
                .flat_map(|s| without.iter().filter_map(|k| own.get(&(chosen, *k, *s)).map(|x| format!("{:.2}", x.0))))
                .collect();
            format!(
                "the phase between X and Y of {} is not measured in the scan{} on {}: the feeds are parallel or \
                 crossed to those of the other linear stations there, or a product is not detected. The phase of \
                 the measurements around it in time is taken there, and what is left in the cross hands of those \
                 scans with it is {} of the parallel hands",
                names.join(", "),
                if list.len() == 1 { "" } else { "s" },
                list.join(", "),
                after.join(", ")
            )
        })
        .collect();

    let converted = convert(data, &array, &kinds, &phases, &middle);
    let mut found = Feeds {
        stations,
        source: xy.source.clone(),
        chosen: opt.align.is_none(),
        xy,
        track,
        raw,
        tone,
        cross_as_labeled: as_labeled,
        cross_converted: if parallel > 0.0 { (cross / parallel).sqrt() } else { f64::NAN },
        cross_of,
        undetermined: undetermined_bands,
        left_out,
        notes: Vec::new(),
        warnings,
    };
    found.warnings.extend(by_steadiness);
    found.warnings.extend(untold);
    let tone_sources: &[String] = found.tone.as_ref().map_or(&[], |t| &t.sources);
    with_line.retain(|name| !tone_sources.contains(name));
    if !with_line.is_empty() {
        found.notes.push(format!(
            "{} {} power in a line (a channel with {LINE_SURE} times the median of its band or more): no source to \
             measure the phase between X and Y on as on one that is not polarized, and not used for it{}",
            with_line.join(", "),
            if with_line.len() == 1 { "has its" } else { "have their" },
            if opt.target_circular.is_some() {
                ""
            } else {
                " (--target-circular takes a target that is a circularly polarized tone, and every source with its \
                 line, to follow the phase on)"
            }
        ));
    }
    // a station that nothing says anything of
    let silent: Vec<&str> = (0..ns)
        .filter(|s| stated[*s].is_none() && above[*s].1 == 0 && pair_has(data, &array, *s))
        .map(|s| array.names[s].as_str())
        .collect();
    if !silent.is_empty() {
        found.warnings.push(format!(
            "nothing says what the feeds of {} are: no baseline of {} has two products detected to {STRONG} rad of \
             phase in a band of a scan of {}. They are taken as the labels of the file say; if they are linear, its \
             products are not made into circular hands and its hands do not add up (--feeds names them)",
            silent.join(", "),
            if silent.len() == 1 { "it" } else { "theirs" },
            listed(&candidates[..named])
        ));
    }
    found.warnings.extend(unseen);
    found.warnings.extend(leftover);
    found.remarks(data, &array);
    Ok(Ok(Box::new((converted, found))))
}

/// A line of the target in a band: the channels it is in and where it is [Hz].
struct Line {
    /// The band it is in, in the data it was looked for in.
    band: usize,
    channels: (usize, usize),
    freq: f64,
    /// The band of the data that are calibrated that has this frequency.
    into: usize,
}

impl Line {
    /// The four products of a row added over the channels of the line; `None` where one of them
    /// is flagged in one of those channels.
    fn products(&self, data: &Data, row: usize) -> Option<Jones> {
        let (n_band, n_chan) = (data.bands.len(), data.n_chan);
        let mut out = [[Complex::new(0.0, 0.0); 2]; 2];
        for chan in self.channels.0..self.channels.1 {
            let at = |hand: usize| ((row * 2 + hand) * n_band + self.band) * n_chan + chan;
            let cells = [
                (0, 0, data.vis[at(0)], data.weight[at(0)]),
                (1, 1, data.vis[at(1)], data.weight[at(1)]),
                (0, 1, data.cross[at(0)], data.cross_weight[at(0)]),
                (1, 0, data.cross[at(1)], data.cross_weight[at(1)]),
            ];
            for (p, q, vis, weight) in cells {
                if weight.is_nan() || weight <= 0.0 {
                    return None;
                }
                out[p][q] += Complex::new(f64::from(vis.re), f64::from(vis.im));
            }
        }
        Some(out)
    }
}

/// The lines of a source in its `rows`: per band, the channels `wanted` where they hold four
/// times the power of the others or more (or where they are all there is); or, with none
/// wanted, the channel with the most power and those beside it that have a quarter of what it
/// has above the rest, where that is `stands` times the median of the band or more.
fn lines(data: &Data, rows: &[usize], wanted: Option<(usize, usize)>, stands: f64) -> Vec<Line> {
    let (n_band, n_chan) = (data.bands.len(), data.n_chan);
    let mut out = Vec::new();
    for band in 0..n_band {
        let mut power = vec![(0.0f64, 0usize); n_chan];
        for &row in rows {
            for (chan, cell) in power.iter_mut().enumerate() {
                for hand in 0..2 {
                    let at = ((row * 2 + hand) * n_band + band) * n_chan + chan;
                    for (vis, weight) in [(data.vis[at], data.weight[at]), (data.cross[at], data.cross_weight[at])] {
                        if weight > 0.0 {
                            *cell = (cell.0 + f64::from(vis.norm_sqr()), cell.1 + 1);
                        }
                    }
                }
            }
        }
        let mean: Vec<f64> = power.iter().map(|(sum, n)| if *n > 0 { sum / *n as f64 } else { 0.0 }).collect();
        let median = |values: &[f64]| {
            let mut sorted = values.to_vec();
            sorted.sort_by(f64::total_cmp);
            sorted.get(sorted.len() / 2).copied().unwrap_or(0.0)
        };
        let channels = match wanted {
            Some((from, to)) => {
                let outside: Vec<f64> = (0..n_chan).filter(|c| *c < from || *c >= to).map(|c| mean[c]).collect();
                let inside = mean[from..to].iter().sum::<f64>() / (to - from) as f64;
                (inside > 0.0 && (outside.len() < 2 || inside >= 4.0 * median(&outside))).then_some((from, to))
            }
            None => {
                let peak = (0..n_chan).max_by(|a, b| mean[*a].total_cmp(&mean[*b])).unwrap_or(0);
                let rest = median(&mean);
                let part = |c: usize| mean[c] - rest >= 0.25 * (mean[peak] - rest);
                let from = (0..peak).rev().take_while(|c| part(*c)).last().unwrap_or(peak);
                let to = (peak + 1..n_chan).take_while(|c| part(*c)).last().map_or(peak + 1, |c| c + 1);
                (n_chan >= 4 && mean[peak] > 0.0 && mean[peak] >= stands * rest && to - from <= n_chan / 2)
                    .then_some((from, to))
            }
        };
        if let Some((from, to)) = channels {
            let weight: f64 = mean[from..to].iter().sum();
            let freq = (from..to).map(|c| mean[c] * data.bands[band].channel(c)).sum::<f64>() / weight;
            out.push(Line { band, channels: (from, to), freq, into: usize::MAX });
        }
    }
    out
}

/// The measurements of the phase between X and Y that the pairs of a scan of a tone give,
/// `n` integrations to each (the last takes what is left; three at least): the phase of their
/// mean, with the error that their scatter gives it.
fn chunks(series: &[(f64, Complex<f64>)], n: usize, offset: f64, source: usize) -> Vec<Point> {
    let count = (series.len() / n.max(1)).max(1);
    let mut out = Vec::new();
    for k in 0..count {
        let of = &series[(k * n).min(series.len())..if k + 1 == count { series.len() } else { (k + 1) * n }];
        if of.len() < 3 {
            continue;
        }
        let m = of.len() as f64;
        let mean = of.iter().map(|x| x.1).sum::<Complex<f64>>() / m;
        let scatter = of.iter().map(|x| (x.1 - mean).norm_sqr()).sum::<f64>() / (m - 1.0) / 2.0;
        if mean.norm() == 0.0 {
            continue;
        }
        out.push(Point {
            time: of.iter().map(|x| x.0).sum::<f64>() / m,
            span: (of[0].0, of[of.len() - 1].0),
            phase: mean.arg(),
            sigma: ((scatter / m).sqrt() / mean.norm()).max(LEAST_PHASE),
            delay: 0.0,
            sigma_delay: f64::INFINITY,
            offset,
            source,
        });
    }
    out
}

/// The phase and the delay between X and Y of every linear station in every band at every
/// time of the data, as the track gives them ([`Track::at`]), or why there is none: one above
/// [`XY_POOR`] is none.
pub(crate) struct Phases {
    times: Vec<f64>,
    cells: usize,
    bands: usize,
    at: Vec<std::result::Result<At, Why>>,
}

impl Phases {
    fn new(track: &Track, kinds: &[Kind], data: &Data) -> Phases {
        let mut times = data.time.clone();
        times.sort_by(f64::total_cmp);
        times.dedup();
        let (bands, cells) = (track.bands, kinds.len() * track.bands);
        let at: Vec<std::result::Result<At, Why>> = times
            .par_iter()
            .flat_map_iter(|time| {
                (0..cells).map(move |cell| match kinds[cell / bands] {
                    Kind::Circular => Err(Why::Never),
                    Kind::Linear => Self::limited(track.at(cell / bands, cell % bands, *time)),
                })
            })
            .collect();
        Phases { times, cells, bands, at }
    }

    fn limited(at: std::result::Result<At, Why>) -> std::result::Result<At, Why> {
        match at {
            Ok(at) if at.sigma > XY_POOR => Err(Why::Poor { sigma: at.sigma }),
            other => other,
        }
    }

    /// At a time of the data.
    fn of(&self, time: f64, station: usize, band: usize) -> std::result::Result<At, Why> {
        match self.times.binary_search_by(|t| t.total_cmp(&time)) {
            Ok(k) => self.at[k * self.cells + station * self.bands + band],
            Err(_) => Err(Why::Never),
        }
    }

    /// At any time: that of a fringe, which is between those of the data.
    fn near(&self, track: &Track, time: f64, station: usize, band: usize) -> Option<At> {
        Self::limited(track.at(station, band, time)).ok()
    }
}

/// Whether a station has any visibility in the data.
fn pair_has(data: &Data, array: &Array, station: usize) -> bool {
    let no = array.numbers[station];
    data.baseline.iter().any(|b| b.0 == no || b.1 == no)
}

/// The refusal where the phase between X and Y of the linear stations is measured nowhere.
fn undetermined(
    array: &Array,
    stated: &[Option<(Kind, Known)>],
    candidates: &[&Source],
    omitted: &str,
    states: Option<&States>,
) -> Error {
    let linear = |s: &usize| match states {
        Some(states) => states[*s] != 0,
        None => stated[*s].is_some_and(|x| x.0 == Kind::Linear),
    };
    let names: Vec<&str> = (0..array.names.len()).filter(linear).map(|s| array.names[s].as_str()).collect();
    let on: Vec<&str> = candidates.iter().map(|s| s.name.as_str()).collect();
    Error::out_of_range(
        "linear feeds",
        format!(
            "the phase between X and Y of the linear feeds ({}) is not determined on {}{omitted}: no baseline has a cross \
             product and a parallel product that are both detected in a band of a scan with {XY_PART} of the flux \
             of an unpolarized source or more in each. It takes a bright source, and feeds that are neither \
             parallel nor crossed (within {:.1} deg) on a baseline of two linear stations; --align names a source",
            names.join(", "),
            if on.len() > 6 { format!("any of {} sources", on.len()) } else { on.join(", ") },
            XY_PART.asin().to_degrees()
        ),
    )
}

/// The data with the products of every baseline of a linear station made into those of circular
/// hands ([`crate::linear`]): RR and LL in place of the parallel products, RL and LR in place of
/// the cross products. `phases`: the phase [rad] at `middle` [Hz] of each band and the delay [s]
/// between X and Y of the linear stations at the times of the data. A visibility made of
/// products of which one is flagged is flagged, and so is every visibility of a linear station
/// in a band at a time without a phase.
pub(crate) fn convert(data: &Data, array: &Array, kinds: &[Kind], phases: &Phases, middle: &[f64]) -> Data {
    let (n_band, n_chan) = (data.bands.len(), data.n_chan);
    let per_row = 2 * n_band * n_chan;
    let mut out = data.clone();
    let rows: Vec<(usize, (Cells, Cells))> = out
        .vis
        .chunks_mut(per_row)
        .zip(out.weight.chunks_mut(per_row))
        .zip(out.cross.chunks_mut(per_row).zip(out.cross_weight.chunks_mut(per_row)))
        .enumerate()
        .collect();
    rows.into_par_iter().for_each(|(row, ((vis, weight), (cross, cross_weight)))| {
        let (a, b) = (array.station(data.baseline[row].0), array.station(data.baseline[row].1));
        if kinds[a] == Kind::Circular && kinds[b] == Kind::Circular {
            return;
        }
        let time = data.time[row];
        for (band, middle) in middle.iter().enumerate().take(n_band) {
            let of = |station: usize| match kinds[station] {
                Kind::Circular => Some([0.0; 2]),
                Kind::Linear => phases.of(time, station, band).ok().map(|at| [at.phase, at.delay]),
            };
            let both = of(a).zip(of(b));
            for chan in 0..n_chan {
                let at = |hand: usize| (hand * n_band + band) * n_chan + chan;
                let Some((first, second)) = both else {
                    for hand in 0..2 {
                        (weight[at(hand)], cross_weight[at(hand)]) = (0.0, 0.0);
                    }
                    continue;
                };
                let away = std::f64::consts::TAU * (data.bands[band].channel(chan) - middle);
                let (first, second) =
                    (matrix(kinds[a], first[0] - away * first[1]), matrix(kinds[b], second[0] - away * second[1]));
                let wide = |x: Complex<f32>| Complex::new(f64::from(x.re), f64::from(x.im));
                let products = [[wide(vis[at(0)]), wide(cross[at(0)])], [wide(cross[at(1)]), wide(vis[at(1)])]];
                let weights = [
                    [f64::from(weight[at(0)]), f64::from(cross_weight[at(0)])],
                    [f64::from(cross_weight[at(1)]), f64::from(weight[at(1)])],
                ];
                let made = converted(&first, &products, &second);
                // the variance of each: that of every product it is made of, by its share
                let weight_of = |p2: usize, q2: usize| {
                    let mut variance = 0.0;
                    for p in 0..2 {
                        for q in 0..2 {
                            let share = first[p2][p].norm_sqr() * second[q2][q].norm_sqr();
                            if share > 0.0 {
                                if weights[p][q] <= 0.0 {
                                    return 0.0;
                                }
                                variance += share / weights[p][q];
                            }
                        }
                    }
                    if variance > 0.0 { 1.0 / variance } else { 0.0 }
                };
                let narrow = |x: Complex<f64>, w: f64| {
                    if w > 0.0 { Complex::new(x.re as f32, x.im as f32) } else { Complex::new(0.0, 0.0) }
                };
                let w = [[weight_of(0, 0), weight_of(0, 1)], [weight_of(1, 0), weight_of(1, 1)]];
                (vis[at(0)], weight[at(0)]) = (narrow(made[0][0], w[0][0]), w[0][0] as f32);
                (vis[at(1)], weight[at(1)]) = (narrow(made[1][1], w[1][1]), w[1][1] as f32);
                (cross[at(0)], cross_weight[at(0)]) = (narrow(made[0][1], w[0][1]), w[0][1] as f32);
                (cross[at(1)], cross_weight[at(1)]) = (narrow(made[1][0], w[1][0]), w[1][0] as f32);
            }
        }
    });
    out
}

impl Feeds {
    /// The linear stations.
    pub fn linear(&self) -> Vec<usize> {
        (0..self.stations.len()).filter(|s| self.stations[*s].kind == Kind::Linear).collect()
    }

    /// How many measurements of a phase between X and Y there are on each source (the tone of
    /// the target under its name).
    pub fn measurements(&self) -> Vec<(String, usize)> {
        let mut counts = vec![0usize; self.track.sources.len()];
        for station in self.linear() {
            for band in 0..self.track.bands {
                self.track.of(station, band).iter().for_each(|p| counts[p.source] += 1);
            }
        }
        self.track.sources.iter().cloned().zip(counts).filter(|(_, n)| *n > 0).collect()
    }

    /// The part of the visibilities of the linear stations that has no phase between X and Y
    /// and is left out.
    pub fn left_out_part(&self) -> f64 {
        let (lost, of) =
            self.left_out.iter().fold((0, 0), |(lost, of), w| (lost + w.stepped + w.unmeasured + w.poor, of + w.of));
        if of > 0 { lost as f64 / of as f64 } else { 0.0 }
    }

    /// The notes and warnings on what was done.
    fn remarks(&mut self, data: &Data, array: &Array) {
        let day = doppio_core::Epoch::<doppio_core::Utc>::new(data.day0, 0.0);
        let clock = |t: f64| {
            let stamp = day.shift(t).to_string();
            stamp.split('T').nth(1).map_or_else(String::new, |x| x.chars().take(8).collect())
        };
        let mut by: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
        for s in self.linear() {
            by.entry(self.stations[s].known.name()).or_default().push(&array.names[s]);
        }
        let how = |known: &str| match known {
            "named" => "as named",
            "file" => "as the file says",
            _ => "by their cross hands, whatever the labels of the file",
        };
        let list: Vec<String> =
            by.iter().map(|(known, names)| format!("{} ({})", names.join(", "), how(known))).collect();
        // what the phases were measured on, per source: how many measurements
        let mut counts = vec![0usize; self.track.sources.len()];
        for station in self.linear() {
            for band in 0..self.track.bands {
                self.track.of(station, band).iter().for_each(|p| counts[p.source] += 1);
            }
        }
        let tone = self.tone.as_ref().map(|t| t.source.as_str());
        let on: Vec<String> = self
            .track
            .sources
            .iter()
            .zip(&counts)
            .enumerate()
            .filter(|(_, (_, n))| **n > 0)
            .map(|(k, (name, n))| match tone {
                Some(t) if k + 1 == self.track.sources.len() && t == name => format!("{n} on the tone of {name}"),
                _ => format!("{n} on {name}"),
            })
            .collect();
        let cross = if self.cross_of == 0 {
            "No scan has two products detected by themselves at a time with a phase: what the cross hands are before \
             and after is not measured"
                .to_string()
        } else {
            format!(
                "In the {} fringes that say something and have a phase at their time (a baseline in a band of a \
                 scan with two products or more detected to {STRONG} rad), the power of the cross hands is {:.2} of \
                 that of the parallel hands (as amplitudes) as the products are labeled, and {:.2} after, each made \
                 with the phase of its time",
                self.cross_of, self.cross_as_labeled, self.cross_converted
            )
        };
        self.notes.push(format!(
            "linear feeds at {}: the four products of their baselines are made into the two circular hands, with the \
             phase between X and Y of each station followed in time, per station and band ({} measurements: {}), and \
             the delay between X and Y from the scans that show one, those of {} first ({}). {cross}",
            list.join("; "),
            counts.iter().sum::<usize>(),
            on.join(", "),
            self.source,
            if self.chosen { "chosen: it gives them the smallest errors" } else { "as named" },
        ));
        if let Some(t) = &self.tone {
            let bands: Vec<String> = t
                .bands
                .iter()
                .map(|(band, channels, freq, n)| {
                    format!(
                        "band {} at {:.3} MHz (channels {} to {}{}), one measurement {}",
                        data.band_numbers[*band],
                        freq / 1e6,
                        channels.0,
                        channels.1 - 1,
                        t.file.as_ref().map_or_else(String::new, |f| format!(" of {f}")),
                        if *n == usize::MAX { "a scan".to_string() } else { format!("every {n} integrations") }
                    )
                })
                .collect();
            let also = match t.sources.len() {
                0 | 1 => String::new(),
                n => format!(
                    " (and {} with the same line: {})",
                    if n == 2 { "one more source".to_string() } else { format!("{} more sources", n - 1) },
                    t.sources[1..].join(", ")
                ),
            };
            let taken: Vec<String> = t
                .levels
                .iter()
                .filter(|l| l.taken)
                .map(|l| {
                    format!(
                        "{} {:+.0} +- {:.0} deg ({} scans)",
                        array.names[l.station],
                        l.offset.to_degrees(),
                        l.sigma.to_degrees(),
                        l.measurements
                    )
                })
                .collect();
            self.notes.push(format!(
                "{}{also} is taken as a tone of the hand {}: all four products of linear feeds have it, and the cross \
                 over the parallel ones give the phase between X and Y of each station, whatever the feed angles; in \
                 {}. {}{}",
                t.source,
                t.hand.name(),
                bands.join("; "),
                match t.confirmed {
                    Some(true) => "The scans of sources that are not polarized bear the hand out",
                    Some(false) =>
                        "The scans of sources that are not polarized do not bear the hand out (see the warning)",
                    None => "Nothing bears the hand out (see the warning)",
                },
                if taken.is_empty() {
                    String::new()
                } else {
                    format!(
                        ". The tone says how the phase changes in time and those scans what it is: what the tone has \
                         beyond them at a station, over the scans next to it in time, is taken out of it ({}), and \
                         its error stays in every phase that the tone gives",
                        taken.join(", ")
                    )
                }
            ));
        }
        for &(station, stretch) in &self.track.inconsistent {
            if let Some((from, to)) = self.track.span_of(station, stretch) {
                self.warnings.push(format!(
                    "the weak scans of {} from {} to {} disagree with the bright scans across bands; a step may have \
                     been missed or misplaced. Only times measured directly to {:.0} deg or better are used there",
                    array.names[station],
                    clock(from),
                    clock(to),
                    xy::XY_SURE.to_degrees()
                ));
            }
        }
        // the bands that follow another band
        let mut followed: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
        for c in &self.track.carried {
            let bands = followed.entry((c.station, c.from)).or_default();
            if !bands.contains(&c.band) {
                bands.push(c.band);
            }
        }
        if !followed.is_empty() {
            let shown: Vec<String> = followed
                .iter()
                .map(|((station, from), bands)| {
                    let mut bands: Vec<usize> = bands.iter().map(|b| data.band_numbers[*b]).collect();
                    bands.sort_unstable();
                    let bands: Vec<String> = bands.iter().map(|b| b.to_string()).collect();
                    format!("{}: {} after {}", array.names[*station], bands.join(", "), data.band_numbers[*from])
                })
                .collect();
            self.notes.push(format!(
                "between two steps the drift of the phase between X and Y is taken from the band of a station that \
                 shows it best, by bands that have {} times fewer measurements to {:.0} deg and do not contradict it, \
                 each at its own level ({}). The size of a step is never taken from another band",
                xy::CARRY,
                xy::XY_SURE.to_degrees(),
                shown.join("; ")
            ));
        }
        // the steps
        for station in self.linear() {
            let steps: Vec<&xy::Step> = self.track.steps_of(station).collect();
            if steps.is_empty() {
                continue;
            }
            let shown: Vec<String> = steps
                .iter()
                .take(6)
                .map(|s| {
                    format!(
                        "by {:+.0} deg in band {} between {} ({:.0} times the error)",
                        s.phase.to_degrees(),
                        data.band_numbers[s.band],
                        self.track.sides(s, &clock),
                        s.sigmas
                    )
                })
                .collect();
            // the steps between the scans of two sources: what is measured on one source is not
            // what is measured on the other, and that is all the data say
            let mut pairs: BTreeMap<(usize, usize), usize> = BTreeMap::new();
            for s in steps.iter().filter(|s| s.before != s.after) {
                *pairs.entry((s.before.min(s.after), s.before.max(s.after))).or_default() += 1;
            }
            let between: usize = pairs.values().sum();
            let listed: Vec<String> = pairs
                .iter()
                .map(|((a, b), n)| format!("{} and {} {n}", self.track.sources[*a], self.track.sources[*b]))
                .collect();
            let sources = match between {
                0 => String::new(),
                n => format!(
                    " {n} of {} between the scans of two sources ({}): what is measured on the one is not what is \
                     measured on the other. The electronics set anew between them do that, and so does a source \
                     that shows the feeds another way than is taken (the data do not say which); each is made with \
                     what is measured on its side.",
                    if steps.len() == 1 { "it is".to_string() } else { format!("the {} are", steps.len()) },
                    listed.join(", ")
                ),
            };
            self.warnings.push(format!(
                "the phase between X and Y of {} steps {}: {}{}.{sources} A step is not smoothed over: every band is \
                 taken anew after it, from what is measured in that band (a step of the delay between X and Y is \
                 another phase in every band, and the size in one band says nothing of the next); the visibilities \
                 between the two times of a step are left out. The difference alone cannot tell which feed changed. \
                 If the X feed changed, the alignment of bands and hands can be wrong across the step: it is referred \
                 to X and is not fitted anew on each side. Check the coherence on both sides",
                array.names[station],
                if steps.len() == 1 { "once".to_string() } else { format!("{} times", steps.len()) },
                shown.join("; "),
                if steps.len() > shown.len() {
                    format!("; and {} more", steps.len() - shown.len())
                } else {
                    String::new()
                }
            ));
        }
        // the delays between two steps: found from the tone, or those of another time
        for station in self.linear() {
            let found: Vec<String> = self
                .track
                .delays
                .iter()
                .filter(|d| d.station == station)
                .map(|d| {
                    format!(
                        "band {} {:+.1} +- {:.1} ns{}",
                        data.band_numbers[d.band],
                        d.delay * 1e9,
                        d.sigma * 1e9,
                        self.track
                            .span_of(station, d.stretch)
                            .map_or_else(String::new, |s| format!(" from {}", clock(s.0)))
                    )
                })
                .collect();
            if !found.is_empty() {
                self.notes.push(format!(
                    "the delay between X and Y of {} where no scan measures one between two steps is taken from the \
                     tone against the scans at the middle of its band, which are apart by that delay: {}",
                    array.names[station],
                    found.join("; ")
                ));
            }
            let without = self.track.without_delay(station);
            // (where a delay is known at another time, or a tone is away from where the scans are)
            let matters =
                |band: usize| self.track.of(station, band).iter().any(|p| p.sigma_delay.is_finite() || p.offset != 0.0);
            if without.iter().any(|(band, _)| matters(*band)) {
                let mut stretches: Vec<usize> = without.iter().map(|w| w.1).collect();
                stretches.dedup();
                let spans: Vec<String> = stretches
                    .iter()
                    .filter_map(|k| self.track.span_of(station, *k))
                    .map(|s| format!("{} to {}", clock(s.0), clock(s.1)))
                    .collect();
                let mut bands: Vec<usize> = without.iter().map(|w| data.band_numbers[w.0]).collect();
                bands.sort_unstable();
                bands.dedup();
                let bands: Vec<String> = bands.iter().map(|b| b.to_string()).collect();
                let width = data.bands.first().map_or(0.0, |b| (b.ch_width * data.n_chan as f64).abs());
                self.warnings.push(format!(
                    "the delay between X and Y of {} is not measured from {} (band{} {}): no scan there shows one, and \
                     it is taken as it was at another time. If it changed with a step, each ns of that turns the phase \
                     by 0.36 deg per MHz from where the phase is measured (the middle of the band for scans, the tone \
                     for a tone): {:.0} deg at the edge of a band",
                    array.names[station],
                    spans.join(", "),
                    if bands.len() == 1 { "" } else { "s" },
                    bands.join(", "),
                    0.36 * width / 2e6
                ));
            }
        }
        for w in self.left_out.iter().filter(|w| w.stepped + w.unmeasured + w.poor > 0) {
            let percent = |n: usize| 100.0 * n as f64 / w.of.max(1) as f64;
            let mut why = Vec::new();
            if w.stepped > 0 {
                why.push(format!("{:.1} % between the two times of a step", percent(w.stepped)));
            }
            if w.unmeasured > 0 {
                why.push(format!(
                    "{:.1} % in a band that nothing measures between two steps (or at all)",
                    percent(w.unmeasured)
                ));
            }
            if w.poor > 0 {
                why.push(format!("{:.1} % where it is known no better than {XY_POOR} rad", percent(w.poor)));
            }
            self.warnings.push(format!(
                "{:.1} % of the visibilities of {} have no phase between X and Y and are left out: {}",
                percent(w.stepped + w.unmeasured + w.poor),
                array.names[w.station],
                why.join(", ")
            ));
        }
        let turned: Vec<&str> =
            self.linear().into_iter().filter(|s| self.stations[*s].turned).map(|s| array.names[s].as_str()).collect();
        if !turned.is_empty() {
            self.notes.push(format!(
                "the feeds of {} are taken a quarter turn from the axis that the mount gives them: that leaves the \
                 least in the cross hands (which feed is called X is a matter of the station)",
                turned.join(", ")
            ));
        }
        let mut by_station: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        self.undetermined.iter().for_each(|(station, band)| by_station.entry(*station).or_default().push(*band));
        for (station, bands) in by_station {
            let list: Vec<String> = bands.iter().map(|b| data.band_numbers[*b].to_string()).collect();
            self.warnings.push(format!(
                "the phase between X and Y of {} is not determined in band{} {} at any time (to {XY_POOR} rad): its \
                 visibilities there are left out",
                array.names[station],
                if list.len() == 1 { "" } else { "s" },
                list.join(", ")
            ));
        }
        // what moved between two scans of the source and is no step
        let moved = self.xy.moved();
        let mut told = Vec::new();
        for m in &moved {
            let stepped = self.track.steps_of(m.station).any(|s| s.from >= m.from && s.to <= m.to);
            if told.contains(&m.station) || stepped {
                continue;
            }
            told.push(m.station);
            let more = moved.iter().filter(|other| other.station == m.station).count() - 1;
            self.warnings.push(format!(
                "the phase between X and Y of {} in band {} moved by {:.0} deg and {:.2} ns between {} and {}, {:.0} \
                 times its errors{}, and that is no step (below {:.0} deg, or not above {} times the error of a step \
                 with a drift taken out): the phase is taken along the line through the measurements around a time \
                 where they show a slope, at their mean where they do not",
                array.names[m.station],
                data.band_numbers[m.band],
                m.phase.to_degrees(),
                m.delay * 1e9,
                clock(m.from),
                clock(m.to),
                m.sigmas,
                if more > 0 { format!(" ({more} more of its bands moved too)") } else { String::new() },
                xy::XY_STEP.to_degrees(),
                xy::STEP_SIGMAS,
            ));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{FRAC_PI_2, PI};

    /// The middle of angles: a few that are far from the rest and measured much better do not
    /// move it, the wrap of the angles does not, and a rate is given where the angles show one.
    #[test]
    fn the_middle_of_angles_is_not_moved_by_a_few_far_ones() {
        let scatter = |k: usize| 0.1 * ((k * 7 % 5) as f64 - 2.0) / 2.0;
        let mut rows: Vec<(f64, f64, f64)> = (0..20).map(|k| (k as f64 * 300.0, wrap(3.1 + scatter(k)), 0.1)).collect();
        // (three scans in another state, ten times better measured)
        rows.extend([(100.0, 1.0, 0.01), (3000.0, -0.4, 0.01), (5900.0, 0.3, 0.01)]);
        let (offset, sigma, n, _, rate) = middle_of(&rows).unwrap();
        assert!(
            wrap(offset - 3.1).abs() < 0.03 && sigma < 0.03 && n == 20 && rate == 0.0,
            "{offset} {sigma} {n} {rate}"
        );
        // a rate of 0.4 rad an hour
        let rows: Vec<(f64, f64, f64)> =
            (0..20).map(|k| (k as f64 * 300.0, wrap(-3.0 + scatter(k) + 0.4 * k as f64 / 12.0), 0.1)).collect();
        let (offset, sigma, n, time, rate) = middle_of(&rows).unwrap();
        assert!((rate * 3600.0 - 0.4).abs() < 0.05 && n == 20 && sigma < 0.03, "{rate} {n} {sigma}");
        assert!(wrap(offset - (-3.0 + 0.4 * time / 3600.0)).abs() < 0.03, "{offset} at {time}");
        assert!(middle_of(&[]).is_none());
    }

    /// The quad of a baseline of two stations with feeds of `kinds` at the feed angles `chi`,
    /// whose Y feeds are ahead of their X feeds by `xy`, on a source that is not polarized: the
    /// four products as a correlator has them, with a fringe phase of the baseline in all four.
    fn quad(stations: (usize, usize), kinds: (Kind, Kind), chi: (f64, f64), xy: (f64, f64)) -> Quad {
        let station = |kind: Kind, chi: f64, xy: f64| {
            let one = Complex::new(1.0, 0.0);
            let zero = Complex::new(0.0, 0.0);
            feed::times(&[[one, zero], [zero, Complex::from_polar(1.0, xy)]], &feed::response(kind, chi))
        };
        let products =
            feed::products(&station(kinds.0, chi.0, xy.0), &feed::UNPOLARIZED, &station(kinds.1, chi.1, xy.1));
        Quad {
            source: 0,
            scan: 0,
            band: 0,
            stations,
            time: 0.0,
            chi,
            fringe: products.map(|row| row.map(|x| x * Complex::from_polar(2.0, 0.7))),
            solved: products.map(|row| row.map(|x| x.norm() > 0.05)),
            delay: [[0.0; 2]; 2],
            sigma_phase: [[0.01; 2]; 2],
            sigma_delay: [[1e-10; 2]; 2],
        }
    }

    /// The pairs of products hold the phase between X and Y of each station of a baseline, with
    /// the signs of the feeds: on a source that is not polarized at any feed angles, and on a
    /// tone that is all in one hand, where the four products are as strong as each other and
    /// `XY = -i exp(i d_2) XX`, `YX = i exp(-i d_1) XX` for the hand R whatever the feed angles.
    /// Taken for the other hand, a tone gives every phase half a turn off. Noise is in the
    /// error: the phase is off by what its variance says, over 2000 realizations.
    #[test]
    fn pairs_of_products_hold_the_phase_between_x_and_y() {
        let (chi, xy) = ((0.3, -0.6), (0.9, -2.0));
        let station = |chi: f64, xy: f64| {
            let (one, zero) = (Complex::new(1.0, 0.0), Complex::new(0.0, 0.0));
            feed::times(&[[one, zero], [zero, Complex::from_polar(1.0, xy)]], &feed::response(Kind::Linear, chi))
        };
        let fringe = Complex::from_polar(3.0, 0.7);
        let seen = |sky: &Jones| {
            feed::products(&station(chi.0, xy.0), sky, &station(chi.1, xy.1)).map(|r| r.map(|x| x * fringe))
        };
        let exact = [[0.0; 2]; 2];
        // a source that is not polarized
        let held =
            pairs(&seen(&feed::UNPOLARIZED), &exact, &model(&[1, 1], (0, 1), chi, &feed::UNPOLARIZED), (true, true));
        assert!(
            wrap(held[0].unwrap().0.arg() - xy.0).abs() < 1e-12 && wrap(held[1].unwrap().0.arg() - xy.1).abs() < 1e-12
        );
        // a tone in the hand R, and in L
        for hand in [Hand::Right, Hand::Left] {
            let a = seen(&hand.sky());
            let sign = if hand == Hand::Right { -1.0 } else { 1.0 };
            let i = Complex::new(0.0, 1.0);
            assert!((a[0][1] - a[0][0] * i * sign * Complex::from_polar(1.0, xy.1)).norm() < 1e-12, "{hand:?}");
            assert!((a[1][0] + a[0][0] * i * sign * Complex::from_polar(1.0, -xy.0)).norm() < 1e-12, "{hand:?}");
            assert!((a[0][0].norm() - a[1][1].norm()).abs() < 1e-12 && (a[0][0].norm() - a[0][1].norm()).abs() < 1e-12);
            let held = pairs(&a, &exact, &model(&[1, 1], (0, 1), chi, &hand.sky()), (true, true));
            assert!(wrap(held[0].unwrap().0.arg() - xy.0).abs() < 1e-12, "{hand:?}");
            assert!(wrap(held[1].unwrap().0.arg() - xy.1).abs() < 1e-12, "{hand:?}");
            let other = pairs(&a, &exact, &model(&[1, 1], (0, 1), chi, &hand.other().sky()), (true, true));
            assert!((wrap(other[0].unwrap().0.arg() - xy.0).abs() - PI).abs() < 1e-12, "{hand:?}");
            assert!((wrap(other[1].unwrap().0.arg() - xy.1).abs() - PI).abs() < 1e-12, "{hand:?}");
        }
        // against a circular station the linear one alone has a phase
        let mixed = feed::products(&station(chi.0, xy.0), &feed::UNPOLARIZED, &feed::response(Kind::Circular, chi.1));
        let held = pairs(&mixed, &exact, &model(&[1, 0], (0, 1), chi, &feed::UNPOLARIZED), (true, false));
        assert!(wrap(held[0].unwrap().0.arg() - xy.0).abs() < 1e-12 && held[1].is_none());
        // with noise: the sum is off across its phase by what its variance says
        let clean = seen(&feed::UNPOLARIZED);
        let expected = model(&[1, 1], (0, 1), chi, &feed::UNPOLARIZED);
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let mut normal = || {
            let mut uniform = || {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                ((state >> 11) as f64 + 0.5) / (1u64 << 53) as f64
            };
            let (r, a) = ((-2.0 * uniform().ln()).sqrt(), std::f64::consts::TAU * uniform());
            Complex::new(r * a.cos(), r * a.sin())
        };
        let (mut z2, mut n) = (0.0, 0.0);
        for _ in 0..2000 {
            let noisy = clean.map(|row| row.map(|x| x + normal() * 0.4));
            let held = pairs(&noisy, &[[0.4; 2]; 2], &expected, (true, true));
            for (k, d) in [xy.0, xy.1].into_iter().enumerate() {
                let (z, variance) = held[k].unwrap();
                z2 += (z * Complex::from_polar(1.0, -d)).im.powi(2) / variance;
                n += 1.0;
            }
        }
        let rms = (z2 / n).sqrt();
        assert!((0.93..1.07).contains(&rms), "{rms}");
    }

    /// The signs, against products made feed by feed (`feed::response`): the phase between X and
    /// Y comes back as it was put in, on baselines of two linear stations and of a linear and a
    /// circular one; the products made with it are those of circular feeds, RR turning by
    /// `chi_1 - chi_2` and LL the other way with nothing in the cross hands. With the feed angles
    /// of the other sign the phase comes back half a turn off, and with the other sign of the
    /// phase the hands do not come out.
    #[test]
    fn the_signs_are_those_of_the_feeds() {
        let chi = [0.3, -0.6, 1.1];
        let xy = [0.9, -2.0, 0.4];
        let kinds = [Kind::Linear, Kind::Linear, Kind::Circular];
        let states = [1u8, 1, 0];
        let pairs = [(0, 1), (0, 2), (2, 1)];
        let quads: Vec<Quad> =
            pairs.iter().map(|&(a, b)| quad((a, b), (kinds[a], kinds[b]), (chi[a], chi[b]), (xy[a], xy[b]))).collect();
        let measured = measure(&quads, &states);
        for station in 0..2 {
            let found = measured[&(0, 0, 0, station)];
            assert!(wrap(found.phase - xy[station]).abs() < 1e-9, "{station}: {found:?}");
        }
        assert!(!measured.contains_key(&(0, 0, 0, 2)));
        assert!(cross_left(&quads, &states, &measured).0 < 1e-9 && pattern_left(&quads, &states) < 1e-9);
        for q in &quads {
            let (a, b) = q.stations;
            let of = |s: usize| matrix(kinds[s], if kinds[s] == Kind::Linear { xy[s] } else { 0.0 });
            let made = converted(&of(a), &q.fringe, &of(b));
            // the feed angle is in the phase of a station as -chi in RR and +chi in LL; what is
            // left besides is the fringe of the baseline and, on the circular station, its own
            // phase between the hands
            let turn = chi[b] - chi[a];
            let rr = made[0][0] * Complex::from_polar(1.0, -feed::hand(-1).unwrap() * turn);
            let ll = made[1][1] * Complex::from_polar(1.0, -feed::hand(-2).unwrap() * turn);
            assert!((rr.norm() - 2.0).abs() < 1e-9 && (ll.norm() - 2.0).abs() < 1e-9, "{rr} {ll}");
            assert!(made[0][1].norm() < 1e-9 && made[1][0].norm() < 1e-9);
            let own = |s: usize, sign: f64| if kinds[s] == Kind::Circular { sign * xy[s] } else { 0.0 };
            assert!(wrap(rr.arg() - 0.7).abs() < 1e-9, "{}", rr.arg());
            assert!(wrap(ll.arg() - 0.7 - own(b, 1.0) - own(a, -1.0)).abs() < 1e-9, "{}", ll.arg());
            // taken out with the other sign, the hands are left turning against each other
            let wrong = made[0][0] * Complex::from_polar(1.0, feed::hand(-1).unwrap() * turn);
            assert!(wrap(wrong.arg() - 0.7).abs() > 0.5);
            // the phase between X and Y with the other sign: the hands do not come out
            let other = |s: usize| matrix(kinds[s], if kinds[s] == Kind::Linear { -xy[s] } else { 0.0 });
            let spoiled = converted(&other(a), &q.fringe, &other(b));
            assert!(spoiled[0][1].norm() + spoiled[1][0].norm() > 0.5, "{spoiled:?}");
        }
        // the feed angles with the other sign: on the baseline of the two linear stations the
        // cross products are held against parallel ones of the other sign
        let mirrored: Vec<Quad> = quads[..1].iter().map(|q| Quad { chi: (-q.chi.0, -q.chi.1), ..q.clone() }).collect();
        let off = measure(&mirrored, &states);
        for station in 0..2 {
            assert!((wrap(off[&(0, 0, 0, station)].phase - xy[station]).abs() - PI).abs() < 1e-9);
        }
        // feeds a quarter turn on, taken as they are: the amplitudes do not fit, and they do with
        // the turn
        let turned = quad((0, 1), (Kind::Linear, Kind::Linear), (chi[0], chi[1] + FRAC_PI_2), (xy[0], xy[1]));
        let turned = Quad { chi: (chi[0], chi[1]), ..turned };
        assert!(pattern_left(std::slice::from_ref(&turned), &[1, 1, 0]) > 0.2);
        assert!(pattern_left(std::slice::from_ref(&turned), &[1, 2, 0]) < 1e-9);
    }

    /// Feeds that are crossed give the sum of two phases and feeds that are parallel their
    /// difference; a baseline that is neither gives each. Three stations of which one is crossed
    /// with two that are nearly parallel are solved together, and a scan with sums and
    /// differences alone is not solved: every phase could be half a turn off at once.
    #[test]
    fn sums_and_differences_are_solved_together() {
        let xy = [0.9, -2.0, 0.4];
        let linear = (Kind::Linear, Kind::Linear);
        let at = |chi: [f64; 3]| -> Vec<Quad> {
            [(0, 1), (0, 2), (1, 2)]
                .iter()
                .map(|&(a, b)| quad((a, b), linear, (chi[a], chi[b]), (xy[a], xy[b])))
                .collect()
        };
        // the first station within 6 deg of crossed with both others, which are 23 deg apart
        let measured = measure(&at([1.6, 0.1, -0.3]), &[1, 1, 1]);
        for (station, truth) in xy.iter().enumerate() {
            assert!(wrap(measured[&(0, 0, 0, station)].phase - truth).abs() < 1e-9, "{station}");
        }
        // the others parallel too: nothing says which half turn
        assert!(measure(&at([1.6, 0.1, 0.05]), &[1, 1, 1]).is_empty());
    }

    #[test]
    fn a_bright_scan_within_the_cut_cannot_set_the_level() {
        let mut rows: Vec<_> =
            (1..=12).map(|i| (300.0 * f64::from(i), if i % 2 == 0 { 0.3 } else { -0.3 }, 0.35)).collect();
        rows.extend([(0.0, 1.1, 0.01), (3900.0, 1.1, 0.01)]);
        let (level, _, n, _, rate) = middle_of(&rows).unwrap();
        assert!(n == 14 && level.abs() < 0.2 && rate == 0.0, "{level} {n} {rate}");
    }
}
