//! `Scene`: the only interface between data and views.
//!
//! Everything a screen draws comes from this plain-data snapshot of one experiment. It is filled either by the
//! pipeline (`real.rs`: a VEX file through the facade crate `doppio`) or by [`Scene::demo`] (`demo.rs`: a synthetic
//! stand-in, flagged by `Meta::synthetic`). No serde, no behaviour beyond trivial accessors.
//!
//! Conventions (all fields, unless a field says otherwise):
//! * SI units: metres, seconds, hertz, radians.
//! * Every `Vec` called a "series" has exactly `time.n` samples, sample `i` being at `time.epoch_unix + i * time.step`
//!   (UTC). For observables that is the time of reception at the station (at the geocentre for delays and for
//!   geocentric series). A series the source of the scene does not model is EMPTY (never zeros); a sample without
//!   a value is NaN.
//! * Space vectors are heliocentric, on ecliptic J2000 axes. Earth-fixed directions are (east longitude, latitude).
//! * Signs: a delay is `t(station b) - t(station a)`; a Doppler shift is the received carrier minus the transmitted
//!   one times the turnaround ratio.
//! * A scene has at least one time sample and one receiving station; the views rely on that.

use crate::math::V3;

pub struct Scene {
    pub meta: Meta,
    pub time: TimeGrid,
    /// Sun, planets and moons. `bodies[i].parent` indexes into this list.
    pub bodies: Vec<Body>,
    pub target: Target,
    pub earth: EarthSeries,
    /// Receiving telescopes first, then uplink-only stations (`uplink_only`).
    pub stations: Vec<Station>,
    /// Parallel to `stations`.
    pub station_series: Vec<StationSeries>,
    /// All pairs `a < b` of receiving stations.
    pub baselines: Vec<Baseline>,
    /// Uplink history in transmit time, ordered; one entry per row of the uplink table. Empty without one.
    pub uplink: Vec<UplinkSegment>,
    /// The schedule, in time order. Empty when the scene has none (the demo).
    pub scans: Vec<Scan>,
    /// Chronological event log.
    pub events: Vec<Event>,
    /// The legacy-defect registry with what each defect does to this experiment.
    pub defects: Vec<LegacyDefect>,
    /// Every `coarse`-th time sample is on the grid of `LegacyDefect::measured` (1: the full grid).
    pub coarse: usize,
    /// The data files behind the scene.
    pub data: Vec<DataRow>,
}

pub struct Meta {
    /// Experiment code, e.g. `GR035`.
    pub experiment: String,
    pub description: String,
    /// Where the numbers come from, e.g. `synthetic demo` or `doppio 0.1.0 · de440s · EOP final`.
    pub source: String,
    /// The built-in synthetic scene: every frame then carries a DEMO badge.
    pub synthetic: bool,
    /// Doppler mode, e.g. `3-way`, or why there is no Doppler.
    pub doppler_mode: String,
    /// Band name, e.g. `X`.
    pub band: String,
    /// Uplink carrier frequency in mid-window [Hz]; 0 without an uplink.
    pub uplink_freq: f64,
    /// Downlink carrier frequency in mid-window [Hz]: the frequency of the dispersive delay terms.
    pub downlink_freq: f64,
    /// Transponder turnaround ratio (numerator, denominator), e.g. (880, 749).
    pub turnaround: (u32, u32),
    /// Lower edge [Hz] and width [Hz] of the recorded sub-band shown in the fringe waterfall.
    pub subband: (f64, f64),
    /// What a reader must know about the run and the numbers do not show (provenance notes).
    pub notes: Vec<String>,
}

pub struct TimeGrid {
    /// UTC of sample 0 as unix time [s].
    pub epoch_unix: f64,
    /// Sample spacing [s].
    pub step: f64,
    /// Number of samples.
    pub n: usize,
}

impl TimeGrid {
    /// Length of the window [s].
    pub fn span(&self) -> f64 {
        self.step * self.n.saturating_sub(1) as f64
    }
    /// Fractional sample index of time `t` [s since epoch], clamped to the grid.
    pub fn index(&self, t: f64) -> f64 {
        (t / self.step).clamp(0.0, self.n.saturating_sub(1) as f64)
    }
    /// Nearest sample index of time `t` [s since epoch].
    pub fn nearest(&self, t: f64) -> usize {
        self.index(t).round() as usize
    }
    /// The grid of every `stride`-th sample.
    pub fn coarse(&self, stride: usize) -> TimeGrid {
        let stride = stride.max(1);
        TimeGrid { epoch_unix: self.epoch_unix, step: self.step * stride as f64, n: self.n.div_ceil(stride) }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum BodyKind {
    Star,
    Planet,
    Moon,
}

pub struct Body {
    pub name: String,
    pub kind: BodyKind,
    /// Index of the body this one orbits (`None` for the Sun).
    pub parent: Option<usize>,
    /// Mean radius [m].
    pub radius: f64,
    /// Heliocentric position series [m].
    pub pos: Vec<V3>,
    /// One revolution of the osculating orbit as a closed polyline relative to the parent [m].
    pub orbit: Vec<V3>,
}

pub struct Target {
    /// e.g. `Mars Express`.
    pub name: String,
    /// Short name for labels, e.g. `MEX`.
    pub code: String,
    /// Index into `Scene::bodies` of the body the spacecraft orbits.
    pub center: usize,
    /// Heliocentric position series [m].
    pub pos: Vec<V3>,
    /// Position series relative to the central body [m].
    pub pos_centric: Vec<V3>,
    /// One revolution of the osculating orbit relative to the central body, closed polyline [m].
    pub orbit: Vec<V3>,
    /// Geocentric range series at the retarded (emission) time [m].
    pub range: Vec<f64>,
    /// Geocentric range-rate series [m/s].
    pub range_rate: Vec<f64>,
    /// One-way downlink light time to the geocentre [s] (with the gravitational delay where the source has one).
    pub light_time: Vec<f64>,
    /// Geocentric astrometric right ascension [rad] and declination [rad].
    pub ra: Vec<f64>,
    pub dec: Vec<f64>,
    /// Sub-spacecraft point on the Earth: east longitude [rad], latitude [rad].
    pub sub_lon: Vec<f64>,
    pub sub_lat: Vec<f64>,
    /// True while the central body blocks the line of sight from the geocentre.
    pub occulted: Vec<bool>,
}

pub struct EarthSeries {
    /// Sub-solar point: east longitude [rad], latitude [rad].
    pub sun_lon: Vec<f64>,
    pub sun_lat: Vec<f64>,
}

pub struct Station {
    /// Catalogue name, e.g. `YEBES40M`.
    pub name: String,
    /// Two-letter code, e.g. `Ys`.
    pub code: String,
    /// Where the coordinates come from (catalogue, solution), free text.
    pub origin: String,
    /// Earth-fixed (ITRS) position [m].
    pub xyz: V3,
    /// Geodetic latitude [rad], east longitude [rad], ellipsoidal height [m].
    pub lat: f64,
    pub lon: f64,
    pub height: f64,
    /// Elevation limit [rad] (0: the horizon, where the source of the scene knows no antenna limit).
    pub min_el: f64,
    /// Transmit-only station (not part of the receiving array, no baselines).
    pub uplink_only: bool,
}

pub struct StationSeries {
    /// Azimuth (north through east) [rad] and elevation [rad] of the target.
    pub az: Vec<f64>,
    pub el: Vec<f64>,
    /// Target above the elevation limit and not occulted.
    pub visible: Vec<bool>,
    /// The station takes part in a scan (on any source) at this sample. Equal to `visible` without a schedule.
    pub scheduled: Vec<bool>,
    /// The station takes part in a scan on the target (`Scan::near_field`) at this sample: `scheduled` without
    /// the calibrator scans. Equal to `visible` without a schedule; never set for an uplink-only station.
    pub on_target: Vec<bool>,
    /// Doppler shift [Hz]: received carrier minus the carrier transmitted one round-trip light time earlier times
    /// the turnaround ratio. Sum of `terms`; NaN where no uplink reaches the sample; empty without a link.
    pub doppler: Vec<f64>,
    /// Additive contributions to `doppler`, in display order.
    pub terms: Vec<Term>,
    /// Station (index into `Scene::stations`) that transmitted what is received at each sample.
    pub tx: Vec<Option<usize>>,
}

/// One named contribution to an observable.
pub struct Term {
    pub name: &'static str,
    pub y: Vec<f64>,
}

pub struct Baseline {
    /// Station indices, `a < b`.
    pub a: usize,
    pub b: usize,
    /// Total group delay `t_b - t_a` [s] of the wavefront that reaches the geocentre at the sample time, without
    /// station clocks. Sum of `terms.additive()`.
    pub delay: Vec<f64>,
    pub terms: DelayTerms,
    /// Projected baseline `b - a` [m]: u east, v north, w toward the target.
    pub u: Vec<f64>,
    pub v: Vec<f64>,
    pub w: Vec<f64>,
}

/// Contributions to `Baseline::delay` [s]. A term the source of the scene does not separate is empty.
#[derive(Default)]
pub struct DelayTerms {
    /// Plane-wave (far-field) relativistic delay toward the target's geocentric direction, without gravitation.
    pub geometric: Vec<f64>,
    /// Near-field wavefront curvature: light-time solution minus the plane wave.
    pub curvature: Vec<f64>,
    /// Gravitational (Shapiro) delay of the solar-system bodies.
    pub gravitational: Vec<f64>,
    pub troposphere: Vec<f64>,
    /// Ionosphere. Group sign in a pipeline scene; the demo keeps the phase sign.
    pub ionosphere: Vec<f64>,
    /// Solar plasma, group sign.
    pub solar_plasma: Vec<f64>,
    /// Antenna axis offset.
    pub axis_offset: Vec<f64>,
    /// Thermal deformation of the antennas.
    pub thermal: Vec<f64>,
    /// Gravitational deformation of the antennas.
    pub antenna_gravity: Vec<f64>,
    /// Station clock offsets (b - a). NOT part of the total: correlators apply clocks themselves.
    pub clock: Vec<f64>,
}

impl DelayTerms {
    /// The modelled terms that add up to the total, in display order.
    pub fn additive(&self) -> Vec<(&'static str, &[f64])> {
        let all: [(&'static str, &[f64]); 9] = [
            ("geometric", &self.geometric),
            ("curvature", &self.curvature),
            ("gravitational", &self.gravitational),
            ("troposphere", &self.troposphere),
            ("ionosphere", &self.ionosphere),
            ("axis offset", &self.axis_offset),
            ("thermal", &self.thermal),
            ("antenna sag", &self.antenna_gravity),
            ("solar plasma", &self.solar_plasma),
        ];
        all.into_iter().filter(|(_, y)| !y.is_empty()).collect()
    }
}

pub struct UplinkSegment {
    /// Index into `Scene::stations`.
    pub station: usize,
    /// Transmit-time interval [s since epoch]; may start before the window.
    pub t_start: f64,
    pub t_stop: f64,
    /// Transmitted carrier frequency at `t_start` [Hz] and its rate [Hz/s].
    pub freq: f64,
    pub rate: f64,
}

pub struct Scan {
    pub name: String,
    /// Scan start and the last station's stop [s since epoch].
    pub t_start: f64,
    pub t_stop: f64,
    /// Source name as scheduled.
    pub source: String,
    /// The source is the near-field target.
    pub near_field: bool,
    /// Indices into `Scene::stations` of the stations taking part.
    pub stations: Vec<usize>,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EventKind {
    Info,
    /// The target rises above / sets below the elevation limit of a station.
    Aos,
    Los,
    Uplink,
    /// The observing array changes.
    Schedule,
    /// Orbit geometry: pericentre, occultation.
    Geometry,
    /// The event the experiment is about (a fly-by): drawn in the hot accent.
    Key,
}

pub struct Event {
    /// Time [s since epoch].
    pub t: f64,
    pub kind: EventKind,
    pub text: String,
}

pub struct LegacyDefect {
    /// Registry id, e.g. `double-shapiro`.
    pub id: String,
    pub name: String,
    /// Location in the legacy code.
    pub location: String,
    /// What the defect is worth according to its source (the registry quotes the tests of the owning crate).
    pub description: String,
    /// Which observables it changes: `delay`, `Doppler` or `delay, Doppler`.
    pub affects: String,
    pub measured: Measured,
}

/// What a defect does to the loaded experiment.
pub enum Measured {
    /// Not computed yet.
    Pending,
    /// Why there is no number (e.g. an input of the defect is not in the data store).
    Unavailable(String),
    Done(Change),
}

impl Measured {
    pub fn pending(&self) -> bool {
        matches!(self, Measured::Pending)
    }
}

/// Legacy minus modern for every receiving station, on a time grid.
#[derive(Clone, Default)]
pub struct Change {
    /// Geocentre -> station delay [s]: `[receiving station][sample]`. A baseline is the difference of two rows.
    pub delay: Vec<Vec<f64>>,
    /// Doppler [Hz], same shape; rows are empty without a link.
    pub doppler: Vec<Vec<f64>>,
}

impl Change {
    /// `self + other`, sample by sample.
    pub fn add(&mut self, other: &Change) {
        for (mine, theirs) in [(&mut self.delay, &other.delay), (&mut self.doppler, &other.doppler)] {
            if mine.is_empty() {
                *mine = theirs.clone();
            } else {
                mine.iter_mut().zip(theirs).for_each(|(a, b)| a.iter_mut().zip(b).for_each(|(x, y)| *x += y));
            }
        }
    }
    /// Baseline series `b - a` of the delay change.
    pub fn baseline(&self, a: usize, b: usize) -> Vec<f64> {
        match (self.delay.get(a), self.delay.get(b)) {
            (Some(a), Some(b)) => a.iter().zip(b).map(|(a, b)| b - a).collect(),
            _ => vec![],
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum DataStatus {
    /// Downloaded by doppio (in the manifest of the data store).
    Ok,
    /// Placed there by hand: used as is.
    Local,
    /// A model of the synthetic demo, not a file.
    Demo,
}

pub struct DataRow {
    /// What the file is for, e.g. `planetary ephemeris`, `EOP`.
    pub kind: String,
    /// Path in the data store.
    pub name: String,
    /// Checksum, origin, or free-form detail.
    pub detail: String,
    /// The long form, shown for the selected row: full checksum, URL, when it was fetched. May be empty.
    pub more: String,
    /// Size on disk [bytes].
    pub bytes: u64,
    pub status: DataStatus,
}

impl Scene {
    /// Index of the body called `name`.
    pub fn body(&self, name: &str) -> Option<usize> {
        self.bodies.iter().position(|b| b.name == name)
    }
    /// Baseline between two receiving stations (in either order) and whether it is stored reversed (`b - a` flips).
    pub fn baseline(&self, s1: usize, s2: usize) -> Option<(usize, bool)> {
        let (a, b) = (s1.min(s2), s1.max(s2));
        self.baselines.iter().position(|bl| bl.a == a && bl.b == b).map(|i| (i, s1 > s2))
    }
    /// Series of whether stations `a` and `b` both have the target above their limit and not occulted.
    pub fn covisible(&self, a: usize, b: usize) -> Vec<bool> {
        let (va, vb) = (&self.station_series[a].visible, &self.station_series[b].visible);
        va.iter().zip(vb).map(|(a, b)| *a && *b).collect()
    }
    /// Station `j` observes the target at sample `i`: scheduled on it (a scan on a calibrator does not count), and
    /// the target above its limit and not occulted.
    pub fn observing(&self, j: usize, i: usize) -> bool {
        let st = &self.station_series[j];
        st.visible.get(i) == Some(&true) && st.on_target.get(i) == Some(&true)
    }
    /// Station `j` is on the target at time `t` [s since epoch]: it observes at the nearest sample and, under a
    /// schedule, is in a scan on the target that runs at `t`. `observing` holds for the whole step around a sample,
    /// in which the array may go to the calibrator and back: a count at the cursor is taken here.
    pub fn on_target_at(&self, j: usize, t: f64) -> bool {
        let running = self.scan_at(t).filter(|x| t < x.t_stop);
        let in_scan = running.is_some_and(|x| x.near_field && x.stations.contains(&j));
        self.observing(j, self.time.nearest(t)) && (in_scan || self.scans.is_empty())
    }
    /// Uplink segment transmitting at time `t` [s since epoch].
    pub fn uplink_at(&self, t: f64) -> Option<&UplinkSegment> {
        self.uplink.iter().find(|u| t >= u.t_start && t < u.t_stop)
    }
    /// The scan running at time `t` [s since epoch], else the last one that started before it.
    pub fn scan_at(&self, t: f64) -> Option<&Scan> {
        let i = self.scans.partition_point(|s| s.t_start <= t);
        i.checked_sub(1).map(|i| &self.scans[i])
    }
    /// Number of receiving stations.
    pub fn n_rx(&self) -> usize {
        self.stations.iter().filter(|s| !s.uplink_only).count()
    }
    /// The moons of the body the target orbits.
    pub fn moons(&self) -> impl Iterator<Item = &Body> {
        self.bodies.iter().filter(|b| b.kind == BodyKind::Moon && b.parent == Some(self.target.center))
    }
    /// A scene with nothing in it but one sample and one station, so that every view can be drawn while the real
    /// one is being built.
    pub fn empty() -> Scene {
        let sun = Body {
            name: "Sun".into(),
            kind: BodyKind::Star,
            parent: None,
            radius: 6.957e8,
            pos: vec![[0.0; 3]],
            orbit: vec![],
        };
        Scene {
            meta: Meta {
                experiment: String::new(),
                description: String::new(),
                source: String::new(),
                synthetic: false,
                doppler_mode: String::new(),
                band: String::new(),
                uplink_freq: 0.0,
                downlink_freq: 1.0,
                turnaround: (1, 1),
                subband: (1.0, 1.0),
                notes: vec![],
            },
            time: TimeGrid { epoch_unix: 0.0, step: 1.0, n: 1 },
            bodies: vec![sun],
            target: Target {
                name: String::new(),
                code: String::new(),
                center: 0,
                pos: vec![[1.0, 0.0, 0.0]],
                pos_centric: vec![[1.0, 0.0, 0.0]],
                orbit: vec![],
                range: vec![1.0],
                range_rate: vec![0.0],
                light_time: vec![0.0],
                ra: vec![0.0],
                dec: vec![0.0],
                sub_lon: vec![0.0],
                sub_lat: vec![0.0],
                occulted: vec![false],
            },
            earth: EarthSeries { sun_lon: vec![0.0], sun_lat: vec![0.0] },
            stations: vec![Station {
                name: String::new(),
                code: String::new(),
                origin: String::new(),
                xyz: [6.371e6, 0.0, 0.0],
                lat: 0.0,
                lon: 0.0,
                height: 0.0,
                min_el: 0.0,
                uplink_only: false,
            }],
            station_series: vec![StationSeries {
                az: vec![0.0],
                el: vec![0.0],
                visible: vec![false],
                scheduled: vec![false],
                on_target: vec![false],
                doppler: vec![],
                terms: vec![],
                tx: vec![None],
            }],
            baselines: vec![],
            uplink: vec![],
            scans: vec![],
            events: vec![],
            defects: vec![],
            coarse: 1,
            data: vec![],
        }
    }
}
