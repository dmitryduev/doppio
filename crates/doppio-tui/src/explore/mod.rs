//! Explore mode (`crema` without an experiment): the spacecraft library and the station catalogue, browsable
//! before any experiment exists.
//!
//! [`Explore`] is plain state like the rest of `App`: the library and the stations (bundled data, upgraded with what
//! the data store has), the shared clock and selections, and what the background worker has delivered so far: a
//! [`Track`] (the selected spacecraft, the Sun, Moon and planets, and the stations of the array, for the UTC day of
//! the clock) and a [`Dome`] (the sky of the selected station). [`Explore::refresh`] turns the state into a
//! [`Request`] whenever what the worker last got no longer matches; `worker.rs` answers with [`Reply`]s, which
//! [`Explore::apply`] folds back in. Nothing in this file or in the views computes a position.
//!
//! The Plan tab (`plan.rs`) works the same way: its request is a field of [`Request`], the observing plan comes
//! back as [`Reply::Plan`]. It is also the way out of this mode: `App::open` names the planned experiment.

use crossterm::event::{KeyCode, KeyModifiers};
use doppio::doppio_core::{Epoch, Utc};
use doppio::doppio_station::geodesy::geodetic_from_itrs;
use doppio::doppio_station::{Mount, StationCatalog};
use doppio::library::{self, Calibrator, Sefd, Spacecraft, StationInfo, Status};
use ratatui::buffer::Buffer;
use ratatui::layout::{Constraint, Layout, Rect};
use ratatui::style::{Color, Modifier, Style};
use ratatui::text::{Line, Span};

use crate::app::{App, REAL_TIME, SPEEDS};
use crate::draw::{Braille, Frame2, fit, panel, put};
use crate::math::{V3, cross, dot, lonlat, norm, sample, sample_angle, utc_string};
use crate::{theme, ui};

pub mod art;
pub mod plan;
pub mod sites;
pub mod spacecraft;
pub mod worker;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Tab {
    Spacecraft,
    Sites,
    Plan,
}

/// Number of tabs.
pub const TABS: usize = 3;
/// The most views a tab has.
const VIEWS: usize = 6;
/// Steps of the zoom of the solar-system view: half-widths from 2000 km (a low orbit about the Moon) to 240 au
/// (past the Voyagers), eight steps a decade.
pub const SOLAR_ZOOMS: usize = 59;

/// Half-width [m] of the solar-system view at step `k` of its zoom.
pub fn solar_half(k: usize) -> f64 {
    2e6 * 10_f64.powf(k.min(SOLAR_ZOOMS - 1) as f64 / 8.0)
}

/// The closest step of the zoom that still shows everything within `reach` [m] of the centre.
pub fn solar_step(reach: f64) -> usize {
    (0..SOLAR_ZOOMS).find(|&k| solar_half(k) >= reach).unwrap_or(SOLAR_ZOOMS - 1)
}

/// What the solar-system view is centred on (`c`).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Origin {
    Sun,
    Earth,
    /// The selected spacecraft.
    Craft,
    /// The body the selected spacecraft is bound to.
    Body,
}
/// uv coverage is computed for arrays of at most this many stations (780 baselines).
pub const MAX_UV: usize = 40;

impl Tab {
    pub const ALL: [Tab; TABS] = [Tab::Spacecraft, Tab::Sites, Tab::Plan];
    pub fn index(self) -> usize {
        self as usize
    }
    /// Name on the command line and in snapshot file names.
    pub fn slug(self) -> &'static str {
        ["spacecraft", "sites", "plan"][self.index()]
    }
    pub fn title(self) -> &'static str {
        ["Spacecraft", "Sites", "Plan"][self.index()]
    }
    pub fn from_slug(s: &str) -> Option<Tab> {
        Tab::ALL.into_iter().find(|x| x.slug() == s)
    }
    /// What `v` cycles through.
    pub fn views(self) -> &'static [&'static str] {
        match self {
            Tab::Spacecraft => &["card", "solar system", "sky", "station sky", "uv coverage"],
            Tab::Sites => &["card", "globe", "station sky", "baseline fan"],
            // (the last one only with a proposals file: `crema --proposals FILE`)
            Tab::Plan => &["summary", "visibility", "calibrators", "schedule", "uv and beam", "proposals"],
        }
    }
    /// Number of zoom levels (`z`) of a view.
    pub fn zooms(self, view: usize) -> usize {
        match self {
            Tab::Spacecraft => [1, SOLAR_ZOOMS, 4, 1, 1][view.min(4)],
            Tab::Sites => [1, 3, 1, 3][view.min(3)],
            Tab::Plan => [1, 1, 2, 3, 1, 1][view.min(5)],
        }
    }
    pub fn about(self) -> &'static str {
        match self {
            Tab::Spacecraft => {
                "The spacecraft library: what flies, what it transmits, where it is at the clock time and how the \
                 selected station and array see it."
            }
            Tab::Sites => {
                "Every station of the built-in catalogue: where it is, what it is, what is above its horizon, and \
                 its baselines to the listed stations."
            }
            Tab::Plan => {
                "An observation before any VEX file exists: when the array sees the spacecraft, which calibrators \
                 lie along its track, a scan-by-scan schedule and the uv coverage it gives. It is recomputed on \
                 every change; the precision is a rule of thumb, the frequency set-up of the VEX file a template."
            }
        }
    }
    /// The keys with a meaning of their own on this tab: (key, word for the status bar, what it does).
    pub fn keys(self) -> &'static [(&'static str, &'static str, &'static str)] {
        match self {
            Tab::Spacecraft => &[
                ("v V", "view", "card / solar system / sky around it / station sky / uv"),
                ("z Z", "zoom", "solar system 2000 km … 240 au in 59 steps; sky ±2° … ±45°"),
                ("c", "centre", "centre on the Sun / Earth / spacecraft / the body it orbits"),
                ("f", "", "solar system: fit, the zoom follows the spacecraft again"),
                ("/", "filter", "filter the list as you type (enter keeps, esc clears)"),
            ],
            Tab::Sites => &[
                ("v V", "view", "card / globe / sky of the station / baseline fan"),
                ("z Z", "zoom", "globe ×1, ×2, ×4"),
                ("/", "filter", "filter as you type: name, code, country, network"),
                ("n N", "network", "list one network (planner catalogue: data fetch plan)"),
                ("a d w s", "", "turn the globe; c centres it on the selection again"),
            ],
            Tab::Plan => &[
                ("h l", "change", "change the selected row of the request (H L: by a day, six hours, five degrees)"),
                ("x", "pick", "take the selected station into the array, or out of it"),
                ("o", "open", "write the VEX file and open it on the nine experiment screens"),
                ("e", "", "write the VEX file (with proposals: and the decision file)"),
                ("p P", "", "proposals: next / previous; enter takes it into the request"),
                ("n N", "", "the array is one network (planner catalogue: data fetch plan)"),
                ("t", "", "start the range at the hour of the clock"),
                ("v V", "", "summary / visibility / calibrators / schedule / uv coverage and beam"),
                ("z Z", "", "calibrators: the field; schedule: whole window, 2 h, 30 min from the clock"),
                ("/", "", "filter the stations as you type"),
            ],
        }
    }
}

/// UTC unix time [s] of a timestamp such as `2013-12-29T07:00:00`.
pub fn parse_clock(s: &str) -> Result<f64, String> {
    let t = Epoch::<Utc>::parse(s).map_err(|e| e.to_string())?;
    Ok(f64::from(t.day() - 40_587) * 86_400.0 + t.sec())
}

/// UTC unix time [s] of now.
pub fn now() -> f64 {
    std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0.0, |d| d.as_secs_f64())
}

/// MJD of the UTC day of a unix time.
pub fn day_of(unix: f64) -> i32 {
    40_587 + (unix / 86_400.0).floor() as i32
}

/// The epoch of a unix time (which knows no leap seconds: neither does the clock of this mode).
pub fn epoch(unix: f64) -> Epoch<Utc> {
    Epoch::new(day_of(unix), unix.rem_euclid(86_400.0))
}

/// Angle between two unit vectors [rad].
fn angle(a: V3, b: V3) -> f64 {
    norm(cross(a, b)).atan2(dot(a, b))
}

/// One station of the built-in catalogue, as shown.
pub struct Site {
    pub name: String,
    pub code: String,
    pub aliases: Vec<String>,
    pub domes: Option<String>,
    pub cdp: Option<String>,
    /// ITRF position [m] at the date the list was built for, and the same as geodetic coordinates (GRS80).
    pub xyz: V3,
    pub lon: f64,
    pub lat: f64,
    pub height: f64,
    /// A position solution is valid at that date; if not, the latest one is shown as it stands.
    pub current: bool,
    /// Where the coordinates and antenna parameters come from.
    pub provenance: String,
    pub mount: Option<Mount>,
    pub axis_offset: Option<f64>,
    /// Dish diameter [m]: the planner catalogue's, else that of the IVS antenna information.
    pub diameter: Option<f64>,
    /// Networks, limits, slew rates and SEFDs of the planner catalogue, when the store has it.
    pub info: Option<StationInfo>,
    /// SEFD at the centres of the S, X and Ka deep-space downlink bands.
    pub sefd: [Option<Sefd>; 3],
}

/// The bands of [`Site::sefd`].
pub const BANDS: [&str; 3] = ["S", "X", "Ka"];

impl Site {
    /// Unit vector of the geodetic direction.
    pub fn unit(&self) -> V3 {
        lonlat(self.lon, self.lat)
    }
    /// Lowest elevation at which the station observes [rad]: the catalogue's limit, else the horizon.
    pub fn limit(&self) -> f64 {
        self.info.as_ref().and_then(StationInfo::elevation_limits).map_or(0.0, |l| l.0)
    }
}

/// The stations of the built-in catalogue, in catalogue order (the worker indexes them the same way), with the
/// planning metadata `infos` attached; positions at unix time `clock`.
pub fn sites(infos: &[StationInfo], clock: f64) -> Vec<Site> {
    let Ok(catalog) = StationCatalog::builtin() else { return vec![] };
    let tt = epoch(clock).to_tt();
    let site = |plan: &library::StationPlan| {
        let st = plan.station;
        let (pos, current) = match st.itrs_position(tt) {
            Ok(pos) => (pos, true),
            Err(_) => (st.solutions.last().map(|s| s.pos).unwrap_or_default(), false),
        };
        let g = geodetic_from_itrs(pos);
        Site {
            name: st.name.clone(),
            code: st.code.clone().unwrap_or_default(),
            aliases: st.aliases.clone(),
            domes: st.domes.clone(),
            cdp: st.cdp.clone(),
            xyz: [pos.x, pos.y, pos.z],
            lon: g.lon,
            lat: g.lat,
            height: g.height,
            current,
            provenance: st.provenance.clone(),
            mount: st.mount,
            axis_offset: st.axis_offset,
            diameter: plan.diameter,
            info: plan.info.cloned(),
            sefd: BANDS.map(|b| library::band_centre(b).and_then(|f| plan.sefd(f))),
        }
    };
    library::plan_stations(&catalog, infos).iter().map(site).collect()
}

/// Sample spacing [s] of the three grids of a [`Track`]; all start at `Track::t0`.
pub const FINE: f64 = 60.0;
pub const COARSE: f64 = 1800.0;
pub const STATION_STEP: f64 = 600.0;

/// What the worker computed for one UTC day: series in SI units and radians, NaN where the pipeline had no answer.
pub struct Track {
    /// MJD of the day and the slug of the spacecraft the request named.
    pub day: i32,
    pub slug: String,
    /// UTC unix time of sample 0 of every series: 0 h of the day.
    pub t0: f64,
    /// What the context had to assume (planning-grade Earth orientation, leap seconds), in words.
    pub notes: Vec<String>,
    /// Sun first, then the planets and the Moon, on the [`COARSE`] grid over four days.
    pub bodies: Vec<BodyTrack>,
    /// Sub-solar point, east longitude and latitude, on the [`COARSE`] grid.
    pub sun_lon: Vec<f64>,
    pub sun_lat: Vec<f64>,
    /// The spacecraft, or why there is none: (what the pipeline said, what to do about it).
    pub craft: Result<CraftTrack, (String, String)>,
    /// Without an orbit for the day: the real state nearest to it, where the store has one.
    pub last: Option<LastSeen>,
    /// The stations of the array that have a position at this date.
    pub stations: Vec<StationTrack>,
}

/// The last real state of a spacecraft whose orbit does not reach the day (an ended mission, or one that is not
/// to be extrapolated).
#[derive(Clone, Debug)]
pub struct LastSeen {
    /// UTC unix time of the state and the orbit source it is from.
    pub unix: f64,
    pub source: String,
    /// Heliocentric position on ecliptic J2000 axes [m], and the body it was bound to there.
    pub helio: V3,
    pub about: &'static str,
}

pub struct BodyTrack {
    pub name: &'static str,
    /// Geocentric astrometric right ascension and declination (empty for the Earth).
    pub ra: Vec<f64>,
    pub dec: Vec<f64>,
    /// Heliocentric position on ecliptic J2000 axes [m].
    pub helio: Vec<V3>,
    /// One revolution of the osculating orbit about the Sun (the Moon: about the Earth), closed polyline [m].
    pub orbit: Vec<V3>,
}

pub struct CraftTrack {
    /// The orbit source that delivered: `esa:MEX`, `horizons:-28`.
    pub source: String,
    /// First and last date of the trajectory JPL Horizons has, where the store knows.
    pub coverage: Option<(String, String)>,
    /// From the geocentre, on the [`FINE`] grid over 24 h: range at the emission time [m], its rate [m/s], one-way
    /// light time [s], astrometric right ascension and declination, and the one-way Doppler ratio minus one.
    pub range: Vec<f64>,
    pub range_rate: Vec<f64>,
    pub light_time: Vec<f64>,
    pub ra: Vec<f64>,
    pub dec: Vec<f64>,
    pub doppler: Vec<f64>,
    /// On the [`COARSE`] grid as far as the ephemeris reaches (four days at most): direction, heliocentric and
    /// geocentric position on ecliptic J2000 axes [m].
    pub ra_c: Vec<f64>,
    pub dec_c: Vec<f64>,
    pub helio: Vec<V3>,
    pub geo: Vec<V3>,
    /// The body the spacecraft is bound to at 0 h of the day, by its state (`doppio::library::bound_to`), and the
    /// two-body orbit through that state relative to that body, ecliptic J2000 axes [m]: an ellipse once around
    /// (with its period [s]), or the part of an open orbit within 400 au.
    pub about: &'static str,
    pub conic: Vec<V3>,
    pub period: Option<f64>,
    /// Bound to a planet or the Moon: the spacecraft from that body on the [`FINE`] grid over 24 h, ecliptic J2000
    /// axes [m] (an orbit of hours is a polygon on the coarse grid). Empty about the Sun.
    pub near: Vec<V3>,
    /// The orbit is not one but the two-body continuation of a real state: (UTC unix time of that state, the
    /// source it is from).
    pub extrapolated: Option<(f64, String)>,
    /// What the store knows about how fresh the orbit is: the upstream revision it is from, when it was fetched,
    /// when upstream was last asked and how far the last refresh moved the spacecraft. `None` for an orbit
    /// without an upstream (a two-body continuation).
    pub fresh: Option<library::Freshness>,
}

/// The clock when a request was made. It does not make a request another one: the worker is not asked again
/// because time went by.
#[derive(Clone, Copy, Debug)]
pub struct At(pub f64);

impl PartialEq for At {
    fn eq(&self, _: &At) -> bool {
        true
    }
}

/// Where the other spacecraft of the library are on a UTC day, as far as the store has their orbits.
pub struct Fleet {
    pub day: i32,
    pub t0: f64,
    /// (Slug, heliocentric position on ecliptic J2000 axes [m] on the [`COARSE`] grid over 24 h).
    pub craft: Vec<(String, Vec<V3>)>,
}

/// The spacecraft from one station on the [`STATION_STEP`] grid over 48 h.
pub struct StationTrack {
    /// Index into `Explore::sites`.
    pub site: usize,
    pub az: Vec<f64>,
    pub el: Vec<f64>,
    /// (u, v) of the baseline geocentre -> station [m]; empty when the array is too large for uv coverage.
    pub u: Vec<f64>,
    pub v: Vec<f64>,
}

/// The numbers of the spacecraft at one instant.
#[derive(Clone, Copy, Debug)]
pub struct Live {
    pub range: f64,
    pub light_time: f64,
    pub range_rate: f64,
    /// One-way Doppler ratio minus one: times the downlink frequency it is the shift.
    pub doppler: f64,
    pub ra: f64,
    pub dec: f64,
    /// Sun-Earth-probe angle [rad].
    pub sun_angle: f64,
    /// Angular rate on the sky [rad/s].
    pub sky_rate: f64,
}

/// The next pass of a spacecraft over a station: unix times, elevation [rad].
#[derive(Clone, Copy, Debug, Default)]
pub struct Pass {
    pub up: bool,
    pub rise: Option<f64>,
    pub transit: Option<(f64, f64)>,
    pub set: Option<f64>,
    /// The rise after that set.
    pub again: Option<f64>,
}

impl Track {
    pub fn station(&self, site: usize) -> Option<&StationTrack> {
        self.stations.iter().find(|s| s.site == site)
    }
    /// The numbers at unix time `clock`, interpolated between the samples; `None` outside the day.
    pub fn live(&self, clock: f64) -> Option<Live> {
        let (c, sun) = (self.craft.as_ref().ok()?, self.bodies.first()?);
        let x = (clock - self.t0) / FINE;
        if c.range.len() < 2 || !(0.0..=(c.range.len() - 1) as f64).contains(&x) {
            return None;
        }
        let i = (x.floor() as usize).min(c.range.len() - 2);
        let dir = |k: usize| lonlat(c.ra[k], c.dec[k]);
        let (ra, dec, xc) = (sample_angle(&c.ra, x), sample(&c.dec, x), (clock - self.t0) / COARSE);
        let live = Live {
            range: sample(&c.range, x),
            light_time: sample(&c.light_time, x),
            range_rate: sample(&c.range_rate, x),
            doppler: sample(&c.doppler, x),
            ra,
            dec,
            sun_angle: angle(lonlat(sample_angle(&sun.ra, xc), sample(&sun.dec, xc)), lonlat(ra, dec)),
            sky_rate: angle(dir(i), dir(i + 1)) / FINE,
        };
        live.range.is_finite().then_some(live)
    }
    /// The sub-solar point as an Earth-fixed unit vector at unix time `clock`.
    pub fn sun(&self, clock: f64) -> Option<V3> {
        let x = (clock - self.t0) / COARSE;
        let p = lonlat(sample_angle(&self.sun_lon, x), sample(&self.sun_lat, x));
        p[0].is_finite().then_some(p)
    }
}

impl StationTrack {
    /// Azimuth and elevation at fractional sample `x`; NaN beyond the series.
    pub fn at(&self, x: f64) -> (f64, f64) {
        if self.el.is_empty() || !(0.0..=(self.el.len() - 1) as f64).contains(&x) {
            return (f64::NAN, f64::NAN);
        }
        (sample_angle(&self.az, x), sample(&self.el, x))
    }
    /// Rise, transit and set above elevation `limit` in the 24 h after unix time `clock`, on a grid starting at
    /// `t0`: crossings by linear interpolation, the transit from a parabola through the highest sample (none when
    /// the spacecraft is up and already past it).
    pub fn pass(&self, t0: f64, clock: f64, limit: f64) -> Pass {
        const N: usize = (86_400.0 / STATION_STEP) as usize;
        let x0 = (clock - t0) / STATION_STEP;
        let el = |k: usize| self.at(x0 + k as f64).1 - limit;
        let time = |x: f64| clock + x * STATION_STEP;
        let crossing = |from: usize, rising: bool| {
            (from..N)
                .map(|k| (k, el(k), el(k + 1)))
                .find(|&(_, a, b)| if rising { a <= 0.0 && b > 0.0 } else { a > 0.0 && b <= 0.0 })
                .map(|(k, a, b)| k as f64 + a / (a - b))
        };
        let up = el(0) > 0.0;
        let rise = if up { None } else { crossing(0, true) };
        if !up && rise.is_none() {
            return Pass::default();
        }
        let first = rise.map_or(0, |x| x.ceil() as usize);
        let set = crossing(first, false);
        let last = set.map_or(N, |x| x.floor() as usize);
        let top = (first..=last).filter(|&k| el(k).is_finite()).max_by(|&a, &b| el(a).total_cmp(&el(b)));
        let transit = top.filter(|&k| k > 0 || !up).map(|k| {
            let (a, b, c) = (el(k.saturating_sub(1)), el(k), el(k + 1));
            let bend = a - 2.0 * b + c;
            // the vertex of the parabola, where the three samples make one that opens downward
            let dx = if k > 0 && bend < 0.0 { ((a - c) / (2.0 * bend)).clamp(-0.5, 0.5) } else { 0.0 };
            (time(k as f64 + dx), if dx == 0.0 { b } else { b - 0.25 * (a - c) * dx } + limit)
        });
        let again = set.and_then(|x| crossing(x.ceil() as usize, true));
        Pass { up, rise: rise.map(time), transit, set: set.map(time), again: again.map(time) }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    Sun,
    Moon,
    Planet,
    Craft,
}

/// The sky of one station for a UTC day: where everything is, on the [`COARSE`] grid over 24 h.
pub struct Dome {
    pub day: i32,
    pub site: usize,
    pub t0: f64,
    pub objects: Vec<DomeObject>,
    /// Library spacecraft without an orbit in the store, and how many of those are still being fetched.
    pub missing: usize,
    pub fetching: usize,
}

pub struct DomeObject {
    /// Body name or spacecraft slug.
    pub label: String,
    pub kind: Kind,
    pub az: Vec<f64>,
    pub el: Vec<f64>,
}

/// What the interface asks the worker for; it is answered whole or overtaken by a newer one.
#[derive(Clone, PartialEq, Debug)]
pub struct Request {
    /// MJD of the UTC day of the clock.
    pub day: i32,
    /// Slug of the selected spacecraft.
    pub craft: String,
    /// The selected station and the stations of the array (indices into the built-in catalogue).
    pub site: usize,
    pub array: Vec<usize>,
    /// The array is small enough for uv coverage.
    pub uv: bool,
    /// A view with every spacecraft the library has an orbit for is on screen: the sky of the selected station,
    /// the solar system.
    pub fleet: bool,
    /// The Plan tab is on screen and this is what it asks for.
    pub plan: Option<doppio::plan::Request>,
    /// A proposal whose request the planner is to compute for comparison: (its id, the request).
    pub check: Option<(String, doppio::plan::Request)>,
    /// `r` / `R` was pressed: (how many times so far, every orbit of the store rather than the selected
    /// spacecraft's). Upstream is asked now whether the orbit was revised.
    pub refresh: Option<(u64, bool)>,
    /// The clock: where a refresh says how far it moved the orbit.
    pub at: At,
}

/// What the worker tells the interface.
pub enum Reply {
    /// The library as far as the store has it: the Horizons index merged in, planner metadata, calibrators; `notes`
    /// say what is missing.
    Library {
        spacecraft: Vec<Spacecraft>,
        infos: Vec<StationInfo>,
        calibrators: Vec<Calibrator>,
        notes: Vec<String>,
    },
    /// One line on what is being done right now.
    Status(String),
    /// There are no positions at all: (what the pipeline said, what to do about it).
    Problem {
        error: String,
        hint: String,
    },
    Track(Box<Track>),
    Dome(Dome),
    Fleet(Fleet),
    /// The observing plan for the request, or why there is none: (what the planner said, what to do about it).
    Plan(Result<Box<plan::Outcome>, (String, String)>),
    /// What the planner makes of the request of proposal `0`.
    Checked(String, Box<doppio::plan::Request>, Result<Box<doppio::plan::ObservingPlan>, (String, String)>),
    /// Upstream was asked about orbits: what came of it in a line for the status bar (empty: nothing to say),
    /// and what failed (the old orbit is then still in use).
    Refreshed {
        news: String,
        failed: Option<String>,
    },
    /// Request number `0` has been served.
    Done(u64),
}

impl Reply {
    /// What the worker could not do, in a line for the status bar.
    pub fn failure(&self) -> Option<String> {
        match self {
            Reply::Problem { error, .. } => Some(error.clone()),
            Reply::Track(t) => {
                let why = t.craft.as_ref().err().filter(|e| !e.0.is_empty());
                why.map(|e| format!("no orbit of {}: {}", t.slug, e.0))
            }
            Reply::Plan(Err((why, _))) => Some(format!("no plan: {why}")),
            Reply::Checked(id, _, Err((why, _))) => Some(format!("proposal {id}: {why}")),
            Reply::Refreshed { failed, .. } => failed.clone(),
            _ => None,
        }
    }
}

pub struct Explore {
    pub tab: Tab,
    /// The clock both tabs share: UTC unix time [s].
    pub clock: f64,
    /// Curated entries first, then the rest of the Horizons index once the store has delivered it.
    pub library: Vec<Spacecraft>,
    pub sites: Vec<Site>,
    /// The unix time the station positions are for.
    pub sites_at: f64,
    pub calibrators: Vec<Calibrator>,
    /// What the store does not have for the library, in words.
    pub notes: Vec<String>,
    /// The selected spacecraft and station (indices into `library` and `sites`), shared by the tabs.
    pub craft: usize,
    pub site: usize,
    /// A spacecraft asked for by name that the library does not have (yet: the Horizons index may still come).
    pub wanted: Option<String>,
    /// Per tab: the filter typed so far; `typing`: keys go into the filter of the current tab.
    pub filter: [String; TABS],
    pub typing: bool,
    /// Only stations of this network are listed.
    pub network: Option<String>,
    /// Per tab: the view shown, and the zoom level of each of its views.
    pub view: [usize; TABS],
    pub zoom: [[usize; VIEWS]; TABS],
    /// The Sites globe is centred on the selected station; else on `centre` (east longitude, latitude).
    pub follow: bool,
    pub centre: (f64, f64),
    pub track: Option<Track>,
    pub dome: Option<Dome>,
    pub fleet: Option<Fleet>,
    /// The solar-system view: what it is centred on, and whether its zoom follows the selected spacecraft (`f`;
    /// else it is `zoom[0][1]`, a step of [`solar_half`]).
    pub origin: Origin,
    pub fit: bool,
    /// The network the settings pin, until the planner catalogue is there to take it from.
    pub pin_network: Option<String>,
    /// The Plan tab: what it asks for and what came back.
    pub plan: plan::Planner,
    /// What the worker is doing, and why there are no positions: (error, hint).
    pub status: String,
    pub problem: Option<(String, String)>,
    /// The request the worker has (or is about to get), its number, the number of the last one served, and the
    /// request the event loop has yet to hand over.
    pub sent: Option<Request>,
    pub serial: u64,
    pub done: u64,
    pub request: Option<(u64, Request)>,
    /// The last press of `r` / `R`: (its number, every orbit of the store).
    pub asked: Option<(u64, bool)>,
}

impl Explore {
    /// The library and stations that are bundled, with the clock at unix time `clock`. Nothing is read from disk.
    pub fn new(clock: f64) -> Explore {
        let sites = sites(&[], clock);
        let mut e = Explore {
            tab: Tab::Spacecraft,
            clock,
            library: library::spacecraft().unwrap_or_default(),
            site: sites.iter().position(|s| s.name == "EFLSBERG").unwrap_or(0),
            sites,
            sites_at: clock,
            calibrators: vec![],
            notes: vec![],
            craft: 0,
            wanted: None,
            filter: Default::default(),
            typing: false,
            network: None,
            view: [0; TABS],
            // (the solar system without the fit: the inner planets)
            zoom: [[0, 41, 1, 0, 0, 0], [0; VIEWS], [0; VIEWS]],
            follow: true,
            centre: (0.0, 0.0),
            track: None,
            dome: None,
            fleet: None,
            origin: Origin::Sun,
            fit: true,
            pin_network: None,
            plan: plan::Planner::new(clock),
            status: String::new(),
            problem: None,
            sent: None,
            serial: 0,
            done: 0,
            request: None,
            asked: None,
        };
        e.refresh();
        e
    }
    /// Selects a spacecraft by slug, name, alias or NAIF id, and a station by name, code or alias.
    pub fn select_craft(&mut self, name: &str) -> bool {
        let found = library::find_spacecraft(&self.library, name).map(|sc| sc.slug.clone());
        let at = found.and_then(|slug| self.library.iter().position(|sc| sc.slug == slug));
        self.wanted = at.is_none().then(|| name.to_string());
        at.map(|i| self.craft = i).is_some()
    }
    pub fn select_site(&mut self, name: &str) -> bool {
        self.site_named(name).map(|i| self.site = i).is_some()
    }
    /// Index of the station of that name, code or alias.
    pub fn site_named(&self, name: &str) -> Option<usize> {
        let is = |s: &str| s.eq_ignore_ascii_case(name);
        self.sites.iter().position(|s| is(&s.name) || is(&s.code) || s.aliases.iter().any(|a| is(a)))
    }
    /// Number of views of the current tab (`v`).
    pub fn views(&self) -> usize {
        self.tab.views().len() - usize::from(self.tab == Tab::Plan && self.plan.inbox.is_none())
    }
    pub fn view(&self) -> usize {
        self.view[self.tab.index()].min(self.views() - 1)
    }
    /// What the worker is doing and what waits for it, a label each.
    pub fn jobs(&self) -> Vec<String> {
        if !self.busy() || self.status.is_empty() {
            return vec![];
        }
        let mut jobs = vec![self.status.clone()];
        let planned = |ask| matches!(&self.plan.outcome, Some(Ok(o)) if o.plan.request == ask);
        if self.tab == Tab::Plan
            && !self.status.starts_with("planning")
            && plan::request(self).is_some_and(|a| !planned(a))
        {
            jobs.push("planning".into());
        }
        let left = self.dome.as_ref().map_or(0, |d| d.fetching);
        if left > 0 && !self.status.contains("coarse orbit") {
            jobs.push(format!("{left} orbits to fetch"));
        }
        jobs
    }
    pub fn zoom(&self) -> usize {
        self.zoom[self.tab.index()][self.view()]
    }
    /// The track, if it is for the day of the clock; `craft`: and for the selected spacecraft.
    pub fn track(&self, craft: bool) -> Option<&Track> {
        let slug = self.library.get(self.craft).map(|sc| sc.slug.as_str());
        self.track.as_ref().filter(|t| t.day == day_of(self.clock) && (!craft || Some(t.slug.as_str()) == slug))
    }
    /// The worker has a request it has not answered.
    pub fn busy(&self) -> bool {
        self.done != self.serial
    }
    /// Indices of the spacecraft that pass the filter, in library order.
    pub fn listed_craft(&self) -> Vec<usize> {
        let words = self.filter[0].to_lowercase();
        let hit = |sc: &Spacecraft| {
            let hay =
                [&sc.name, &sc.slug, &sc.agency, &sc.aliases, &sc.designation, &sc.location].map(|s| s.to_lowercase());
            words.split_whitespace().all(|w| hay.iter().any(|h| h.contains(w)))
        };
        (0..self.library.len()).filter(|&i| hit(&self.library[i])).collect()
    }
    /// Indices of the stations of the selected network that pass the filter, in catalogue order.
    pub fn listed_sites(&self) -> Vec<usize> {
        self.sites_matching(&self.filter[1], self.network.as_ref())
    }
    /// Indices of the stations of `network` (all without one) in which every word of `filter` occurs.
    pub fn sites_matching(&self, filter: &str, network: Option<&String>) -> Vec<usize> {
        let words = filter.to_lowercase();
        let hit = |s: &Site| {
            let info = s.info.as_ref();
            let mut hay = vec![s.name.to_lowercase(), s.code.to_lowercase(), s.aliases.join(" ").to_lowercase()];
            hay.extend(info.map(|i| format!("{} {} {}", i.country, i.full_name, i.networks.join(" ")).to_lowercase()));
            let member = network.is_none_or(|n| info.is_some_and(|i| i.networks.contains(n)));
            member && words.split_whitespace().all(|w| hay.iter().any(|h| h.contains(w)))
        };
        (0..self.sites.len()).filter(|&i| hit(&self.sites[i])).collect()
    }
    /// The networks of the planner catalogue, sorted; empty without it.
    pub fn networks(&self) -> Vec<String> {
        let mut all: Vec<String> =
            self.sites.iter().filter_map(|s| s.info.as_ref()).flat_map(|i| i.networks.clone()).collect();
        all.sort();
        all.dedup();
        all
    }
    /// The array: the listed stations and the selected one.
    pub fn array(&self) -> Vec<usize> {
        let mut array = self.listed_sites();
        if !self.sites.is_empty() && !array.contains(&self.site) {
            array.push(self.site);
            array.sort_unstable();
        }
        array
    }
    /// Downlink frequency [Hz] for Doppler and uv coverage, with where it comes from: the spacecraft's own carrier,
    /// else the centre of the deep-space allocation of its first band, else of X band.
    pub fn downlink(&self) -> (f64, String) {
        let sc = self.library.get(self.craft);
        let band = sc.and_then(|sc| sc.bands.first()).map_or("X", String::as_str);
        let centre = library::band_centre(band).unwrap_or(8425e6);
        match sc.and_then(|sc| sc.downlink(band)) {
            Some(f) => (f, format!("{band} {:.3} MHz", f / 1e6)),
            None if sc.is_some_and(|sc| !sc.bands.is_empty()) => {
                (centre, format!("{band}-band centre {:.0} MHz", centre / 1e6))
            }
            None => (centre, format!("{:.0} MHz, band unknown", centre / 1e6)),
        }
    }
    /// Folds a reply of the worker into the state.
    pub fn apply(&mut self, reply: Reply) {
        match reply {
            Reply::Library { spacecraft, infos, calibrators, notes } => {
                let slug = self.library.get(self.craft).map(|sc| sc.slug.clone());
                let name = self.sites.get(self.site).map(|s| s.name.clone());
                if !spacecraft.is_empty() {
                    self.library = spacecraft;
                    self.craft = self.library.iter().position(|sc| Some(&sc.slug) == slug.as_ref()).unwrap_or(0);
                    if let Some(name) = self.wanted.take() {
                        self.select_craft(&name);
                    }
                }
                if !infos.is_empty() {
                    (self.sites, self.sites_at) = (sites(&infos, self.clock), self.clock);
                    self.site = self.sites.iter().position(|s| Some(&s.name) == name.as_ref()).unwrap_or(0);
                }
                (self.calibrators, self.notes) = (calibrators, notes);
                // the network the settings pin: the list of the Sites tab and the array of the Plan tab
                if let Some(name) = self.pin_network.take().filter(|_| !self.networks().is_empty()) {
                    match self.networks().into_iter().find(|n| n.eq_ignore_ascii_case(&name)) {
                        Some(n) => {
                            self.network = Some(n.clone());
                            plan::take(self, Some(n));
                        }
                        None => self.notes.push(format!("network {name} (settings) is not in the planner catalogue")),
                    }
                }
                plan::default_array(self);
            }
            Reply::Status(line) => self.status = line,
            Reply::Problem { error, hint } => self.problem = Some((error, hint)),
            Reply::Track(track) => (self.track, self.problem) = (Some(*track), None),
            Reply::Dome(dome) => self.dome = Some(dome),
            Reply::Fleet(fleet) => self.fleet = Some(fleet),
            Reply::Plan(outcome) => {
                (self.plan.outcome, self.plan.wrote, self.plan.decided) = (Some(outcome), None, None)
            }
            Reply::Checked(id, ask, outcome) => {
                if let Some(inbox) = &mut self.plan.inbox {
                    inbox.checked.insert(id, (*ask, outcome));
                }
            }
            Reply::Refreshed { .. } => {} // (the status bar has it: `App::apply`)
            Reply::Done(serial) => {
                self.done = serial;
                if !self.busy() {
                    self.status.clear();
                }
            }
        }
        self.refresh();
    }
    /// Advances the clock by `dt` simulated seconds.
    pub fn tick(&mut self, dt: f64) {
        self.clock += dt;
        self.refresh();
    }
    /// Keeps the selections inside the lists and asks the worker for what the state now needs.
    pub fn refresh(&mut self) {
        for (tab, list) in [(0, self.listed_craft()), (1, self.listed_sites())] {
            let sel = if tab == 0 { &mut self.craft } else { &mut self.site };
            if let Some(&first) = list.first().filter(|_| !list.contains(sel)) {
                *sel = first;
            }
        }
        if self.tab == Tab::Plan && !plan::rows(self).contains(&self.plan.row) {
            self.plan.row = 0;
        }
        let Some(sc) = self.library.get(self.craft) else { return };
        // a calibrator and a band are chosen for one spacecraft
        if self.plan.slug != sc.slug {
            (self.plan.slug, self.plan.calibrator, self.plan.band) = (sc.slug.clone(), None, None);
        }
        let array = self.array();
        let want = Request {
            day: day_of(self.clock),
            craft: sc.slug.clone(),
            site: self.site,
            uv: array.len() <= MAX_UV,
            array,
            fleet: (self.tab == Tab::Sites && self.view() == 2) || (self.tab == Tab::Spacecraft && self.view() == 1),
            plan: if self.tab == Tab::Plan { plan::request(self) } else { None },
            check: if self.tab == Tab::Plan { plan::to_check(self) } else { None },
            refresh: self.asked,
            at: At(self.clock),
        };
        if self.sent.as_ref() != Some(&want) {
            self.serial += 1;
            self.request = Some((self.serial, want.clone()));
            self.sent = Some(want);
        }
    }
    fn select(&mut self, step: isize) {
        let list = match self.tab {
            Tab::Spacecraft => self.listed_craft(),
            Tab::Sites => self.listed_sites(),
            Tab::Plan => plan::rows(self),
        };
        let sel = match self.tab {
            Tab::Spacecraft => &mut self.craft,
            Tab::Sites => &mut self.site,
            Tab::Plan => &mut self.plan.row,
        };
        let at = list.iter().position(|i| i == sel).unwrap_or(0) as isize;
        if let Some(&i) = list.get((at + step).clamp(0, list.len().saturating_sub(1) as isize) as usize) {
            *sel = i;
        }
    }
    /// A key while the filter is being typed.
    pub fn type_key(&mut self, code: KeyCode) {
        let filter = &mut self.filter[self.tab.index()];
        match code {
            KeyCode::Char(c) => filter.push(c),
            KeyCode::Backspace => drop(filter.pop()),
            KeyCode::Esc => (*filter, self.typing) = (String::new(), false),
            KeyCode::Enter => self.typing = false,
            KeyCode::Up => self.select(-1),
            KeyCode::Down => self.select(1),
            _ => {}
        }
    }
}

/// Folds one key into the state of explore mode (the keys that work on every screen of crema keep their meaning).
pub fn key(app: &mut App, code: KeyCode, mods: KeyModifiers) {
    if app.explore.as_ref().is_some_and(|e| e.tab == Tab::Plan) && plan::key(app, code) {
        return;
    }
    let Some(e) = app.explore.as_mut() else { return };
    let (t, v) = (e.tab.index(), e.view());
    let solar = e.tab == Tab::Spacecraft && v == 1;
    let big = mods.contains(KeyModifiers::SHIFT);
    let turn = |e: &mut Explore, lon: f64, lat: f64| {
        let from = if e.follow { e.sites.get(e.site).map_or((0.0, 0.0), |s| (s.lon, s.lat)) } else { e.centre };
        e.centre = (from.0 + lon.to_radians(), (from.1 + lat.to_radians()).clamp(-1.57, 1.57));
        e.follow = false;
    };
    match code {
        KeyCode::Esc => app.focus = false,
        KeyCode::Char(c @ '1'..='9') => e.tab = *Tab::ALL.get(c as usize - '1' as usize).unwrap_or(&e.tab),
        KeyCode::Tab => e.tab = Tab::ALL[(t + 1) % TABS],
        KeyCode::BackTab => e.tab = Tab::ALL[(t + TABS - 1) % TABS],
        KeyCode::Char(' ') => app.playing = !app.playing,
        KeyCode::Char('[') => app.shift_speed(false),
        KeyCode::Char(']') => app.shift_speed(true),
        KeyCode::Left => e.clock -= if big { 86_400.0 } else { 600.0 },
        KeyCode::Right => e.clock += if big { 86_400.0 } else { 600.0 },
        // now, and on with it in real time
        KeyCode::Char('0') | KeyCode::Home => (e.clock, app.speed, app.playing) = (now(), REAL_TIME, true),
        KeyCode::Up | KeyCode::Char('k') => e.select(-1),
        KeyCode::Down | KeyCode::Char('j') => e.select(1),
        KeyCode::PageUp => e.select(-10),
        KeyCode::PageDown => e.select(10),
        KeyCode::Char('/') => e.typing = true,
        KeyCode::Char('v') => e.view[t] = (v + 1) % e.views(),
        KeyCode::Char('V') => e.view[t] = (v + e.views() - 1) % e.views(),
        // the solar system: a ladder from what is on screen, in with z and out with Z; the fit lets go
        KeyCode::Char(c @ ('z' | '+' | '=' | 'Z' | '-')) if solar => {
            let at = spacecraft::solar_zoom(e);
            e.zoom[t][v] = if matches!(c, 'Z' | '-') { (at + 1).min(SOLAR_ZOOMS - 1) } else { at.saturating_sub(1) };
            e.fit = false;
        }
        KeyCode::Char('f') if solar => e.fit = true,
        KeyCode::Char('c') if solar => e.origin = spacecraft::next_origin(e),
        KeyCode::Char('z' | '+' | '=') => e.zoom[t][v] = (e.zoom[t][v] + 1) % e.tab.zooms(v),
        KeyCode::Char('Z' | '-') => e.zoom[t][v] = (e.zoom[t][v] + e.tab.zooms(v) - 1) % e.tab.zooms(v),
        KeyCode::Char(c @ ('n' | 'N')) => {
            // none, then every network in turn
            let nets = e.networks();
            let at = e.network.as_ref().and_then(|n| nets.iter().position(|x| x == n)).map_or(0, |i| i + 1);
            let next = (at + if c == 'n' { 1 } else { nets.len() }) % (nets.len() + 1);
            e.network = next.checked_sub(1).map(|i| nets[i].clone());
        }
        KeyCode::Char('a') => turn(e, -15.0, 0.0),
        KeyCode::Char('d') => turn(e, 15.0, 0.0),
        KeyCode::Char('w') => turn(e, 0.0, 15.0),
        KeyCode::Char('s') => turn(e, 0.0, -15.0),
        KeyCode::Char('c') => e.follow = true,
        // upstream is asked now whether the orbit was revised: of the selected spacecraft, or (R) every one
        KeyCode::Char(c @ ('r' | 'R')) => e.asked = Some((e.asked.map_or(1, |a| a.0 + 1), c == 'R')),
        KeyCode::Enter => app.focus = !app.focus,
        KeyCode::Char('?') => app.help = true,
        _ => {}
    }
}

/// Tab whose header label covers column `col` of a terminal `width` cells wide.
pub fn tab_at(e: &Explore, width: u16, col: u16) -> Option<Tab> {
    let tabs = ui::lay_tabs(
        &titles(),
        8 + badges(e, width).iter().map(|b| b.0.chars().count() as u16 + 1).sum::<u16>(),
        width,
    );
    tabs.iter().position(|(x, l)| (*x..*x + l.chars().count() as u16).contains(&col)).map(|i| Tab::ALL[i])
}

fn titles() -> Vec<(&'static str, &'static str)> {
    Tab::ALL.iter().map(|t| (t.title(), t.title())).collect()
}

/// What every frame must say about its numbers: positions that stand on assumed Earth orientation or leap seconds.
fn badges(e: &Explore, width: u16) -> Vec<(String, Color)> {
    let graded = |notes: &[String]| notes.iter().any(|n| n.starts_with("PLANNING GRADE"));
    let planning = match (e.tab, &e.plan.outcome) {
        (Tab::Plan, Some(Ok(o))) => graded(&o.plan.notes),
        _ => e.track(false).is_some_and(|t| graded(&t.notes)),
    };
    let text = if width < 100 { " PLAN " } else { " PLANNING GRADE " };
    let mut badges: Vec<(String, Color)> = planning.then(|| (text.to_string(), theme::HOT)).into_iter().collect();
    // an orbit that is a two-body continuation of the last real state: on every frame that shows it
    let guessed = match (e.tab, &e.plan.outcome) {
        (Tab::Plan, Some(Ok(o))) => o.plan.notes.iter().any(|n| n.starts_with("EXTRAPOLATED")),
        _ => e.track(true).and_then(|t| t.craft.as_ref().ok()).is_some_and(|c| c.extrapolated.is_some()),
    };
    if guessed {
        badges.insert(0, (if width < 100 { " EXTRAP " } else { " EXTRAPOLATED " }.to_string(), theme::HOT));
    }
    badges
}

/// The frame of explore mode: header, the current tab, footer, help.
pub fn render(app: &App, e: &Explore, buf: &mut Buffer, area: Rect) {
    let tag = match (&e.plan.wrote, e.tab) {
        // what became of the VEX file, on every view of the Plan tab
        (Some(Ok(path)), Tab::Plan) => format!("wrote {} ", path.display()),
        (Some(Err(why)), Tab::Plan) => format!("{} ", fit(why, 60)),
        _ => format!("explore · {} spacecraft · {} stations ", e.library.len(), e.sites.len()),
    };
    ui::header_bar(buf, Rect { height: 1, ..area }, &badges(e, area.width), &titles(), e.tab.index(), &tag);
    let own = e.tab.keys().iter().filter(|k| !k.1.is_empty()).take(3);
    let mut hints: Vec<(usize, &str, &str)> = own.enumerate().map(|(rank, k)| (rank + 1, k.0, k.1)).collect();
    hints.extend([(4, "space", "play"), (5, "←→", "time"), (6, "0", "now"), (0, "?", "help"), (0, "q", "quit")]);
    let at = e.clock.rem_euclid(86_400.0) / 86_400.0;
    let footer = Rect { y: area.bottom() - 1, height: 1, ..area };
    let doing = ui::activity(app, area.width);
    ui::footer_bar(buf, footer, app.playing, SPEEDS[app.speed], &utc_string(e.clock), hints, at, doing);
    let content = ui::content(area);
    if content.width >= 20 && content.height >= 6 {
        view(app, e, buf, content);
    }
    if app.help {
        const EVERYWHERE: [(&str, &str); 12] = [
            ("1 2 3 Tab", "switch tab (Shift-Tab: back)"),
            ("r  R", "ask upstream now whether the orbit was revised and fetch it again (R: every orbit)"),
            ("↑  ↓", "select a spacecraft, station or row (PgUp PgDn: by ten)"),
            ("space", "run / hold the clock"),
            ("[  ]", "slower / faster: ×14400 down through ×0 to ×−14400"),
            ("0", "now, in real time (also Home)"),
            ("←  →", "ten minutes back / on (Shift: a day)"),
            ("enter", "maximise the main view, esc to restore"),
            ("mouse", "wheel moves the clock, click a tab"),
            ("--at", "command line: the clock, --at 2013-12-29T07:00:00"),
            ("?", "this help; any key closes it"),
            ("q", "quit"),
        ];
        let own: Vec<(&str, &str)> = e.tab.keys().iter().map(|k| (k.0, k.2)).collect();
        ui::help_panel(buf, area, &format!("this tab · {}", e.tab.title()), e.tab.about(), &own, &EVERYWHERE);
    }
}

/// The current tab.
fn view(app: &App, e: &Explore, buf: &mut Buffer, area: Rect) {
    match e.tab {
        Tab::Spacecraft => spacecraft::view(app, e, buf, area),
        Tab::Sites => sites::view(app, e, buf, area),
        Tab::Plan => plan::view(app, e, buf, area),
    }
}

/// The three columns of a tab: list, main view and detail panel. In focus mode the main view has everything; a
/// terminal too narrow for three columns (or `detail` = 0) has no detail panel.
fn columns(app: &App, area: Rect, detail: u16) -> (Rect, Rect, Rect) {
    let none = Rect { width: 0, ..area };
    if app.focus {
        return (none, area, none);
    }
    let list = if area.width >= 150 {
        34
    } else if area.width >= 110 {
        28
    } else {
        24
    };
    let detail = if area.width >= 110 { detail } else { 0 };
    let [list, main, detail] =
        Layout::horizontal([Constraint::Length(list), Constraint::Fill(1), Constraint::Length(detail)]).areas(area);
    (list, main, detail)
}

/// One row of a list panel.
struct Row {
    index: usize,
    mark: (&'static str, Color),
    text: String,
    right: String,
    /// A rule above this row, with a caption.
    rule: Option<&'static str>,
}

/// A scrolling list with the row of index `selected` highlighted, under a title that shows the filter.
fn list_panel(buf: &mut Buffer, area: Rect, e: &Explore, what: &str, total: usize, rows: &[Row], selected: usize) {
    if area.width < 8 {
        return;
    }
    let filter = &e.filter[e.tab.index()];
    let title = match (e.typing, filter.is_empty()) {
        (true, _) => format!(" /{filter}▏ {} of {total} ", rows.len()),
        (false, false) => format!(" /{filter} · {} of {total} ", rows.len()),
        (false, true) => format!(" {what} "),
    };
    let inner = panel(buf, area, title);
    let width = inner.width as usize;
    // every rule takes a line of its own
    let line_of = |k: usize| k + rows[..=k].iter().filter(|r| r.rule.is_some()).count();
    let at = rows.iter().position(|r| r.index == selected).unwrap_or(0);
    let lines = rows.len() + rows.iter().filter(|r| r.rule.is_some()).count();
    let height = inner.height as usize;
    let top = (rows.get(at).map_or(0, |_| line_of(at)).saturating_sub(height / 2)).min(lines.saturating_sub(height));
    for (k, row) in rows.iter().enumerate() {
        let y = line_of(k) as i32 - top as i32;
        if let Some(caption) = row.rule {
            let rule = format!("── {caption} {}", "─".repeat(width));
            put(buf, inner, 0, y - 1, &fit(&rule, width).replace('…', "─"), theme::fg(theme::BORDER));
        }
        let on = row.index == selected;
        let style =
            if on { Style::new().fg(theme::FOAM).bg(theme::ROAST).add_modifier(Modifier::BOLD) } else { theme::text() };
        if on {
            put(buf, inner, 0, y, &" ".repeat(width), style);
        }
        let room = width.saturating_sub(3 + row.right.chars().count() + usize::from(!row.right.is_empty()));
        put(buf, inner, 0, y, row.mark.0, if on { style.fg(row.mark.1) } else { theme::fg(row.mark.1) });
        put(buf, inner, 2, y, &fit(&row.text, room), style);
        let right = if on { style } else { theme::muted() };
        put(buf, inner, width as i32 - row.right.chars().count() as i32 - 1, y, &row.right, right);
    }
    if rows.is_empty() {
        put(buf, inner, 1, 1, "nothing matches", theme::muted());
    }
}

/// `text` broken into lines of at most `width` cells at its spaces (a longer word is cut).
fn wrap(text: &str, width: usize) -> Vec<String> {
    let mut lines = vec![String::new()];
    for word in text.split_whitespace() {
        let mut word: Vec<char> = word.chars().collect();
        loop {
            let last = lines.last_mut().expect("at least one line");
            let used = last.chars().count();
            if used + usize::from(used > 0) + word.len() <= width.max(1) {
                if used > 0 {
                    last.push(' ');
                }
                last.extend(word.iter());
                break;
            } else if used > 0 {
                lines.push(String::new());
            } else {
                last.extend(word.drain(..width.max(1)));
            }
        }
    }
    lines
}

/// A caption and its value for a card `width` cells wide; a long value continues under itself.
fn kv(k: &str, v: &str, width: u16) -> Vec<Line<'static>> {
    let lines = wrap(v, usize::from(width).saturating_sub(14));
    let line = |(i, text): (usize, String)| {
        let caption = if i == 0 { k } else { "" };
        Line::from(vec![Span::styled(format!(" {caption:<12} "), theme::label()), Span::styled(text, theme::text())])
    };
    lines.into_iter().enumerate().map(line).collect()
}

/// A paragraph of a card.
fn prose(text: &str, width: u16, style: Style) -> Vec<Line<'static>> {
    wrap(text, usize::from(width).saturating_sub(2)).into_iter().map(|l| Line::styled(format!(" {l}"), style)).collect()
}

/// Marker of a library entry by its status.
fn status_mark(status: Status) -> (&'static str, Color) {
    match status {
        Status::Active => ("●", theme::GOOD),
        Status::Ended => ("○", theme::MUTED),
        Status::NoContact => ("◌", theme::CARAMEL),
        Status::Unknown => ("·", theme::MUTED),
    }
}

/// A sky dome on `c`: zenith in the centre, horizon on the rim, north up and east right as on a compass, with
/// elevation rings at 30 and 60 degrees, the elevation `limit` of the antenna and its horizon mask. Returns the
/// frame; [`dome_xy`] gives the world coordinates of a direction.
fn dome(c: &mut Braille, site: &Site) -> Frame2 {
    let fr = Frame2::fit(c, 0.0, 0.0, 1.12);
    let (ox, oy) = fr.to(0.0, 0.0);
    c.circle(ox, oy, fr.scale, theme::BORDER, 1, 1);
    for el in [30.0, 60.0] {
        c.circle(ox, oy, (1.0 - el / 90.0) * fr.scale, theme::BORDER, 0, 4);
    }
    if site.limit() > 0.0 {
        c.circle(ox, oy, (1.0 - site.limit() / std::f64::consts::FRAC_PI_2) * fr.scale, theme::ROAST, 1, 2);
    }
    let mask = site.info.as_ref().map_or(&[][..], |i| &i.horizon);
    for w in mask.windows(2) {
        let (a, b) = (dome_xy(w[0].0, w[0].1), dome_xy(w[1].0, w[1].1));
        let (p, q) = (fr.to(a.0, a.1), fr.to(b.0, b.1));
        c.line(p.0, p.1, q.0, q.1, theme::ROAST, 1, 1);
    }
    fr
}

/// The compass letters of a dome drawn with frame `fr` in `area`.
fn dome_compass(buf: &mut Buffer, area: Rect, fr: &Frame2) {
    let (cx, cy) = fr.cell(0.0, 0.0);
    let (rx, ry) = ((fr.scale / 2.0) as i32, (fr.scale / 4.0) as i32);
    put(buf, area, cx, cy - ry - 1, "N", theme::muted());
    put(buf, area, cx, cy + ry + 1, "S", theme::muted());
    put(buf, area, cx + rx + 1, cy, "E", theme::muted());
    put(buf, area, cx - rx - 1, cy, "W", theme::muted());
}

/// World coordinates on a dome of a direction: zenith distance in units of 90 degrees.
fn dome_xy(az: f64, el: f64) -> (f64, f64) {
    let z = 1.0 - el / std::f64::consts::FRAC_PI_2;
    (z * az.sin(), z * az.cos())
}

/// `07:09` of a unix time, with `+1d` when it is on a later UTC day than `clock`.
fn clock_time(unix: f64, clock: f64) -> String {
    let days = day_of(unix) - day_of(clock);
    format!("{}{}", crate::math::hhmm(unix), if days > 0 { format!(" +{days}d") } else { String::new() })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A pass over a station whose elevation is a sine of the hour: rise, transit and set land where they must.
    #[test]
    fn rise_transit_set() {
        // el = 40 deg * sin(2 pi (t - 3 h) / 24 h): up from 03:00 to 15:00, highest at 09:00
        let el: Vec<f64> = (0..289)
            .map(|k| 40_f64.to_radians() * (std::f64::consts::TAU * (k as f64 * 600.0 - 10_800.0) / 86_400.0).sin())
            .collect();
        let st = StationTrack { site: 0, az: vec![0.0; 289], el, u: vec![], v: vec![] };
        let pass = st.pass(0.0, 3600.0, 0.0);
        let (rise, (top, peak), set) = (pass.rise.unwrap(), pass.transit.unwrap(), pass.set.unwrap());
        assert!(!pass.up && (rise - 10_800.0).abs() < 5.0 && (set - 54_000.0).abs() < 5.0, "{rise} {set}");
        assert!((top - 32_400.0).abs() < 60.0 && (peak.to_degrees() - 40.0).abs() < 0.01, "{top} {peak}");
        // already up: no rise, the set of this pass and the next rise; a limit above the peak: no pass at all
        let pass = st.pass(0.0, 18_000.0, 10_f64.to_radians());
        assert!(pass.up && pass.rise.is_none() && pass.transit.is_some() && pass.set.is_some_and(|t| t < 54_000.0));
        let pass = st.pass(0.0, 36_000.0, 0.0);
        assert!(pass.transit.is_none() && pass.again.is_some_and(|t| (t - 97_200.0).abs() < 5.0), "{pass:?}");
        assert_eq!(wrap("one two three", 7), ["one two", "three"]);
        assert!(st.pass(0.0, 0.0, 41_f64.to_radians()).transit.is_none());
        assert_eq!((day_of(1_388_300_400.0), epoch(1_388_300_400.0).sec()), (56_655, 25_200.0));
    }

    /// The zoom of the solar-system view: many even steps from a low lunar orbit to past the Voyagers, and the
    /// step that fits a distance is the closest one that holds it.
    #[test]
    fn the_zoom_ladder_reaches_from_the_moon_to_the_voyagers() {
        const AU: f64 = 1.495_978_707e11;
        assert_eq!(solar_half(0), 2e6);
        assert!(solar_half(SOLAR_ZOOMS - 1) > 200.0 * AU && solar_half(SOLAR_ZOOMS + 7) == solar_half(SOLAR_ZOOMS - 1));
        for k in 1..SOLAR_ZOOMS {
            let ratio = solar_half(k) / solar_half(k - 1);
            assert!(
                (ratio - 10_f64.powf(0.125)).abs() < 1e-9,
                "step {k}: every step is the same factor, a third wider"
            );
        }
        // the Moon's distance, the inner planets, Jupiter, Voyager 1: each fits, and the step before does not
        for reach in [3.844e8, 1.7 * AU, 5.5 * AU, 173.0 * AU] {
            let k = solar_step(reach);
            assert!(solar_half(k) >= reach && solar_half(k - 1) < reach, "{reach}");
        }
        assert_eq!((solar_step(0.0), solar_step(1e30)), (0, SOLAR_ZOOMS - 1));
        assert_eq!(Tab::Spacecraft.zooms(1), SOLAR_ZOOMS);
    }

    /// Bundled data only: the curated library, the built-in stations, filters, selections and the request.
    #[test]
    fn state_from_bundled_data() {
        let mut e = Explore::new(1_388_300_400.0);
        assert!(e.library.len() > 25 && e.sites.len() > 200 && e.library[e.craft].slug == "mex");
        assert_eq!(e.sites[e.site].name, "EFLSBERG");
        let (serial, first) = e.request.take().expect("a request for the worker");
        assert_eq!((serial, first.day, first.craft.as_str(), first.fleet), (1, 56_655, "mex", false));
        assert!(first.array.len() == e.sites.len() && !first.uv);
        e.tab = Tab::Sites;
        "vlba".chars().for_each(|c| e.type_key(KeyCode::Char(c)));
        e.refresh();
        let listed = e.listed_sites();
        // the ten VLBA antennas and two more that carry the name as an alias
        assert!((10..=MAX_UV).contains(&listed.len()) && listed.contains(&e.site), "{} listed", listed.len());
        let (_, narrowed) = e.request.take().expect("the array changed");
        assert!(narrowed.uv && narrowed.array == listed);
        e.refresh();
        assert!(e.request.is_none() && e.busy(), "nothing new to ask");
        e.apply(Reply::Done(2));
        assert!(!e.busy() && e.select_craft("-28") && e.library[e.craft].slug == "juice" && !e.select_site("nowhere"));
    }
}
