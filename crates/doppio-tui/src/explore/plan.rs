//! The Plan tab: an observation before any VEX file exists. The left column is the request (spacecraft, band,
//! range, limits) and the array (stations taken in and out by hand, or one network). `doppio::plan` makes the plan
//! in the worker thread on every change, and the views draw what came back: when each station sees the target and
//! which windows the array has, the calibrators along the track, the schedule scan by scan, and the uv coverage
//! with the beam it synthesises. `e` writes the VEX file, `o` opens it on the experiment screens (`App::open`).
//! Nothing here computes a position: every number is one of [`ObservingPlan`].
//!
//! With `crema --proposals FILE` the tab also holds the candidates of an agent (`doppio::proposals`): the
//! [`Inbox`]. Its view shows each proposal with the numbers its proposer claims beside what the planner computes
//! for the same request; `enter` takes one into the request, where it stands exactly as proposed until a row is
//! changed, and writing the VEX file writes the decision file beside the proposals.

use std::collections::BTreeMap;
use std::path::PathBuf;
use std::time::SystemTime;

use crossterm::event::KeyCode;
use doppio::doppio_core::{Epoch, Utc};
use doppio::library::{self, Band};
use doppio::plan::{Kind, ObservingPlan, PlannedScan, Request as Ask, Snr};
use doppio::proposals::{Decision, Proposal, Proposals, RequestSpec, VERSION};
use ratatui::buffer::Buffer;
use ratatui::layout::{Constraint, Layout, Rect};
use ratatui::style::Style;
use ratatui::text::{Line, Span};
use ratatui::widgets::{Paragraph, Widget};

use super::spacecraft::{message, tangent};
use super::{BANDS, Explore, Row, columns, epoch, kv, list_panel, prose};
use crate::app::App;
use crate::draw::{Braille, Frame2, Marks, fit, heatmap, panel, put, time_axis};
use crate::math::{AU, C, MAS, hhmm, utc_string};
use crate::real::{Options, unix};
use crate::scene::TimeGrid;
use crate::screens::uv::Beam;
use crate::theme;

/// The rows of the request, above the stations of the list.
const PARAMS: [&str; 12] = [
    "spacecraft",
    "band",
    "from",
    "range",
    "observe",
    "elevation ≥",
    "Sun ≥",
    "calibrator ≤",
    "unresolved ≥",
    "stations ≥",
    "calibrator",
    "mode",
];
/// Unresolved flux densities [Jy] a calibrator can be asked to have.
const FLUXES: [f64; 7] = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0];
/// The view of the tab that shows the proposals.
pub const PROPOSALS: usize = 5;

/// The request the planner was given for a proposal, and the plan that came back or (what the planner said, what
/// to do about it).
pub type Checked = (Ask, Result<Box<ObservingPlan>, (String, String)>);

/// The proposals of an agent and what became of them.
pub struct Inbox {
    pub path: PathBuf,
    /// The file as last read (it is read again when it changes on disk), and why the latest version of it could
    /// not be read.
    pub file: Option<Proposals>,
    pub error: Option<String>,
    stamp: Option<SystemTime>,
    /// Index of the proposal on screen.
    pub at: usize,
    /// Proposal id -> what the planner made of it.
    pub checked: BTreeMap<String, Checked>,
    /// The proposal the request was taken from.
    pub taken: Option<Taken>,
}

/// A proposal taken into the request.
pub struct Taken {
    pub id: String,
    /// Its request as its proposer wrote it, and what the rows of the form made of it: what differs from that
    /// now is the scientist's change.
    pub exact: Ask,
    pub form: Option<Ask>,
}

impl Inbox {
    /// The inbox on the proposals file at `path`, read once.
    pub fn open(path: impl Into<PathBuf>) -> Inbox {
        let (file, error, stamp, checked) = (None, None, None, BTreeMap::new());
        let mut inbox = Inbox { path: path.into(), file, error, stamp, at: 0, checked, taken: None };
        inbox.poll();
        inbox
    }
    /// Reads the file again if it has changed on disk; `true` when it was read. The proposal on screen stays the
    /// one it was (by its id); a version that cannot be read leaves the last good one in place.
    pub fn poll(&mut self) -> bool {
        let stamp = match std::fs::metadata(&self.path).and_then(|m| m.modified()) {
            Ok(stamp) if Some(stamp) == self.stamp => return false,
            Ok(stamp) => stamp,
            Err(e) => {
                let news = self.stamp.take().is_some() || self.error.is_none();
                self.error = Some(format!("cannot read {}: {e}", self.path.display()));
                return news;
            }
        };
        self.stamp = Some(stamp);
        match Proposals::load(&self.path) {
            Ok(file) => {
                let on = self.proposal().map(|p| p.id.clone());
                self.at = file.proposals.iter().position(|p| Some(&p.id) == on.as_ref()).unwrap_or(0);
                (self.file, self.error) = (Some(file), None);
            }
            Err(e) => self.error = Some(e.to_string()),
        }
        true
    }
    /// The proposal on screen.
    pub fn proposal(&self) -> Option<&Proposal> {
        self.file.as_ref()?.proposals.get(self.at)
    }
}

/// What the Plan tab asks for, and what came back.
pub struct Planner {
    /// Start of the range (UTC unix time, a whole hour) and its length [h].
    pub from: f64,
    pub hours: u32,
    /// Length of the observation to place in the range [h]; 0: every window as long as it is.
    pub duration: u32,
    /// Index into [`BANDS`]; `None`: the first band of the spacecraft.
    pub band: Option<usize>,
    /// Lowest elevation, smallest angle from the Sun and largest calibrator separation [deg].
    pub elevation: u32,
    pub sun: u32,
    pub separation: u32,
    /// Index into [`FLUXES`].
    pub flux: usize,
    pub min_stations: usize,
    /// The phase calibrator to schedule; `None`: the best one.
    pub calibrator: Option<String>,
    pub doppler_only: bool,
    /// The array: indices into `Explore::sites`, sorted; and the network it was taken from, if untouched since.
    pub picked: Vec<usize>,
    pub preset: Option<String>,
    /// The selected row of the list: a number of [`PARAMS`], or their count plus the index of a station.
    pub row: usize,
    /// Slug of the spacecraft the calibrator and the band were chosen for.
    pub slug: String,
    /// What the worker made of the last request it answered: the plan, or (what the planner said, what to do).
    pub outcome: Option<Result<Box<Outcome>, (String, String)>>,
    /// The VEX file written from `outcome`, or why there is none.
    pub wrote: Option<Result<PathBuf, String>>,
    /// Where the VEX file goes: the working directory.
    pub dir: PathBuf,
    /// The proposals of an agent (`crema --proposals FILE`), and the decision file written with the VEX file.
    pub inbox: Option<Inbox>,
    pub decided: Option<Result<PathBuf, String>>,
}

impl Planner {
    /// The defaults of `doppio plan`, for the 24 hours from the hour of `clock`.
    pub fn new(clock: f64) -> Planner {
        Planner {
            from: (clock / 3600.0).floor() * 3600.0,
            hours: 24,
            duration: 0,
            band: None,
            elevation: 10,
            sun: 10,
            separation: 5,
            flux: 2,
            min_stations: 2,
            calibrator: None,
            doppler_only: false,
            picked: vec![],
            preset: None,
            row: 0,
            slug: String::new(),
            outcome: None,
            wrote: None,
            dir: PathBuf::new(),
            inbox: None,
            decided: None,
        }
    }
    /// Reads the proposals file again if it has changed on disk; `true` when it was read.
    pub fn poll(&mut self) -> bool {
        self.inbox.as_mut().is_some_and(Inbox::poll)
    }
}

/// A plan and the beam of its uv coverage.
pub struct Outcome {
    pub plan: ObservingPlan,
    /// The dirty beam of the target scans, on an image of half-width `fov` [mas].
    pub beam: Beam,
    pub fov: f64,
}

impl Outcome {
    pub fn new(plan: ObservingPlan) -> Outcome {
        let lambda = C / plan.setup.carrier;
        let (beam, fov) = {
            let uv = plan.baselines_uv();
            let longest = uv.iter().map(|p| p.3.hypot(p.4)).fold(0.0, f64::max) / lambda;
            // the image is eight resolution elements across
            let fov = if longest > 0.0 { 4.0 * MAS / longest } else { 1.0 };
            // ponytail: every k-th uv point, some 6000 at most, goes into the beam: the main lobe is the same with
            // all of them and a large array stays quick. Sum them all if the sidelobes are ever read off it.
            let stride = uv.len().div_ceil(6000).max(1);
            (Beam::of(uv.iter().step_by(stride).map(|p| (p.3 / lambda, p.4 / lambda)), fov), fov)
        };
        Outcome { plan, beam, fov }
    }
}

/// The band of the request: the chosen one, else the first band of the spacecraft the planner knows, else X.
fn band(e: &Explore) -> &'static str {
    let bands = e.library.get(e.craft).map_or(&[][..], |sc| &sc.bands);
    let own = bands.iter().find_map(|x| BANDS.iter().find(|b| *b == x));
    e.plan.band.map_or(own.copied().unwrap_or("X"), |b| BANDS[b])
}

/// What the tab asks the planner for; `None` without a spacecraft or with no station in the array. A proposal
/// that was taken stands as its proposer wrote it (limits between the steps of the rows, a cycle time, a network)
/// and only what has been changed in the form since replaces it, field by field.
pub fn request(e: &Explore) -> Option<Ask> {
    fn pick<T: PartialEq + Clone>(to: &mut T, now: &T, then: &T) {
        if now != then {
            *to = now.clone();
        }
    }
    let now = form(e);
    let Some(taken) = e.plan.inbox.as_ref().and_then(|inbox| inbox.taken.as_ref()) else { return now };
    let (now, then) = match (now, &taken.form) {
        (now, then) if now == *then => return Some(taken.exact.clone()),
        (Some(now), Some(then)) => (now, then),
        (now, _) => return now,
    };
    let mut ask = taken.exact.clone();
    pick(&mut ask.spacecraft, &now.spacecraft, &then.spacecraft);
    pick(&mut ask.band, &now.band, &then.band);
    pick(&mut ask.from, &now.from, &then.from);
    pick(&mut ask.to, &now.to, &then.to);
    pick(&mut ask.min_elevation, &now.min_elevation, &then.min_elevation);
    pick(&mut ask.min_sun_separation, &now.min_sun_separation, &then.min_sun_separation);
    pick(&mut ask.max_calibrator_separation, &now.max_calibrator_separation, &then.max_calibrator_separation);
    pick(&mut ask.min_unresolved_flux, &now.min_unresolved_flux, &then.min_unresolved_flux);
    pick(&mut ask.min_stations, &now.min_stations, &then.min_stations);
    pick(&mut ask.duration, &now.duration, &then.duration);
    pick(&mut ask.calibrator, &now.calibrator, &then.calibrator);
    pick(&mut ask.doppler_only, &now.doppler_only, &then.doppler_only);
    if now.stations != then.stations {
        (ask.stations, ask.network) = (now.stations, None);
    }
    Some(ask)
}

/// The next proposal the planner is to compute for comparison, the one on screen first.
pub fn to_check(e: &Explore) -> Option<(String, Ask)> {
    let inbox = e.plan.inbox.as_ref()?;
    let list = &inbox.file.as_ref()?.proposals;
    let from_here = (0..list.len()).map(|k| &list[(inbox.at + k) % list.len()]);
    let mut asks = from_here.filter_map(|p| Some((p.id.clone(), p.request.to_request().ok()?)));
    asks.find(|(id, ask)| inbox.checked.get(id).is_none_or(|done| done.0 != *ask))
}

/// Takes the proposal on screen into the request: the rows show it as nearly as they can, and [`request`]
/// keeps it exact until one of them is changed.
fn adopt(e: &mut Explore) {
    let Some(proposal) = e.plan.inbox.as_ref().and_then(Inbox::proposal) else { return };
    let (id, exact) = match proposal.request.to_request() {
        Ok(exact) => (proposal.id.clone(), exact),
        Err(why) => return e.plan.wrote = Some(Err(format!("proposal {}: {why}", proposal.id))),
    };
    // (a filter on the list must not move the selection off the spacecraft of the proposal)
    e.filter[0].clear();
    e.select_craft(&exact.spacecraft);
    if let Some(sc) = e.library.get(e.craft) {
        e.plan.slug = sc.slug.clone();
    }
    let p = &mut e.plan;
    let deg = |x: f64, lo: f64, hi: f64| x.to_degrees().round().clamp(lo, hi) as u32;
    let nearest =
        |jy: f64| (0..FLUXES.len()).min_by(|&a, &b| (FLUXES[a] - jy).abs().total_cmp(&(FLUXES[b] - jy).abs()));
    p.band = BANDS.iter().position(|b| b.eq_ignore_ascii_case(&exact.band));
    p.from = unix(exact.from);
    p.hours = (exact.to.since(exact.from) / 3600.0).round().clamp(1.0, 96.0) as u32;
    p.duration = exact.duration.map_or(0, |d| (d / 3600.0).round().clamp(1.0, 96.0) as u32);
    p.elevation = deg(exact.min_elevation, 0.0, 60.0);
    p.sun = deg(exact.min_sun_separation, 0.0, 90.0);
    p.separation = deg(exact.max_calibrator_separation, 1.0, 20.0);
    p.flux = nearest(exact.min_unresolved_flux).unwrap_or(2);
    p.min_stations = exact.min_stations.clamp(2, 40);
    (p.calibrator, p.doppler_only) = (exact.calibrator.clone(), exact.doppler_only);
    // the array: the stations it names, with the antennas of its network
    let mut picked: Vec<usize> = exact.stations.iter().filter_map(|name| e.site_named(name)).collect();
    picked.extend(exact.network.iter().flat_map(|n| members(e, n)));
    picked.sort_unstable();
    picked.dedup();
    (e.plan.picked, e.plan.preset) = (picked, exact.network.clone().filter(|_| exact.stations.is_empty()));
    let form = form(e);
    if let Some(inbox) = &mut e.plan.inbox {
        inbox.taken = Some(Taken { id, exact, form });
    }
}

/// What the rows of the form ask for.
fn form(e: &Explore) -> Option<Ask> {
    let (sc, p) = (e.library.get(e.craft)?, &e.plan);
    if p.picked.is_empty() {
        return None;
    }
    let deg = |x: u32| f64::from(x).to_radians();
    Some(Ask {
        stations: p.picked.iter().filter_map(|&i| e.sites.get(i)).map(|s| s.name.clone()).collect(),
        band: band(e).to_string(),
        min_elevation: deg(p.elevation),
        min_sun_separation: deg(p.sun),
        max_calibrator_separation: deg(p.separation),
        min_unresolved_flux: FLUXES[p.flux],
        min_stations: p.min_stations,
        duration: (p.duration > 0).then(|| f64::from(p.duration.min(p.hours)) * 3600.0),
        calibrator: p.calibrator.clone(),
        doppler_only: p.doppler_only,
        ..Ask::new(&sc.slug, epoch(p.from), epoch(p.from + f64::from(p.hours) * 3600.0))
    })
}

/// The rows of the list: the request, the stations of the array, then the other stations; a filter narrows both
/// lists of stations. See [`Planner::row`].
pub fn rows(e: &Explore) -> Vec<usize> {
    let listed = e.sites_matching(&e.filter[super::Tab::Plan.index()], None);
    let (inside, outside): (Vec<usize>, Vec<usize>) = listed.into_iter().partition(|i| e.plan.picked.contains(i));
    (0..PARAMS.len()).chain(inside.into_iter().chain(outside).map(|i| PARAMS.len() + i)).collect()
}

/// The antennas of a network the planner itself would take (`doppio::plan::select_stations`): in service, with a
/// catalogue SEFD in the band and a position.
fn members(e: &Explore, network: &str) -> Vec<usize> {
    let sc = e.library.get(e.craft);
    let f = sc.and_then(|sc| sc.downlink(band(e))).or_else(|| library::band_centre(band(e))).unwrap_or(8.4e9);
    let member = |i: &usize| {
        let s = &e.sites[*i];
        let fit = |info: &library::StationInfo| {
            info.networks.iter().any(|n| n == network) && !info.decommissioned && info.tabulated_sefd(f).is_some()
        };
        s.current && s.info.as_ref().is_some_and(fit)
    };
    (0..e.sites.len()).filter(member).collect()
}

/// Makes the array the antennas of `network`; `None` empties it.
pub(super) fn take(e: &mut Explore, network: Option<String>) {
    e.plan.picked = network.as_ref().map_or(vec![], |n| members(e, n));
    e.plan.preset = network;
}

/// With the planner catalogue in the store and nothing picked, the array starts as the EVN (a default like any
/// other: `n` goes through the networks, `x` takes single stations).
pub fn default_array(e: &mut Explore) {
    if e.plan.picked.is_empty() && e.plan.preset.is_none() && e.networks().iter().any(|n| n == "EVN") {
        take(e, Some("EVN".into()));
    }
}

/// The value of row `k` of the request.
fn value(e: &Explore, k: usize) -> String {
    let p = &e.plan;
    match k {
        0 => e.library.get(e.craft).map_or(String::new(), |sc| sc.name.clone()),
        1 => band(e).to_string(),
        2 => utc_string(p.from)[..16].to_string(),
        3 => format!("{} h", p.hours),
        4 if p.duration == 0 => "each window".into(),
        4 => format!("the best {} h", p.duration.min(p.hours)),
        5 => format!("{}°", p.elevation),
        6 => format!("{}°", p.sun),
        7 => format!("{}°", p.separation),
        8 => format!("{} Jy", FLUXES[p.flux]),
        9 => p.min_stations.to_string(),
        10 => p.calibrator.clone().unwrap_or_else(|| "the best".into()),
        _ if p.doppler_only => "Doppler only".into(),
        _ => "phase-referenced".into(),
    }
}

/// Changes row `k` of the request by one step down or up (`d` = -1, 1); `big`: by a larger one where there is one.
fn step(e: &mut Explore, k: usize, d: i32, big: bool) {
    let bump = |x: u32, by: u32, lo: u32, hi: u32| (x as i32 + d * by as i32).clamp(lo as i32, hi as i32) as u32;
    let wide = if big { 5 } else { 1 };
    if k == 0 {
        // the next spacecraft of the list of the Spacecraft tab
        let list = e.listed_craft();
        let at = list.iter().position(|i| *i == e.craft).unwrap_or(0) as i32;
        e.craft = *list.get((at + d).max(0) as usize).or(list.last()).unwrap_or(&e.craft);
        return;
    }
    let p = &mut e.plan;
    match k {
        1 => p.band = ((p.band.map_or(0, |b| b as i32 + 1) + d).rem_euclid(4) as usize).checked_sub(1),
        2 => p.from += f64::from(d) * if big { 86_400.0 } else { 3600.0 },
        3 => p.hours = bump(p.hours, if big { 6 } else { 1 }, 1, 96),
        4 => p.duration = bump(p.duration.min(p.hours), 1, 0, p.hours),
        5 => p.elevation = bump(p.elevation, wide, 0, 60),
        6 => p.sun = bump(p.sun, wide, 0, 90),
        7 => p.separation = bump(p.separation, 1, 1, 20),
        8 => p.flux = bump(p.flux as u32, 1, 0, FLUXES.len() as u32 - 1) as usize,
        9 => p.min_stations = bump(p.min_stations as u32, 1, 2, 40) as usize,
        10 => {
            // the best one, then every candidate of the plan in its order
            let Some(Ok(o)) = &p.outcome else { return };
            let names: Vec<&String> = o.plan.calibrators.iter().map(|c| &c.name).collect();
            let at = p.calibrator.as_ref().and_then(|c| names.iter().position(|n| *n == c)).map_or(0, |i| i + 1);
            let next = (at as i32 + d).rem_euclid(names.len() as i32 + 1) as usize;
            p.calibrator = next.checked_sub(1).map(|i| names[i].clone());
        }
        _ => p.doppler_only = !p.doppler_only,
    }
}

/// Takes the selected station into the array or out of it; the selection moves on to its neighbour.
fn toggle(e: &mut Explore) {
    let Some(site) = e.plan.row.checked_sub(PARAMS.len()) else { return };
    let at = rows(e).iter().position(|r| *r == e.plan.row).unwrap_or(0);
    let next = match e.plan.picked.binary_search(&site) {
        Ok(k) => {
            e.plan.picked.remove(k);
            at // the stations below it in the array have moved up
        }
        Err(k) => {
            e.plan.picked.insert(k, site);
            at + 1
        }
    };
    e.plan.preset = None;
    let rows = rows(e);
    e.plan.row = rows[next.min(rows.len() - 1)];
}

/// Writes the VEX file of the plan into the working directory and returns what opens it in experiment mode.
fn write(e: &mut Explore) -> Option<Options> {
    let plan = match &e.plan.outcome {
        // a row or the array changed and the new plan is not in yet, or the array is empty: the plan that is
        // held answers another request than the one on screen, and its file would be taken for this one
        Some(Ok(o)) if request(e).as_ref() != Some(&o.plan.request) => {
            let why = "nothing written: this plan is not for the request on screen. Wait for the new plan (an \
                       empty array gets none: x takes a station in), then e or o again.";
            e.plan.wrote = Some(Err(why.into()));
            return None;
        }
        Some(Ok(o)) if !o.plan.scans.is_empty() => &o.plan,
        Some(Ok(o)) => {
            let why = o.plan.notes.last().cloned().unwrap_or_default();
            e.plan.wrote = Some(Err(format!("no schedule to write: {why}")));
            return None;
        }
        _ => {
            e.plan.wrote = Some(Err("there is no plan to write yet".into()));
            return None;
        }
    };
    let path = e.plan.dir.join(format!("{}.vex", plan.experiment().name.to_lowercase()));
    let opts = Options {
        vex: path.clone(),
        near_field: vec![format!("{}={}", plan.near_field.0, plan.near_field.1)],
        craft: Some(plan.slug.clone()),
        orbit: plan.orbit.clone(),
        ..Options::default()
    };
    let done = std::fs::write(&path, plan.vex()).map_err(|err| format!("cannot write {}: {err}", path.display()));
    let ok = done.is_ok();
    // with proposals on the table, the decision goes beside them: which one, edited or not, the request as it
    // was planned, the VEX file (a plan of the scientist's own is a decision too)
    if let Some(inbox) = e.plan.inbox.as_ref().filter(|_| ok) {
        let decision = Decision {
            version: VERSION,
            chosen: inbox.taken.as_ref().map(|taken| taken.id.clone()),
            edited: inbox.taken.as_ref().is_some_and(|taken| taken.exact != plan.request),
            request: RequestSpec::from_request(&plan.request),
            vex: Some(path.display().to_string()),
            decided: utc_string(super::now()).replace(' ', "T"),
            note: None,
        };
        let to = Decision::path_for(&inbox.path);
        e.plan.decided = Some(decision.save(&to).map(|()| to).map_err(|err| format!("no decision file: {err}")));
    }
    e.plan.wrote = Some(done.map(|()| path));
    ok.then_some(opts)
}

/// A key of the Plan tab; `false`: not one of its own.
pub fn key(app: &mut App, code: KeyCode) -> bool {
    let Some(e) = app.explore.as_mut() else { return false };
    match code {
        KeyCode::Char(c @ ('h' | 'l' | 'H' | 'L')) if e.plan.row < PARAMS.len() => {
            step(e, e.plan.row, if c.eq_ignore_ascii_case(&'l') { 1 } else { -1 }, c.is_ascii_uppercase());
        }
        KeyCode::Char('h' | 'l' | 'H' | 'L') => {}
        KeyCode::Char('x') => toggle(e),
        KeyCode::Char(c @ ('n' | 'N')) => {
            // none, then every network in turn (without the planner catalogue there is none to take)
            let nets = e.networks();
            let at = e.plan.preset.as_ref().and_then(|n| nets.iter().position(|x| x == n)).map_or(0, |i| i + 1);
            let next = (at + if c == 'n' { 1 } else { nets.len() }) % (nets.len() + 1);
            if !nets.is_empty() {
                take(e, next.checked_sub(1).map(|i| nets[i].clone()));
            }
        }
        KeyCode::Char('t') => e.plan.from = (e.clock / 3600.0).floor() * 3600.0,
        // the proposals: the next one or the one before, on their view; enter takes the one on screen
        KeyCode::Char(c @ ('p' | 'P')) if e.plan.inbox.is_some() => {
            let on_view = e.view() == PROPOSALS;
            e.view[super::Tab::Plan.index()] = PROPOSALS;
            if let Some(inbox) = e.plan.inbox.as_mut().filter(|_| on_view) {
                let n = inbox.file.as_ref().map_or(1, |f| f.proposals.len().max(1));
                inbox.at = (inbox.at + if c == 'p' { 1 } else { n - 1 }) % n;
            }
        }
        KeyCode::Enter if e.plan.inbox.is_some() && e.view() == PROPOSALS => adopt(e),
        KeyCode::Char('e') => drop(write(e)),
        KeyCode::Char('o') => app.open = write(e),
        _ => return false,
    }
    true
}

// ---------------------------------------------------------------------------------------------------------- views

fn minute(t: Epoch<Utc>) -> String {
    utc_string(unix(t))[..16].to_string()
}

/// `weakest / median / best` baseline SNR, with `~` where an SEFD is an estimate.
fn snr(s: &Option<Snr>) -> String {
    let one = |b: &doppio::plan::BaselineSnr| format!("{:.0}{}", b.snr, if b.estimated { "~" } else { "" });
    s.as_ref().map_or("-".into(), |s| format!("{} / {} / {}", one(&s.weakest), one(&s.median), one(&s.best)))
}

/// The plan to draw, or the lines that say why there is none.
fn outcome(e: &Explore) -> Result<&Outcome, Vec<Line<'static>>> {
    let warn = |s: &str| Line::styled(s.to_string(), theme::fg(theme::HOT));
    let hint = |s: &str| Line::styled(s.to_string(), theme::fg(theme::CREMA));
    if request(e).is_none() {
        let mut lines = vec![
            warn("no stations in the array"),
            Line::raw("↓ to the stations of the list, x takes one in or out; / filters them as you type."),
        ];
        lines.push(match e.networks().is_empty() {
            true => hint("With the planner station catalogue (`doppio data fetch plan`) n takes a whole network."),
            false => hint("n takes a whole network."),
        });
        return Err(lines);
    }
    match &e.plan.outcome {
        Some(Ok(o)) => Ok(o),
        Some(Err((error, what))) => Err(vec![warn("no plan"), Line::raw(error.clone()), hint(what)]),
        None => match &e.problem {
            Some((error, what)) => Err(vec![warn("no plan"), Line::raw(error.clone()), hint(what)]),
            None => Err(vec![Line::styled(
                format!("{} …", if e.status.is_empty() { "planning" } else { &e.status }),
                theme::muted(),
            )]),
        },
    }
}

pub fn view(app: &App, e: &Explore, buf: &mut Buffer, area: Rect) {
    let v = e.view();
    // (the uv view needs the width for its two pictures, and says what the summary would)
    let (list, main, side) = columns(app, area, if v == 0 || v >= 4 { 0 } else { 46 });
    rows_panel(e, buf, list);
    if side.width > 0 {
        summary(e, buf, side);
    }
    if v == 0 {
        return summary(e, buf, main);
    }
    if v == PROPOSALS {
        return proposals(e, buf, main);
    }
    let o = match outcome(e) {
        Ok(o) => o,
        Err(why) => {
            let inner = panel(buf, main, format!(" {} ", e.tab.views()[v]));
            return message(buf, inner, why);
        }
    };
    match v {
        1 => visibility(e, &o.plan, buf, main),
        2 => calibrators(e, &o.plan, buf, main),
        3 => schedule(e, &o.plan, buf, main),
        _ => coverage(o, buf, main),
    }
}

/// The left column: the request, the array and the stations that can join it.
fn rows_panel(e: &Explore, buf: &mut Buffer, area: Rect) {
    let ids = rows(e);
    let first_in = ids.iter().position(|id| id.checked_sub(PARAMS.len()).is_some_and(|i| e.plan.picked.contains(&i)));
    let first_out = ids.iter().position(|id| id.checked_sub(PARAMS.len()).is_some_and(|i| !e.plan.picked.contains(&i)));
    let row = |(k, &id): (usize, &usize)| match id.checked_sub(PARAMS.len()) {
        None => Row {
            index: id,
            mark: ("", theme::MUTED),
            text: PARAMS[id].into(),
            right: value(e, id),
            rule: (id == 0).then_some("request · h l change"),
        },
        Some(i) => {
            let (s, on) = (&e.sites[i], e.plan.picked.contains(&i));
            let rule = match () {
                _ if Some(k) == first_in => Some("array · x takes out"),
                _ if Some(k) == first_out => Some("stations · x takes in"),
                _ => None,
            };
            Row {
                index: id,
                mark: if on { ("●", theme::GOOD) } else { ("·", theme::MUTED) },
                text: format!("{:<2} {}", s.code, s.name),
                right: s.diameter.map_or(String::new(), |d| format!("{d:.0} m")),
                rule,
            }
        }
    };
    let rows: Vec<Row> = ids.iter().enumerate().map(row).collect();
    let what = match &e.plan.preset {
        Some(n) => format!("plan · {n} · {} stations", e.plan.picked.len()),
        None => format!("plan · {} stations", e.plan.picked.len()),
    };
    list_panel(buf, area, e, &what, e.sites.len(), &rows, e.plan.row);
}

/// The plan in words: what was asked, the windows, the calibrator, the schedule, the rule-of-thumb precision, the
/// notes of the planner and the VEX file.
fn summary(e: &Explore, buf: &mut Buffer, area: Rect) {
    let inner = panel(buf, area, " the plan ");
    let o = match outcome(e) {
        Ok(o) => o,
        Err(why) => return message(buf, inner, why),
    };
    let (plan, w) = (&o.plan, inner.width);
    let head = |text: &str| Line::styled(format!(" {text}"), theme::label());
    let mut lines = vec![];
    if request(e).as_ref() != Some(&plan.request) {
        lines.push(Line::styled(" for the request before the last change: planning …", theme::fg(theme::CARAMEL)));
    }
    if let Some(taken) = e.plan.inbox.as_ref().and_then(|inbox| inbox.taken.as_ref()) {
        let edited = if request(e).as_ref() == Some(&taken.exact) { "as proposed" } else { "edited since" };
        lines.extend(kv("proposal", &format!("{} · {edited}", taken.id), w));
    }
    let s = &plan.setup;
    let on_record = if s.carrier_documented { "on record" } else { "band centre" };
    lines.extend(kv("spacecraft", &format!("{} ({})", plan.spacecraft, plan.slug), w));
    lines.extend(kv("carrier", &format!("{} band, {:.3} MHz ({on_record})", s.band, s.carrier / 1e6), w));
    lines.extend(kv("orbit", &plan.orbit_source, w));
    lines.extend(kv("range", &format!("{} to {} UTC", minute(plan.request.from), &minute(plan.request.to)[5..]), w));
    if let Some(first) = plan.track.first() {
        let au = first.distance.map_or(String::new(), |d| format!("{:.3} au, ", d / AU));
        let rate = first.rate.to_degrees() * 3600.0 * 60.0;
        let text = format!("{au}{:.1}° from the Sun, {rate:.2}″/min on the sky", first.sun_separation.to_degrees());
        lines.extend(kv("target", &text, w));
    }
    lines.extend([Line::raw(""), head("windows, by baseline-hours")]);
    for (k, win) in plan.windows.iter().enumerate().take(4) {
        let text = format!(
            "{} to {} · {:.1} h · {}-{} stations · {:.1} baseline-h · longest {:.0} km",
            &minute(win.span.start)[5..],
            hhmm(unix(win.span.stop)),
            win.span.length() / 3600.0,
            win.fewest,
            win.most,
            win.baseline_hours,
            win.max_baseline / 1e3
        );
        lines.extend(kv(&format!("{}{}", k + 1, if k == 0 { " scheduled" } else { "" }), &text, w));
    }
    if plan.windows.len() > 4 {
        lines.extend(prose(&format!("and {} more", plan.windows.len() - 4), w, theme::muted()));
    }
    if plan.windows.is_empty() {
        lines.extend(prose("none: the array never has enough stations on the target", w, theme::fg(theme::HOT)));
    }
    if let Some(c) = plan.calibrators.iter().find(|c| Some(&c.name) == plan.calibrator.as_ref()) {
        let text = format!(
            "{} ({}), {:.2}° away, {:.3} Jy unresolved, path {:.2} mm",
            c.name,
            c.ivs,
            c.separation[1].to_degrees(),
            c.flux_unresolved,
            c.path_error * 1e3
        );
        lines.extend([Line::raw("")]);
        lines.extend(kv("calibrator", &text, w));
    }
    if !plan.fringe_finders.is_empty() {
        let names: Vec<&str> = plan.fringe_finders.iter().map(|f| f.name.as_str()).collect();
        lines.extend(kv("fringe find.", &names.join(", "), w));
    }
    if let (Some(a), Some(b)) = (plan.scans.first(), plan.scans.last()) {
        let count = |k: Kind| plan.scans.iter().filter(|s| s.kind == k).count();
        let on_target: f64 = plan.scans.iter().filter(|s| s.kind == Kind::Target).map(|s| s.length).sum();
        let text = format!(
            "{} to {} · {} scans ({} fringe finder, {} calibrator, {} target) · {:.1} h on the target",
            &minute(a.start)[5..],
            hhmm(unix(b.start) + b.length),
            plan.scans.len(),
            count(Kind::FringeFinder),
            count(Kind::Calibrator),
            count(Kind::Target),
            on_target / 3600.0
        );
        lines.extend(kv("schedule", &text, w));
    }
    if let Some(p) = &plan.precision {
        lines.extend([Line::raw(""), head("RULE OF THUMB (Reid & Honma 2014)")]);
        let thermal = p.thermal.map_or("-".into(), |t| format!("{:.2}", t * MAS * 1e3));
        let text = format!(
            "beam {:.2} mas (longest baseline {:.0} km); systematic {:.0} µas (separation × 2 cm / baseline); thermal \
             {thermal} µas (calibrator alone, SNR {:.0}: the spacecraft's own SNR is not known here). Not an error \
             budget.",
            p.beam * MAS,
            p.max_baseline / 1e3,
            p.systematic * MAS * 1e3,
            p.snr.unwrap_or(f64::NAN)
        );
        lines.extend(prose(&text, w, theme::text()));
    }
    lines.extend([Line::raw(""), head("VEX file")]);
    match &e.plan.wrote {
        Some(Ok(path)) => {
            let (pattern, target) = &plan.near_field;
            let text = format!(
                "wrote {} ({} scans; the frequency set-up is a TEMPLATE, not validated against field systems). \
                 Again: crema {} --craft {target} --near-field '{pattern}'",
                path.display(),
                plan.scans.len(),
                path.display()
            );
            lines.extend(prose(&text, w, theme::fg(theme::GOOD)));
        }
        Some(Err(why)) => lines.extend(prose(why, w, theme::fg(theme::HOT))),
        None => {
            lines.extend(prose("e writes it · o writes it and opens it on the experiment screens", w, theme::muted()))
        }
    }
    match &e.plan.decided {
        Some(Ok(path)) => {
            lines.extend(prose(&format!("decision written: {}", path.display()), w, theme::fg(theme::GOOD)))
        }
        Some(Err(why)) => lines.extend(prose(why, w, theme::fg(theme::HOT))),
        None => {}
    }
    if !plan.notes.is_empty() {
        lines.extend([Line::raw(""), head("notes of the planner")]);
        // (what the orbit and the Earth orientation stand on comes first: it must not scroll out of the panel)
        let loud = |n: &&String| n.starts_with("PLANNING GRADE") || n.starts_with("EXTRAPOLATED");
        for note in plan.notes.iter().filter(loud) {
            lines.extend(prose(note, w, theme::fg(theme::HOT)));
        }
        for note in plan.notes.iter().filter(|n| !loud(n)) {
            lines.extend(prose(note, w, theme::muted()));
        }
    }
    Paragraph::new(lines).render(inner, buf);
}

/// A number of a plan that a claim can be held against.
enum Ours {
    /// Within 5 % of a claimed number.
    Number(f64),
    /// A UTC unix time: within a quarter of an hour of a claimed timestamp.
    Time(f64),
    /// One of these names, whatever the case.
    Name(Vec<String>),
}

/// How a claim stands against what the planner computed.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Mark {
    Holds,
    Contradicted,
    /// The planner has no such number, or the claim is not of its kind.
    Unchecked,
}

/// The numbers of a plan a proposer can make claims about: (claim key, caption, the number as shown, the number
/// to compare). The keys follow the request of `doppio::proposals`: the unit is the suffix.
fn numbers(plan: &ObservingPlan) -> Vec<(&'static str, &'static str, String, Ours)> {
    let mut rows = vec![];
    let mut number = |key, caption, shown: String, x: f64| rows.push((key, caption, shown, Ours::Number(x)));
    if let Some(w) = plan.windows.first() {
        let (hours, sun) = (w.span.length() / 3600.0, w.min_sun_separation.to_degrees());
        number("window_h", "window", format!("{hours:.2} h"), hours);
        number("stations", "stations", w.stations.len().to_string(), w.stations.len() as f64);
        number("baseline_hours", "baseline-hours", format!("{:.1}", w.baseline_hours), w.baseline_hours);
        number("max_baseline_km", "longest baseline", format!("{:.0} km", w.max_baseline / 1e3), w.max_baseline / 1e3);
        number("min_sun_deg", "from the Sun", format!("{sun:.1}°"), sun);
    }
    if let Some(c) = plan.calibrators.iter().find(|c| Some(&c.name) == plan.calibrator.as_ref()) {
        let sep = c.separation[1].to_degrees();
        number("separation_deg", "separation", format!("{sep:.2}° in mid-window"), sep);
        number("flux_jy", "unresolved flux", format!("{:.3} Jy", c.flux_unresolved), c.flux_unresolved);
        if let Some(s) = &c.snr {
            number(
                "calibrator_snr",
                "calibrator SNR",
                format!("{:.0} on the median baseline", s.median.snr),
                s.median.snr,
            );
        }
    }
    if !plan.scans.is_empty() {
        let on_target: f64 = plan.scans.iter().filter(|s| s.kind == Kind::Target).map(|s| s.length).sum();
        number("scans", "scans", plan.scans.len().to_string(), plan.scans.len() as f64);
        number("on_target_h", "on the target", format!("{:.2} h", on_target / 3600.0), on_target / 3600.0);
    }
    if let Some(p) = &plan.precision {
        number("beam_mas", "beam", format!("{:.2} mas", p.beam * MAS), p.beam * MAS);
    }
    if let Some(w) = plan.windows.first() {
        rows.insert(0, ("window_start", "window start", minute(w.span.start), Ours::Time(unix(w.span.start))));
    }
    if let Some(c) = plan.calibrators.iter().find(|c| Some(&c.name) == plan.calibrator.as_ref()) {
        let at = rows.iter().position(|r| r.0 == "separation_deg").unwrap_or(rows.len());
        rows.insert(
            at,
            (
                "calibrator",
                "calibrator",
                format!("{} ({})", c.name, c.ivs),
                Ours::Name(vec![c.name.clone(), c.ivs.clone()]),
            ),
        );
    }
    rows
}

/// A claim, as a number or as text, against the planner's number.
fn judge(number: Option<f64>, text: Option<&str>, ours: &Ours) -> Mark {
    let holds = match (ours, number, text) {
        (Ours::Number(x), Some(claim), _) => (claim - x).abs() <= 0.05 * x.abs().max(claim.abs()),
        (Ours::Time(t), _, Some(claim)) => match super::parse_clock(claim) {
            Ok(claim) => (claim - t).abs() <= 900.0,
            Err(_) => return Mark::Unchecked,
        },
        (Ours::Name(names), _, Some(claim)) => names.iter().any(|n| n.eq_ignore_ascii_case(claim)),
        _ => return Mark::Unchecked,
    };
    if holds { Mark::Holds } else { Mark::Contradicted }
}

/// The claims of a proposal against the plan the planner made for its request: (key or caption, what the
/// proposer claims, what the planner computed, how the two stand), the planner's numbers first, then the claims
/// it has no number for.
pub fn verdicts(proposal: &Proposal, plan: &ObservingPlan) -> Vec<(String, String, String, Mark)> {
    let said = |key: &str| {
        let v = proposal.claims.get(key)?;
        Some((v.to_string().trim_matches('"').to_string(), v.as_f64(), v.as_str().map(str::to_string)))
    };
    let rows = numbers(plan);
    let mut out: Vec<(String, String, String, Mark)> = rows
        .iter()
        .map(|(key, caption, shown, ours)| match said(key) {
            Some((claim, number, text)) => {
                (key.to_string(), claim, shown.clone(), judge(number, text.as_deref(), ours))
            }
            None => (caption.to_string(), String::new(), shown.clone(), Mark::Unchecked),
        })
        .collect();
    for key in proposal.claims.keys().filter(|key| !rows.iter().any(|r| r.0 == key.as_str())) {
        let claim = said(key).map_or(String::new(), |c| c.0);
        out.push((key.clone(), claim, "no number of that name".into(), Mark::Unchecked));
    }
    out
}

/// A request of a proposal in a line: what it states, in its own words.
fn spec_line(r: &RequestSpec) -> String {
    let mut parts = vec![r.spacecraft.clone()];
    parts.extend(r.network.clone());
    parts.extend((!r.stations.is_empty()).then(|| r.stations.join(",")));
    parts.push(format!("{} to {}", r.from, r.to));
    parts.extend(r.band.as_ref().map(|b| format!("{b} band")));
    parts.extend(r.min_elevation_deg.map(|x| format!("elevation ≥ {x}°")));
    parts.extend(r.min_sun_deg.map(|x| format!("Sun ≥ {x}°")));
    parts.extend(r.max_separation_deg.map(|x| format!("calibrator ≤ {x}°")));
    parts.extend(r.min_flux_jy.map(|x| format!("unresolved ≥ {x} Jy")));
    parts.extend(r.min_stations.map(|x| format!("stations ≥ {x}")));
    parts.extend(r.duration_h.map(|x| format!("observe {x} h")));
    parts.extend(r.cycle_s.map(|x| format!("cycle {x} s")));
    parts.extend(r.slew_s.map(|x| format!("slew {x} s")));
    parts.extend(r.calibrator.as_ref().map(|c| format!("calibrator {c}")));
    parts.extend(r.doppler_only.then(|| "Doppler only".to_string()));
    parts.join(" · ")
}

/// The proposals: the list, and for the one on screen its rationale, its request and its claims beside the
/// planner's numbers for the same request.
fn proposals(e: &Explore, buf: &mut Buffer, area: Rect) {
    let Some(inbox) = &e.plan.inbox else { return };
    let name = inbox.path.file_name().map_or(String::new(), |n| n.to_string_lossy().into_owned());
    let inner = panel(buf, area, format!(" proposals · {name} "));
    let w = inner.width;
    let mut lines: Vec<Line> = vec![];
    if let Some(why) = &inbox.error {
        lines.extend(prose(why, w, theme::fg(theme::HOT)));
    }
    let Some(file) = &inbox.file else { return Paragraph::new(lines).render(inner, buf) };
    lines.extend(kv("question", &file.question, w));
    lines.extend(kv("from", &format!("{} · {} UTC", file.author, file.created.replace('T', " ")), w));
    lines.push(Line::raw(""));
    // how each one stands: against the plan the planner made for its request
    let stand = |p: &Proposal| -> (String, Style) {
        let ask = match p.request.to_request() {
            Ok(ask) => ask,
            Err(why) => return (format!("✗ its request cannot be read: {why}"), theme::fg(theme::HOT)),
        };
        match inbox.checked.get(&p.id).filter(|done| done.0 == ask) {
            None if e.busy() => ("… the planner is on it".into(), theme::muted()),
            None => ("· not planned yet".into(), theme::muted()),
            Some((_, Err((why, _)))) => (format!("✗ no plan: {why}"), theme::fg(theme::HOT)),
            Some((_, Ok(plan))) => {
                let marks: Vec<Mark> = verdicts(p, plan).into_iter().filter(|v| !v.1.is_empty()).map(|v| v.3).collect();
                let count = |m: Mark| marks.iter().filter(|x| **x == m).count();
                match (count(Mark::Contradicted), marks.len()) {
                    (0, 0) => ("· planned · no claims".into(), theme::muted()),
                    (0, n) => (format!("✓ {} of {n} claims hold", count(Mark::Holds)), theme::fg(theme::GOOD)),
                    (bad, n) => (format!("✗ {bad} of {n} claims contradicted"), theme::fg(theme::HOT)),
                }
            }
        }
    };
    let taken = inbox.taken.as_ref();
    for (k, p) in file.proposals.iter().enumerate() {
        let on = k == inbox.at;
        let (state, style) = stand(p);
        let mine = if taken.is_some_and(|t| t.id == p.id) { " ● taken" } else { "" };
        let room = usize::from(w).saturating_sub(16 + state.chars().count() + mine.chars().count());
        lines.push(Line::from(vec![
            Span::styled(if on { " ▸ " } else { "   " }, theme::strong()),
            Span::styled(format!("{:<8} ", fit(&p.id, 8)), theme::label()),
            Span::styled(format!("{:<room$}", fit(&p.title, room)), if on { theme::strong() } else { theme::text() }),
            Span::styled(mine, theme::fg(theme::GOOD)),
            Span::styled(format!("  {state}"), style),
        ]));
    }
    if file.proposals.is_empty() {
        lines.extend(prose("the file holds no proposal yet: it is read again when it changes", w, theme::muted()));
    }
    match &e.plan.decided {
        Some(Ok(path)) => {
            lines.extend(prose(&format!("decision written: {}", path.display()), w, theme::fg(theme::GOOD)))
        }
        Some(Err(why)) => lines.extend(prose(why, w, theme::fg(theme::HOT))),
        None => {}
    }
    if let Some(p) = inbox.proposal() {
        let rule = format!("── {} · {} {}", p.id, p.title, "─".repeat(usize::from(w)));
        lines.extend([
            Line::raw(""),
            Line::styled(fit(&rule, usize::from(w)).replace('…', "─"), theme::fg(theme::BORDER)),
        ]);
        lines.extend(prose(&p.rationale, w, theme::text()));
        lines.push(Line::raw(""));
        lines.extend(kv("request", &spec_line(&p.request), w));
        if let Some(t) = taken.filter(|t| t.id == p.id) {
            let edited = if request(e).as_ref() == Some(&t.exact) { "as proposed" } else { "and edited since" };
            lines.extend(kv("", &format!("taken into the request, {edited}"), w));
        }
        lines.push(Line::raw(""));
        let (a, b) = (18, usize::from(w).saturating_sub(38) / 2);
        let row = |key: &str, claim: &str, ours: &str| {
            format!(" {:<a$} {:<b$} {:<b$}", fit(key, a), fit(claim, b), fit(ours, b))
        };
        lines.push(Line::styled(row("", "the proposer claims", "crema's planner, same request"), theme::label()));
        let ask = p.request.to_request().ok();
        match inbox.checked.get(&p.id).filter(|done| Some(&done.0) == ask.as_ref()) {
            Some((_, Ok(plan))) => {
                for (key, claim, ours, mark) in verdicts(p, plan) {
                    let (sign, style) = match mark {
                        Mark::Holds => ("✓", theme::fg(theme::GOOD)),
                        Mark::Contradicted => ("✗ contradicted", theme::fg(theme::HOT)),
                        Mark::Unchecked => ("", theme::muted()),
                    };
                    let text = if mark == Mark::Contradicted { theme::fg(theme::HOT) } else { theme::text() };
                    lines.push(Line::from(vec![
                        Span::styled(row(&key, &claim, &ours), text),
                        Span::styled(sign, style),
                    ]));
                }
                let loud = |n: &&String| n.starts_with("PLANNING GRADE") || n.starts_with("EXTRAPOLATED");
                for note in plan.notes.iter().filter(loud) {
                    lines.extend(prose(note, w, theme::fg(theme::HOT)));
                }
            }
            Some((_, Err((why, hint)))) => {
                lines.extend(prose(
                    &format!("the planner has no plan for this request: {why}"),
                    w,
                    theme::fg(theme::HOT),
                ));
                lines.extend(prose(hint, w, theme::fg(theme::CREMA)));
                for (key, v) in &p.claims {
                    lines.push(Line::styled(row(key, v.to_string().trim_matches('"'), ""), theme::text()));
                }
            }
            None => {
                for (key, v) in &p.claims {
                    lines.push(Line::styled(row(key, v.to_string().trim_matches('"'), "…"), theme::text()));
                }
            }
        }
    }
    let rect = Rect { height: inner.height.saturating_sub(1), ..inner };
    Paragraph::new(lines).render(rect, buf);
    let hint =
        " p P the next / the one before · enter takes it into the request · e writes the VEX file and the decision ";
    put(buf, inner, 0, i32::from(inner.height) - 1, &fit(hint, usize::from(w)), theme::muted());
}

/// One row of a strip chart over `[t0, t1]`: a label in the gutter, then `glyph(time of the column's middle,
/// seconds a column covers)` in every column.
#[allow(clippy::too_many_arguments)]
fn strip(
    buf: &mut Buffer,
    area: Rect,
    y: i32,
    label: (&str, Style),
    (t0, t1): (f64, f64),
    glyph: impl Fn(f64, f64) -> Option<(&'static str, Style)>,
) {
    put(buf, area, 0, y, &fit(label.0, GUTTER as usize - 1), label.1);
    let cols = i32::from(area.width) - GUTTER;
    let dt = (t1 - t0) / f64::from(cols.max(1));
    for x in 0..cols {
        if let Some((ch, style)) = glyph(t0 + (f64::from(x) + 0.5) * dt, dt) {
            put(buf, area, GUTTER + x, y, ch, style);
        }
    }
}

/// Cells left of a strip chart for the station code.
const GUTTER: i32 = 5;

/// The UTC axis under strip charts over `[t0, t1]`, with a mark where the clock is.
fn axis(buf: &mut Buffer, area: Rect, y: i32, (t0, t1): (f64, f64), clock: f64) {
    let cols = area.width.saturating_sub(GUTTER as u16);
    let rect = Rect { x: area.x + GUTTER as u16, y: area.y + y.max(0) as u16, width: cols, height: 1 };
    if y < 0 || y >= i32::from(area.height) || cols < 6 {
        return;
    }
    time_axis(buf, rect, &TimeGrid { epoch_unix: t0, step: 1.0, n: 2 }, (0.0, t1 - t0));
    // the clock: a mark between the labels, a lit character on one
    let x = ((clock - t0) / (t1 - t0) * f64::from(cols)) as u16;
    if let Some(cell) = buf.cell_mut((rect.x + x, rect.y)).filter(|_| (t0..t1).contains(&clock)) {
        if cell.symbol() == " " {
            cell.set_char('▲');
        }
        cell.set_style(theme::strong());
    }
}

/// When every station sees the target: one row per station over the requested range, shaded by elevation while
/// the station is up (its own limits and the requested ones), with the windows of the array above.
fn visibility(e: &Explore, plan: &ObservingPlan, buf: &mut Buffer, area: Rect) {
    let span = (unix(plan.request.from), unix(plan.request.to));
    let title = format!(
        " {} from {} stations · {} to {} UTC ",
        plan.spacecraft,
        plan.stations.len(),
        minute(plan.request.from),
        &minute(plan.request.to)[5..]
    );
    let inner = panel(buf, area, title);
    let (h, n) = (i32::from(inner.height), plan.track.len());
    if h < 5 || n < 2 || inner.width < 16 {
        return;
    }
    let sample = |t: f64| (((t - span.0) / (span.1 - span.0) * (n - 1) as f64).round() as usize).min(n - 1);
    // the windows, best first: the scheduled one is the bright one
    for (k, w) in plan.windows.iter().enumerate().rev() {
        let (a, b) = (unix(w.span.start), unix(w.span.stop));
        let style = if k == 0 { theme::fg(theme::GOOD) } else { theme::fg(theme::CARAMEL) };
        strip(buf, inner, 0, ("win", theme::label()), span, |t, dt| {
            let first = t - dt / 2.0 <= a && a < t + dt / 2.0;
            let rank = ["1", "2", "3", "4", "5", "6", "7", "8", "9"].get(k).copied().unwrap_or("·");
            (t + dt / 2.0 > a && t - dt / 2.0 < b).then_some((if first { rank } else { "━" }, style))
        });
    }
    // the stations take the rows they need; what is left under the chart lists them in numbers
    let rows = ((h - 4).max(0) as usize).min(plan.stations.len());
    let scheduled = plan.windows.first().map_or(&[][..], |w| &w.stations);
    for (j, st) in plan.stations.iter().enumerate().take(rows) {
        let up: Vec<(f64, f64)> = st.up.iter().map(|i| (unix(i.start), unix(i.stop))).collect();
        let label = if scheduled.contains(&st.code) { theme::text() } else { theme::muted() };
        strip(buf, inner, 1 + j as i32, (&st.code, label), span, |t, _| {
            let el = st.elevation.get(sample(t)).copied().unwrap_or(f64::NAN).to_degrees();
            if up.iter().any(|i| (i.0..=i.1).contains(&t)) {
                let ch = [(60.0, "█"), (40.0, "▓"), (20.0, "▒")].iter().find(|g| el >= g.0).map_or("░", |g| g.1);
                Some((ch, theme::fg(theme::coffee(el / 90.0))))
            } else {
                (el > 0.0).then_some(("·", theme::fg(theme::BORDER)))
            }
        });
    }
    let shown = plan.stations.len().min(rows) as i32;
    // how many stations are up: a digit, + for ten and more
    strip(buf, inner, 1 + shown, ("up", theme::label()), span, |t, _| {
        const DIGITS: [&str; 11] = [" ", "1", "2", "3", "4", "5", "6", "7", "8", "9", "+"];
        let up = plan.track[sample(t)].stations_up;
        let enough = up >= plan.request.min_stations;
        Some((DIGITS[up.min(10)], if enough { theme::fg(theme::GOOD) } else { theme::muted() }))
    });
    axis(buf, inner, 2 + shown, span, e.clock);
    let more = match plan.stations.len() - shown as usize {
        0 => String::new(),
        left => format!("{left} more stations do not fit · "),
    };
    let legend = format!(" {more}░▒▓█ up: <20° <40° <60° ≥60° · · outside its limits · ━ windows, 1 scheduled ");
    put(buf, inner, 0, h - 1, &fit(&legend, inner.width as usize), theme::muted());
    let head = format!(
        " {:<4} {:<9} {:>5} {:>9} {:>4}  {:<13}  up (UTC)",
        "", "station", "dish", "SEFD", "el ≥", "slew az/el"
    );
    if shown + 6 < h {
        put(buf, inner, 0, shown + 4, &fit(&head, inner.width as usize), theme::label());
    }
    for (j, st) in plan.stations.iter().enumerate().take((h - shown - 6).max(0) as usize) {
        let up: Vec<String> =
            st.up.iter().map(|i| format!("{}-{}", &minute(i.start)[5..], hhmm(unix(i.stop)))).collect();
        let line = format!(
            " {:<4} {:<9} {:>5} {:>9} {:>4}  {:<13}  {}",
            st.code,
            st.name,
            st.diameter.map_or("-".into(), |d| format!("{d:.0} m")),
            st.sefd.map_or("-".into(), |v| format!("{v:.0}{} Jy", if st.sefd_estimated { "~" } else { "" })),
            format!("{:.0}°{}", st.min_elevation.to_degrees(), if st.own_limits { "" } else { "*" }),
            st.slew.map_or("-".into(), |r| format!(
                "{:.0}/{:.0} °/min",
                r.0.to_degrees() * 60.0,
                r.1.to_degrees() * 60.0
            )),
            if up.is_empty() { "never".into() } else { up.join(", ") }
        );
        put(buf, inner, 0, shown + 5 + j as i32, &fit(&line, inner.width as usize), theme::text());
    }
    if shown + 6 + (plan.stations.len() as i32) < h {
        let note = " ~ estimated from the dish diameter · * no limit of its own on record ";
        put(buf, inner, 0, shown + 5 + plan.stations.len() as i32, note, theme::muted());
    }
}

/// The RFC band the planner reads the flux densities of for a band of the request.
fn rfc_band(band: &str) -> Band {
    match band {
        "S" => Band::S,
        "X" => Band::X,
        _ => Band::K,
    }
}

/// The phase calibrators along the track: a map of the sky around the target with the candidates, and the table
/// with the numbers behind the ranking; the fringe finders under it.
fn calibrators(e: &Explore, plan: &ObservingPlan, buf: &mut Buffer, area: Rect) {
    let wide = e.zoom() == 1;
    let table = (4 + plan.calibrators.len().min(10) + plan.fringe_finders.len()) as u16;
    let [map, table] =
        Layout::vertical([Constraint::Fill(1), Constraint::Length(table.min(area.height / 2))]).areas(area);

    // --- the map: centred on the target in the middle of the window (of the range without one)
    let inside = |t: Epoch<Utc>| plan.window.is_none_or(|w| w.contains(t));
    let during: Vec<&doppio::plan::TrackPoint> = plan.track.iter().filter(|p| inside(p.utc)).collect();
    let Some(mid) = during.get(during.len() / 2) else { return };
    let centre = (mid.ra, mid.dec);
    let reach = plan.request.max_calibrator_separation.to_degrees();
    let far = plan.fringe_finders.iter().map(|f| f.separation.to_degrees()).fold(3.0 * reach, f64::max);
    let fov = if wide { (1.1 * far).min(80.0) } else { 1.3 * reach };
    let inner = panel(buf, map, format!(" sky around {} · ±{fov:.1}° · N up, E left ", plan.spacecraft));
    let mut c = Braille::new(inner);
    let fr = Frame2::fit(&c, 0.0, 0.0, fov.to_radians().sin());
    let (w, h) = c.size();
    let on = |p: (f64, f64)| p.0 >= 0.0 && p.1 >= 0.0 && p.0 < w && p.1 < h;
    let dot_of = |ra: f64, dec: f64| tangent(ra, dec, centre).map(|(x, y)| fr.to(x, y)).filter(|p| on(*p));
    let cell = |p: (f64, f64)| ((p.0 / 2.0).floor() as i32, (p.1 / 4.0).floor() as i32);
    // how far the search reaches from the target in mid-window
    let (ox, oy) = fr.to(0.0, 0.0);
    c.circle(ox, oy, reach.to_radians().sin() * fr.scale, theme::BORDER, 0, 3);
    for pair in plan.track.windows(2) {
        if let (Some(p), Some(q)) = (dot_of(pair[0].ra, pair[0].dec), dot_of(pair[1].ra, pair[1].dec)) {
            let (color, prio) = if inside(pair[0].utc) { (theme::SIGNAL, 4) } else { (theme::SIGNAL_DIM, 3) };
            c.line(p.0, p.1, q.0, q.1, color, prio, 1);
        }
    }
    c.render(buf);
    let mut marks = Marks::new(inner);
    let here = cell((ox, oy));
    marks.mark(buf, here.0, here.1, "✦", theme::strong(), Some((&plan.slug.to_uppercase(), theme::strong())));
    let size = |jy: f64| [(1.0, "●"), (0.2, "○"), (0.05, "∘")].iter().find(|g| jy >= g.0).map_or("·", |g| g.1);
    for (k, cal) in plan.calibrators.iter().enumerate() {
        let Some(p) = dot_of(cal.ra, cal.dec) else { continue };
        let chosen = Some(&cal.name) == plan.calibrator.as_ref();
        let style = if chosen { theme::fg(theme::GOOD) } else { theme::fg(theme::CREMA) };
        let label = format!("{} {}", k + 1, cal.name);
        marks.mark(buf, cell(p).0, cell(p).1, size(cal.flux_unresolved), style, Some((&label, style)));
    }
    for f in &plan.fringe_finders {
        if let Some(p) = dot_of(f.ra, f.dec) {
            let style = theme::fg(theme::MARS);
            marks.mark(buf, cell(p).0, cell(p).1, size(f.flux_unresolved), style, Some((&f.name, style)));
        }
    }
    // the rest of the catalogue in the field, for what the candidates were chosen from
    let band = rfc_band(&plan.setup.band);
    let radius = (fov * w.hypot(h) / w.min(h)).min(90.0).to_radians();
    for (cal, _) in library::cone_search(&e.calibrators, centre.0, centre.1, radius, band, 0.0).iter().take(600) {
        if let Some(p) = dot_of(cal.ra, cal.dec) {
            marks.mark(buf, cell(p).0, cell(p).1, "·", theme::fg(theme::BORDER), None);
        }
    }
    let legend = format!(
        " · <0.05  ∘ <0.2  ○ <1  ● ≥1 Jy unresolved · numbered: candidates by rank · circle: {reach:.0}° from the \
         target in mid-window "
    );
    put(buf, inner, 0, i32::from(inner.height) - 1, &fit(&legend, inner.width as usize), theme::muted());

    // --- the numbers
    let scan = plan.calibrators.first().and_then(|c| c.snr.as_ref()).map_or(0.0, |s| s.scan);
    let title = format!(
        " {} candidates within {reach:.0}° of the track · SNR of one {scan:.0} s scan on one baseline ",
        plan.calibrators.len()
    );
    let inner = panel(buf, table, title);
    let width = inner.width as usize;
    let head = format!(
        " {:>2}  {:<10} {:<9} {:<17} {:>8} {:>6} {:>6}  {:<19}",
        "#", "source", "IVS name", "sep start mid end", "path", "unres", "total", "SNR weak/med/best"
    );
    put(buf, inner, 0, 0, &fit(&head, width), theme::label());
    let room = inner.height.saturating_sub(1 + plan.fringe_finders.len().min(5) as u16) as usize;
    for (k, c) in plan.calibrators.iter().enumerate().take(room.max(1)) {
        let chosen = Some(&c.name) == plan.calibrator.as_ref();
        let sep: Vec<String> = c.separation.iter().map(|x| format!("{:.2}", x.to_degrees())).collect();
        let mut flags = vec![];
        flags.extend(chosen.then_some("scheduled"));
        flags.extend(c.in_beam.then_some("in-beam"));
        flags.extend((!c.detectable).then_some("weak"));
        flags.extend(c.icrf3.then_some("ICRF3"));
        let line = format!(
            " {:>2}  {:<10} {:<9} {:<17} {:>5.2} mm {:>6.3} {:>6}  {:<19} {}",
            k + 1,
            c.name,
            c.ivs,
            format!("{}°", sep.join(" ")),
            c.path_error * 1e3,
            c.flux_unresolved,
            c.flux_total.map_or("-".into(), |f| format!("{f:.3}")),
            snr(&c.snr),
            flags.join(" ")
        );
        let style = match (chosen, c.detectable) {
            (true, _) => theme::fg(theme::GOOD),
            (false, true) => theme::text(),
            (false, false) => theme::muted(),
        };
        put(buf, inner, 0, 1 + k as i32, &fit(&line, width), style);
    }
    let shown = plan.calibrators.len().min(room.max(1)) as i32;
    for (k, f) in plan.fringe_finders.iter().enumerate() {
        let up: Vec<String> = f.up.iter().map(|x| format!("{:.0}", x * 100.0)).collect();
        let line = format!(
            " ff  {:<10} {:<9} {:>5.1}° from the target    {:>6.2} Jy         {:<19} {} % of the stations reach it",
            f.name,
            f.ivs,
            f.separation.to_degrees(),
            f.flux_unresolved,
            snr(&f.snr),
            up.join(" ")
        );
        put(buf, inner, 0, 1 + shown + k as i32, &fit(&line, width), theme::fg(theme::MARS));
    }
}

/// The scan a station (`None`: any station) is in during the column `[t - dt/2, t + dt/2]`. A column that covers
/// more than one scan shows a fringe finder before the target before the calibrator; a column shorter than a
/// phase-referencing cycle shows the scan in its middle first.
fn scan_at<'a>(
    scans: &'a [PlannedScan],
    starts: &[f64],
    code: Option<&str>,
    t: f64,
    dt: f64,
) -> Option<&'a PlannedScan> {
    let first = starts.partition_point(|s| *s <= t - dt / 2.0).saturating_sub(1);
    let middle = |s: &PlannedScan| dt > 240.0 || !(unix(s.start)..unix(s.start) + s.length).contains(&t);
    let rank = |s: &PlannedScan| match s.kind {
        Kind::FringeFinder => (false, 0),
        Kind::Target => (middle(s), 1),
        Kind::Calibrator => (middle(s), 2),
    };
    scans[first..]
        .iter()
        .zip(&starts[first..])
        .take_while(|(_, start)| **start < t + dt / 2.0)
        .filter(|(s, start)| **start + s.length > t - dt / 2.0)
        .map(|(s, _)| s)
        .filter(|s| code.is_none_or(|c| s.stations.iter().any(|x| x.code == c)))
        .min_by_key(|s| rank(s))
}

/// The proposed schedule: who observes what when, and the scans from the clock on.
fn schedule(e: &Explore, plan: &ObservingPlan, buf: &mut Buffer, area: Rect) {
    let (Some(a), Some(b)) = (plan.scans.first(), plan.scans.last()) else {
        let why = plan.notes.last().cloned().unwrap_or_default();
        let lines = vec![Line::styled("no schedule", theme::fg(theme::HOT)), Line::raw(why)];
        let inner = panel(buf, area, " schedule ");
        return message(buf, inner, lines);
    };
    let whole = (unix(a.start), unix(b.start) + b.length);
    // the clock is the cursor; outside the schedule it is its start
    let cursor = if (whole.0..whole.1).contains(&e.clock) { e.clock } else { whole.0 };
    let span = match [f64::INFINITY, 7200.0, 1800.0][e.zoom().min(2)] {
        length if length < whole.1 - whole.0 => {
            let from = cursor.min(whole.1 - length);
            (from, from + length)
        }
        _ => whole,
    };
    let stations: Vec<&doppio::plan::PlannedStation> = plan
        .stations
        .iter()
        .filter(|st| plan.scans.iter().any(|s| s.stations.iter().any(|x| x.code == st.code)))
        .collect();
    let rows = (stations.len() as u16).min(area.height.saturating_sub(10));
    let [top, bottom] = Layout::vertical([Constraint::Length(rows + 5), Constraint::Fill(1)]).areas(area);
    let title = format!(" schedule · {} to {} UTC · {} scans ", minute(epoch(span.0)), hhmm(span.1), plan.scans.len());
    let inner = panel(buf, top, title);
    let starts: Vec<f64> = plan.scans.iter().map(|s| unix(s.start)).collect();
    let glyph = |s: &PlannedScan| match s.kind {
        Kind::Target => ("█", theme::fg(theme::SIGNAL)),
        Kind::Calibrator => ("▒", theme::fg(theme::CREMA)),
        Kind::FringeFinder => ("▓", theme::fg(theme::MARS)),
    };
    strip(buf, inner, 0, ("scan", theme::label()), span, |t, dt| scan_at(&plan.scans, &starts, None, t, dt).map(glyph));
    for (j, st) in stations.iter().enumerate().take(rows as usize) {
        let own = |t: f64, dt: f64| scan_at(&plan.scans, &starts, Some(&st.code), t, dt).map(glyph);
        strip(buf, inner, 1 + j as i32, (&st.code, theme::text()), span, own);
    }
    axis(buf, inner, 1 + i32::from(rows), span, cursor);
    let legend = format!(
        " █ {} · ▒ {} · ▓ fringe finder · z: all of it, 2 h, 30 min from the clock ",
        plan.slug.to_uppercase(),
        plan.calibrator.as_deref().unwrap_or("calibrator")
    );
    put(buf, inner, 0, i32::from(inner.height) - 1, &fit(&legend, inner.width as usize), theme::muted());

    // --- the scans from the cursor on
    let inner = panel(buf, bottom, " scans from the clock on ");
    let width = inner.width as usize;
    let head =
        format!(" {:<7} {:<9} {:>5}  {:<12} {:<13} {:>6}  stations", "scan", "start", "sec", "source", "", "lowest");
    put(buf, inner, 0, 0, &fit(&head, width), theme::label());
    let from = plan.scans.iter().position(|s| unix(s.start) + s.length > cursor).unwrap_or(0);
    let from = from.min(plan.scans.len().saturating_sub(inner.height.saturating_sub(1) as usize));
    for (k, s) in plan.scans[from..].iter().enumerate().take(inner.height.saturating_sub(1) as usize) {
        let (kind, style) = match s.kind {
            Kind::Target => ("target", theme::fg(theme::SIGNAL)),
            Kind::Calibrator => ("calibrator", theme::fg(theme::CREMA)),
            Kind::FringeFinder => ("fringe finder", theme::fg(theme::MARS)),
        };
        let lowest = s.stations.iter().map(|st| st.el).fold(f64::INFINITY, f64::min).to_degrees();
        let codes: Vec<&str> = s.stations.iter().map(|st| st.code.as_str()).collect();
        let line = format!(
            " {:<7} {:<9} {:>5.0}  {:<12} {:<13} {:>5.0}°  {}",
            s.name,
            &utc_string(unix(s.start))[11..],
            s.length,
            s.source,
            kind,
            lowest,
            codes.join(" ")
        );
        put(buf, inner, 0, 1 + k as i32, &fit(&line, width), style);
    }
}

/// The predicted uv coverage of the target scans, the beam it synthesises and the rule-of-thumb precision.
fn coverage(o: &Outcome, buf: &mut Buffer, area: Rect) {
    let plan = &o.plan;
    let lambda = C / plan.setup.carrier;
    let uv = plan.baselines_uv();
    let longest = uv.iter().map(|p| p.3.hypot(p.4)).fold(0.0, f64::max);
    if longest == 0.0 {
        let why = plan.notes.last().cloned().unwrap_or_default();
        let lines = vec![Line::styled("no baseline on the target", theme::fg(theme::HOT)), Line::raw(why)];
        let inner = panel(buf, area, " uv coverage ");
        return message(buf, inner, lines);
    }
    let [left, right] = Layout::horizontal([Constraint::Fill(1), Constraint::Fill(1)]).areas(area);
    let half = longest / lambda * 1.04;
    let inner =
        panel(buf, left, format!(" predicted uv coverage · ±{:.0} Mλ at {} band ", half / 1e6, plan.setup.band));
    let plot = Rect { height: inner.height.saturating_sub(2), ..inner };
    let mut c = Braille::new(plot);
    let fr = Frame2::fit(&c, 0.0, 0.0, half);
    let ((ox, oy), (w, h)) = (fr.to(0.0, 0.0), c.size());
    c.line(0.0, oy, w, oy, theme::BORDER, 0, 4);
    c.line(ox, 0.0, ox, h, theme::BORDER, 0, 4);
    for p in &uv {
        for sign in [1.0, -1.0] {
            let (px, py) = fr.to(sign * p.3 / lambda, sign * p.4 / lambda);
            c.dot(px, py, theme::SIGNAL, 3);
        }
    }
    c.render(buf);
    put(buf, plot, 1, 0, "v ↑  u →", theme::muted());
    let scans = plan.scans.iter().filter(|s| s.kind == Kind::Target).count();
    let line = format!(
        " {scans} target scans · {} points · longest {:.0} km = {:.0} Mλ ",
        uv.len(),
        longest / 1e3,
        longest / lambda / 1e6
    );
    put(buf, inner, 0, i32::from(inner.height) - 2, &fit(&line, inner.width as usize), theme::text());
    let legend = " every baseline in the middle of every target scan, and its mirror image ";
    put(buf, inner, 0, i32::from(inner.height) - 1, &fit(legend, inner.width as usize), theme::muted());

    let inner = panel(buf, right, format!(" synthesised (dirty) beam · ±{:.2} mas · N ↑ E ← ", o.fov));
    let mut lines = vec![match o.beam.fwhm() {
        Some((a, b, pa)) => {
            Line::styled(format!(" FWHM {a:.2} × {b:.2} mas, PA {pa:.0}° (natural weighting)"), theme::fg(theme::CREMA))
        }
        None => Line::styled(" one direction only: no beam", theme::muted()),
    }];
    if let Some(p) = &plan.precision {
        let thermal = p.thermal.map_or("-".into(), |t| format!("{:.2}", t * MAS * 1e3));
        let text = format!(
            "RULE OF THUMB (Reid & Honma 2014): λ/B {:.2} mas · systematic {:.0} µas · thermal {thermal} µas \
             (calibrator alone). Not an error budget: below 10 GHz the ionosphere dominates, and the SNR of the \
             spacecraft is not known here.",
            p.beam * MAS,
            p.systematic * MAS * 1e3
        );
        lines.extend(prose(&text, inner.width, theme::muted()));
    }
    // the words under the picture, which is as large a square as the rest allows
    let rows = (lines.len() as u16).min(inner.height / 2);
    let room = Rect { height: inner.height - rows, ..inner };
    let px = room.width.min(room.height * 2);
    let img =
        Rect { x: room.x + (room.width - px) / 2, y: room.y + (room.height - px / 2) / 2, width: px, height: px / 2 };
    heatmap(buf, img, |x, y, nx, ny| {
        let f = |p: usize, n: usize| (p as f64 + 0.5) / n as f64 * 2.0 - 1.0;
        theme::beam(o.beam.at(f(x, nx), f(y, ny)))
    });
    Paragraph::new(lines).render(Rect { y: room.bottom(), height: rows, ..inner }, buf);
}
