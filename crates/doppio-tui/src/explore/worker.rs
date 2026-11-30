//! The explore worker: everything that touches the data store or the pipeline, off the interface thread.
//!
//! One [`Context`] per UTC day (`doppio::library::planning_context`, so any date works and says what it had to
//! assume) holds the spacecraft resolved so far. A [`Request`] is answered with a [`Track`] and, when the sky of a
//! station is on screen, a [`Dome`]. Nothing here computes physics of its own: directions, light times, Doppler,
//! elevations and uvw are observation-level calls of the pipeline; positions come from its ephemerides.
//!
//! Orbits: what the store already has is used as it is (kernels or Horizons tables). Online, a missing orbit of
//! the selected spacecraft is fetched, and for the views that show the whole library (the station sky, the solar
//! system) a coarse Horizons table of every curated spacecraft. When no source reaches the day, an active mission
//! goes on as the two-body orbit through its last real state (`doppio::library::extrapolate`, when the settings
//! allow it) and says so wherever it is shown; any other one is shown where it was last known to be.
//!
//! Fresh orbits: an orbit of the store that held predictions is one answer of one day. After the track of the
//! selected spacecraft is out, upstream is asked whether its trajectory was revised (`doppio::library::
//! refresh_orbit`: at most once a day per spacecraft unless the `orbit_refresh` setting says otherwise), and `r` /
//! `R` ask at once. What was revised is fetched again, the day is computed anew, and the status bar says how far
//! the spacecraft moved; if anything fails the old orbit stays in use and the status bar says that.
//!
//! The Plan tab is answered by `doppio::plan_observation` on a planning context of its own for the requested range.

use std::collections::BTreeMap;
use std::path::PathBuf;
use std::sync::mpsc::{Receiver, Sender};

use doppio::config::TroposphereModel;
use doppio::doppio_core::constants::{ARCSEC, C};
use doppio::doppio_core::{Body as Naif, Epoch, Result, Utc, Vec3};
use doppio::doppio_data::orbits::{Refresh, When};
use doppio::doppio_data::{Store, horizons};
use doppio::doppio_station::StationCatalog;
use doppio::library::{self, Spacecraft, Status};
use doppio::{Config, Context, Link, SpacecraftConfig, Target as Aim};

use super::plan::Outcome;
use super::{
    BodyTrack, COARSE, CraftTrack, Dome, DomeObject, FINE, Fleet, Kind, LastSeen, Reply, Request, STATION_STEP,
    StationTrack, Track, epoch,
};
use crate::app::Msg;
use crate::math::{AU, V3, utc_string};
use crate::real::{conic, eq2ecl, osculating, par_map, unix};

/// Sun, planets and the Moon: (name, name the pipeline resolves, kind, index of the body it orbits).
const BODIES: [(&str, &str, Kind, usize); 10] = [
    ("Sun", "sun", Kind::Sun, 0),
    ("Mercury", "mercury", Kind::Planet, 0),
    ("Venus", "venus", Kind::Planet, 0),
    ("Earth", "399", Kind::Planet, 0),
    ("Moon", "moon", Kind::Moon, 3),
    ("Mars", "mars", Kind::Planet, 0),
    ("Jupiter", "jupiter", Kind::Planet, 0),
    ("Saturn", "saturn", Kind::Planet, 0),
    ("Uranus", "uranus", Kind::Planet, 0),
    ("Neptune", "neptune", Kind::Planet, 0),
];
/// Step [min] of the Horizons tables fetched for the station sky: a spacecraft is placed to a fraction of a
/// degree, which is all a dome shows.
const FLEET_STEP: u32 = 30;
/// Days of the coarse grid.
const DAYS_AHEAD: f64 = 4.0;

/// The context of one UTC day and how each spacecraft asked for so far resolved.
struct Day {
    day: i32,
    ctx: Context,
    notes: Vec<String>,
    /// Slug -> its orbit, or why there is none.
    fine: BTreeMap<String, std::result::Result<Found, String>>,
    /// Slug -> coarse Horizons table, for spacecraft without a fine orbit.
    coarse: BTreeMap<String, SpacecraftConfig>,
    /// Names of the spacecraft the context holds.
    names: Vec<String>,
}

pub struct Worker {
    store: Option<Store>,
    library: Vec<Spacecraft>,
    catalog: Option<StationCatalog>,
    day: Option<Day>,
    /// The last request served, and the day whose library orbits have all been looked for.
    done: Option<Request>,
    fleet: Option<i32>,
    /// The last request of the Plan tab that was answered, and the last proposal that was checked.
    planned: Option<doppio::plan::Request>,
    checked: Option<(String, doppio::plan::Request)>,
    /// An active mission beyond its orbit goes on as a two-body orbit (the `extrapolate` setting).
    extrapolate: bool,
    /// The spacecraft and day whose orbit was last kept fresh in passing, and the number of the last `r` / `R`
    /// that was served.
    kept: Option<(String, i32)>,
    refreshed: u64,
}

/// An orbit for a span, and how it was had.
#[derive(Clone, Debug)]
pub(crate) struct Found {
    /// `esa:MEX`, `horizons:-28`, `two-body from horizons:-28`.
    pub source: String,
    pub config: SpacecraftConfig,
    /// Not an orbit but the two-body continuation of a real state: (UTC unix time of that state, its source).
    pub from: Option<(f64, String)>,
}

fn span(day: i32) -> (Epoch<Utc>, Epoch<Utc>) {
    (Epoch::new(day, 0.0), Epoch::new(day + 1, 0.0))
}

/// An error of the pipeline without the parentheses that repeat the offline flag and a URL per file.
fn brief(e: impl std::fmt::Display) -> String {
    let mut s = e.to_string();
    while let Some(a) = s.find(" (offline:") {
        let b = s[a..].find(')').map_or(s.len(), |b| a + b + 1);
        s.replace_range(a..b, "");
    }
    s
}

fn offline(store: &Store) -> Store {
    let mut twin = Store::at(store.root());
    twin.offline = true;
    twin
}

/// A planning context for the day of `t0` holding `spacecraft`, and what it had to assume.
fn context(
    store: &Store,
    spacecraft: Vec<SpacecraftConfig>,
    t0: Epoch<Utc>,
    t1: Epoch<Utc>,
) -> Result<(Context, Vec<String>)> {
    let mut config = Config::default();
    // pointing without refraction, Doppler and uvw from the geocentre: no meteorology is needed
    config.media.troposphere = TroposphereModel::Off;
    config.spacecraft = spacecraft;
    let (ctx, grade) = library::planning_context(config, store, t0, t1)?;
    // (which revision an orbit is from is on the card, in lines of its own)
    let said = |n: &String| n.starts_with("planning context:") || n.starts_with("orbit of ");
    Ok((ctx, grade.notes.into_iter().filter(|n| !said(n)).collect()))
}

impl Day {
    fn configs(&self) -> Vec<SpacecraftConfig> {
        let fine = self.fine.values().filter_map(|r| r.as_ref().ok()).map(|found| found.config.clone());
        let coarse = self.coarse.iter().filter(|(slug, _)| !matches!(self.fine.get(*slug), Some(Ok(_))));
        fine.chain(coarse.map(|(_, config)| config.clone())).collect()
    }
    /// Brings the context in line with the resolved orbits.
    fn rebuild(&mut self, store: &Store) -> Result<()> {
        let configs = self.configs();
        let names: Vec<String> = configs.iter().map(|c| c.name.clone()).collect();
        if names != self.names {
            let (t0, t1) = span(self.day);
            (self.ctx, self.notes) = context(store, configs, t0, t1)?;
            self.names = names;
        }
        Ok(())
    }
}

/// The orbit of `sc` for the span: what the store has, else (online) a download; and when no source reaches the
/// span and `extrapolate` allows it, for an active mission the two-body orbit through its last real state.
pub(crate) fn resolve(
    store: &Store,
    sc: &Spacecraft,
    (t0, t1): (Epoch<Utc>, Epoch<Utc>),
    extrapolate: bool,
    send: &mut dyn FnMut(Reply),
) -> std::result::Result<Found, String> {
    let mut why = vec![];
    match library::orbit(&offline(store), sc, t0, t1) {
        Ok(orbit) => return Ok(Found { source: orbit.source, config: orbit.config, from: None }),
        Err(e) if store.offline => why.push(brief(e)),
        Err(_) => {
            // ponytail: when something has to be downloaded the Horizons table goes first (a megabyte, against the
            // hundreds of megabytes of a mission's kernels); kernels that are in the store win, above.
            let mut tokens = sc.ephemeris.clone();
            tokens.sort_by_key(|t| !t.starts_with("horizons:"));
            for token in tokens {
                send(Reply::Status(format!("fetching the orbit of {} ({token})", sc.name)));
                match library::orbit_from(store, sc, &token, t0, t1) {
                    Ok(config) => return Ok(Found { source: token, config, from: None }),
                    Err(e) => why.push(format!("{token}: {}", brief(e))),
                }
            }
        }
    }
    // a coarser table of the store that covers the span is orbit enough in cruise: about the Sun nothing happens
    // in half an hour (about a planet a pericentre does, and the table would be read as if it did not)
    let twin = offline(store);
    if let Ok((id, rel)) = library::coarse_table(&twin, sc, t0, t1, FLEET_STEP)
        && library::last_state(&twin, sc, t0).is_ok_and(|last| last.bound.name == "Sun")
    {
        let config =
            SpacecraftConfig { name: sc.slug.clone(), id: Some(id), horizons: Some(rel), ..Default::default() };
        return Ok(Found { source: format!("horizons:{id}, every {FLEET_STEP} min"), config, from: None });
    }
    // a mission that has ended (or that nothing is known about) is never continued
    if extrapolate && sc.status == Status::Active {
        send(Reply::Status(format!("no orbit of {} for this span: continuing its last real state", sc.name)));
        match library::extrapolate(store, sc, t0, t1) {
            Ok(guess) => {
                let from = Some((unix(guess.from.utc), guess.from.source));
                return Ok(Found { source: guess.orbit.source, config: guess.orbit.config, from });
            }
            Err(e) => why.push(format!("no state to continue: {}", brief(e))),
        }
    }
    Err(why.join("; "))
}

/// Asks upstream about the orbits of `crafts` and fetches again what was revised (`when`: as the policy of the
/// store says, or now). `at`: the clock, where the change is measured and around which orbit files count as in use.
/// Says in the status bar what it is doing and what came of it; returns whether any file was fetched again.
fn freshen(store: &Store, crafts: &[&Spacecraft], at: f64, when: When, send: &mut dyn FnMut(Reply)) -> bool {
    let (clock, mut asked, mut revised, mut failed) = (epoch(at), 0, vec![], vec![]);
    // in use: what the views show, the days of the clock and the coarse tables that reach ten days ahead
    let in_use = (clock.shift(-2.0 * 86_400.0), clock.shift(10.0 * 86_400.0));
    for (k, sc) in crafts.iter().enumerate() {
        let of = if crafts.len() > 1 { format!(" ({} of {})", k + 1, crafts.len()) } else { String::new() };
        send(Reply::Status(format!("asking upstream about the orbit of {}{of}", sc.name)));
        for done in library::refresh_orbit(store, sc, in_use, clock, when) {
            asked += usize::from(done.outcome.checked);
            if let Some(why) = &done.outcome.error {
                failed.push(format!("{}: orbit not refreshed, the old one is in use: {}", sc.name, brief(why)));
            }
            if done.outcome.refetched.is_empty() {
                continue;
            }
            // (the numbers first: the status bar has room for some forty characters)
            revised.push(match done.moved {
                Some(m) => format!("{} moved {:.3} km · {:.4}″", sc.slug, m.distance / 1e3, m.angle / ARCSEC),
                None => format!("{} ({} files)", sc.slug, done.outcome.refetched.len()),
            });
        }
    }
    let news = match (revised.len(), asked) {
        // (in passing, an orbit that is the one upstream has is no news: the card says when it was asked)
        (0, n) if n == 0 || when == When::Policy => String::new(),
        (0, 1) if crafts.len() == 1 => format!("the orbit of {} is the one upstream has", crafts[0].name),
        (0, n) => format!("{n} orbits asked about: none was revised"),
        (1, _) => format!("{}: its orbit was revised and fetched again", revised[0]),
        (n, _) => format!("{}: {n} orbits were revised and fetched again", revised.join("; ")),
    };
    let more = if failed.len() > 1 { format!(" (and {} more)", failed.len() - 1) } else { String::new() };
    let failed = failed.first().map(|why| format!("{why}{more}"));
    if !news.is_empty() || failed.is_some() {
        send(Reply::Refreshed { news, failed });
    }
    !revised.is_empty()
}

/// A coarse Horizons table of `sc` for the span, as a spacecraft of its own name.
fn coarse(store: &Store, sc: &Spacecraft, (t0, t1): (Epoch<Utc>, Epoch<Utc>)) -> Option<SpacecraftConfig> {
    let (id, rel) = library::coarse_table(store, sc, t0, t1, FLEET_STEP).ok()?;
    Some(SpacecraftConfig { name: format!("{}~", sc.slug), id: Some(id), horizons: Some(rel), ..Default::default() })
}

impl Worker {
    /// A worker on the store at `data_dir` (else `$DOPPIO_DATA`, else `~/.doppio`). `offline`: nothing is fetched
    /// (`--offline`, or the `auto_update` setting switched off); `extrapolate`: the setting of that name.
    pub fn new(data_dir: Option<PathBuf>, offline: bool, extrapolate: bool) -> Worker {
        let mut store = match data_dir {
            Some(dir) => Some(Store::at(dir)),
            None => Store::open().ok(),
        };
        if let Some(store) = &mut store {
            store.offline |= offline;
        }
        let library = library::spacecraft().unwrap_or_default();
        let catalog = StationCatalog::builtin().ok();
        Worker {
            store,
            library,
            catalog,
            day: None,
            done: None,
            fleet: None,
            planned: None,
            checked: None,
            extrapolate,
            kept: None,
            refreshed: 0,
        }
    }

    /// When upstream is asked whether an orbit was revised (the `orbit_refresh` setting).
    pub fn orbit_refresh(mut self, policy: Refresh) -> Worker {
        if let Some(store) = &mut self.store {
            store.orbit_refresh = policy;
        }
        self
    }

    /// The library as far as the store has it (fetched when it is online): the Horizons index, the planner station
    /// catalogue and the calibrators.
    pub fn library(&mut self) -> Reply {
        let (mut infos, mut calibrators, mut notes) = (vec![], vec![], vec![]);
        match &self.store {
            None => notes.push("no data store: the curated library and the built-in stations only".to_string()),
            Some(store) => {
                match library::all_spacecraft(store) {
                    Ok(all) => self.library = all,
                    Err(_) => notes.push("the Horizons index is not in the store: curated spacecraft only".into()),
                }
                match library::station_infos(store) {
                    Ok(list) => infos = list,
                    Err(_) => notes.push(
                        "the planner station catalogue is not in the store: no networks, limits or catalogue SEFDs"
                            .into(),
                    ),
                }
                match library::calibrators(store) {
                    Ok(list) => calibrators = list,
                    Err(_) => notes.push("the calibrator catalogue (RFC) is not in the store".into()),
                }
                if !notes.is_empty() {
                    notes.push("`doppio data fetch plan` fetches them".into());
                }
            }
        }
        Reply::Library { spacecraft: self.library.clone(), infos, calibrators, notes }
    }

    /// Headless use: serves what `app` asks for, here and now, until it asks for nothing more.
    pub fn settle(&mut self, app: &mut crate::app::App) {
        while let Some((serial, request)) = app.explore.as_mut().and_then(|e| e.request.take()) {
            let mut replies = vec![];
            self.serve(&request, &mut |reply| replies.push(reply), &mut || false);
            replies.push(Reply::Done(serial));
            replies.into_iter().for_each(|reply| app.apply(Msg::Explore(reply)));
        }
    }

    /// Answers `req`: replies go out through `send` as they are ready; `newer` says that a newer request waits
    /// (downloads for the station sky then stop and resume with a later request).
    pub fn serve(&mut self, req: &Request, send: &mut dyn FnMut(Reply), newer: &mut dyn FnMut() -> bool) {
        let (Some(store), Some(catalog)) = (&self.store, &self.catalog) else {
            return send(Reply::Problem {
                error: "there is no data store: no ephemeris to compute positions from".into(),
                hint: "set DOPPIO_DATA or --data-dir and run `doppio data fetch plan` once with the network".into(),
            });
        };
        // `r` / `R`: upstream is asked now, about the selected spacecraft or every one the store has an orbit of
        if let Some((count, all)) = req.refresh.filter(|r| r.0 != self.refreshed) {
            self.refreshed = count;
            let wanted = |sc: &&Spacecraft| if all { library::orbit_in_store(store, sc) } else { sc.slug == req.craft };
            let crafts: Vec<&Spacecraft> = self.library.iter().filter(wanted).collect();
            if freshen(store, &crafts, req.at.0, When::Now, send) {
                // what was fetched again is read again
                (self.day, self.done, self.fleet, self.planned, self.checked) = (None, None, None, None, None);
            }
        }
        // the Plan tab first: it waits for nothing else
        if let Some(ask) = req.plan.as_ref().filter(|ask| self.planned.as_ref() != Some(*ask)) {
            let reply = observing_plan(store, &self.library, ask, self.extrapolate, send);
            send(Reply::Plan(reply.map(|plan| Box::new(Outcome::new(plan)))));
            self.planned = Some(ask.clone());
        }
        // what the planner makes of a proposal, to put beside what its proposer claims
        if let Some(check) = req.check.as_ref().filter(|check| self.checked.as_ref() != Some(*check)) {
            let reply = observing_plan(store, &self.library, &check.1, self.extrapolate, send);
            send(Reply::Checked(check.0.clone(), Box::new(check.1.clone()), reply.map(Box::new)));
            self.checked = Some(check.clone());
        }
        let (t0, t1) = span(req.day);
        let date = &utc_string(unix(t0))[..10];
        if self.day.as_ref().is_none_or(|d| d.day != req.day) {
            (self.day, self.done, self.fleet) = (None, None, None);
            send(Reply::Status(format!("ephemerides and Earth orientation for {date}")));
            match context(store, vec![], t0, t1) {
                Ok((ctx, notes)) => {
                    let (fine, coarse) = (BTreeMap::new(), BTreeMap::new());
                    self.day = Some(Day { day: req.day, ctx, notes, fine, coarse, names: vec![] });
                }
                Err(e) => {
                    let hint = if store.offline {
                        "run crema once online (no --offline, no DOPPIO_OFFLINE, auto_update on): it fetches leap \
                         seconds, the planetary ephemeris and Earth orientation into the data store"
                    } else {
                        "the data store could not be completed over the network"
                    };
                    return send(Reply::Problem { error: brief(e), hint: hint.into() });
                }
            }
        }
        let Some(day) = self.day.as_mut() else { return };

        // the selected spacecraft
        let craft = self.library.iter().find(|sc| sc.slug == req.craft);
        if let Some(sc) = craft.filter(|sc| !day.fine.contains_key(&sc.slug)) {
            // ponytail: an orbit that could not be had stays unavailable for the day (a restart asks again)
            let resolved = resolve(store, sc, (t0, t1), self.extrapolate, send);
            day.fine.insert(sc.slug.clone(), resolved);
            if let Err(e) = day.rebuild(store) {
                day.fine.insert(sc.slug.clone(), Err(brief(e)));
            }
        }
        let same = |done: &Request| done.craft == req.craft && done.array == req.array && done.uv == req.uv;
        if !self.done.as_ref().is_some_and(same) {
            if let Some(sc) = craft {
                send(Reply::Status(format!("{} on {date}: geocentre and {} stations", sc.name, req.array.len())));
            }
            send(Reply::Track(Box::new(track(day, store, catalog, req, craft))));
        }
        // the orbit that is on screen is kept fresh: once for a spacecraft and a day here, and upstream is asked
        // as the policy of the store says (the track above did not wait for it)
        // ponytail: the selected spacecraft only. The coarse tables of the views that show the whole library
        // live ten days and place a spacecraft to a fraction of a degree; `R` asks about all of them.
        let key = (req.craft.clone(), req.day);
        if let Some(sc) = craft.filter(|_| !store.offline && self.kept.as_ref() != Some(&key)) {
            self.kept = Some(key);
            if freshen(store, &[sc], req.at.0, When::Policy, send) {
                (self.day, self.done, self.fleet, self.planned, self.checked) = (None, None, None, None, None);
                return self.serve(req, send, newer);
            }
        }

        // the sky of the selected station with everything the library has an orbit for
        if req.fleet
            && !(self.fleet == Some(req.day)
                && self.done.as_ref().is_some_and(|d| d.fleet && d.site == req.site && d.craft == req.craft))
        {
            let twin = offline(store);
            let has = |day: &Day, sc: &Spacecraft| {
                matches!(day.fine.get(&sc.slug), Some(Ok(_))) || day.coarse.contains_key(&sc.slug)
            };
            // candidates: the curated spacecraft, and whatever else has Horizons files in the store
            let known =
                |sc: &Spacecraft| sc.curated || store.root().join(format!("horizons/sc{}", sc.naif_id.abs())).is_dir();
            let mut missing = vec![];
            for sc in self.library.iter().filter(|sc| known(sc)) {
                if has(day, sc) {
                    continue;
                }
                if let Ok(orbit) = library::orbit(&twin, sc, t0, t1) {
                    day.fine
                        .insert(sc.slug.clone(), Ok(Found { source: orbit.source, config: orbit.config, from: None }));
                } else if let Some(config) = coarse(&twin, sc, (t0, t1)) {
                    day.coarse.insert(sc.slug.clone(), config);
                } else if sc.curated {
                    missing.push(sc);
                }
            }
            let _ = day.rebuild(store);
            let fetching = if store.offline { 0 } else { missing.len() };
            send(Reply::Dome(dome(day, catalog, req, &self.library, missing.len(), fetching)));
            send(Reply::Fleet(fleet(day, &self.library)));
            let mut complete = true;
            for (k, sc) in missing.iter().enumerate().take(fetching) {
                if newer() {
                    complete = false;
                    break;
                }
                send(Reply::Status(format!("fetching a coarse orbit of {} ({} of {})", sc.name, k + 1, missing.len())));
                if let Some(config) = coarse(store, sc, (t0, t1)) {
                    day.coarse.insert(sc.slug.clone(), config);
                }
                // the sky fills in as the orbits arrive, six at a time
                if (k + 1) % 6 == 0 || k + 1 == missing.len() {
                    let _ = day.rebuild(store);
                    let left = missing[k + 1..].len();
                    let absent = missing.iter().filter(|sc| !has(day, sc)).count();
                    send(Reply::Dome(dome(day, catalog, req, &self.library, absent, left)));
                    send(Reply::Fleet(fleet(day, &self.library)));
                }
            }
            self.fleet = complete.then_some(req.day);
        }
        self.done = Some(req.clone());
    }
}

/// The observing plan for `ask`, or (what the planner said, what to do about it). The orbit is found as for the
/// track (what the store has, else Horizons before a mission's kernels) and handed to the planner, which builds
/// its own planning context for the range and reads the catalogues.
fn observing_plan(
    store: &Store,
    library: &[Spacecraft],
    ask: &doppio::plan::Request,
    extrapolate: bool,
    send: &mut dyn FnMut(Reply),
) -> std::result::Result<doppio::plan::ObservingPlan, (String, String)> {
    let offline = |what: &str| match store.offline {
        true => format!("run crema once online (no --offline, auto_update on): it fetches {what}"),
        false => "the data store could not be completed over the network".to_string(),
    };
    let sc = library.iter().find(|sc| sc.slug == ask.spacecraft).ok_or_else(|| {
        (format!("{} is not in the library", ask.spacecraft), "choose a spacecraft on the Spacecraft tab".to_string())
    })?;
    send(Reply::Status(format!("planning {} with {} stations", sc.name, ask.stations.len())));
    // (what is shown may be passed on: no path of someone's data store in it)
    let tidy = |text: String| text.replace(&*store.root().to_string_lossy(), "the data store");
    // (an extrapolated orbit says so in the notes of the plan: `library::planning_context` sees to that)
    let found = resolve(store, sc, (ask.from, ask.to), extrapolate, send)
        .map_err(|why| (tidy(why), offline(&format!("the orbit of {} for this range", sc.name))))?;
    let config = Config { spacecraft: vec![found.config], ..Config::default() };
    let (_, mut plan) = doppio::plan_observation(config, store, ask).map_err(|e| {
        let missing = matches!(&e, doppio::doppio_core::Error::Missing(m) if m.contains("data store"));
        let hint = match missing {
            true => offline("ephemerides and Earth orientation (`doppio data fetch plan core`)"),
            false => "change the request: the array, the range or the limits".to_string(),
        };
        (tidy(brief(e)), hint)
    })?;
    plan.orbit_source = found.source;
    Ok(plan)
}

/// The thread of the worker: the library first, then the latest request, again and again.
pub fn run(mut worker: Worker, requests: Receiver<(u64, Request)>, tx: Sender<Msg>) {
    let _ = tx.send(Msg::Explore(worker.library()));
    let mut waiting: Option<(u64, Request)> = None;
    loop {
        let Some((serial, req)) = waiting.take().or_else(|| requests.recv().ok()) else { return };
        // only the latest request counts
        let (serial, req) = requests.try_iter().last().unwrap_or((serial, req));
        let mut newer = || {
            waiting = waiting.take().or_else(|| requests.try_iter().last());
            waiting.is_some()
        };
        let mut send = |reply| drop(tx.send(Msg::Explore(reply)));
        worker.serve(&req, &mut send, &mut newer);
        if tx.send(Msg::Explore(Reply::Done(serial))).is_err() {
            return; // the interface is gone
        }
    }
}

/// The series of one day: the bodies, the spacecraft from the geocentre, and the spacecraft from every station of
/// the array.
fn track(day: &Day, store: &Store, catalog: &StationCatalog, req: &Request, sc: Option<&Spacecraft>) -> Track {
    let (ctx, t0) = (&day.ctx, span(day.day).0);
    let (eph, earth, geo) = (ctx.ephemeris(), ctx.earth_orientation(), ctx.geocentre());
    let tdb = |utc: Epoch<Utc>| eph.tdb(utc.to_tt());
    let coarse_n = (DAYS_AHEAD * 86_400.0 / COARSE) as usize + 1;
    let at = |k: usize, step: f64| t0.shift(k as f64 * step);
    let ecl = |v: Vec3| eq2ecl(v);
    let sun_at = |utc: Epoch<Utc>| eph.state(Naif::SUN, tdb(utc));

    // Sun, planets and the Moon
    let (mut sun_lon, mut sun_lat) = (vec![], vec![]);
    let mut bodies = vec![];
    for (name, target, _, parent) in BODIES {
        let Ok(Aim::Body { worldline, .. }) = ctx.target(target) else { continue };
        let aim = Aim::Body { name: name.into(), worldline: worldline.clone() };
        let mut body = BodyTrack { name, ra: vec![], dec: vec![], helio: vec![], orbit: vec![] };
        for k in 0..coarse_n {
            let utc = at(k, COARSE);
            let helio = worldline.state(tdb(utc)).and_then(|s| Ok(ecl(s.pos - sun_at(utc)?.pos)));
            body.helio.push(helio.unwrap_or([f64::NAN; 3]));
            if name == "Earth" {
                continue;
            }
            let (ra, dec) = ctx.pointing(&geo, &aim, utc, false).map_or((f64::NAN, f64::NAN), |p| (p.ra, p.dec));
            body.ra.push(ra);
            body.dec.push(dec);
            if name == "Sun" {
                let ground =
                    earth.rotation(utc.to_tt()).map(|r| (r.m.transpose() * Vec3::from_lon_lat(ra, dec)).to_lon_lat());
                let (lon, lat) = ground.unwrap_or((f64::NAN, f64::NAN));
                sun_lon.push(lon);
                sun_lat.push(lat);
            }
        }
        // the osculating orbit about the Sun (the Moon: about the Earth) at the start of the day
        let centre = if parent == 0 { Naif::SUN } else { Naif::EARTH };
        if let (Ok(s), Ok(c), Ok(mu)) = (worldline.state(tdb(t0)), eph.state(centre, tdb(t0)), eph.gm(centre))
            && name != "Sun"
        {
            body.orbit = osculating(s.pos - c.pos, s.vel - c.vel, mu, 720);
        }
        bodies.push(body);
    }

    let mut track = Track {
        day: day.day,
        slug: req.craft.clone(),
        t0: unix(t0),
        notes: day.notes.clone(),
        bodies,
        sun_lon,
        sun_lat,
        craft: Err(("no spacecraft is selected".into(), String::new())),
        last: None,
        stations: vec![],
    };
    let Some(sc) = sc else { return track };
    let found = match day.fine.get(&sc.slug) {
        Some(Ok(found)) => found.clone(),
        other => {
            let why = other.and_then(|r| r.as_ref().err()).cloned().unwrap_or_default();
            let hint = if store.offline {
                format!("run crema once online (no --offline, auto_update on): it fetches the orbit of {}", sc.name)
            } else {
                "no source of the library entry delivered an orbit for this day".to_string()
            };
            track.craft = Err((why, hint));
            // where it was last known to be
            track.last = library::last_state(store, sc, t0).ok().map(|last| LastSeen {
                unix: unix(last.utc),
                source: last.source,
                helio: eq2ecl(last.helio),
                about: last.bound.name,
            });
            return track;
        }
    };
    let Ok(Aim::Body { worldline, .. }) = ctx.target(&sc.slug) else { return track };
    let aim = Aim::Body { name: sc.slug.clone(), worldline: worldline.clone() };

    // from the geocentre, every minute of the day
    let fine = |k: usize| -> Result<[f64; 6]> {
        let utc = at(k, FINE);
        let point = ctx.pointing(&geo, &aim, utc, false)?;
        let light_time = point.light_time.unwrap_or(0.0);
        let t = tdb(utc);
        let (here, sent) = (eph.state(Naif::EARTH, t)?, worldline.state(t - light_time)?);
        let r = sent.pos - here.pos;
        let k = r.unit();
        // as `real.rs`: d(range)/dt for a retarded emitter
        let rate = k.dot(sent.vel - here.vel) / (1.0 + k.dot(sent.vel) / C);
        let ratio = ctx.doppler(&geo, &aim, &Link::OneWay { frequency: 1.0 }, utc, None)?.ratio;
        Ok([r.norm(), rate, light_time, point.ra, point.dec, ratio - 1.0])
    };
    let n = (86_400.0 / FINE) as usize + 1;
    let rows = par_map(n, |k| Ok(fine(k).unwrap_or([f64::NAN; 6]))).unwrap_or_default();
    let column = |j: usize| rows.iter().map(|r| r[j]).collect::<Vec<f64>>();
    // the body it is bound to and the two-body orbit through its state, at 0 h (else at noon)
    let bound = [0.0, 43_200.0].iter().find_map(|dt| {
        let t = tdb(t0.shift(*dt));
        library::bound_to(&**eph, worldline.state(t).ok()?, t).ok()
    });
    let near = |k: usize| -> Result<V3> {
        let (t, body) = (tdb(at(k, FINE)), bound.map_or(Naif::SUN, |b| b.body));
        Ok(ecl(worldline.state(t)?.pos - eph.state(body, t)?.pos))
    };
    let orbits = bound.is_some_and(|b| b.name != "Sun");
    let mut craft = CraftTrack {
        source: found.source,
        near: if orbits { (0..n).map(|k| near(k).unwrap_or([f64::NAN; 3])).collect() } else { vec![] },
        about: bound.map_or("Sun", |b| b.name),
        conic: bound.map_or(vec![], |b| conic(b.state.pos, b.state.vel, b.mu, 360, 400.0 * AU)),
        period: bound.and_then(|b| b.period()),
        extrapolated: found.from,
        fresh: library::freshness(store, &found.config),
        coverage: None,
        range: column(0),
        range_rate: column(1),
        light_time: column(2),
        ra: column(3),
        dec: column(4),
        doppler: column(5),
        ra_c: vec![],
        dec_c: vec![],
        helio: vec![],
        geo: vec![],
    };
    // the days ahead, as far as the ephemeris reaches
    for k in 0..coarse_n {
        let utc = at(k, COARSE);
        let state = || -> Result<(f64, f64, Vec3, Vec3)> {
            let point = ctx.pointing(&geo, &aim, utc, false)?;
            let (s, t) = (worldline.state(tdb(utc))?, tdb(utc));
            Ok((point.ra, point.dec, s.pos - eph.state(Naif::SUN, t)?.pos, s.pos - eph.state(Naif::EARTH, t)?.pos))
        };
        let Ok((ra, dec, helio, geo)) = state() else { break };
        craft.ra_c.push(ra);
        craft.dec_c.push(dec);
        craft.helio.push(ecl(helio));
        craft.geo.push(ecl(geo));
    }
    // what Horizons has of it, where the store knows (two small requests a day when it is online)
    let id = sc.ephemeris.iter().find_map(|t| t.strip_prefix("horizons:")?.parse::<i32>().ok());
    let date = |t: Epoch<doppio::doppio_core::Tdb>| {
        let (y, m, d) = t.ymd();
        format!("{y:04}-{m:02}-{d:02}")
    };
    craft.coverage = id.and_then(|id| horizons::coverage(store, id).ok()).map(|(a, b)| (date(a), date(b)));
    track.craft = Ok(craft);

    // from the stations of the array, every ten minutes of two days
    let n = (2.0 * 86_400.0 / STATION_STEP) as usize + 1;
    let stations = par_map(req.array.len(), |j| {
        let Some(obs) = catalog.stations().get(req.array[j]).and_then(|st| ctx.observer_for(st.clone()).ok()) else {
            return Ok(None);
        };
        let mut st = StationTrack { site: req.array[j], az: vec![], el: vec![], u: vec![], v: vec![] };
        for k in 0..n {
            let utc = at(k, STATION_STEP);
            let (az, el) = ctx.pointing(&obs, &aim, utc, false).map_or((f64::NAN, f64::NAN), |p| (p.az, p.el));
            st.az.push(az);
            st.el.push(el);
            if req.uv {
                let uvw = ctx.uvw(&geo, &obs, &aim, utc).unwrap_or(Vec3::new(f64::NAN, f64::NAN, f64::NAN));
                st.u.push(uvw.x);
                st.v.push(uvw.y);
            }
        }
        Ok(Some(st))
    });
    track.stations = stations.unwrap_or_default().into_iter().flatten().collect();
    track
}

/// Where every spacecraft the context holds a real orbit for is, from the Sun.
fn fleet(day: &Day, library: &[Spacecraft]) -> Fleet {
    let (ctx, t0) = (&day.ctx, span(day.day).0);
    let eph = ctx.ephemeris();
    let n = (86_400.0 / COARSE) as usize + 1;
    let guessed = |slug: &str| matches!(day.fine.get(slug), Some(Ok(found)) if found.from.is_some());
    let place = |sc: &Spacecraft| {
        let name = day.names.iter().find(|n| **n == sc.slug || **n == format!("{}~", sc.slug))?;
        let Ok(Aim::Body { worldline, .. }) = ctx.target(name) else { return None };
        let at = |k: usize| -> Result<V3> {
            let t = eph.tdb(t0.shift(k as f64 * COARSE).to_tt());
            Ok(eq2ecl(worldline.state(t)?.pos - eph.state(Naif::SUN, t)?.pos))
        };
        let helio: Vec<V3> = (0..n).map(|k| at(k).unwrap_or([f64::NAN; 3])).collect();
        helio.iter().any(|p| p[0].is_finite()).then(|| (sc.slug.clone(), helio))
    };
    let craft = library.iter().filter(|sc| !guessed(&sc.slug)).filter_map(place).collect();
    Fleet { day: day.day, t0: unix(t0), craft }
}

/// The sky of the selected station: Sun, Moon, planets and every spacecraft the context holds.
fn dome(
    day: &Day,
    catalog: &StationCatalog,
    req: &Request,
    library: &[Spacecraft],
    missing: usize,
    fetching: usize,
) -> Dome {
    let (ctx, t0) = (&day.ctx, span(day.day).0);
    let mut dome = Dome { day: day.day, site: req.site, t0: unix(t0), objects: vec![], missing, fetching };
    let Some(obs) = catalog.stations().get(req.site).and_then(|st| ctx.observer_for(st.clone()).ok()) else {
        return dome;
    };
    let bodies = BODIES.iter().filter(|b| b.0 != "Earth").map(|b| (b.0.to_string(), b.1.to_string(), b.2));
    let craft = library.iter().filter_map(|sc| {
        let name = day.names.iter().find(|n| **n == sc.slug || **n == format!("{}~", sc.slug))?;
        Some((sc.slug.clone(), name.clone(), Kind::Craft))
    });
    let all: Vec<(String, String, Kind)> = bodies.chain(craft).collect();
    let n = (86_400.0 / COARSE) as usize + 1;
    let objects = par_map(all.len(), |j| {
        let (label, target, kind) = all[j].clone();
        let Ok(aim) = ctx.target(&target) else { return Ok(None) };
        let point = |k: usize| ctx.pointing(&obs, &aim, t0.shift(k as f64 * COARSE), false);
        let (az, el) = (0..n).map(|k| point(k).map_or((f64::NAN, f64::NAN), |p| (p.az, p.el))).unzip();
        Ok(Some(DomeObject { label, kind, az, el }))
    });
    dome.objects = objects.unwrap_or_default().into_iter().flatten().collect();
    dome
}
