//! The library under an explore / planning front end: what there is to observe, with what, and
//! against which calibrators, before any experiment file exists.
//!
//! * Spacecraft: [`spacecraft`] is the curated table `data/spacecraft.toml` (deep-space missions
//!   with their radio parameters, every value with its source); [`all_spacecraft`] adds every
//!   other spacecraft JPL Horizons has a trajectory for. [`orbit`] turns an entry and a UTC span
//!   into the [`SpacecraftConfig`] the pipeline loads: kernels of the ESA SPICE Service, or a
//!   Horizons vector table fetched for that span.
//! * Calibrators: [`calibrators`] is the Radio Fundamental Catalogue with flux densities
//!   (positions from ICRF3 where a source is in both); search it with [`cone_search`].
//! * Stations: [`station_infos`] is the planning metadata (dish, networks, mount limits, slew
//!   rates, SEFD per band) of the antennas an external catalogue covers; [`plan_stations`]
//!   attaches it to the stations of a catalogue and adds the dish diameter, so that every
//!   station with a known dish has an SEFD: the catalogue's, or an estimate flagged as one.
//! * [`planning_context`]: a [`Context`] for any date, including dates no Earth-orientation
//!   product or leap-second announcement reaches yet, with what had to be assumed spelled out in
//!   [`PlanningGrade`] and in the provenance of everything computed from it.
//! * Beyond the end of an orbit: [`last_state`] is the real state nearest to a date no source
//!   reaches, [`extrapolate`] its two-body continuation as an orbit the pipeline loads. Such an
//!   orbit says what it is wherever it goes: in its file, in [`Orbit::notes`], and through
//!   [`planning_context`] in the provenance of everything computed from it.
//!
//! * Fresh orbits: an orbit of the store that reaches into predicted time is one answer of one
//!   day. [`orbit`] keeps what it hands out fresh in passing (the policy of the store, once a day
//!   by default: `doppio_data::orbits`), [`refresh_orbit`] does it on demand and says how far the
//!   orbit moved, [`freshness`] is what a card shows, and the revision an orbit is from goes into
//!   the provenance of everything a [`planning_context`] computes ([`record_orbits`] for any
//!   other context).
//!
//! Downloads (all through the data store, pack `plan` of `doppio data fetch`): the Horizons
//! major-body list, the RFC catalogue, the EVN Observation Planner station catalogue and
//! finals2000A; Horizons vector tables are fetched per request.

use std::collections::BTreeMap;
use std::f64::consts::TAU;
use std::fmt::Write as _;

use doppio_core::{Body, Ephemeris, Epoch, Error, Result, State, Tdb, Utc, Vec3};
use doppio_data::catalogs::{planner_stations, rfc};
use doppio_data::eop::{C04Series, c04, finals_all, leap_seconds};
use doppio_data::orbits::{self, Ledger, Outcome, Shift, When};
use doppio_data::{LeapSeconds, Resource, Store, esa, horizons, parse_leap_seconds};
use doppio_earth::{EopKind, EopSeries};
use doppio_ephem::two_body;
use doppio_station::{SourceCatalog, Station, StationCatalog, planning};
use serde::Deserialize;

pub use doppio_data::horizons::HorizonsBody;
pub use doppio_station::planning::{Sefd, StationInfo, join as join_stations};
pub use doppio_station::rfc::{Band, Calibrator, Flux, cone_search};

use crate::config::{Config, IonosphereModel, SpacecraftConfig, TroposphereModel};
use crate::context::Context;

/// The curated spacecraft table, compiled for doppio from public pages of JPL Horizons, the PDS
/// and the DSN; every technical value names its source in the file (see also `REFERENCES.md`).
const SPACECRAFT_TOML: &str = include_str!("../data/spacecraft.toml");
/// Fields of a `[[spacecraft]]` entry that must name their source.
const SOURCED: [&str; 6] = ["mass_kg", "bus_m", "hga_m", "bands", "downlink_hz", "turnaround"];
/// Rows of a Horizons table that [`orbit`] asks for at most: beyond ten days it widens the step.
const HORIZONS_ROWS: f64 = 20_000.0;

/// Is the mission still flying?
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Status {
    Active,
    /// The source reports the end of the mission.
    Ended,
    /// Not declared over, but silent.
    NoContact,
    /// Not curated: Horizons lists the object, nothing more is known here.
    #[default]
    Unknown,
}

/// A spacecraft of the library. For curated entries every field comes from `spacecraft.toml`
/// (schema in its header); for the rest of the Horizons index only the names and the id are set.
/// A technical field that is `None` / empty is unknown, never zero.
#[derive(Clone, Debug, Default, PartialEq, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Spacecraft {
    /// Short name for command lines and configurations (`mex`, `juice`).
    pub slug: String,
    pub name: String,
    /// NAIF / Horizons id (negative).
    pub naif_id: i32,
    pub agency: String,
    /// ISO date (`2023-04-14`), or year and month.
    pub launch: String,
    pub status: Status,
    /// Where it is: `orbiting Mars`, `cruise to Jupiter (arrival July 2031)`.
    pub location: String,
    /// Orbit sources in order of preference: `esa:<MISSION>`, `horizons:<id>`.
    pub ephemeris: Vec<String>,
    /// Mass [kg] and which mass that is (`launch`, `dry`, ...).
    pub mass_kg: Option<f64>,
    pub mass_kind: Option<String>,
    /// Body dimensions [m], as many as the source gives.
    pub bus_m: Vec<f64>,
    /// Diameter of the high-gain antenna [m].
    pub hga_m: Option<f64>,
    /// Downlink bands: `S`, `X`, `Ka`.
    pub bands: Vec<String>,
    /// Downlink carrier frequency [Hz] per band (keys `s`, `x`, `ka`), where a document gives it.
    pub downlink_hz: BTreeMap<String, f64>,
    /// Coherent turn-around ratios `[downlink, uplink]`, keyed by uplink then downlink band
    /// (`xx`, `sx`, `xs`, `ss`).
    pub turnaround: BTreeMap<String, [u32; 2]>,
    /// VLBI / PRIDE / radio-science history.
    pub radio: Option<String>,
    /// Field name -> URL of the document the value was read from.
    pub sources: BTreeMap<String, String>,
    /// COSPAR designation and other names from the Horizons index ([`all_spacecraft`] only).
    #[serde(skip)]
    pub designation: String,
    #[serde(skip)]
    pub aliases: String,
    /// From `spacecraft.toml` (else: a bare row of the Horizons index).
    #[serde(skip)]
    pub curated: bool,
}

impl Spacecraft {
    /// The documented downlink carrier [Hz] in `band` (`"X"`, any case), if one is on record;
    /// [`band_centre`] gives a nominal value otherwise.
    pub fn downlink(&self, band: &str) -> Option<f64> {
        self.downlink_hz.get(&band.to_ascii_lowercase()).copied()
    }

    /// The coherent turn-around ratio (downlink / uplink frequency) for an uplink and a downlink
    /// band, if a document of the mission states it.
    pub fn turnaround_ratio(&self, uplink: &str, downlink: &str) -> Option<f64> {
        let [down, up] = *self.turnaround.get(&format!("{uplink}{downlink}").to_ascii_lowercase())?;
        Some(f64::from(down) / f64::from(up))
    }
}

/// Centre of the deep-space downlink allocation of a band [Hz]: S 2290-2300 MHz, X 8400-8450
/// MHz, Ka 31800-32300 MHz (DSN 810-005, module 201, Rev. E, table of frequency allocations,
/// <https://deepspace.jpl.nasa.gov/dsndocs/810-005/201/201E.pdf>). A nominal frequency for
/// planning when the carrier of a spacecraft is not on record.
pub fn band_centre(band: &str) -> Option<f64> {
    match band.to_ascii_lowercase().as_str() {
        "s" => Some(2295e6),
        "x" => Some(8425e6),
        "ka" => Some(32_050e6),
        _ => None,
    }
}

/// The curated spacecraft table (`crates/doppio/data/spacecraft.toml`), in file order.
pub fn spacecraft() -> Result<Vec<Spacecraft>> {
    #[derive(Deserialize)]
    struct File {
        spacecraft: Vec<Spacecraft>,
    }
    let bad = |d: String| Error::parse("spacecraft.toml", d);
    let mut list = toml::from_str::<File>(SPACECRAFT_TOML).map_err(|e| bad(e.to_string()))?.spacecraft;
    for (i, sc) in list.iter().enumerate() {
        let clash = |o: &Spacecraft| o.slug == sc.slug || o.naif_id == sc.naif_id;
        let named = !sc.slug.is_empty() && !sc.name.is_empty() && sc.naif_id < 0 && !sc.ephemeris.is_empty();
        if !named || list[..i].iter().any(clash) {
            return Err(bad(format!("{:?}: needs a name, a unique slug and id, and an ephemeris", sc.slug)));
        }
        sc.ephemeris.iter().try_for_each(|e| source(e).map(drop))?;
        // a technical value and the document it was read from go together
        let present = [
            sc.mass_kg.is_some(),
            !sc.bus_m.is_empty(),
            sc.hga_m.is_some(),
            !sc.bands.is_empty(),
            !sc.downlink_hz.is_empty(),
            !sc.turnaround.is_empty(),
        ];
        for (field, present) in SOURCED.iter().zip(present) {
            if sc.sources.get(*field).is_some_and(|url| url.starts_with("https://")) != present {
                return Err(bad(format!("{}: {field} and its source go together", sc.slug)));
            }
        }
    }
    list.iter_mut().for_each(|sc| sc.curated = true);
    Ok(list)
}

/// The spacecraft list of JPL Horizons from the data store (fetched when missing or a month old).
pub fn horizons_index(store: &Store) -> Result<Vec<HorizonsBody>> {
    horizons::parse_spacecraft(&read(store, &horizons::major_bodies())?)
}

/// Everything with an ephemeris: the curated entries first (with their Horizons designation and
/// aliases filled in), then every other spacecraft of the Horizons index as a bare entry whose
/// only orbit source is `horizons:<id>` and whose slug is derived from its name.
pub fn all_spacecraft(store: &Store) -> Result<Vec<Spacecraft>> {
    let mut list = spacecraft()?;
    for body in horizons_index(store)? {
        if let Some(sc) = list.iter_mut().find(|sc| sc.naif_id == body.id) {
            (sc.designation, sc.aliases) = (body.designation, body.aliases);
            continue;
        }
        let words = body.name.split(|c: char| !c.is_ascii_alphanumeric()).filter(|w| !w.is_empty());
        let mut slug = words.collect::<Vec<_>>().join("-").to_ascii_lowercase();
        if slug.is_empty() || list.iter().any(|sc| sc.slug == slug) {
            slug = format!("{slug}{}", body.id);
        }
        list.push(Spacecraft {
            slug,
            name: body.name,
            naif_id: body.id,
            ephemeris: vec![format!("horizons:{}", body.id)],
            designation: body.designation,
            aliases: body.aliases,
            ..Default::default()
        });
    }
    Ok(list)
}

/// Find a spacecraft by slug, name, alias or id (`mex`, `Mars Express`, `MEX`, `-41`), ignoring case.
pub fn find_spacecraft<'a>(list: &'a [Spacecraft], name: &str) -> Option<&'a Spacecraft> {
    let name = name.trim();
    let id = name.parse::<i32>().ok();
    let is = |s: &str| s.eq_ignore_ascii_case(name);
    list.iter().find(|sc| is(&sc.slug) || is(&sc.name) || Some(sc.naif_id) == id || sc.aliases.split(' ').any(is))
}

/// One orbit source of a library entry.
enum Source {
    Esa(&'static esa::Mission),
    Horizons(i32),
}

fn source(token: &str) -> Result<Source> {
    let bad = || Error::parse("ephemeris source", format!("{token:?} is neither esa:<MISSION> nor horizons:<id>"));
    match token.split_once(':') {
        Some(("esa", m)) => Ok(Source::Esa(esa::mission(m)?)),
        Some(("horizons", id)) => id.parse().ok().filter(|id| *id < 0).map(Source::Horizons).ok_or_else(bad),
        _ => Err(bad()),
    }
}

/// An orbit the pipeline can load, and how it was obtained.
#[derive(Clone, Debug, PartialEq)]
pub struct Orbit {
    /// Goes into `Config::spacecraft`; the target is then found under the entry's slug.
    pub config: SpacecraftConfig,
    /// The source that delivered: `esa:JUICE`, `horizons:-28`.
    pub source: String,
    /// Why sources of higher preference were passed over, and anything else worth showing.
    pub notes: Vec<String>,
}

/// The orbit of `sc` over the UTC span `[t0, t1]` from the first of its sources that has it.
///
/// * `esa:<MISSION>`: the orbit kernels of the ESA SPICE Service covering the span are selected
///   and fetched (tens to hundreds of MB the first time), as the pipeline itself would.
/// * `horizons:<id>`: a geocentric vector table from JPL Horizons, one request cached per
///   (id, padded span, step), see [`doppio_data::horizons::orbit_table`]. The step is one minute
///   (enough for a low orbiter with the default Hermite interpolation), widened for spans beyond
///   ten days so that a table stays under 20000 rows. A span outside what Horizons has fails
///   with the span it does cover.
///
/// If no source delivers, the error lists the reason for each.
pub fn orbit(store: &Store, sc: &Spacecraft, t0: Epoch<Utc>, t1: Epoch<Utc>) -> Result<Orbit> {
    let mut notes = Vec::new();
    for token in &sc.ephemeris {
        match orbit_from(store, sc, token, t0, t1) {
            Ok(config) => return Ok(Orbit { config, source: token.clone(), notes }),
            Err(e) => notes.push(format!("{token}: {e}")),
        }
    }
    Err(Error::Missing(format!("orbit of {} for {t0} .. {t1}: {}", sc.name, notes.join("; "))))
}

/// As [`orbit`], from one named source (`esa:MEX`, `horizons:-41`) whether or not the entry
/// lists it. A source of another body is refused.
pub fn orbit_from(
    store: &Store,
    sc: &Spacecraft,
    token: &str,
    t0: Epoch<Utc>,
    t1: Epoch<Utc>,
) -> Result<SpacecraftConfig> {
    let config = SpacecraftConfig { name: sc.slug.clone(), id: Some(sc.naif_id), ..Default::default() };
    let provider = source(token)?;
    // the orbit keeps the name of `sc`: that of another body under it would be tracked and planned
    // as `sc`. Another provider for the same body (`horizons:-41` for Mars Express) is fine.
    let body = match provider {
        Source::Esa(mission) => mission.body.0,
        Source::Horizons(id) => id,
    };
    if body != sc.naif_id {
        return Err(Error::parse(
            "ephemeris source",
            format!(
                "{token} is the orbit of NAIF {body}, and {} is {}: its sources are {}",
                sc.name,
                sc.naif_id,
                sc.ephemeris.join(", ")
            ),
        ));
    }
    let config = match provider {
        Source::Esa(mission) => {
            // the pipeline loads kernels from six hours before the span (`LEAD` of context.rs);
            // online, the listing of the mission is asked for again as the policy of the store says
            esa::orbit_spks(store, mission, t0.shift(-6.0 * 3600.0), t1)?;
            SpacecraftConfig { id: Some(mission.body.0), mission: Some(mission.name.to_lowercase()), ..config }
        }
        Source::Horizons(id) => {
            let step = ((t1.since(t0) / 60.0 + 3.0 * 1440.0) / HORIZONS_ROWS).ceil().max(1.0) as u32;
            let rel = match horizons::orbit_table(store, id, t0, t1, step) {
                Ok(path) => path.strip_prefix(store.root()).unwrap_or(&path).to_string_lossy().replace('\\', "/"),
                // not that very table (offline, or the network failed): one of the store that
                // covers the span at least as finely is as good
                Err(e) => cached_table(store, id, t0, t1, step).ok_or(e)?,
            };
            // kept fresh in passing: the tables of this span are fetched again if upstream revised
            // the trajectory since. What that did, or that it failed and the old tables are still
            // there, is in the ledger ([`freshness`]); [`refresh_orbit`] is the same on demand.
            refresh_horizons(store, &sc.slug, id, (t0, t1), t0, When::Policy);
            SpacecraftConfig { id: Some(id), horizons: Some(rel), ..config }
        }
    };
    tidy_extrapolated(store, &sc.slug, Some((t0, t1)));
    Ok(config)
}

/// A store on the same directory with the same switches (a context wants one of its own).
fn twin(store: &Store) -> Store {
    let mut twin = Store::at(store.root());
    (twin.offline, twin.retries, twin.orbit_refresh) = (store.offline, store.retries, store.orbit_refresh);
    twin
}

// ---------------------------------------------------------------------------------------------
// fresh orbits

/// How far a refresh moved an orbit at one moment.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Moved {
    pub at: Epoch<Utc>,
    /// Between the position the old files gave and the one the new files give: the distance [m],
    /// and the angle as seen from the geocentre [rad].
    pub distance: f64,
    pub angle: f64,
}

/// What [`refresh_orbit`] did to the files of one orbit source of a spacecraft.
#[derive(Clone, Debug, PartialEq)]
pub struct Refreshed {
    /// `horizons:-28`, `esa:JUICE`.
    pub source: String,
    /// Whether upstream was asked, the revision it has, the files fetched again or deleted as
    /// superseded, and what failed (then whatever the store had is still there).
    pub outcome: Outcome,
    /// Where files were fetched again: how far that moved the spacecraft at the moment asked
    /// about. `None` also when the old or the new files do not reach that moment, or the store
    /// lacks the planetary ephemeris to read them with.
    pub moved: Option<Moved>,
}

/// Geocentric position [m] of the spacecraft of `config` at `at`, read from the store as the
/// pipeline reads it.
fn geocentric(store: &Store, config: &SpacecraftConfig, at: Epoch<Utc>) -> Result<Vec3> {
    let mut quiet = twin(store);
    quiet.offline = true;
    let ctx = bare_context(&quiet, vec![config.clone()], at)?;
    let line = &ctx.spacecraft.iter().find(|s| s.0 == config.name).ok_or_else(|| Error::Other("no orbit".into()))?.1;
    let tdb = ctx.eph.tdb(at.to_tt());
    Ok(line.state(tdb)?.pos - ctx.eph.state(Body::EARTH, tdb)?.pos)
}

/// How far the files of an orbit source that were just fetched again moved the spacecraft at `at`
/// (`before`: where the old ones had it, `config`: how the new ones load), written into the ledger
/// in `dir` of the store as well.
fn measure(
    store: &Store,
    dir: &str,
    outcome: &Outcome,
    before: Option<Vec3>,
    config: &SpacecraftConfig,
    at: Epoch<Utc>,
) -> Option<Moved> {
    let (old, new) = (before?, geocentric(store, config, at).ok()?);
    let moved = Moved { at, distance: (new - old).norm(), angle: old.unit().cross(new.unit()).norm().asin() };
    let mut ledger = Ledger::load(store, dir);
    let unix = |t: Epoch<Utc>| (f64::from(t.day() - 40_587) * 86_400.0 + t.sec()).max(0.0) as u64;
    let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_secs());
    ledger.moved = Some(Shift {
        fetched_unix: now,
        at_unix: unix(at),
        km: moved.distance / 1e3,
        arcsec: moved.angle / doppio_core::constants::ARCSEC,
        was: outcome.refetched.iter().map(|f| f.1.clone()).find(|was| !was.is_empty()).unwrap_or_default(),
    });
    let _ = ledger.save(store, dir);
    Some(moved)
}

/// The Horizons tables of object `id` (spacecraft `slug`) kept fresh: `doppio_data::orbits::
/// refresh_horizons`, and how far that moved the spacecraft at `at`: by the finest of the tables
/// fetched again that hold that moment, read before and after.
fn refresh_horizons(
    store: &Store,
    slug: &str,
    id: i32,
    in_use: (Epoch<Utc>, Epoch<Utc>),
    at: Epoch<Utc>,
    when: When,
) -> (Outcome, Option<Moved>) {
    let dir = format!("horizons/sc{}", id.unsigned_abs());
    // (name, step, how it loads, where it had the spacecraft)
    let mut look: Option<(String, u32, SpacecraftConfig, Option<Vec3>)> = None;
    let mut last_look = |name: &str| {
        let Some((a, b, step)) = horizons::table_span(name) else { return };
        if a <= tdb_of(at) && tdb_of(at) <= b && look.as_ref().is_none_or(|l| step < l.1) {
            let horizons = Some(format!("{dir}/{name}"));
            let config = SpacecraftConfig { name: slug.to_string(), id: Some(id), horizons, ..Default::default() };
            let before = geocentric(store, &config, at).ok();
            look = Some((name.to_string(), step, config, before));
        }
    };
    let outcome = orbits::refresh_horizons(store, id, (tdb_of(in_use.0), tdb_of(in_use.1)), when, &mut last_look);
    let fetched = |name: &String| outcome.refetched.iter().any(|f| f.0 == *name);
    let moved = look.filter(|l| fetched(&l.0)).and_then(|l| measure(store, &dir, &outcome, l.3, &l.2, at));
    (outcome, moved)
}

/// Ask upstream whether the orbit of `sc` was revised and fetch again what the store holds of it,
/// source by source (a source the store has nothing of is left alone, and so is a missing orbit:
/// that is [`orbit`]'s business).
///
/// * `in_use`: the UTC span being looked at. Horizons tables that overlap it are the ones fetched
///   again, and of those only the ones that reached into predicted time under a revision upstream
///   no longer has ([`When::Force`]: all of them). For the ESA SPICE Service every orbit kernel of
///   the store that the mission's listing has replaced gets its successor.
/// * `at`: the moment for [`Refreshed::moved`] (the clock of whoever asks).
/// * `when`: [`When::Policy`] asks upstream only if the policy of the store says it is time (a
///   source it is not time for is not in the answer); [`When::Now`] asks.
///
/// Nothing gets worse: a new file replaces the old one only after it checked out, and a failure
/// is reported in [`Refreshed::outcome`] with the old files still in place. Two-body tables of
/// [`extrapolate`] that are a day old go as well (they are listed among the deleted files).
pub fn refresh_orbit(
    store: &Store,
    sc: &Spacecraft,
    in_use: (Epoch<Utc>, Epoch<Utc>),
    at: Epoch<Utc>,
    when: When,
) -> Vec<Refreshed> {
    let mut all = Vec::new();
    for token in &sc.ephemeris {
        match source(token) {
            Ok(Source::Horizons(id)) if !cached_tables(store, id).is_empty() => {
                let (outcome, moved) = refresh_horizons(store, &sc.slug, id, in_use, at, when);
                if when != When::Policy || outcome.checked || !outcome.refetched.is_empty() || outcome.error.is_some() {
                    all.push(Refreshed { source: token.clone(), outcome, moved });
                }
            }
            Ok(Source::Esa(m)) if store.root().join("esa").join(m.dir).is_dir() => {
                let dir = format!("esa/{}", m.dir);
                let ledger = Ledger::load(store, &dir);
                if when == When::Policy && !ledger.due_now(store) {
                    continue;
                }
                let (name, mission) = (sc.slug.clone(), Some(m.name.to_lowercase()));
                let config = SpacecraftConfig { name, id: Some(m.body.0), mission, ..Default::default() };
                let before = geocentric(store, &config, at).ok();
                let outcome = esa::refresh_orbit(store, m, None).unwrap_or_else(|e| Outcome {
                    revision: ledger.revision.clone(),
                    error: Some(e.to_string()),
                    ..Default::default()
                });
                let fetched = !outcome.refetched.is_empty();
                let moved = if fetched { measure(store, &dir, &outcome, before, &config, at) } else { None };
                all.push(Refreshed { source: token.clone(), outcome, moved });
            }
            _ => {}
        }
    }
    let gone = tidy_extrapolated(store, &sc.slug, None);
    if let Some(first) = all.first_mut() {
        first.outcome.dropped.extend(gone);
    }
    all
}

/// Does the store hold orbit files of `sc` that [`refresh_orbit`] would look after?
pub fn orbit_in_store(store: &Store, sc: &Spacecraft) -> bool {
    sc.ephemeris.iter().any(|token| match source(token) {
        Ok(Source::Horizons(id)) => !cached_tables(store, id).is_empty(),
        Ok(Source::Esa(m)) => store.root().join("esa").join(m.dir).is_dir(),
        Err(_) => false,
    })
}

/// What the store knows about how fresh the orbit of a spacecraft configuration is.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Freshness {
    /// The upstream revision the orbit was fetched under (JPL Horizons: date of the data sheet and
    /// its digest; ESA SPICE Service: the kernel dataset version). Empty: it was never held
    /// against upstream.
    pub revision: String,
    /// Unix time the orbit file was fetched; 0: not known (a file placed by hand, kernels).
    pub fetched_unix: u64,
    /// It reaches into predicted time (or upstream does not say where the prediction begins): a
    /// later revision replaces it.
    pub predicted: bool,
    /// When upstream was last asked (Unix time; 0: never), the revision it had then, and what
    /// failed last: asking, or fetching the orbit again.
    pub checked_unix: u64,
    pub upstream: String,
    pub error: Option<String>,
    /// What the last refresh that fetched files of this source again did to the orbit.
    pub moved: Option<Shift>,
}

/// [`Freshness`] of the orbit `config` names, if it is a Horizons table of the store or the
/// kernels of an ESA mission (anything else has no upstream to be held against).
pub fn freshness(store: &Store, config: &SpacecraftConfig) -> Option<Freshness> {
    let of = |ledger: Ledger| Freshness {
        checked_unix: ledger.checked_unix,
        upstream: ledger.revision,
        error: ledger.error,
        moved: ledger.moved,
        ..Default::default()
    };
    if let Some((dir, name)) =
        config.horizons.as_ref().and_then(|rel| rel.rsplit_once('/')).filter(|d| d.0.starts_with("horizons/"))
    {
        let ledger = Ledger::load(store, dir);
        let record = ledger.tables.get(name).cloned();
        let fetched = || {
            store
                .list()
                .ok()?
                .into_iter()
                .find(|c| c.entry.path == format!("{dir}/{name}"))
                .map(|c| c.entry.fetched_unix)
        };
        return Some(match record {
            Some(t) => {
                Freshness { revision: t.revision, fetched_unix: t.fetched_unix, predicted: t.predicted, ..of(ledger) }
            }
            None => Freshness { fetched_unix: fetched().unwrap_or(0), predicted: true, ..of(ledger) },
        });
    }
    let mission = esa::mission(config.mission.as_ref()?).ok()?;
    let ledger = Ledger::load(store, &format!("esa/{}", mission.dir));
    Some(Freshness { revision: ledger.revision.clone(), predicted: true, ..of(ledger) })
}

/// `2026-11-24T14:05:00Z` of a Unix time.
fn utc_stamp(unix: u64) -> String {
    let t = Epoch::<Utc>::new(40_587 + (unix / 86_400) as i32, (unix % 86_400) as f64);
    let ((y, mo, d), (h, mi, s)) = (t.ymd(), t.hms());
    format!("{y:04}-{mo:02}-{d:02}T{h:02}:{mi:02}:{s:02.0}Z")
}

/// One line per spacecraft of `config` whose orbit has an upstream: the file or mission, the
/// revision it is from, when it was fetched and when upstream was last asked.
pub fn orbit_notes(config: &Config, store: &Store) -> Vec<String> {
    let note = |sc: &SpacecraftConfig| {
        let f = freshness(store, sc)?;
        let what = match (&sc.horizons, &sc.mission) {
            (Some(rel), _) => format!("{rel}, JPL Horizons revision"),
            // (not "dataset": the planner puts "the data store" for the path of a store, which may be `data`)
            (_, Some(m)) => format!("ESA SPICE Service kernels of {}, release", m.to_uppercase()),
            _ => return None,
        };
        let revision = if f.revision.is_empty() { "not known" } else { &f.revision };
        let when = |unix: u64, never: &str| if unix == 0 { never.to_string() } else { utc_stamp(unix) };
        let fetched = if sc.horizons.is_some() {
            format!(", fetched {}", when(f.fetched_unix, "by hand"))
        } else {
            String::new()
        };
        Some(format!(
            "orbit of {}: {what} {revision}{fetched}, upstream last asked {}",
            sc.name,
            when(f.checked_unix, "never")
        ))
    };
    config.spacecraft.iter().filter_map(note).collect()
}

/// Write [`orbit_notes`] into the provenance of `ctx`, a context that was not made by
/// [`planning_context`] (which does it itself).
pub fn record_orbits(ctx: &Context, store: &Store) {
    let notes = orbit_notes(ctx.config(), store);
    ctx.provenance.lock().unwrap().notes.extend(notes);
}

/// A UTC epoch on the TDB scale, to the 2 ms of TDB - TT (file names and table edges need no more).
fn tdb_of(t: Epoch<Utc>) -> Epoch<Tdb> {
    Epoch::new(t.to_tt().day(), t.to_tt().sec())
}

/// The Horizons tables of object `id` in the store, by their file names
/// (`vec_<start>_<stop>_<step>m.txt`): (first epoch, last epoch, step [min], path below the store).
fn cached_tables(store: &Store, id: i32) -> Vec<(Epoch<Tdb>, Epoch<Tdb>, u32, String)> {
    let dir = format!("horizons/sc{}", id.unsigned_abs());
    let entry = |name: String| {
        let (a, b, step) = horizons::table_span(&name)?;
        Some((a, b, step, format!("{dir}/{name}")))
    };
    let files = std::fs::read_dir(store.root().join(&dir)).into_iter().flatten().flatten();
    let mut out: Vec<_> = files.filter_map(|f| entry(f.file_name().to_string_lossy().into_owned())).collect();
    out.sort_by(|a, b| a.3.cmp(&b.3)); // a directory lists in no particular order
    out
}

/// A Horizons table of the store that covers `[t0, t1]` with a step of at most `step` minutes:
/// the finest, and of those the one that reaches back furthest (light time, the pipeline's lead).
fn cached_table(store: &Store, id: i32, t0: Epoch<Utc>, t1: Epoch<Utc>, step: u32) -> Option<String> {
    let (a, b) = (tdb_of(t0), tdb_of(t1));
    let tables = cached_tables(store, id).into_iter().filter(|t| t.2 <= step && t.0 <= a && b <= t.1 + 120.0);
    tables.min_by(|x, y| x.2.cmp(&y.2).then((x.0 - y.0).total_cmp(&0.0))).map(|t| t.3)
}

/// A Horizons table of `sc` that places it over `[t0, t1]` to the accuracy of `step_min` minutes
/// between nodes (a map, a sky dome), as (Horizons id, path below the store): one of the store
/// that covers the span at least as finely, else a fetch of that step for ten days from `t0`, so
/// that the days that follow need none.
pub fn coarse_table(
    store: &Store,
    sc: &Spacecraft,
    t0: Epoch<Utc>,
    t1: Epoch<Utc>,
    step_min: u32,
) -> Result<(i32, String)> {
    let id = sc.ephemeris.iter().find_map(|t| t.strip_prefix("horizons:")?.parse::<i32>().ok());
    let id = id.ok_or_else(|| Error::Missing(format!("{}: the entry has no Horizons source", sc.name)))?;
    if let Some(rel) = cached_table(store, id, t0, t1, step_min) {
        return Ok((id, rel));
    }
    let wide = horizons::orbit_table(store, id, t0, t1.shift(9.0 * 86_400.0), step_min);
    let path = wide.or_else(|_| horizons::orbit_table(store, id, t0, t1, step_min))?;
    Ok((id, path.strip_prefix(store.root()).unwrap_or(&path).to_string_lossy().replace('\\', "/")))
}

// ---------------------------------------------------------------------------------------------
// beyond the end of an orbit

/// The body a state is bound to, and the state relative to it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bound {
    /// `Sun`, `Moon` or the name of a planet.
    pub name: &'static str,
    pub body: Body,
    /// GM of that body [m^3/s^2].
    pub mu: f64,
    /// The state relative to it, ICRF axes [m, m/s].
    pub state: State,
    /// The body as the `CENTER_NAME` of a CCSDS OEM.
    center_name: &'static str,
}

impl Bound {
    /// Period of the two-body orbit through the state [s]; `None` for an open one.
    pub fn period(&self) -> Option<f64> {
        let a = 1.0 / (2.0 / self.state.pos.norm() - self.state.vel.norm2() / self.mu);
        (a > 0.0).then(|| TAU * (a * a * a / self.mu).sqrt())
    }
}

/// The Moon and the planets as centres of a two-body orbit: (name, OEM centre, body, its primary).
/// A terrestrial planet is tried as itself and then as its barycentre (what a planetary kernel
/// without satellite ephemerides has); the giant planets are their systems.
const CENTRES: [(&str, &str, Body, Body); 12] = [
    ("Moon", "MOON", Body::MOON, Body::EARTH),
    ("Mercury", "MERCURY", Body::MERCURY, Body::SUN),
    ("Mercury", "MERCURY BARYCENTER", Body::MERCURY_BARYCENTER, Body::SUN),
    ("Venus", "VENUS", Body::VENUS, Body::SUN),
    ("Venus", "VENUS BARYCENTER", Body::VENUS_BARYCENTER, Body::SUN),
    ("Earth", "EARTH", Body::EARTH, Body::SUN),
    ("Mars", "MARS", Body::MARS, Body::SUN),
    ("Mars", "MARS BARYCENTER", Body::MARS_BARYCENTER, Body::SUN),
    ("Jupiter", "JUPITER BARYCENTER", Body::JUPITER_BARYCENTER, Body::SUN),
    ("Saturn", "SATURN BARYCENTER", Body::SATURN_BARYCENTER, Body::SUN),
    ("Uranus", "URANUS BARYCENTER", Body::URANUS_BARYCENTER, Body::SUN),
    ("Neptune", "NEPTUNE BARYCENTER", Body::NEPTUNE_BARYCENTER, Body::SUN),
];

/// Which body the BCRS state `s` at `tdb` is bound to, decided by the state itself: the Moon or
/// the planet inside whose sphere of influence (Laplace: its distance from its primary times
/// (m / M)^(2/5)) the state lies with negative two-body energy; else the Sun.
pub fn bound_to(eph: &dyn Ephemeris, s: State, tdb: Epoch<Tdb>) -> Result<Bound> {
    let about = |c: State| State { pos: s.pos - c.pos, vel: s.vel - c.vel };
    for (name, center_name, body, primary) in CENTRES {
        let (Ok(c), Ok(mu), Ok(p), Ok(mu_p)) =
            (eph.state(body, tdb), eph.gm(body), eph.state(primary, tdb), eph.gm(primary))
        else {
            continue;
        };
        let (state, reach) = (about(c), (c.pos - p.pos).norm() * (mu / mu_p).powf(0.4));
        let r = state.pos.norm();
        if r < reach && state.vel.norm2() / 2.0 - mu / r < 0.0 {
            return Ok(Bound { name, body, mu, state, center_name });
        }
    }
    let (sun, mu) = (eph.state(Body::SUN, tdb)?, eph.gm(Body::SUN)?);
    Ok(Bound { name: "Sun", body: Body::SUN, mu, state: about(sun), center_name: "SUN" })
}

/// The real state of a spacecraft nearest to a date that no orbit source reaches.
#[derive(Clone, Debug, PartialEq)]
pub struct LastState {
    /// When it is for, and the source it is from (`horizons:-28`).
    pub utc: Epoch<Utc>,
    pub tdb: Epoch<Tdb>,
    pub source: String,
    /// The body the spacecraft is bound to there ([`bound_to`]), with the state relative to it.
    pub bound: Bound,
    /// Heliocentric position there, ICRF axes [m].
    pub helio: Vec3,
}

/// A context with nothing but leap seconds, the planetary ephemeris and `spacecraft`, at `t`.
fn bare_context(store: &Store, spacecraft: Vec<SpacecraftConfig>, t: Epoch<Utc>) -> Result<Context> {
    let (leap, _) = planning_leap_seconds(store, t)?;
    leap.install()?;
    let mut config = Config::default();
    (config.media.troposphere, config.media.ionosphere) = (TroposphereModel::Off, IonosphereModel::Off);
    config.spacecraft = spacecraft;
    let eop = EopSeries::planning(t.day() - 2, t.day() + 2)?;
    Context::builder(config).store(twin(store)).leap_seconds(leap).eop(eop).build(t, t)
}

/// The real state of `sc` nearest to `near`, for a date its orbit does not reach: a node of a
/// Horizons table of the store. Online, the end of the trajectory Horizons has is fetched first
/// when `near` lies beyond it; offline it is the nearest end of whatever tables the store holds.
// ponytail: Horizons tables only. Kernels of the ESA SPICE Service in the store that reach
// further are not looked at: read the last segment of the mission's SPKs if that ever matters.
pub fn last_state(store: &Store, sc: &Spacecraft, near: Epoch<Utc>) -> Result<LastState> {
    let token = sc.ephemeris.iter().find(|t| t.starts_with("horizons:"));
    let Some(Ok(Source::Horizons(id))) = token.map(|t| source(t)) else {
        return Err(Error::Missing(format!("last state of {}: the entry has no Horizons source", sc.name)));
    };
    let at = tdb_of(near);
    if !store.offline
        && let Ok((first, last)) = horizons::coverage(store, id)
        && (at > last || at < first)
    {
        // a table that ends (or starts) where the trajectory does; whether it came is seen below
        let edge = if at > last { last - 600.0 } else { first + 600.0 };
        let utc = Epoch::<Utc>::new(edge.day(), edge.sec());
        let _ = horizons::orbit_table(store, id, utc, utc, 1);
    }
    // the node at or before the date; the first node for a date before the table
    let node = |t: &(Epoch<Tdb>, Epoch<Tdb>, u32, String)| {
        let step = f64::from(t.2) * 60.0;
        t.0 + ((at - t.0).clamp(0.0, t.1 - t.0) / step).floor() * step
    };
    let tables = cached_tables(store, id);
    let nearest = tables.iter().map(|t| (node(t), t)).min_by(|a, b| {
        (at - a.0).abs().total_cmp(&(at - b.0).abs()).then(a.1.2.cmp(&b.1.2)) // of two as near, the finer table
    });
    let Some((tdb, table)) = nearest else {
        let offline = if store.offline { " (offline)" } else { "" };
        return Err(Error::Missing(format!(
            "last state of {}: no Horizons table of {id} in the data store{offline}",
            sc.name
        )));
    };
    let config =
        SpacecraftConfig { name: sc.slug.clone(), id: Some(id), horizons: Some(table.3.clone()), ..Default::default() };
    let utc = tdb.to_tt(0.0).to_utc();
    let ctx = bare_context(store, vec![config], utc)?;
    let line = &ctx.spacecraft.iter().find(|s| s.0 == sc.slug).ok_or_else(|| Error::Other("no orbit".into()))?.1;
    let s = line.state(tdb)?;
    let helio = s.pos - ctx.eph.state(Body::SUN, tdb)?.pos;
    Ok(LastState { utc, tdb, source: format!("horizons:{id}"), bound: bound_to(&*ctx.eph, s, tdb)?, helio })
}

/// Directory of the data store that holds the tables of [`extrapolate`].
const EXTRAPOLATED: &str = "extrapolated";

/// An orbit that is not one: the two-body continuation of a real state.
#[derive(Clone, Debug, PartialEq)]
pub struct Extrapolated {
    /// Loads like any other orbit; `source` and `notes` say what it is.
    pub orbit: Orbit,
    /// The real state it continues.
    pub from: LastState,
}

/// What an extrapolated orbit says about itself: its file, the notes of [`Orbit`], the
/// provenance of a planning context and the header of a planned VEX file all carry this line.
fn warning(sc: &Spacecraft, from: &LastState, t0: Epoch<Utc>) -> String {
    let days = t0.since(from.utc) / 86_400.0;
    let (which, way) = if days >= 0.0 { ("last", "before") } else { ("first", "after") };
    let about = match from.bound.name {
        "Sun" => "the Sun",
        "Moon" => "the Moon",
        "Earth" => "the Earth",
        planet => planet,
    };
    let ((y, mo, d), (h, mi, _)) = (from.utc.ymd(), from.utc.hms());
    format!(
        "EXTRAPOLATED ORBIT: {} is on a two-body orbit about {about} through its {which} real state, \
         {y:04}-{mo:02}-{d:02} {h:02}:{mi:02} UTC ({}), {:.1} d {way} this span. No manoeuvre, no fly-by, no \
         perturbation: a guess at where it is, not an ephemeris",
        sc.name,
        from.source,
        days.abs()
    )
}

/// The two-body orbit through `from` as a CCSDS OEM (KVN, TDB, ICRF, about the body the state is
/// bound to) with a node every `step` seconds from `start` to `stop`; `comment` is its first line.
fn oem(
    sc: &Spacecraft,
    from: &LastState,
    (start, stop): (Epoch<Tdb>, Epoch<Tdb>),
    step: f64,
    comment: &str,
) -> Result<String> {
    let b = &from.bound;
    let mut text = format!(
        "CCSDS_OEM_VERS = 2.0\nCOMMENT {comment}\nMETA_START\nOBJECT_NAME = {}\nOBJECT_ID = {}\nCENTER_NAME = {}\n\
         REF_FRAME = ICRF\nTIME_SYSTEM = TDB\nMETA_STOP\n",
        sc.name, sc.naif_id, b.center_name
    );
    for k in 0..=((stop - start) / step).floor() as usize {
        let t = start + k as f64 * step;
        let s = two_body(b.mu, b.state, t - from.tdb)?;
        let ((y, mo, d), (h, mi, sec)) = (t.ymd(), t.hms());
        let km = [s.pos.x, s.pos.y, s.pos.z, s.vel.x, s.vel.y, s.vel.z].map(|v| format!("{:.15e}", v / 1e3));
        let _ = writeln!(text, "{y:04}-{mo:02}-{d:02}T{h:02}:{mi:02}:{sec:06.3} {}", km.join(" "));
    }
    Ok(text)
}

/// The orbit of `sc` over the UTC span `[t0, t1]` when no source has it: the two-body orbit
/// through its nearest real state ([`last_state`]) about the body that state is bound to, written
/// into the data store as a CCSDS OEM the pipeline loads like any other orbit.
///
/// What it is worth: nothing after a manoeuvre or a fly-by, and otherwise what a two-body orbit
/// is worth (measured against real orbits in `two_body_against_real_orbits` below: JUICE in
/// cruise and Mars Express in orbit). The caller decides whether the mission is one to continue
/// at all; an ended mission should be shown at its [`last_state`] instead.
pub fn extrapolate(store: &Store, sc: &Spacecraft, t0: Epoch<Utc>, t1: Epoch<Utc>) -> Result<Extrapolated> {
    let from = last_state(store, sc, t0)?;
    // as a Horizons table: two days before the span (light time, the pipeline's lead), two after
    let span = (Epoch::<Tdb>::new(t0.day() - 2, 0.0), Epoch::<Tdb>::new(t1.day() + 2, 0.0));
    // ponytail: 200 nodes a revolution (a minute to an hour apart) for the Hermite interpolant and
    // 20000 rows at most, so a low orbiter is under-sampled beyond two weeks: write one arc a day then.
    // One table per span is written (kilobytes in cruise, megabytes for a low orbiter) and never
    // read by a later call, so the ones a day old go, and so does one a real orbit has caught up
    // with ([`tidy_extrapolated`]).
    let step = from.bound.period().map_or(3600.0, |p| (p / 200.0).round().clamp(60.0, 3600.0));
    let step = step.max(((span.1 - span.0) / HORIZONS_ROWS).ceil());
    let note = warning(sc, &from, t0);
    let stamp = |t: Epoch<Tdb>| {
        let ((y, mo, d), (h, mi, _)) = (t.ymd(), t.hms());
        format!("{y:04}{mo:02}{d:02}T{h:02}{mi:02}")
    };
    let rel = format!("{EXTRAPOLATED}/{}/twobody_{}_{}_{}.oem", sc.slug, stamp(from.tdb), stamp(span.0), stamp(span.1));
    let path = store.root().join(&rel);
    tidy_extrapolated(store, &sc.slug, None);
    std::fs::create_dir_all(path.parent().unwrap_or(store.root()))?;
    std::fs::write(&path, oem(sc, &from, span, step, &note)?)?;
    let config = SpacecraftConfig { name: sc.slug.clone(), id: Some(sc.naif_id), oem: Some(rel), ..Default::default() };
    let source = format!("two-body from {}", from.source);
    Ok(Extrapolated { orbit: Orbit { config, source, notes: vec![note] }, from })
}

/// Housekeeping of the two-body tables of [`extrapolate`] for one spacecraft: a table is deleted
/// when a real orbit was just had for a span (`real`, UTC) inside the days it was written for, and
/// when it is a day old (a table is written anew by every call and only read by the context built
/// right after). Returns what went, as paths below the store.
fn tidy_extrapolated(store: &Store, slug: &str, real: Option<(Epoch<Utc>, Epoch<Utc>)>) -> Vec<String> {
    let dir = store.root().join(EXTRAPOLATED).join(slug);
    let mut gone = Vec::new();
    for file in std::fs::read_dir(&dir).into_iter().flatten().flatten() {
        let name = file.file_name().to_string_lossy().into_owned();
        // twobody_<real state>_<start>_<stop>.oem, the span padded by two days on either side
        let Some(stamps) = name.strip_prefix("twobody_").and_then(|n| n.strip_suffix(".oem")) else { continue };
        let mut span = stamps.split('_').skip(1).map(horizons::stamp_epoch);
        let (Some(Some(a)), Some(Some(b))) = (span.next(), span.next()) else { continue };
        let caught_up =
            real.is_some_and(|(t0, t1)| a + 2.0 * 86_400.0 <= tdb_of(t1) && tdb_of(t0) <= b - 2.0 * 86_400.0);
        let old = file.metadata().and_then(|m| m.modified()).ok().and_then(|t| t.elapsed().ok());
        if (caught_up || old.is_some_and(|age| age.as_secs() > 86_400)) && std::fs::remove_file(file.path()).is_ok() {
            gone.push(format!("{EXTRAPOLATED}/{slug}/{name}"));
        }
    }
    gone
}

/// What the extrapolated orbits among the spacecraft of `config` say about themselves.
fn extrapolation_notes(config: &Config, store: &Store) -> Vec<String> {
    let tables = config.spacecraft.iter().filter_map(|s| s.oem.as_ref()).filter(|p| p.starts_with(EXTRAPOLATED));
    let note = |rel: &String| {
        let text = std::fs::read_to_string(store.root().join(rel)).ok()?;
        text.lines().find_map(|l| l.strip_prefix("COMMENT ")).map(str::to_string)
    };
    tables.filter_map(note).collect()
}

/// A text file of the store: fetched (or refreshed) when the store is online, else the cached copy.
fn read(store: &Store, r: &Resource) -> Result<String> {
    let path = store.fetch(r).or_else(|e| store.cached(r).map_err(|_| e))?;
    Ok(std::fs::read_to_string(path)?)
}

/// The Radio Fundamental Catalogue (23866 compact sources with S/C/X/U/K flux densities) from the
/// data store, with the ICRF3 S/X position adopted for the sources ICRF3 has
/// ([`Calibrator::icrf3`]).
pub fn calibrators(store: &Store) -> Result<Vec<Calibrator>> {
    let mut list = doppio_station::rfc::parse_calibrators(&read(store, &rfc())?)?;
    doppio_station::rfc::adopt_icrf3(&mut list, &SourceCatalog::icrf3()?);
    Ok(list)
}

/// Planning metadata of antennas (dish diameter, networks, mount, axis limits, slew rates, SEFD
/// per band) from the EVN Observation Planner station catalogue in the data store; attach it to
/// a station catalogue with [`plan_stations`]. Antennas the catalogue does not cover have none.
pub fn station_infos(store: &Store) -> Result<Vec<StationInfo>> {
    planning::parse(&read(store, &planner_stations())?)
}

/// What planning knows about one station of a catalogue.
#[derive(Clone, Copy, Debug)]
pub struct StationPlan<'a> {
    pub station: &'a Station,
    /// Its entry in the planner catalogue (networks, mount limits, slew rates, SEFDs), if any.
    pub info: Option<&'a StationInfo>,
    /// Dish diameter [m]: the planner catalogue's, else that of the IVS antenna file embedded in
    /// the station catalogue.
    pub diameter: Option<f64>,
}

impl StationPlan<'_> {
    /// SEFD at `frequency` [Hz]: the planner catalogue's value for that receiver band; else an
    /// estimate from the dish diameter (50 K, 50 % efficiency:
    /// [`planning::ESTIMATE_TSYS`], [`planning::ESTIMATE_EFFICIENCY`]) with `estimated` set,
    /// which says nothing about whether the antenna has a receiver there; else `None`.
    pub fn sefd(&self, frequency: f64) -> Option<Sefd> {
        let estimate = |d| planning::sefd_from_diameter(d, planning::ESTIMATE_TSYS, planning::ESTIMATE_EFFICIENCY);
        match self.info.and_then(|i| i.tabulated_sefd(frequency)) {
            Some(jy) => Some(Sefd { jy, estimated: false }),
            None => self.diameter.map(|d| Sefd { jy: estimate(d), estimated: true }),
        }
    }
}

/// The planning view of every station of `catalog`, in catalogue order: its planner entry
/// ([`join_stations`]; pass `&[]` when the planner catalogue is not available) and its dish
/// diameter.
pub fn plan_stations<'a>(catalog: &'a StationCatalog, infos: &'a [StationInfo]) -> Vec<StationPlan<'a>> {
    let dishes = doppio_station::catalog::dish_diameters().unwrap_or_default();
    let ivs = |st: &Station| dishes.iter().find(|d| d.0 == st.name).map(|d| d.1);
    let joined = join_stations(infos, catalog);
    let plan = |(station, info): (&'a Station, Option<&'a StationInfo>)| StationPlan {
        station,
        info,
        diameter: info.and_then(|i| i.diameter).or_else(|| ivs(station)),
    };
    catalog.stations().iter().zip(joined).map(plan).collect()
}

/// What Earth orientation a planning run stands on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EopGrade {
    /// IERS series (20 C04, continued by the rapid values and predictions of finals2000A).
    Iers,
    /// No IERS product covers the span: UT1 = UTC, no polar motion ([`EopSeries::planning`]).
    /// Measured against the IERS prediction for 2027-03-01 (UT1 - UTC = -0.18 s): JUICE seen
    /// from Effelsberg moves by 2.7 arcsec; 13.5 arcsec is the worst case.
    Planning,
}

/// What [`planning_context`] had to assume.
#[derive(Clone, Debug, PartialEq)]
pub struct PlanningGrade {
    pub eop: EopGrade,
    /// The span lies beyond the expiry of the leap-second table: no further leap second assumed.
    pub leap_seconds_assumed: bool,
    /// The same in words, ready to show; also appended to the provenance notes of the context.
    pub notes: Vec<String>,
}

/// The daily EOP series for the UTC span `[t0, t1]`: 20 C04 where it reaches, continued by
/// finals2000A (fetched when the store is online), with celestial pole offsets that the
/// predictions lack taken as zero; and if that still does not cover the span, the planning-grade
/// stand-in. Returns the series, its grade and notes on what was done.
pub fn earth_orientation(store: &Store, t0: Epoch<Utc>, t1: Epoch<Utc>) -> (EopSeries, EopGrade, Vec<String>) {
    // the pipeline's six-hour lead before the span and the four-point interpolation window
    let (first, last) = (t0.day() - 2, t1.day() + 2);
    let covers = |s: &EopSeries| s.mjd()[0] <= first && s.mjd()[s.len() - 1] >= last;
    let series = |r: &Resource, parse: fn(&str) -> Result<EopSeries>| read(store, r).and_then(|text| parse(&text));
    let mut notes = Vec::new();
    let combined = series(&c04(C04Series::C20), EopSeries::parse_c04);
    match &combined {
        Ok(s) if covers(s) => return (s.clone(), EopGrade::Iers, notes),
        Ok(_) => {}
        Err(e) => notes.push(format!("20 C04: {e}")),
    }
    let finals = series(&finals_all(), EopSeries::parse_finals);
    if let Err(e) = &finals {
        notes.push(format!("finals2000A: {e}"));
    }
    let joined = match (combined, finals) {
        (Ok(c), Ok(f)) => c.merge(&f).ok(),
        (Ok(one), Err(_)) | (Err(_), Ok(one)) => Some(one),
        (Err(_), Err(_)) => None,
    };
    if let Some(mut s) = joined.filter(covers) {
        if s.zero_missing_pole_offsets() > 0 {
            notes.push("EOP predictions without dX, dY: celestial pole offsets taken as zero (< 0.3 mas)".into());
        }
        let window = s.mjd().iter().zip(s.kind()).filter(|(mjd, _)| (first..=last).contains(*mjd));
        let predicted = window.filter(|(_, kind)| **kind == EopKind::Predicted).count();
        if predicted > 0 {
            notes.push(format!("Earth orientation: {predicted} of the daily values used are IERS predictions"));
        }
        return (s, EopGrade::Iers, notes);
    }
    notes.push(format!(
        "PLANNING GRADE: no Earth-orientation product in the data store covers MJD {first}..{last}; \
         UT1 = UTC and no polar motion are assumed (up to 13.5 arcsec in Earth rotation, 0.6 arcsec in \
         the pole; 1 to 3 arcsec in 2026-2027). Fit for visibility, pointing and uv coverage, not for correlation"
    ));
    // cannot fail: at least five consecutive days after 1972
    let s = EopSeries::planning(first, last).expect("planning EOP series");
    (s, EopGrade::Planning, notes)
}

/// The leap-second table for a run ending at `t1`. Beyond its expiry (the IERS announces a leap
/// second about six months ahead) the table is extended on the assumption that none follows; the
/// flag says so.
fn planning_leap_seconds(store: &Store, t1: Epoch<Utc>) -> Result<(LeapSeconds, bool)> {
    let mut table = parse_leap_seconds(&read(store, &leap_seconds())?)?;
    let assumed = table.ensure_covers(t1).is_err();
    if assumed {
        table.expires = t1.shift(86_400.0);
    }
    Ok((table, assumed))
}

/// A [`Context`] for planning over the UTC span `[t0, t1]`, at any date: like
/// [`Context::new`], except that
///
/// * Earth orientation comes from [`earth_orientation`] (IERS values and predictions where they
///   exist, the UT1 = UTC stand-in beyond);
/// * a span beyond the expiry of the leap-second table assumes that no leap second follows;
/// * the troposphere is the GPT3 climatology and the ionosphere is off (site products and
///   ionosphere maps do not exist for a future date, and planning needs neither).
///
/// Everything assumed is returned in [`PlanningGrade`] and written into the provenance notes,
/// so that a product computed from this context says what it stands on: that includes a
/// spacecraft of `config` whose orbit is an extrapolation ([`extrapolate`]). `config` is otherwise
/// taken as it is (spacecraft from [`orbit`], say); the context reads from `store`.
pub fn planning_context(
    mut config: Config,
    store: &Store,
    t0: Epoch<Utc>,
    t1: Epoch<Utc>,
) -> Result<(Context, PlanningGrade)> {
    let (leap, leap_seconds_assumed) = planning_leap_seconds(store, t1)?;
    // before any UTC-tagged file is parsed
    leap.install()?;
    let (series, eop, mut notes) = earth_orientation(store, t0, t1);
    if leap_seconds_assumed {
        notes.push(format!("PLANNING GRADE: {t1} is beyond the leap-second table; no further leap second assumed"));
    }
    notes.extend(extrapolation_notes(&config, store));
    notes.extend(orbit_notes(&config, store));
    if config.media.troposphere != TroposphereModel::Off {
        config.media.troposphere = TroposphereModel::Gpt3;
    }
    config.media.ionosphere = IonosphereModel::Off;
    notes.push("planning context: troposphere from the GPT3 climatology, no ionosphere".into());
    let ctx = Context::builder(config).store(twin(store)).leap_seconds(leap).eop(series).build(t0, t1)?;
    ctx.provenance.lock().unwrap().notes.extend(notes.iter().cloned());
    Ok((ctx, PlanningGrade { eop, leap_seconds_assumed, notes }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use doppio_core::constants::{ARCSEC, DEG};
    use doppio_core::{Body, Tdb};

    /// The curated table: complete identification, a source for every technical value, and the
    /// documented numbers of Mars Express.
    #[test]
    fn curated_table() {
        let list = spacecraft().unwrap();
        assert!((25..=35).contains(&list.len()), "{}", list.len());
        for sc in &list {
            let filled =
                !sc.name.is_empty() && !sc.agency.is_empty() && sc.launch.len() >= 7 && !sc.location.is_empty();
            assert!(filled && sc.curated && sc.status != Status::Unknown, "{}", sc.slug);
            // (the loader has already refused a technical value without its source)
            assert!(sc.sources.keys().all(|k| SOURCED.contains(&k.as_str())), "{}", sc.slug);
            assert_eq!(sc.mass_kg.is_some(), sc.mass_kind.is_some(), "{}", sc.slug);
            assert!(sc.bands.iter().all(|b| band_centre(b).is_some()), "{}", sc.slug);
            assert!(sc.downlink_hz.keys().all(|b| band_centre(b).is_some()), "{}", sc.slug);
        }
        let mex = find_spacecraft(&list, "Mars Express").unwrap();
        assert_eq!((mex.slug.as_str(), mex.naif_id, mex.status), ("mex", -41, Status::Active));
        assert_eq!(mex.ephemeris, ["esa:MEX", "horizons:-41"]);
        assert_eq!((mex.downlink("X"), mex.downlink("ka")), (Some(8_420_432_000.0), None));
        assert_eq!(mex.turnaround_ratio("X", "X"), Some(880.0 / 749.0));
        assert_eq!(mex.turnaround_ratio("s", "x"), Some(880.0 / 221.0));
        assert!(find_spacecraft(&list, "-28").is_some_and(|sc| sc.slug == "juice"));
        // the ESA missions of the table are missions doppio-data knows
        assert!(source("esa:JUICE").is_ok() && source("esa:NOPE").is_err() && source("horizons:41").is_err());
    }

    /// A scratch store holding copies of fixture files.
    fn scratch(name: &str, files: &[(&Resource, &str)]) -> Store {
        let root = std::env::temp_dir().join(format!("doppio-library-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        for (r, text) in files {
            let path = root.join(&r.path);
            std::fs::create_dir_all(path.parent().unwrap()).unwrap();
            std::fs::write(path, text).unwrap();
        }
        let mut store = Store::at(root);
        store.offline = true;
        store
    }

    /// The Horizons index merged with the curated table, offline from the fixture excerpt.
    #[test]
    fn index_merges_with_the_curated_table() {
        let excerpt = include_str!("../../doppio-data/tests/data/horizons_major_bodies_excerpt.txt");
        let store = scratch("index", &[(&horizons::major_bodies(), excerpt)]);
        let all = all_spacecraft(&store).unwrap();
        let curated = spacecraft().unwrap().len();
        // of the ten spacecraft of the excerpt three are not curated
        assert_eq!(all.len(), curated + 3);
        let mex = find_spacecraft(&all, "MEX").unwrap(); // by its Horizons alias
        assert_eq!((mex.slug.as_str(), mex.designation.as_str(), mex.curated), ("mex", "2003-022A", true));
        let bare = find_spacecraft(&all, "-158").unwrap();
        assert_eq!(bare.name, "Chandrayaan-3 (LANDER spacecraft)");
        assert_eq!((bare.slug.as_str(), bare.status), ("chandrayaan-3-lander-spacecraft", Status::Unknown));
        assert_eq!((bare.ephemeris.as_slice(), bare.curated), (["horizons:-158".to_string()].as_slice(), false));
        // offline and nothing cached: a Horizons orbit is refused with the missing file named
        let e = orbit(&store, bare, Epoch::from_ymd(2026, 11, 22, 0.0), Epoch::from_ymd(2026, 11, 22, 3600.0));
        let e = e.unwrap_err().to_string();
        assert!(e.contains("horizons:-158") && e.contains("vec_20261120T0000_20261124T0000_1m.txt"), "{e}");
        // the orbit of another body is not this spacecraft's: refused by name, not looked for
        let (t0, t1) = (Epoch::from_ymd(2026, 11, 22, 0.0), Epoch::from_ymd(2026, 11, 23, 0.0));
        let e = orbit_from(&store, mex, "esa:JUICE", t0, t1).unwrap_err().to_string();
        assert!(e.contains("esa:JUICE is the orbit of NAIF -28") && e.contains("horizons:-41"), "{e}");
        std::fs::remove_dir_all(store.root()).unwrap();
    }

    /// Earth orientation for a date the store has no product for: the labelled stand-in. With a
    /// finals2000A excerpt in the store, a date inside it is IERS grade.
    #[test]
    fn earth_orientation_grades() {
        let finals = include_str!("../../doppio-earth/tests/data/eop/finals2000A.2016-2017.all");
        let store = scratch("eop", &[(&finals_all(), finals)]);
        let day = |y, m, d| Epoch::<Utc>::from_ymd(y, m, d, 0.0);
        let (s, grade, notes) = earth_orientation(&store, day(2017, 1, 1), day(2017, 1, 2));
        assert_eq!(grade, EopGrade::Iers, "{notes:?}");
        assert!(s.at(day(2017, 1, 1)).unwrap().xp != 0.0);
        let (s, grade, notes) = earth_orientation(&store, day(2031, 7, 1), day(2031, 7, 2));
        assert_eq!(grade, EopGrade::Planning);
        assert!(notes.iter().any(|n| n.starts_with("PLANNING GRADE")), "{notes:?}");
        let e = s.at(day(2031, 7, 1).shift(43_200.0)).unwrap();
        assert_eq!((e.xp, e.yp, e.kind), (0.0, 0.0, EopKind::Predicted));
        std::fs::remove_dir_all(store.root()).unwrap();
    }

    /// Without a planner catalogue the station view still has the dishes of the IVS antenna file,
    /// hence estimated SEFDs, flagged.
    #[test]
    fn stations_without_a_planner_catalogue() {
        let cat = StationCatalog::builtin().unwrap();
        let plans = plan_stations(&cat, &[]);
        assert_eq!(plans.len(), cat.stations().len());
        let wz = plans.iter().find(|p| p.station.name == "WETTZELL").unwrap();
        assert!(wz.info.is_none() && wz.diameter == Some(20.0));
        // 2 k 50 K / (0.5 pi 10^2 m^2) = 879 Jy
        let s = wz.sefd(8.4e9).unwrap();
        assert!(s.estimated && (s.jy - 879.0).abs() < 0.5, "{s:?}");
        assert!(plans.iter().filter(|p| p.diameter.is_some()).count() > 150);
        assert!(plans.iter().any(|p| p.diameter.is_none() && p.sefd(8.4e9).is_none()));
    }

    /// Bound by the state itself, and the table of a two-body continuation reads back as the
    /// orbit it tabulates: here the 7-h circular orbit of the mock Mars Express, which is one.
    #[test]
    fn bound_and_continued() {
        use doppio_core::Worldline;
        use doppio_ephem::{TableOptions, TabulatedOrbit};
        use doppio_model::mock::MockEphemeris;
        let t = Epoch::<Tdb>::from_ymd(2013, 12, 29, 0.0);
        let eph =
            std::sync::Arc::new(MockEphemeris::solar_system(t, 0.983 * 1.495_978_707e11, 56.7 * DEG, 200.0 * DEG));
        let mex = eph.state(Body::MEX, t).unwrap();
        let bound = bound_to(&*eph, mex, t).unwrap();
        assert_eq!((bound.name, bound.body, bound.center_name), ("Mars", Body::MARS_BARYCENTER, "MARS BARYCENTER"));
        assert!((bound.period().unwrap() / 3600.0 - 7.0).abs() < 0.1, "{:?}", bound.period());
        // the same place at three times the speed is a fly-by; opposite the Moon on its orbit is the Earth's
        let mars = eph.state(Body::MARS_BARYCENTER, t).unwrap();
        let fast = State { pos: mex.pos, vel: mars.vel + (mex.vel - mars.vel) * 3.0 };
        let passing = bound_to(&*eph, fast, t).unwrap();
        assert!(passing.name == "Sun" && passing.period().is_some_and(|p| p > 3e7), "{passing:?}");
        let (earth, moon) = (eph.state(Body::EARTH, t).unwrap(), eph.state(Body::MOON, t).unwrap());
        let opposite = State { pos: earth.pos * 2.0 - moon.pos, vel: earth.vel * 2.0 - moon.vel };
        assert_eq!(bound_to(&*eph, opposite, t).unwrap().name, "Earth");

        let sc = Spacecraft { slug: "mock".into(), name: "mock orbiter".into(), naif_id: -41, ..Default::default() };
        let utc = Epoch::<Utc>::from_ymd(2013, 12, 29, 0.0);
        let from = LastState { utc, tdb: t, source: "horizons:-41".into(), bound, helio: mex.pos };
        let note = warning(&sc, &from, utc.shift(3.5 * 86_400.0));
        assert!(
            note.starts_with("EXTRAPOLATED ORBIT: mock orbiter is on a two-body orbit about Mars through its last")
        );
        assert!(note.contains("2013-12-29 00:00 UTC (horizons:-41), 3.5 d before this span"), "{note}");
        let text = oem(&sc, &from, (t - 86_400.0, t + 2.0 * 86_400.0), 126.0, &note).unwrap();
        let table = TabulatedOrbit::from_oem(&text, eph.clone(), TableOptions::default()).unwrap();
        assert_eq!((table.center, table.coverage().0), (Body::MARS_BARYCENTER, t - 86_400.0));
        for dt in [-80_000.3, 1234.5, 100_000.0] {
            // between the nodes: the interpolant against the orbit itself, and against the mock's orbiter
            let (got, want) = (table.relative_state(t + dt).unwrap(), two_body(bound.mu, bound.state, dt).unwrap());
            assert!((got.pos - want.pos).norm() < 1e-4 && (got.vel - want.vel).norm() < 1e-7, "{dt}");
            let truth = eph.state(Body::MEX, t + dt).unwrap();
            assert!((table.state(t + dt).unwrap().pos - truth.pos).norm() < 1e-3, "{dt}");
        }
        // a store that holds the table: a planning context would say what the orbit is
        let store = scratch("extrapolated", &[]);
        let rel = format!("{EXTRAPOLATED}/mock/twobody.oem");
        std::fs::create_dir_all(store.root().join(&rel).parent().unwrap()).unwrap();
        std::fs::write(store.root().join(&rel), text).unwrap();
        let mut config = Config::default();
        config.spacecraft.push(SpacecraftConfig { name: "mock".into(), oem: Some(rel), ..Default::default() });
        assert_eq!(extrapolation_notes(&config, &store), [note]);
        // and the tables of a store are found by their names
        let dir = store.root().join("horizons/sc41");
        std::fs::create_dir_all(&dir).unwrap();
        for name in ["vec_20131226T0000_20131231T0000_1m.txt", "vec_20131227T0000_20131229T1200_30m.txt", "notes.txt"] {
            std::fs::write(dir.join(name), "").unwrap();
        }
        let day = |d, sod| Epoch::<Utc>::from_ymd(2013, 12, d, sod);
        assert_eq!(cached_tables(&store, -41).len(), 2);
        let fine = cached_table(&store, -41, day(28, 0.0), day(29, 0.0), 1);
        assert_eq!(fine.as_deref(), Some("horizons/sc41/vec_20131226T0000_20131231T0000_1m.txt"));
        assert!(cached_table(&store, -41, day(30, 0.0), day(31, 600.0), 30).is_none(), "not covered to its end");
        std::fs::remove_dir_all(store.root()).unwrap();
    }

    /// What a two-body continuation is worth, on real orbits (Horizons tables of the store; a
    /// table that is not there is fetched when the store is online, else that case is skipped):
    /// JUICE in cruise from 2026-11-22 and Mars Express in orbit from 2013-12-27. Printed: the
    /// largest error in position and in the direction from the geocentre up to each age. The
    /// README of crema quotes these numbers; the bounds are five times what was measured.
    #[test]
    fn two_body_against_real_orbits() {
        let Some(store) = real_store() else { return };
        let list = spacecraft().unwrap();
        // (spacecraft, start, step of the table [min], ages [d], bound on the position error at the last age [m])
        let cases: [(&str, &str, u32, &[f64], f64); 2] = [
            ("juice", "2026-11-22T00:00:00", 60, &[1.0, 10.0, 30.0, 100.0, 365.0], 4e8),
            ("mex", "2013-12-27T00:00:00", 5, &[1.0 / 24.0, 7.0 / 24.0, 1.0, 5.0, 30.0], 6e7),
        ];
        for (slug, start, step, ages, bound_on) in cases {
            let sc = find_spacecraft(&list, slug).unwrap();
            let t0 = Epoch::<Utc>::parse(start).unwrap();
            let t1 = t0.shift(ages[ages.len() - 1] * 86_400.0);
            let id = sc.ephemeris.iter().find_map(|t| t.strip_prefix("horizons:")?.parse::<i32>().ok()).unwrap();
            let Ok(path) = horizons::orbit_table(&store, id, t0, t1, step) else {
                eprintln!("SKIP {slug}: no {step}-minute Horizons table for {t0} .. {t1} in the store");
                continue;
            };
            let rel = path.strip_prefix(store.root()).unwrap().to_string_lossy().into_owned();
            let config =
                SpacecraftConfig { name: slug.into(), id: Some(id), horizons: Some(rel), ..Default::default() };
            let ctx = bare_context(&store, vec![config], t0).unwrap_or_else(|e| panic!("{e}"));
            let line = ctx.spacecraft[0].1.clone();
            let tdb0 = tdb_of(t0);
            let bound = bound_to(&*ctx.eph, line.state(tdb0).unwrap(), tdb0).unwrap();
            eprintln!(
                "{}: two-body about {} from {t0} (period {:.2} d)",
                sc.name,
                bound.name,
                bound.period().unwrap_or(f64::NAN) / 86_400.0
            );
            let (mut dpos, mut dvel, mut ddir, mut k) = (0f64, 0f64, 0f64, 0usize);
            for age in ages {
                while (k as f64) * f64::from(step) * 60.0 <= age * 86_400.0 {
                    let dt = k as f64 * f64::from(step) * 60.0;
                    let t = tdb0 + dt;
                    let (real, centre) = (line.state(t).unwrap(), ctx.eph.state(bound.body, t).unwrap());
                    let guess = centre + two_body(bound.mu, bound.state, dt).unwrap();
                    let earth = ctx.eph.state(Body::EARTH, t).unwrap().pos;
                    dpos = dpos.max((guess.pos - real.pos).norm());
                    dvel = dvel.max((guess.vel - real.vel).norm());
                    ddir = ddir.max((guess.pos - earth).unit().cross((real.pos - earth).unit()).norm());
                    k += 1;
                }
                eprintln!(
                    "  up to {age:8.3} d: {:10.1} km, {:9.4} m/s, {:7.2} arcsec from the geocentre",
                    dpos / 1e3,
                    dvel,
                    ddir / ARCSEC
                );
            }
            assert!(dpos > 1e3 && dpos < bound_on, "{slug}: {dpos} m");
        }
    }

    /// What a card and a provenance record say of an orbit, from the ledger beside it; and the
    /// two-body tables that go: the one a real orbit caught up with, and the one a day old.
    #[test]
    fn freshness_and_housekeeping() {
        let store = scratch("fresh", &[]);
        let name = "vec_20261124T0000_20261125T0000_60m.txt";
        let table =
            orbits::Table { revision: "2026-11-03/7c1d0a55".into(), fetched_unix: 1_795_500_000, predicted: true };
        let ledger = Ledger {
            checked_unix: 1_795_530_000,
            revision: "2026-11-24/0badcafe".into(),
            error: Some(format!("{name}: no table")),
            tables: [(name.to_string(), table)].into(),
            ..Default::default()
        };
        ledger.save(&store, "horizons/sc28").unwrap();
        let table = |name: &str| SpacecraftConfig {
            name: "juice".into(),
            horizons: Some(format!("horizons/sc28/{name}")),
            ..Default::default()
        };
        let f = freshness(&store, &table(name)).unwrap();
        assert_eq!(
            (f.revision.as_str(), f.upstream.as_str(), f.predicted),
            ("2026-11-03/7c1d0a55", "2026-11-24/0badcafe", true)
        );
        assert_eq!((f.fetched_unix, f.checked_unix, f.error.is_some()), (1_795_500_000, 1_795_530_000, true));
        // a table the ledger has no record of: nothing is known but when upstream was asked
        let bare = freshness(&store, &table("vec_20300113T0000_20300114T0000_60m.txt")).unwrap();
        assert_eq!((bare.revision.as_str(), bare.fetched_unix, bare.predicted), ("", 0, true));
        // an orbit without an upstream has no freshness; a mission has its listing's
        let oem = SpacecraftConfig { name: "x".into(), oem: Some("extrapolated/x/t.oem".into()), ..Default::default() };
        assert_eq!(freshness(&store, &oem), None);
        let mex = SpacecraftConfig { name: "mex".into(), mission: Some("mex".into()), ..Default::default() };
        assert_eq!(freshness(&store, &mex), Some(Freshness { predicted: true, ..Default::default() }));
        let config = Config { spacecraft: vec![table(name), oem, mex], ..Default::default() };
        assert_eq!(
            orbit_notes(&config, &store),
            [
                format!(
                    // (oracle for the two times: `date -u -r 1795500000`)
                    "orbit of juice: horizons/sc28/{name}, JPL Horizons revision 2026-11-03/7c1d0a55, fetched \
                     2026-11-24T06:00:00Z, upstream last asked 2026-11-24T14:20:00Z"
                ),
                "orbit of mex: ESA SPICE Service kernels of MEX, release not known, upstream last asked never"
                    .to_string()
            ]
        );

        let dir = store.root().join(EXTRAPOLATED).join("juice");
        std::fs::create_dir_all(&dir).unwrap();
        let file = |span: &str| dir.join(format!("twobody_20261120T0000_{span}.oem"));
        // written for 2026-11-24 (padded by two days), for a day of 2030, and one from two days ago
        let (now, far, old) = (
            file("20261122T0000_20261127T0000"),
            file("20300111T0000_20300116T0000"),
            file("20310101T0000_20310106T0000"),
        );
        [&now, &far, &old].iter().for_each(|f| std::fs::write(f, "CCSDS_OEM_VERS = 2.0\n").unwrap());
        let two_days_ago = std::time::SystemTime::now() - std::time::Duration::from_secs(2 * 86_400);
        std::fs::File::options().write(true).open(&old).unwrap().set_modified(two_days_ago).unwrap();
        let day = |d: u32| Epoch::<Utc>::from_ymd(2026, 11, d, 0.0);
        // a real orbit for a day the table was not written for leaves it; the old one goes at once
        assert_eq!(tidy_extrapolated(&store, "juice", Some((day(28), day(29)))).len(), 1);
        assert!(now.exists() && far.exists() && !old.exists());
        let gone = tidy_extrapolated(&store, "juice", Some((day(24), day(25))));
        assert_eq!(gone, ["extrapolated/juice/twobody_20261120T0000_20261122T0000_20261127T0000.oem"]);
        assert!(!now.exists() && far.exists());
        std::fs::remove_dir_all(store.root()).unwrap();
    }

    /// How far a refresh moved an orbit, on the real ephemeris: the table of JUICE for 2026-11-24
    /// against the same table 12 km further along x.
    #[test]
    fn a_moved_orbit_is_measured() {
        let Some(real) = real_store() else { return };
        let text = include_str!("../../doppio-data/tests/data/horizons_vec_20261124T0000_20261125T0000_60m.txt");
        let shifted: String = text
            .lines()
            .map(|l| match l.split(',').collect::<Vec<_>>() {
                f if f.len() >= 8 && f[2].trim().parse::<f64>().is_ok() => {
                    let x = f[2].trim().parse::<f64>().unwrap() + 12.0;
                    format!("{},{}, {x:.15E},{}\n", f[0], f[1], f[3..].join(","))
                }
                _ => format!("{l}\n"),
            })
            .collect();
        let dir = std::env::temp_dir().join(format!("doppio-library-moved-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("old.txt"), text).unwrap();
        std::fs::write(dir.join("new.txt"), shifted).unwrap();
        let at = Epoch::<Utc>::from_ymd(2026, 11, 24, 43_200.0);
        let table = |name: &str| SpacecraftConfig {
            name: "juice".into(),
            id: Some(-28),
            horizons: Some(dir.join(name).to_string_lossy().into_owned()),
            ..Default::default()
        };
        let Ok(old) = geocentric(&real, &table("old.txt"), at) else {
            eprintln!("SKIP: the store has no planetary ephemeris");
            return;
        };
        let new = geocentric(&real, &table("new.txt"), at).unwrap();
        let (moved, angle) = ((new - old).norm(), old.unit().cross(new.unit()).norm().asin());
        assert!((moved - 12e3).abs() < 1.0, "{moved} m");
        // JUICE was 0.39 au away: 12 km across the line of sight would be 0.042 arcsec
        assert!(angle > 0.0 && angle <= 12e3 / old.norm() * 1.0001, "{} arcsec", angle / ARCSEC);
        eprintln!(
            "12 km along x at {:.3} au: {:.4} arcsec from the geocentre",
            old.norm() / 1.495_978_707e11,
            angle / ARCSEC
        );
        std::fs::remove_dir_all(dir).unwrap();
    }

    fn real_store() -> Option<Store> {
        if std::env::var_os("DOPPIO_DATA").is_none() {
            eprintln!("SKIP: DOPPIO_DATA is not set");
            return None;
        }
        Some(Store::open().unwrap())
    }

    /// Mars Express through both routes on the GR035 day, on real data. The ESA route is the ESOC
    /// kernel on DE440s (with MAR097 for the centre of Mars); the Horizons route is a 1-minute
    /// geocentric table (Horizons serves the same ESOC orbit, on DE441). Measured on 2026-11-22
    /// at 301 epochs over 25 hours: positions within 1.9 cm, the direction from the geocentre
    /// within 1.4e-8 arcsec, velocities within 4.2e-5 m/s (the 1-minute table against the
    /// kernel's own velocity records, cf. `horizons_table` in doppio-ephem). Bounds: 5 times that.
    #[test]
    fn mex_through_both_routes() {
        let Some(store) = real_store() else { return };
        let (t0, t1): (Epoch<Utc>, Epoch<Utc>) =
            (Epoch::parse("2013-12-28T17:40:00").unwrap(), Epoch::parse("2013-12-29T18:30:00").unwrap());
        let list = spacecraft().unwrap();
        let mex = find_spacecraft(&list, "mex").unwrap();
        let mut config = Config::default();
        for (name, token) in [("esa", "esa:MEX"), ("hz", "horizons:-41")] {
            let sc = orbit_from(&store, mex, token, t0, t1).unwrap_or_else(|e| panic!("{token}: {e}"));
            config.spacecraft.push(SpacecraftConfig { name: name.into(), ..sc });
        }
        let (ctx, grade) = planning_context(config, &store, t0, t1).unwrap_or_else(|e| panic!("{e}"));
        assert_eq!((grade.eop, grade.leap_seconds_assumed), (EopGrade::Iers, false));
        let line = |name: &str| ctx.spacecraft.iter().find(|s| s.0 == name).unwrap().1.clone();
        let (esa, hz) = (line("esa"), line("hz"));
        let (mut dpos, mut ddir, mut dvel) = (0f64, 0f64, 0f64);
        for k in 0..=300 {
            let tt = t0.shift(k as f64 * 300.0).to_tt();
            let tdb = Epoch::<Tdb>::new(tt.day(), tt.sec());
            let earth = ctx.eph.state(Body::EARTH, tdb).unwrap();
            let (a, b) = (esa.state(tdb).unwrap(), hz.state(tdb).unwrap());
            let (ra, rb) = (a.pos - earth.pos, b.pos - earth.pos);
            dpos = dpos.max((ra - rb).norm());
            ddir = ddir.max(ra.unit().cross(rb.unit()).norm());
            dvel = dvel.max((a.vel - b.vel).norm());
        }
        eprintln!(
            "MEX, ESA kernels vs Horizons table: max |dr| {:.2e} km, direction from the geocentre {:.2e} arcsec, \
             |dv| {:.2e} m/s",
            dpos / 1e3,
            ddir / ARCSEC,
            dvel
        );
        assert!(dpos < 0.1 && ddir < 7e-8 * ARCSEC && dvel < 2e-4, "{dpos} m, {} arcsec, {dvel} m/s", ddir / ARCSEC);
    }

    /// Planning beyond the EOP files, on real data: JUICE (Horizons route) seen from Effelsberg.
    /// On 2027-03-01 the store's finals2000A still has predictions: IERS grade, and the same
    /// pointing with the UT1 = UTC stand-in shows what that mode costs. In 2030 nothing reaches:
    /// the context is built all the same, labelled planning grade in the provenance, with the
    /// leap-second table extended. And a span after the end of the JUICE trajectory is refused
    /// with the span Horizons covers.
    #[test]
    fn planning_beyond_the_eop_files() {
        let Some(store) = real_store() else { return };
        let list = spacecraft().unwrap();
        let juice = find_spacecraft(&list, "juice").unwrap();
        let utc = |s: &str| Epoch::<Utc>::parse(s).unwrap();
        let point = |ctx: &Context, t: Epoch<Utc>| {
            let (ef, sc) = (ctx.observer("EFLSBERG").unwrap(), ctx.target("juice").unwrap());
            ctx.pointing(&ef, &sc, t, false).unwrap_or_else(|e| panic!("{e}"))
        };
        let config = |t0, t1| {
            let mut config = Config::default();
            config.spacecraft.push(orbit_from(&store, juice, "horizons:-28", t0, t1).unwrap_or_else(|e| panic!("{e}")));
            config
        };

        let (t0, t1) = (utc("2027-03-01T00:00:00"), utc("2027-03-01T06:00:00"));
        let t = t0.shift(3.0 * 3600.0);
        let (ctx, grade) = planning_context(config(t0, t1), &store, t0, t1).unwrap_or_else(|e| panic!("{e}"));
        assert_eq!((grade.eop, grade.leap_seconds_assumed), (EopGrade::Iers, false), "{:?}", grade.notes);
        eprintln!("2027-03-01: {:?}", grade.notes);
        let iers = point(&ctx, t);
        // the same with the stand-in forced
        let mut plain = config(t0, t1);
        (plain.media.troposphere, plain.media.ionosphere) = (TroposphereModel::Off, IonosphereModel::Off);
        let stand_in = EopSeries::planning(t0.day() - 2, t1.day() + 2).unwrap();
        let forced = Context::builder(plain).store(Store::open().unwrap()).eop(stand_in).build(t0, t1).unwrap();
        let rough = point(&forced, t);
        let (daz, del) = ((rough.az - iers.az) * iers.el.cos() / ARCSEC, (rough.el - iers.el) / ARCSEC);
        let eop = earth_orientation(&store, t0, t1).0.at(t).unwrap();
        eprintln!(
            "JUICE from Effelsberg, 2027-03-01T03:00: az {:.4} el {:.4} deg. UT1 = UTC stand-in minus IERS \
             prediction: {daz:+.3} arcsec along azimuth, {del:+.3} arcsec in elevation (predicted UT1-UTC {:+.4} s, \
             pole {:.3}, {:.3} arcsec)",
            iers.az / DEG,
            iers.el / DEG,
            eop.ut1_tai + doppio_core::time::tai_minus_utc(t.day()),
            eop.xp / ARCSEC,
            eop.yp / ARCSEC
        );
        assert!(daz.hypot(del) < 15.0 && daz.hypot(del) > 1e-3);
        // the astrometric place hardly depends on Earth orientation (only through the station's
        // parallax and light time)
        assert!((rough.ra - iers.ra).abs() < 1e-3 * ARCSEC);

        // ponytail: planning grade only until the predictions of finals2000A (a year ahead) and the
        // leap-second table reach this date, early in 2029; move it on then.
        let (t0, t1) = (utc("2030-01-15T00:00:00"), utc("2030-01-15T06:00:00"));
        let (ctx, grade) = planning_context(config(t0, t1), &store, t0, t1).unwrap_or_else(|e| panic!("{e}"));
        assert_eq!((grade.eop, grade.leap_seconds_assumed), (EopGrade::Planning, true));
        let notes = ctx.provenance().notes;
        assert_eq!(notes.iter().filter(|n| n.starts_with("PLANNING GRADE")).count(), 2, "{notes:?}");
        let p = point(&ctx, t0.shift(3.0 * 3600.0));
        eprintln!(
            "JUICE from Effelsberg, 2030-01-15T03:00 (planning grade): az {:.3} el {:.3} deg",
            p.az / DEG,
            p.el / DEG
        );
        assert!(p.el.is_finite() && p.light_time.is_some_and(|lt| lt > 100.0));
        let late =
            orbit(&store, juice, utc("2032-01-01T00:00:00"), utc("2032-01-01T06:00:00")).unwrap_err().to_string();
        eprintln!("JUICE in 2032: {late}");
        assert!(late.contains("Horizons covers 2023-04-14") && late.contains(".. 2031-07-21"), "{late}");
    }

    /// The real catalogues of the store: counts, a calibrator search around a known source, and
    /// how many stations of the built-in catalogue get planning metadata.
    #[test]
    fn real_catalogues() {
        let Some(store) = real_store() else { return };
        let all = all_spacecraft(&store).unwrap();
        let curated = all.iter().filter(|sc| sc.curated).count();
        eprintln!("spacecraft: {curated} curated, {} in all", all.len());
        assert!(all.len() > 250 && all.iter().filter(|sc| sc.curated).all(|sc| !sc.designation.is_empty()));

        let cal = calibrators(&store).unwrap();
        let icrf3 = cal.iter().filter(|c| c.icrf3).count();
        eprintln!("calibrators: {} RFC sources, {icrf3} with the ICRF3 position", cal.len());
        assert!(cal.len() > 20_000 && icrf3 > 4000);
        let oj287 = cal.iter().find(|c| c.ivs == "OJ287").unwrap();
        let near = cone_search(&cal, oj287.ra, oj287.dec, 3.0 * DEG, Band::X, 0.1);
        eprintln!("within 3 deg of OJ287 with >= 0.1 Jy unresolved at X: {}", near.len());
        assert!(near[0].0.ivs == "OJ287" && near.len() > 1 && near.windows(2).all(|w| w[0].1 <= w[1].1));
    }

    /// The real planner catalogue joined to the built-in station catalogue: how many antennas get
    /// planning metadata and a catalogue SEFD. Skips (unlike the other real-data tests) when the
    /// store lacks the file: it lives on raw.githubusercontent.com, which a TLS-inspecting proxy
    /// can put out of reach of the store's own HTTPS client.
    #[test]
    fn real_station_metadata() {
        let Some(store) = real_store() else { return };
        let Ok(infos) = station_infos(&store) else {
            eprintln!("SKIP: {} is not in the data store", planner_stations().path);
            return;
        };
        let cat = StationCatalog::builtin().unwrap();
        let plans = plan_stations(&cat, &infos);
        let joined: Vec<_> = plans.iter().filter_map(|p| Some((p.station, p.info?))).collect();
        let x = |p: &&StationPlan| p.sefd(8.4e9).is_some();
        eprintln!(
            "of {} built-in stations: {} with a dish diameter, {} with an SEFD at 8.4 GHz ({} of them estimates)",
            plans.len(),
            plans.iter().filter(|p| p.diameter.is_some()).count(),
            plans.iter().filter(x).count(),
            plans.iter().filter(|p| p.sefd(8.4e9).is_some_and(|s| s.estimated)).count(),
        );
        let count = |f: &dyn Fn(&StationInfo) -> bool| joined.iter().filter(|(_, i)| f(i)).count();
        eprintln!(
            "stations: {} in the planner catalogue, {} of the {} built-in ones joined; with a catalogue SEFD: {} \
             (at 8.4 GHz: {}, at 2.3 GHz: {}); with mount and axis limits: {}; with slew rates: {}; \
             with a dish diameter: {}",
            infos.len(),
            joined.len(),
            cat.stations().len(),
            count(&|i| !i.sefds.is_empty()),
            count(&|i| i.tabulated_sefd(8.4e9).is_some()),
            count(&|i| i.tabulated_sefd(2.3e9).is_some()),
            count(&|i| i.mount.is_some() && i.axis1_limits.is_some() && i.axis2_limits.is_some()),
            count(&|i| i.axis1_rate.is_some() && i.axis2_rate.is_some()),
            count(&|i| i.diameter.is_some()),
        );
        // entries left out, with the station nearest to their listed position
        for info in infos.iter().filter(|i| !joined.iter().any(|(_, j)| j.name == i.name)) {
            let dist = |st: &Station| (st.solutions.last().unwrap().pos - info.position).norm();
            let near = cat.stations().iter().min_by(|a, b| dist(a).total_cmp(&dist(b))).unwrap();
            if dist(near) < 5e3 {
                eprintln!(
                    "NOT JOINED {:16} ({}): nearest {} at {:.1} m",
                    info.name,
                    info.sched_name,
                    near.name,
                    dist(near)
                );
            }
        }
        let of = |name: &str| joined.iter().find(|(st, _)| st.name == name).map(|(_, i)| i.name.as_str());
        // Effelsberg is the 100-m dish it should be; the old 14-m Yebes dish and the 26-m Kashima
        // one do not inherit their big neighbours; the three entries listed at a neighbour's
        // position go to the dish of their own size
        let ef = joined.iter().find(|(st, _)| st.name == "EFLSBERG").unwrap().1;
        assert_eq!((ef.code.as_str(), ef.diameter), ("Ef", Some(100.0)));
        assert!(ef.networks.iter().any(|n| n == "EVN") && ef.sefd(8.4e9).is_some_and(|s| !s.estimated));
        assert_eq!((of("YEBES40M"), of("YEBES"), of("KASHIMA"), of("MIZNAO10")), (Some("Yebes"), None, None, None));
        assert_eq!(
            (of("DSS63"), of("DSS65"), of("HOBART12")),
            (Some("Robledo 70"), Some("Robledo 34"), Some("Hobart 12m"))
        );
        assert_eq!((of("WETTZELL"), of("WETTZ13N")), (Some("Wettzell"), None));
        assert_eq!((of("TSUKUB32"), of("TSUKUBA")), (Some("Tsukuba"), None));
        assert!(joined.len() > 50);
    }
}
