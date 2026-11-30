//! Keeping the orbits of the store fresh.
//!
//! Upstream revises spacecraft trajectories: a new navigation solution replaces the last one, a
//! prediction gives way to the arc reconstructed from tracking data. A file of the store is one
//! answer of one day, so it can go stale, and this module is what notices:
//!
//! * The fingerprint. One small request says whether the trajectory behind an object changed: for
//!   JPL Horizons the data sheet of the object ([`crate::horizons::parse_object_page`]: its
//!   `Revised:` date and a digest of the sheet, which names the trajectory files and says up to
//!   when they are fitted to data); for the ESA SPICE Service the mission's meta-kernel, which
//!   names every orbit kernel with its version ([`crate::esa::refresh_orbit`]).
//! * The ledger. Beside the files of each source (`horizons/sc28/orbits.json`,
//!   `esa/JUICE/orbits.json`) a [`Ledger`] records when upstream was last asked and what it said,
//!   and per table under which revision and when it was fetched and whether it reached into
//!   predicted time.
//! * What is fetched again: a table that reached into predicted time, whose revision is no longer
//!   the one upstream has, and that is in use (it overlaps the span asked for). A table that ended
//!   before the prediction began is an arc reconstructed from data and stays; one nobody looks at
//!   stays until somebody does, and is then fetched again without upstream being asked anew.
//! * Never worse: the new file is downloaded beside the old one and takes its place only after it
//!   passed its checks ([`crate::Store::refresh_checked`]); on any failure the old file stays and
//!   the ledger says what failed.
//! * [`Refresh`], the policy (`DOPPIO_ORBIT_REFRESH`, [`crate::Store::orbit_refresh`]): upstream
//!   is asked at most once a day per source, never, or every time; [`When::Now`] asks on demand.
//!   A store that is offline asks nothing.
//!
//! What this cannot see: a trajectory that upstream replaces without touching the data sheet or
//! the meta-kernel; a change of the planetary ephemeris Horizons reduces its geocentric tables
//! with; an arc already reconstructed that a later solution fits again ([`When::Force`] fetches
//! those too); and whatever a data sheet says in words this module does not read.

use std::collections::BTreeMap;
use std::io::Write;

use doppio_core::{Epoch, Error, Result, Tdb};
use serde::{Deserialize, Serialize};

use crate::horizons;
use crate::resource::Resource;
use crate::store::{Store, now_unix, write_atomic};

/// When upstream is asked whether the orbit of a spacecraft changed.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Refresh {
    /// At most once a day per spacecraft, and only when its orbit is asked for.
    #[default]
    Daily,
    /// Only on demand ([`When::Now`]).
    Never,
    /// Every time its orbit is asked for.
    Always,
}

impl Refresh {
    pub const NAMES: [&str; 3] = ["daily", "never", "always"];
    pub fn parse(s: &str) -> Option<Refresh> {
        let at = Self::NAMES.iter().position(|n| n.eq_ignore_ascii_case(s.trim()))?;
        Some([Refresh::Daily, Refresh::Never, Refresh::Always][at])
    }
    pub fn name(self) -> &'static str {
        Self::NAMES[self as usize]
    }
}

/// How a refresh was asked for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum When {
    /// In passing, while an orbit is being used: as the policy of the store says.
    Policy,
    /// On demand: upstream is asked now, whatever the policy.
    Now,
    /// On demand, and every table in use is fetched again whatever upstream says.
    Force,
}

/// One orbit table of the store.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct Table {
    /// The upstream revision it was fetched under.
    pub revision: String,
    pub fetched_unix: u64,
    /// It reached into predicted time then (or upstream did not say where the prediction began).
    pub predicted: bool,
}

/// How far the files fetched again put a spacecraft from where the old ones had it. This module
/// cannot measure that (it reads no ephemeris): whoever can writes it into the ledger.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Shift {
    /// When the files were fetched again, and the moment the shift is for (Unix times, UTC).
    pub fetched_unix: u64,
    pub at_unix: u64,
    /// The distance [km] and the angle as seen from the geocentre [arcsec].
    pub km: f64,
    pub arcsec: f64,
    /// The revision the old files were fetched under; empty: not known.
    pub was: String,
}

/// What the store knows about the freshness of the orbit files of one source.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Ledger {
    /// When upstream was last asked (Unix time; 0: never), and what failed last: asking, or
    /// fetching a table again. A success clears it.
    pub checked_unix: u64,
    pub error: Option<String>,
    /// What upstream said then: its revision, the day (MJD) that revision is of, and the first
    /// day (MJD) that is a prediction, where it says.
    pub revision: String,
    pub revised: Option<i32>,
    pub predicted_from: Option<i32>,
    /// File name -> its record.
    pub tables: BTreeMap<String, Table>,
    /// What the last refresh that fetched files again did to the orbit.
    pub moved: Option<Shift>,
}

impl Ledger {
    /// The ledger in directory `dir` of the store (`horizons/sc28`); empty if there is none.
    pub fn load(store: &Store, dir: &str) -> Ledger {
        let text = std::fs::read(store.root().join(dir).join("orbits.json"));
        text.ok().and_then(|bytes| serde_json::from_slice(&bytes).ok()).unwrap_or_default()
    }
    pub fn save(&self, store: &Store, dir: &str) -> Result<()> {
        let json = serde_json::to_vec_pretty(self).map_err(|e| Error::Other(format!("orbit ledger: {e}")))?;
        write_atomic(&store.root().join(dir).join("orbits.json"), |file, _| Ok(file.write_all(&json)?))
    }
    /// Is it time for `store` to ask upstream again, by its policy? Never when it is offline.
    pub fn due_now(&self, store: &Store) -> bool {
        !store.offline && self.due(store.orbit_refresh, now_unix())
    }
    /// Is it time to ask upstream again, at Unix time `now`? A failed attempt counts as one.
    pub fn due(&self, policy: Refresh, now: u64) -> bool {
        match policy {
            Refresh::Never => false,
            Refresh::Always => true,
            Refresh::Daily => now.saturating_sub(self.checked_unix) >= 86_400,
        }
    }
}

/// What a refresh did.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Outcome {
    /// Upstream was asked just now (and answered).
    pub checked: bool,
    /// The revision upstream has, as far as the store knows; empty: never asked.
    pub revision: String,
    /// Files fetched again (names for tables, paths below the store for kernels), with the
    /// revision each replaced.
    pub refetched: Vec<(String, String)>,
    /// Files of the store deleted because they are superseded.
    pub dropped: Vec<String>,
    /// What failed; whatever was in the store is still there.
    pub error: Option<String>,
}

/// The Horizons tables of object `id` kept fresh: see the module. `in_use` is the TDB span being
/// looked at; `about_to` is called with the name of each table right before it is fetched again
/// (the caller may want a last look at the old one).
pub fn refresh_horizons(
    store: &Store,
    id: i32,
    in_use: (Epoch<Tdb>, Epoch<Tdb>),
    when: When,
    about_to: &mut dyn FnMut(&str),
) -> Outcome {
    let dir = format!("horizons/sc{}", id.unsigned_abs());
    let table = |name: &str| {
        let (a, b, step) = horizons::table_span(name)?;
        Some(horizons::vectors(id, a, b, step)).filter(|r| r.path.ends_with(name))
    };
    refresh_tables(store, &dir, &horizons::object_page(id), &table, in_use, when, about_to)
}

/// [`refresh_horizons`] with the two things it asks upstream for spelled out: the data sheet, and
/// the request that makes the table of a file name.
// ponytail: tables are replaced in place, so nothing superseded piles up, but tables of
// overlapping spans are all kept (one per span ever asked for, a megabyte each at one minute):
// drop a table that another one covers at least as finely and as freshly if a store ever grows.
pub fn refresh_tables(
    store: &Store,
    dir: &str,
    page: &Resource,
    table: &dyn Fn(&str) -> Option<Resource>,
    in_use: (Epoch<Tdb>, Epoch<Tdb>),
    when: When,
    about_to: &mut dyn FnMut(&str),
) -> Outcome {
    let (mut ledger, mut out, now) = (Ledger::load(store, dir), Outcome::default(), now_unix());
    let was = ledger.clone();
    if store.offline || (when == When::Policy && store.orbit_refresh == Refresh::Never) {
        out.revision = ledger.revision;
        out.error = (when != When::Policy).then(|| "the data store is offline: nothing was asked".to_string());
        return out;
    }
    let mut asked = true;
    if when != When::Policy || ledger.due(store.orbit_refresh, now) {
        // the sheet itself goes through the same door: an error page never replaces the last good one
        let read = |path: &std::path::Path| horizons::parse_object_page(&std::fs::read_to_string(path)?);
        ledger.checked_unix = now;
        match store.refresh_checked(page, &|tmp| read(tmp).map(drop)).and_then(|path| read(&path)) {
            Ok(sheet) => {
                (ledger.revision, ledger.revised, ledger.predicted_from) =
                    (sheet.revision, sheet.revised, sheet.predicted_from);
                (ledger.error, out.checked) = (None, true);
            }
            Err(e) => (ledger.error, asked) = (Some(format!("asking upstream: {e}")), false),
        }
    }
    let managed = store.list().unwrap_or_default();
    let prefix = format!("{dir}/");
    let files = managed.iter().filter_map(|c| Some((c.entry.path.strip_prefix(&prefix)?, c.entry.fetched_unix)));
    // (upstream did not answer, or was never asked: there is nothing to hold the tables against)
    let known = asked && !ledger.revision.is_empty();
    // in passing, what failed is tried again when upstream is next asked, not on every use
    let again = when != When::Policy || out.checked || was.error.is_none();
    let mut failed = None;
    for (name, fetched_unix) in files.filter(|_| known) {
        let Some((a, b, step)) = horizons::table_span(name) else { continue };
        let predicts = |ledger: &Ledger| ledger.predicted_from.is_none_or(|day| b.day() >= day);
        let record = ledger.tables.get(name).filter(|t| t.fetched_unix == fetched_unix).cloned().unwrap_or_else(|| {
            // fetched outside this module (a first fetch): under the present revision if that was
            // after upstream was last asked, or after the day the revision is of; else unknown,
            // and then nothing is known about where the prediction began for it either
            let day = 40_587 + (fetched_unix / 86_400) as i32;
            let under = fetched_unix >= was.checked_unix.max(1) && was.revision == ledger.revision
                || ledger.revised.is_some_and(|revised| day > revised);
            let revision = if under { ledger.revision.clone() } else { String::new() };
            Table { revision, fetched_unix, predicted: !under || predicts(&ledger) }
        });
        let used = a <= in_use.1 && in_use.0 <= b;
        let stale = record.predicted && record.revision != ledger.revision;
        if !used || !(stale && again || when == When::Force) {
            // (a table of unknown revision gets its record when it is used, not before)
            if !record.revision.is_empty() {
                ledger.tables.insert(name.to_string(), record);
            }
            continue;
        }
        about_to(name);
        let request = table(name).ok_or_else(|| Error::Other(format!("{name}: no request makes this table")));
        let valid = |tmp: &std::path::Path| horizons::check_table(&std::fs::read_to_string(tmp)?, a, b, step);
        match request.and_then(|r| store.refresh_checked(&r, &valid)) {
            Ok(_) => {
                // (the time the manifest has for it: that is how the record is recognised as its own)
                let path = format!("{prefix}{name}");
                let entry = store.list().ok().and_then(|all| all.into_iter().find(|c| c.entry.path == path));
                let fresh = Table { revision: ledger.revision.clone(), predicted: predicts(&ledger), fetched_unix: 0 };
                let fetched_unix = entry.map_or_else(now_unix, |c| c.entry.fetched_unix);
                ledger.tables.insert(name.to_string(), Table { fetched_unix, ..fresh });
                out.refetched.push((name.to_string(), record.revision));
            }
            Err(e) => failed = Some(format!("{name}: {e}")),
        }
    }
    if failed.is_some() || !out.refetched.is_empty() {
        ledger.error = failed;
    }
    // records of tables that are gone, or that were replaced behind the ledger's back
    let managed = store.list().unwrap_or_default();
    let there = |name: &str, t: &Table| {
        managed
            .iter()
            .any(|c| c.entry.path.strip_prefix(&prefix) == Some(name) && c.entry.fetched_unix == t.fetched_unix)
    };
    ledger.tables.retain(|name, t| there(name, t));
    (out.revision, out.error) = (ledger.revision.clone(), ledger.error.clone());
    if ledger != was
        && let Err(e) = ledger.save(store, dir)
    {
        out.error.get_or_insert(e.to_string());
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn policy_and_the_daily_limit() {
        assert_eq!(Refresh::parse(" Daily"), Some(Refresh::Daily));
        assert_eq!((Refresh::parse("never"), Refresh::parse("ALWAYS")), (Some(Refresh::Never), Some(Refresh::Always)));
        assert_eq!((Refresh::parse("weekly"), Refresh::Always.name()), (None, "always"));
        let ledger = Ledger { checked_unix: 1_000_000, ..Default::default() };
        // a day after the last check, not a second before; never asked: due
        assert!(!ledger.due(Refresh::Daily, 1_000_000 + 86_399) && ledger.due(Refresh::Daily, 1_000_000 + 86_400));
        assert!(Ledger::default().due(Refresh::Daily, 1_795_000_000));
        assert!(!ledger.due(Refresh::Never, u64::MAX) && ledger.due(Refresh::Always, 1_000_000));
    }
}
