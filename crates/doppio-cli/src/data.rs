//! `doppio data`: the local data store (`$DOPPIO_DATA`, else `~/.doppio`).

use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use clap::Subcommand;
use doppio::doppio_core::constants::ARCSEC;
use doppio::doppio_core::{Epoch, Error, Utc};
use doppio::doppio_data::eop::{C04Series, c04, finals_all, leap_seconds};
use doppio::doppio_data::orbits::When;
use doppio::doppio_data::{
    Resource, Status, Store, Verdict, bundled, catalogs, host, kernels, media, offline_flag, packs,
};
use doppio::library::{self, Spacecraft};

use crate::output::{self, Downloads, Progress};
use crate::{Global, exit_code, products, usage};

/// Single resources `data fetch` knows by name, besides the planetary ephemerides.
const RESOURCES: [&str; 11] = [
    "leap-seconds",
    "finals",
    "c04",
    "c04-14",
    "c04-08",
    "c04-05",
    "gpt3",
    "mar099s",
    "earthstns",
    "naif0012",
    "sched-locations",
];

#[derive(Subcommand)]
pub enum Data {
    /// Download into the store: packs, single resources, or whatever a VEX experiment needs
    #[command(after_help = "\
Packs:      core (42 MB: DE440s, leap seconds, EOP; the GPT3 grid is bundled),
            legacy-de (147 MB: DE405, DE421, DE430), mex-gr035 (260 MB), vex-em081 (26 MB),
            vgosdb (16 MB), plan (4 MB: spacecraft list, station catalogue;
            the calibrator catalogue is bundled)
Resources:  de440s de440 de440t de442s de442 de432s de430 de421 de405, leap-seconds, finals,
            c04, c04-14, c04-08, c04-05, gpt3, mar099s, earthstns, naif0012, sched-locations

Examples:
  doppio data fetch core                          before the first run
  doppio data fetch gr035.vix --spacecraft mex    all this experiment needs: orbit, EOP, media
  doppio data fetch gr035.vix --spacecraft mex --legacy all     ... and pypride's inputs
  doppio data fetch de421 leap-seconds

Files already in the store are kept; EOP and leap seconds are refreshed when stale. The files of
packs and resources come several at a time (four, two from one host), each with its progress
line on a terminal; in a pipe or with --json there is one line per finished file on stderr.
The files of an experiment are fetched one after the other, with one line for all of them.")]
    Fetch {
        /// Pack names, resource names, or VEX files
        #[arg(required = true, value_name = "PACK|RESOURCE|VEX")]
        what: Vec<String>,
    },
    /// Bring what the store already holds up to date: files that go stale, spacecraft orbits
    #[command(after_help = "\
Examples:
  doppio data update                        everything the store holds that upstream renews
  doppio data update --json | jq '.files[] | select(.outcome | startswith(\"FAILED\"))'

Two things are looked after:

  * The files that go stale: finals2000A and 20 C04 (Earth orientation, a day), leap seconds,
    the planner station catalogue and the Horizons list of spacecraft (30 days). One that is
    past its age is fetched again, several at a time as `doppio data fetch` does. One the
    store does not have is not fetched (`doppio data fetch` is for that), and one placed by
    hand stays as it is.
  * The spacecraft orbits: what `doppio data refresh` does without arguments, for every
    spacecraft the store has orbit files of. Files doppio did not fetch itself are never
    replaced: where the data sheet or kernel listing of a spacecraft is one, its row says
    FAILED (exit code 1); where the store lacks it, it is fetched.

A new file replaces the old one only after it arrived whole; one that cannot be fetched is
reported in its row, the others are still done, and the exit code is then 1. Refused with
--offline (exit code 2).")]
    Update,
    /// List what doppio downloaded, and how complete each pack is
    #[command(after_help = "\
Examples:
  doppio data ls
  doppio data ls --json | jq '.files[] | select(.size > 1e7) | .path'

Files you placed in the store yourself are used but not listed: doppio never refreshes or
deletes them.")]
    Ls,
    /// Re-hash every downloaded file against the manifest (exit code 4 if one is missing or changed)
    #[command(after_help = "\
Examples:
  doppio data verify
  doppio data verify --json | jq .changed")]
    Verify,
    /// Ask upstream whether spacecraft orbits in the store were revised; fetch again what was
    #[command(after_help = "\
Examples:
  doppio data refresh                       every spacecraft the store holds an orbit of
  doppio data refresh juice mex             these two
  doppio data refresh juice --at 2027-03-01T12:00:00     the files in use around that date
  doppio data refresh juice --all --force   every file of JUICE, whatever upstream says

One small request per spacecraft says whether its trajectory was revised: the data sheet of
JPL Horizons (its revision date and a digest), the meta-kernel of the ESA SPICE Service (the
orbit kernels it names). Fetched again are the files in use (those that overlap the two days
before the clock and the ten after; --all: every one) that reached into predicted time under a
revision upstream no longer has; an arc that was already fitted to tracking data stays (--force
fetches it too). A new file replaces the old one only after it checked out; if anything fails
the old file stays, the row says FAILED and the exit code is 1. The last column is how far the
new files move the spacecraft at the clock time: kilometres, and the angle from the geocentre.

Without this command an orbit is kept fresh in passing, whenever it is used: upstream is asked
at most once a day per spacecraft. DOPPIO_ORBIT_REFRESH=never leaves that to this command,
=always asks on every use; offline nothing is asked.")]
    Refresh {
        /// Spacecraft (slug, name, alias or NAIF id) [default: all with an orbit in the store]
        #[arg(value_name = "SPACECRAFT", allow_negative_numbers = true)]
        names: Vec<String>,
        /// The clock: which files are in use, and where the change is measured [default: now]
        #[arg(long, value_name = "UTC")]
        at: Option<String>,
        /// Every orbit file of the store, not only those in use around the clock
        #[arg(long)]
        all: bool,
        /// Fetch the files again even if upstream says nothing changed
        #[arg(long)]
        force: bool,
    },
    /// Delete the downloaded files of packs; files you placed yourself are never touched
    #[command(after_help = "\
Examples:
  doppio data prune legacy-de -n        what it would free
  doppio data prune legacy-de vgosdb

A file shared with another pack goes too; it is fetched again on demand.")]
    Prune {
        /// Pack names: core, legacy-de, mex-gr035, vex-em081, vgosdb, plan
        #[arg(required = true, value_name = "PACK")]
        pack: Vec<String>,
        /// Only say what would be deleted
        #[arg(short = 'n', long)]
        dry_run: bool,
    },
}

fn resources(name: &str) -> anyhow::Result<Vec<Resource>> {
    if packs::PACKS.contains(&name) {
        return Ok(packs::pack(name)?);
    }
    Ok(vec![match name {
        "leap-seconds" => leap_seconds(),
        "finals" => finals_all(),
        "c04" => c04(C04Series::C20),
        "c04-14" => c04(C04Series::LegacyC14),
        "c04-08" => c04(C04Series::LegacyC08),
        "c04-05" => c04(C04Series::LegacyC05),
        "gpt3" => media::gpt3_grid(true),
        "mar099s" => kernels::mars_satellites(),
        "earthstns" => kernels::earth_stations(), // read with [stations] kernels = ["earthstns"]
        "naif0012" => kernels::lsk(),             // not read by doppio: for tools/oracle and SPICE users
        "sched-locations" => catalogs::sched_locations(),
        de if kernels::DE_NAMES.contains(&de) => kernels::de(de)?,
        _ => {
            return Err(usage(format!(
                "{name:?} is not a pack ({}), a resource ({}, {}) or a readable VEX file",
                packs::PACKS.join(", "),
                kernels::DE_NAMES.join(", "),
                RESOURCES.join(", ")
            )));
        }
    }])
}

fn pack(name: &str) -> anyhow::Result<Vec<Resource>> {
    packs::pack(name).map_err(|_| usage(format!("{name:?} is not a pack; the packs are {}", packs::PACKS.join(", "))))
}

/// Bring `files` into the store, their downloads several at a time ([`Store::fetch_all`]) and
/// shown by `ui`: the outcome of each as the tables word it, and the worst exit code.
fn fetch_files(store: &Store, ui: &Downloads, files: &[Resource]) -> anyhow::Result<(Vec<String>, u8)> {
    let mut before = files.iter().map(|r| store.status(r)).collect::<Result<Vec<_>, _>>()?;
    // there is something to do for a file that is missing, or stale where it can be fetched again
    let todo = |status: Status| status == Status::Missing || status == Status::Stale && !store.offline;
    // a file named twice (two packs hold it) is brought in by its first mention: the later ones
    // find it in the store, and are neither counted nor reported as fetched
    for i in 1..files.len() {
        if todo(before[i]) && files[..i].iter().any(|r| r.path == files[i].path) {
            before[i] = Status::Fresh;
        }
    }
    let outcome = |i: usize, fetched: &Result<PathBuf, Error>| match fetched {
        Ok(path) => {
            let bytes = std::fs::metadata(path).map_or(0, |m| m.len());
            let how = match before[i] {
                Status::Fresh => "in the store",
                Status::Unmanaged => "in the store (placed by hand)",
                Status::Stale if store.offline => "in the store (stale: not fetched again offline)",
                Status::Missing if bundled::find(&files[i].path).is_some() => "bundled: unpacked",
                Status::Missing | Status::Stale => "fetched",
            };
            format!("{how}, {}", output::size(bytes))
        }
        Err(e) => format!("FAILED: {e}"),
    };
    // the progress counts and reports the files there is something to do for
    ui.expect(before.iter().filter(|status| todo(**status)).count());
    let fetched = store.fetch_all(files, &|i, done| {
        if todo(before[i]) {
            ui.finished(&format!("{}: {}", files[i].usable_path(), outcome(i, done)));
        }
    });
    let mut code = 0;
    let outcomes = fetched.into_iter().enumerate().map(|(i, done)| {
        let text = outcome(i, &done);
        if let Err(e) = done {
            code = code.max(exit_code(&anyhow::Error::new(e)));
        }
        text
    });
    Ok((outcomes.collect(), code))
}

/// The rows of a file table for `--json`; `first` names what the first column holds.
fn files_json(first: &str, rows: &[Vec<String>]) -> Vec<serde_json::Value> {
    rows.iter().map(|r| serde_json::json!({ first: r[0], "path": r[1], "outcome": r[2] })).collect()
}

fn fetch(global: &Global, store: &Store, ui: &Downloads, what: &[String]) -> anyhow::Result<u8> {
    let config = global.config()?;
    let experiment = |name: &String| Path::new(name).is_file();
    // packs and resources first, all of them at once; the rows stay in the order of the arguments
    let mut files = Vec::new();
    for (k, name) in what.iter().enumerate().filter(|(_, name)| !experiment(name)) {
        files.extend(resources(name)?.into_iter().map(|r| (k, r)));
    }
    let (of, files): (Vec<usize>, Vec<Resource>) = files.into_iter().unzip();
    // (the experiments are read before anything is fetched: a file that is no VEX file ends the
    // command while the store is still as it was)
    let mut experiments = Vec::new();
    for (k, name) in what.iter().enumerate().filter(|(_, name)| experiment(name)) {
        experiments.push((k, products::read_vex(Path::new(name))?));
    }
    let (outcomes, code) = fetch_files(store, ui, &files)?;
    ui.close();
    let mut rows = vec![Vec::new(); what.len()];
    for ((k, r), outcome) in of.into_iter().zip(&files).zip(outcomes) {
        rows[k].push(vec![what[k].clone(), r.usable_path().to_string(), outcome]);
    }
    for (k, exp) in experiments {
        // an experiment: building its context fetches whatever is missing, and so does the first use
        // of a station that observes (the gridded troposphere, if the site product lacks it)
        let ctx = products::context(global, config.clone(), &exp, 0.0)?;
        let observes = |code: &str| exp.scans.iter().any(|scan| scan.stations.iter().any(|s| s.code == code));
        for station in exp.stations.iter().filter(|s| observes(&s.code)) {
            doppio::observer_of(&ctx, station)?;
        }
        let provenance = ctx.provenance();
        rows[k] = provenance
            .files
            .into_iter()
            .map(|f| vec![exp.name.clone(), f.path, format!("ready ({})", f.role)])
            .collect();
    }
    let rows: Vec<Vec<String>> = rows.into_iter().flatten().collect();
    let mut out = output::stdout();
    if global.json {
        writeln!(out, "{}", serde_json::json!({ "store": store.root(), "files": files_json("what", &rows) }))?;
    } else {
        output::table(&mut out, &["what", "file", "outcome"], &rows)?;
    }
    out.flush()?;
    if code != 0 {
        let offline = if store.offline { " (the store is offline: drop --offline / DOPPIO_OFFLINE)" } else { "" };
        let _ = writeln!(
            std::io::stderr(),
            "error: not everything could be fetched into {}{offline}",
            store.root().display()
        );
    }
    Ok(code)
}

/// The error of a command that only asks upstream, on a store that is offline: what switched the
/// network off, and the way out. A shell that once ran `export DOPPIO_OFFLINE=1` stays offline.
fn offline_refusal(command: &str) -> anyhow::Error {
    let why = match std::env::var("DOPPIO_OFFLINE") {
        Ok(value) if offline_flag(Some(&value)) => format!(
            "DOPPIO_OFFLINE={value} is set in this shell. `unset DOPPIO_OFFLINE` lifts it; for this command \
             alone: `DOPPIO_OFFLINE=0 doppio data {command}`"
        ),
        _ => "--offline was given, or the configuration says `[data] offline = true`".to_string(),
    };
    usage(format!("data {command} asks upstream, and the store is offline: {why}"))
}

/// `data update`: the files of the store that go stale, then its orbits.
fn update(global: &Global, store: &Store, ui: &Downloads) -> anyhow::Result<u8> {
    if store.offline {
        return Err(offline_refusal("update"));
    }
    // the files that go stale, where the store has a copy: an old one is fetched again
    let mut files = Vec::new();
    for r in packs::aging()? {
        if store.status(&r)? != Status::Missing {
            files.push(r);
        }
    }
    let (outcomes, code) = fetch_files(store, ui, &files)?;
    let max_age = |r: &Resource| match r.max_age.map_or(0.0, |age| age.as_secs_f64() / 86_400.0) {
        1.0 => "1 day".to_string(),
        days => format!("{days} days"),
    };
    let rows: Vec<Vec<String>> =
        files.iter().zip(outcomes).map(|(r, o)| vec![max_age(r), r.usable_path().into(), o]).collect();
    // the orbits, as `data refresh` without arguments. The spacecraft are those of the list the
    // store has by now: nothing is fetched to find out what there is to update.
    let mut cached = Store::at(store.root());
    cached.offline = true;
    let library = library::all_spacecraft(&cached).or_else(|_| library::spacecraft())?;
    let crafts: Vec<&Spacecraft> = library.iter().filter(|sc| library::orbit_in_store(store, sc)).collect();
    let at = now();
    let (orbits, orbits_json, failed) = refresh_orbits(store, ui, &crafts, at, false, When::Now);
    ui.close();
    let mut out = output::stdout();
    if global.json {
        let files = files_json("max_age", &rows);
        let all = serde_json::json!({ "store": store.root(), "files": files, "at": output::stamp(at), "orbits": orbits_json });
        writeln!(out, "{all}")?;
    } else if rows.is_empty() && orbits.is_empty() {
        let root = store.root().display();
        writeln!(out, "nothing to update: {root} holds no file that goes stale and no spacecraft orbit")?;
    } else {
        if !rows.is_empty() {
            output::table(&mut out, &["max age", "file", "outcome"], &rows)?;
        }
        if !orbits.is_empty() {
            if !rows.is_empty() {
                writeln!(out)?;
            }
            orbit_table(&mut out, at, &orbits)?;
        }
    }
    out.flush()?;
    let code = code.max(u8::from(failed));
    if code != 0 {
        let _ = writeln!(
            std::io::stderr(),
            "error: not everything in {} could be brought up to date",
            store.root().display()
        );
    }
    Ok(code)
}

fn ls(global: &Global, store: &Store) -> anyhow::Result<u8> {
    let files = store.list()?;
    let total: u64 = files.iter().map(|c| c.disk_bytes).sum();
    let mut pack_rows = Vec::new();
    for name in packs::PACKS {
        let resources = packs::pack(name)?;
        let mut present = 0;
        for r in &resources {
            present += usize::from(store.status(r)? != Status::Missing);
        }
        pack_rows.push((name, present, resources.len()));
    }
    let mut out = output::stdout();
    if global.json {
        let files: Vec<_> = files
            .iter()
            .map(|c| {
                let mut entry = serde_json::to_value(&c.entry)?;
                entry["disk_bytes"] = c.disk_bytes.into();
                Ok(entry)
            })
            .collect::<serde_json::Result<_>>()?;
        let packs: Vec<_> = pack_rows
            .iter()
            .map(|(name, present, of)| serde_json::json!({ "name": name, "present": present, "files": of }))
            .collect();
        let all = serde_json::json!({ "store": store.root(), "files": files, "total_bytes": total, "packs": packs });
        writeln!(out, "{}", serde_json::to_string_pretty(&all)?)?;
        return Ok(0);
    }
    let rows: Vec<Vec<String>> = files
        .iter()
        .map(|c| {
            let from = if c.entry.url.starts_with("bundled") { "bundled" } else { host(&c.entry.url) };
            let day = c.entry.fetched_utc.get(..10).unwrap_or("-");
            vec![c.entry.path.clone(), output::size(c.disk_bytes), day.to_string(), from.to_string()]
        })
        .collect();
    if !rows.is_empty() {
        output::table(&mut out, &["file", "size", "fetched", "from"], &rows)?;
        writeln!(out)?;
    }
    writeln!(
        out,
        "{} files, {} downloaded into {} (files placed by hand are not listed)",
        files.len(),
        output::size(total),
        store.root().display()
    )?;
    let rows: Vec<Vec<String>> =
        pack_rows.iter().map(|(name, present, of)| vec![name.to_string(), format!("{present}/{of}")]).collect();
    writeln!(out)?;
    output::table(&mut out, &["pack", "present"], &rows)?;
    if files.is_empty() {
        writeln!(out, "\nThe store is empty: `doppio data fetch core` fetches what every run needs.")?;
    }
    Ok(0)
}

fn verify(global: &Global, store: &Store) -> anyhow::Result<u8> {
    let verdicts = {
        let _progress = Progress::start(global.quiet, format!("hashing the files of {}", store.root().display()));
        store.verify()?
    };
    let of = |want: fn(&Verdict) -> bool| -> Vec<&str> {
        verdicts.iter().filter(|(_, v)| want(v)).map(|(path, _)| path.as_str()).collect()
    };
    let (missing, corrupt) = (of(|v| *v == Verdict::Missing), of(|v| matches!(v, Verdict::Corrupt(_))));
    let ok = verdicts.len() - missing.len() - corrupt.len();
    let mut out = output::stdout();
    if global.json {
        writeln!(
            out,
            "{}",
            serde_json::json!({ "store": store.root(), "ok": ok, "missing": missing, "changed": corrupt })
        )?;
    } else {
        for (what, paths) in [("MISSING", &missing), ("CHANGED", &corrupt)] {
            paths.iter().try_for_each(|path| writeln!(out, "{what}  {path}"))?;
        }
        writeln!(out, "{ok} files match the manifest, {} missing, {} changed", missing.len(), corrupt.len())?;
    }
    out.flush()?;
    if missing.is_empty() && corrupt.is_empty() {
        return Ok(0);
    }
    eprintln!(
        "hint: delete a changed file from {} and fetch it again (`doppio data fetch`, or simply the next run)",
        store.root().display()
    );
    Ok(4)
}

fn prune(global: &Global, store: &Store, names: &[String], dry_run: bool) -> anyhow::Result<u8> {
    let mut doomed = Vec::new();
    for name in names {
        doomed.extend(pack(name)?);
    }
    // what is there to delete: the manifest entries of these packs
    let files: Vec<_> = store.list()?.into_iter().filter(|c| doomed.iter().any(|r| r.path == c.entry.path)).collect();
    let bytes = if dry_run { files.iter().map(|c| c.disk_bytes).sum() } else { store.prune(&doomed)? };
    let mut out = output::stdout();
    let paths: Vec<&str> = files.iter().map(|c| c.entry.path.as_str()).collect();
    if global.json {
        writeln!(out, "{}", serde_json::json!({ "dry_run": dry_run, "files": paths, "bytes": bytes }))?;
    } else {
        paths.iter().try_for_each(|path| writeln!(out, "{path}"))?;
        let verb = if dry_run { "would delete" } else { "deleted" };
        writeln!(out, "{verb} {} files, {} of {}", files.len(), output::size(bytes), names.join(", "))?;
    }
    Ok(0)
}

/// The clock of a refresh that was given none.
fn now() -> Epoch<Utc> {
    let unix = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_secs());
    Epoch::new(40_587 + (unix / 86_400) as i32, (unix % 86_400) as f64)
}

/// Hold the orbits of `crafts` against upstream ([`library::refresh_orbit`]), one spacecraft at a
/// time: the rows of the orbit table, the same for `--json`, and whether anything failed.
// ponytail: one spacecraft after the other (a question of a few kB each, and the files it brings
// are fetched one by one inside the library); run them through the transfer slots of the store
// like the files of `fetch_files` once a store holds enough orbits for the wait to matter.
fn refresh_orbits(
    store: &Store,
    ui: &Downloads,
    crafts: &[&Spacecraft],
    at: Epoch<Utc>,
    all: bool,
    when: When,
) -> (Vec<Vec<String>>, Vec<serde_json::Value>, bool) {
    // in use: what is being looked at now and in the days ahead (all: any date)
    let in_use = if all {
        (Epoch::new(0, 0.0), Epoch::new(200_000, 0.0))
    } else {
        (at.shift(-2.0 * 86_400.0), at.shift(10.0 * 86_400.0))
    };
    let (mut rows, mut json, mut failed) = (Vec::new(), Vec::new(), false);
    for (k, sc) in crafts.iter().enumerate() {
        ui.stage(format!("{} ({} of {}): asking upstream", sc.name, k + 1, crafts.len()));
        let done = library::refresh_orbit(store, sc, in_use, at, when);
        if done.is_empty() {
            rows.push(vec![
                sc.slug.clone(),
                "-".into(),
                "-".into(),
                "-".into(),
                "-".into(),
                "no orbit of it in the store".into(),
            ]);
        }
        for r in done {
            let o = &r.outcome;
            failed |= o.error.is_some();
            let was: Vec<&str> = o.refetched.iter().map(|f| f.1.as_str()).filter(|rev| !rev.is_empty()).collect();
            let moved = r.moved.map(|m| (m.distance / 1e3, m.angle / ARCSEC));
            let note = match (&o.error, o.refetched.is_empty()) {
                (Some(e), _) => format!("FAILED, the old files are kept: {e}"),
                (None, true) if o.dropped.is_empty() => "nothing to fetch again".to_string(),
                (None, true) => format!("{} superseded files deleted", o.dropped.len()),
                (None, false) if was.is_empty() => "fetched under a revision not known".to_string(),
                (None, false) => format!("was {}", was[0]),
            };
            rows.push(vec![
                sc.slug.clone(),
                r.source.clone(),
                o.revision.clone(),
                if o.refetched.is_empty() { "-".into() } else { format!("{} files", o.refetched.len()) },
                moved.map_or("-".into(), |(km, arcsec)| format!("{km:.3} km, {arcsec:.4} arcsec")),
                note,
            ]);
            json.push(serde_json::json!({
                "spacecraft": sc.slug, "source": r.source, "asked": o.checked, "revision": o.revision,
                "fetched_again": o.refetched.iter().map(|f| serde_json::json!({ "file": f.0, "was": f.1 })).collect::<Vec<_>>(),
                "deleted": o.dropped, "moved_km": moved.map(|m| m.0), "moved_arcsec": moved.map(|m| m.1), "error": o.error,
            }));
        }
    }
    (rows, json, failed)
}

/// The table of [`refresh_orbits`].
fn orbit_table(out: &mut impl Write, at: Epoch<Utc>, rows: &[Vec<String>]) -> std::io::Result<()> {
    let moved = format!("moved at {}", &output::stamp(at)[..16]);
    output::table(out, &["spacecraft", "source", "upstream revision", "fetched again", &moved, "note"], rows)
}

fn refresh(
    global: &Global,
    store: &Store,
    ui: &Downloads,
    names: &[String],
    at: Option<&str>,
    all: bool,
    force: bool,
) -> anyhow::Result<u8> {
    if store.offline {
        return Err(offline_refusal("refresh"));
    }
    let at = match at {
        Some(text) => Epoch::<Utc>::parse(text).map_err(|e| usage(format!("--at {text}: {e}")))?,
        None => now(),
    };
    let library = library::all_spacecraft(store).or_else(|_| library::spacecraft())?;
    let mut crafts = Vec::new();
    for name in names {
        let found = library::find_spacecraft(&library, name);
        crafts.push(
            found.ok_or_else(|| {
                usage(format!("{name:?} is not a spacecraft of the library (slug, name, alias or NAIF id, as `doppio plan` takes them)"))
            })?,
        );
    }
    if names.is_empty() {
        crafts.extend(library.iter().filter(|sc| library::orbit_in_store(store, sc)));
    }
    let when = if force { When::Force } else { When::Now };
    let (rows, json, failed) = refresh_orbits(store, ui, &crafts, at, all, when);
    ui.close();
    let mut out = output::stdout();
    if global.json {
        writeln!(out, "{}", serde_json::json!({ "store": store.root(), "at": output::stamp(at), "orbits": json }))?;
    } else {
        orbit_table(&mut out, at, &rows)?;
    }
    out.flush()?;
    Ok(u8::from(failed))
}

pub fn run(global: &Global, command: &Data) -> anyhow::Result<u8> {
    let mut store = global.store(&global.config()?)?;
    // what the store says about its transfers goes to the progress display
    let ui = Arc::new(Downloads::start(global.quiet, global.json));
    let watcher = ui.clone();
    store.progress = Some(Box::new(move |transfer| watcher.watch(transfer)));
    match command {
        Data::Fetch { what } => fetch(global, &store, &ui, what),
        Data::Update => update(global, &store, &ui),
        Data::Ls => ls(global, &store),
        Data::Verify => verify(global, &store),
        Data::Refresh { names, at, all, force } => refresh(global, &store, &ui, names, at.as_deref(), *all, *force),
        Data::Prune { pack, dry_run } => prune(global, &store, pack, *dry_run),
    }
}
