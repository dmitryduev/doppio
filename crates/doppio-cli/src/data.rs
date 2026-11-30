//! `doppio data`: the local data store (`$DOPPIO_DATA`, else `~/.doppio`).

use std::io::Write;
use std::path::Path;

use clap::Subcommand;
use doppio::doppio_core::constants::ARCSEC;
use doppio::doppio_core::{Epoch, Utc};
use doppio::doppio_data::eop::{C04Series, c04, finals_all, leap_seconds};
use doppio::doppio_data::orbits::When;
use doppio::doppio_data::{Resource, Status, Store, Verdict, bundled, kernels, media, packs};
use doppio::library;

use crate::output::{self, Progress};
use crate::{Global, exit_code, products, usage};

/// Single resources `data fetch` knows by name, besides the planetary ephemerides.
const RESOURCES: [&str; 9] =
    ["leap-seconds", "finals", "c04", "c04-14", "c04-08", "c04-05", "gpt3", "mar099s", "naif0012"];

#[derive(Subcommand)]
pub enum Data {
    /// Download into the store: packs, single resources, or whatever a VEX experiment needs
    #[command(after_help = "\
Packs:      core (42 MB: DE440s, leap seconds, EOP; the GPT3 grid is bundled),
            legacy-de (147 MB: DE405, DE421, DE430), mex-gr035 (228 MB), vex-em081 (26 MB),
            vgosdb (16 MB), plan (4 MB: spacecraft list, station catalogue;
            the calibrator catalogue is bundled)
Resources:  de440s de440 de440t de442s de442 de430 de421 de405, leap-seconds, finals,
            c04, c04-14, c04-08, c04-05, gpt3, mar099s, naif0012

Examples:
  doppio data fetch core                          before the first run
  doppio data fetch gr035.vix --spacecraft mex    all this experiment needs: orbit, EOP, media
  doppio data fetch gr035.vix --spacecraft mex --legacy all     ... and pypride's inputs
  doppio data fetch de421 leap-seconds

Files already in the store are kept; EOP and leap seconds are refreshed when stale.")]
    Fetch {
        /// Pack names, resource names, or VEX files
        #[arg(required = true, value_name = "PACK|RESOURCE|VEX")]
        what: Vec<String>,
    },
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
        #[arg(value_name = "SPACECRAFT")]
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
        "naif0012" => kernels::lsk(), // not read by doppio: for tools/oracle and SPICE users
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

fn fetch(global: &Global, store: &Store, what: &[String]) -> anyhow::Result<u8> {
    let config = global.config()?;
    // (what, file, outcome), and the worst exit code
    let (mut rows, mut code) = (Vec::new(), 0);
    for name in what {
        if Path::new(name).is_file() {
            // an experiment: building its context fetches whatever is missing
            let exp = products::read_vex(Path::new(name))?;
            let provenance = products::context(global, config.clone(), &exp, 0.0)?.provenance();
            rows.extend(
                provenance.files.into_iter().map(|f| vec![exp.name.clone(), f.path, format!("ready ({})", f.role)]),
            );
            continue;
        }
        let resources = resources(name)?;
        for (i, r) in resources.iter().enumerate() {
            let before = store.status(r)?;
            let _progress = Progress::start(global.quiet, format!("{name} {}/{}: {}", i + 1, resources.len(), r.path));
            let outcome = match store.fetch(r) {
                Ok(path) => {
                    let bytes = std::fs::metadata(&path).map_or(0, |m| m.len());
                    let how = match before {
                        Status::Fresh => "in the store",
                        Status::Unmanaged => "in the store (placed by hand)",
                        Status::Missing if bundled::find(&r.path).is_some() => "bundled: unpacked",
                        Status::Missing | Status::Stale => "fetched",
                    };
                    format!("{how}, {}", output::size(bytes))
                }
                Err(e) => {
                    let e = anyhow::Error::new(e);
                    code = code.max(exit_code(&e));
                    format!("FAILED: {e}")
                }
            };
            rows.push(vec![name.clone(), r.usable_path().to_string(), outcome]);
        }
    }
    let mut out = output::stdout();
    if global.json {
        let files: Vec<_> =
            rows.iter().map(|r| serde_json::json!({ "what": r[0], "path": r[1], "outcome": r[2] })).collect();
        writeln!(out, "{}", serde_json::json!({ "store": store.root(), "files": files }))?;
    } else {
        output::table(&mut out, &["what", "file", "outcome"], &rows)?;
    }
    out.flush()?;
    if code != 0 {
        let offline = if store.offline { " (the store is offline: drop --offline / DOPPIO_OFFLINE)" } else { "" };
        eprintln!("error: not everything could be fetched into {}{offline}", store.root().display());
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
            let host = c.entry.url.split("://").nth(1).and_then(|rest| rest.split('/').next()).unwrap_or("-");
            let host = if c.entry.url.starts_with("bundled") { "bundled" } else { host };
            let day = c.entry.fetched_utc.get(..10).unwrap_or("-");
            vec![c.entry.path.clone(), output::size(c.disk_bytes), day.to_string(), host.to_string()]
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

fn refresh(
    global: &Global,
    store: &Store,
    names: &[String],
    at: Option<&str>,
    all: bool,
    force: bool,
) -> anyhow::Result<u8> {
    if store.offline {
        return Err(usage("data refresh asks upstream: not with --offline / DOPPIO_OFFLINE"));
    }
    let at = match at {
        Some(text) => Epoch::<Utc>::parse(text).map_err(|e| usage(format!("--at {text}: {e}")))?,
        None => {
            let unix = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_secs());
            Epoch::new(40_587 + (unix / 86_400) as i32, (unix % 86_400) as f64)
        }
    };
    // in use: what is being looked at now and in the days ahead (--all: any date)
    let in_use = if all {
        (Epoch::new(0, 0.0), Epoch::new(200_000, 0.0))
    } else {
        (at.shift(-2.0 * 86_400.0), at.shift(10.0 * 86_400.0))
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
    let (mut rows, mut json, mut failed) = (Vec::new(), Vec::new(), false);
    for (k, sc) in crafts.iter().enumerate() {
        let done = {
            let _progress =
                Progress::start(global.quiet, format!("{} ({} of {}): asking upstream", sc.name, k + 1, crafts.len()));
            library::refresh_orbit(store, sc, in_use, at, when)
        };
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
    let mut out = output::stdout();
    if global.json {
        writeln!(out, "{}", serde_json::json!({ "store": store.root(), "at": output::stamp(at), "orbits": json }))?;
    } else {
        let moved = format!("moved at {}", &output::stamp(at)[..16]);
        output::table(
            &mut out,
            &["spacecraft", "source", "upstream revision", "fetched again", &moved, "note"],
            &rows,
        )?;
    }
    out.flush()?;
    Ok(u8::from(failed))
}

pub fn run(global: &Global, command: &Data) -> anyhow::Result<u8> {
    let store = global.store(&global.config()?)?;
    match command {
        Data::Fetch { what } => fetch(global, &store, what),
        Data::Ls => ls(global, &store),
        Data::Verify => verify(global, &store),
        Data::Refresh { names, at, all, force } => refresh(global, &store, names, at.as_deref(), *all, *force),
        Data::Prune { pack, dry_run } => prune(global, &store, pack, *dry_run),
    }
}
