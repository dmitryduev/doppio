//! The download cache: a directory of files plus `manifest.json` recording where each came from.
//!
//! Rules: a download goes to a temporary sibling and is renamed into place only after its size
//! and magic bytes check out and the manifest has its record; files that doppio did not download
//! itself are used as they are and never refreshed, overwritten or deleted; with `offline` set
//! the network is never touched.

use std::fs::{self, File};
use std::io::{BufReader, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU32, Ordering};
use std::sync::{Condvar, Mutex};
use std::time::{Duration, SystemTime, UNIX_EPOCH};

use doppio_core::time::ymd_from_mjd;
use doppio_core::{Error, Result};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::bundled;
use crate::net;
use crate::orbits::Refresh;
use crate::resource::{Kind, Resource};

const MANIFEST: &str = "manifest.json";
/// Sequence number in the names of temporary files.
static SEQ: AtomicU32 = AtomicU32::new(0);
/// A temporary file not written to for this long belongs to a dead process: a live transfer
/// writes at least once per stall timeout (60 s, `net::STALL`).
const ABANDONED: Duration = Duration::from_secs(3600);
/// What a download must pass before it replaces the file it refreshes: given its temporary path.
type Check<'a> = dyn Fn(&Path) -> Result<()> + 'a;
/// How many leading bytes are kept for the magic check.
const HEAD: usize = 1024;
/// How many downloads run at once, in all and from one host: the sources are small academic and
/// agency servers.
pub const MAX_TRANSFERS: usize = 4;
pub const MAX_PER_HOST: usize = 2;

/// A download as it goes, for whoever shows progress ([`Store::progress`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Transfer<'a> {
    /// Cache path of the file, and the URL its bytes are coming from (the source or a mirror).
    pub path: &'a str,
    pub url: &'a str,
    /// Bytes so far, and the size the server announced (HTTP `Content-Length`; FTP states none).
    pub done: u64,
    pub total: Option<u64>,
    /// The transfer of this attempt is over, whether it made it or not; a retry or a mirror
    /// begins a new one.
    pub over: bool,
}

/// What a store tells about its downloads: called from the thread that downloads, between two
/// chunks, so it had better be quick.
pub type Watch = Box<dyn Fn(&Transfer) + Send + Sync>;

/// The hosts of the transfers in flight.
#[derive(Default)]
struct Slots {
    busy: Mutex<Vec<String>>,
    freed: Condvar,
}

/// One transfer slot, given back when dropped.
struct Slot<'a>(&'a Slots, &'a str);

impl Slots {
    /// Wait until fewer than [`MAX_TRANSFERS`] transfers run, fewer than [`MAX_PER_HOST`] of
    /// them from `host`, and take a slot.
    fn take<'a>(&'a self, host: &'a str) -> Slot<'a> {
        let full = |busy: &mut Vec<String>| {
            busy.len() >= MAX_TRANSFERS || busy.iter().filter(|h| *h == host).count() >= MAX_PER_HOST
        };
        // (nothing panics while this lock is held, so it is never poisoned)
        let mut busy = self.freed.wait_while(self.busy.lock().unwrap(), full).unwrap();
        busy.push(host.to_string());
        Slot(self, host)
    }
}

impl Drop for Slot<'_> {
    fn drop(&mut self) {
        let mut busy = self.0.busy.lock().unwrap();
        if let Some(at) = busy.iter().position(|h| h == self.1) {
            busy.swap_remove(at);
        }
        self.0.freed.notify_all();
    }
}

/// Manifest record of one downloaded file.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Entry {
    /// Cache path of the file as served, relative to the store root.
    pub path: String,
    /// The URL that delivered the bytes (the primary source or a mirror).
    pub url: String,
    /// Size in bytes and SHA-256 (hex) of the file as served.
    pub size: u64,
    pub sha256: String,
    pub kind: Kind,
    /// Fetch time: seconds since 1970-01-01T00:00:00 UTC, and the same as an ISO 8601 string.
    pub fetched_unix: u64,
    pub fetched_utc: String,
    /// Relative path of the inflated sibling, if the resource asked for one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inflated: Option<String>,
}

#[derive(Serialize, Deserialize)]
struct Manifest {
    version: u32,
    entries: Vec<Entry>,
}

/// Where a resource stands in the cache.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Status {
    Missing,
    /// Downloaded by doppio and within its `max_age` (or immutable).
    Fresh,
    /// Downloaded by doppio, older than its `max_age`: the next online `fetch` refreshes it.
    Stale,
    /// Present but not in the manifest (put there by the user): used as is, never touched.
    Unmanaged,
}

/// One line of the cache report.
#[derive(Clone, Debug, PartialEq)]
pub struct Cached {
    pub entry: Entry,
    /// Seconds since the file was fetched.
    pub age: u64,
    /// Bytes on disk now: the file as served plus its inflated sibling.
    pub disk_bytes: u64,
}

/// Outcome of re-hashing one manifest entry.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Verdict {
    Ok,
    /// The file as served is no longer on disk.
    Missing,
    /// The file changed since it was fetched; carries its present SHA-256.
    Corrupt(String),
}

/// A cache directory. Safe to share between threads and between processes: files appear
/// atomically and the manifest is updated under a file lock (two processes wanting the same
/// missing file may both download it; the last rename wins, both get a complete file). However
/// many threads fetch, at most [`MAX_TRANSFERS`] downloads of one `Store` run at a time and at
/// most [`MAX_PER_HOST`] from one host; the others wait their turn.
pub struct Store {
    root: PathBuf,
    /// Never touch the network: a missing file is an error, a stale one is used as is.
    pub offline: bool,
    /// How many times a transfer that failed for a transient reason (connection dropped,
    /// timeout, HTTP 5xx) is tried again before moving on to the next mirror. Default 2.
    pub retries: u32,
    /// When upstream is asked whether an orbit of the store was revised ([`crate::orbits`]):
    /// `DOPPIO_ORBIT_REFRESH` = `daily` (the default), `never` or `always`.
    pub orbit_refresh: Refresh,
    /// Told about every download of this store as it goes: when the transfer of an attempt begins
    /// (0 bytes), after every chunk, and when that transfer is over.
    pub progress: Option<Watch>,
    slots: Slots,
    agent: ureq::Agent,
}

impl Store {
    /// The user's store: `$DOPPIO_DATA`, else `~/.doppio`; offline if `DOPPIO_OFFLINE=1`.
    pub fn open() -> Result<Store> {
        let root = resolve_root(std::env::var_os("DOPPIO_DATA").map(PathBuf::from), std::env::home_dir())?;
        let mut store = Store::at(root);
        store.offline = offline_flag(std::env::var("DOPPIO_OFFLINE").ok().as_deref());
        Ok(store)
    }

    /// The store of a configuration (`[data] dir`, `[data] offline`): rooted at `dir`, or the
    /// user's ([`Store::open`]) if `dir` is empty; offline if `offline` or `DOPPIO_OFFLINE` says so.
    pub fn configured(dir: &str, offline: bool) -> Result<Store> {
        let mut store = if dir.is_empty() { Store::open()? } else { Store::at(dir) };
        store.offline |= offline || offline_flag(std::env::var("DOPPIO_OFFLINE").ok().as_deref());
        Ok(store)
    }

    /// A store rooted at `root` (created on first download), online whatever `DOPPIO_OFFLINE` says.
    pub fn at(root: impl Into<PathBuf>) -> Store {
        let orbit_refresh =
            std::env::var("DOPPIO_ORBIT_REFRESH").ok().and_then(|v| Refresh::parse(&v)).unwrap_or_default();
        Store {
            root: root.into(),
            offline: false,
            retries: 2,
            orbit_refresh,
            progress: None,
            slots: Slots::default(),
            agent: net::agent(),
        }
    }

    pub fn root(&self) -> &Path {
        &self.root
    }

    /// Where the usable (inflated, if asked) file of `r` lives, whether or not it is there yet.
    pub fn path_of(&self, r: &Resource) -> PathBuf {
        self.root.join(r.usable_path())
    }

    // ponytail: the manifest is re-read from disk on every call (a few hundred entries, well
    // under a millisecond); keep it in memory keyed on its mtime if fetch ever sits in a hot loop.
    pub fn status(&self, r: &Resource) -> Result<Status> {
        r.validate()?;
        if !self.root.join(&r.path).exists() && !self.path_of(r).exists() {
            return Ok(Status::Missing);
        }
        let entry = self.read_manifest()?.into_iter().find(|e| e.path == r.path);
        Ok(match (entry, r.max_age) {
            (None, _) => Status::Unmanaged,
            (Some(e), Some(max)) if now_unix().saturating_sub(e.fetched_unix) >= max.as_secs() => Status::Stale,
            _ => Status::Fresh,
        })
    }

    /// The cached copy of `r`, whatever its age, without touching the network.
    pub fn cached(&self, r: &Resource) -> Result<PathBuf> {
        r.validate()?;
        let (raw, usable) = (self.root.join(&r.path), self.path_of(r));
        if raw.exists() {
            let mut head = Vec::new();
            File::open(&raw)?.take(HEAD as u64).read_to_end(&mut head)?;
            r.kind.check(&head).map_err(|why| Error::parse(raw.display().to_string(), why))?;
            if r.inflate && !usable.exists() {
                inflate(&raw, &usable)?;
            }
        } else if !usable.exists() {
            return Err(Error::Missing(format!("{} in {}", r.path, self.root.display())));
        }
        Ok(usable)
    }

    /// The local path of `r`: the cached copy if there is a fresh one, else a download (to a
    /// temporary file, verified, renamed into place, inflated, recorded in the manifest).
    /// A failed refresh of a stale copy is an error; [`Store::cached`] still returns that copy.
    pub fn fetch(&self, r: &Resource) -> Result<PathBuf> {
        match self.status(r)? {
            Status::Fresh | Status::Unmanaged => self.cached(r),
            Status::Stale if self.offline => self.cached(r),
            Status::Missing if bundled::find(&r.path).is_some() => self.unpack(r),
            Status::Missing if self.offline => Err(Error::Missing(format!(
                "{} in {} (offline: DOPPIO_OFFLINE is set; source {})",
                r.path,
                self.root.display(),
                r.urls[0]
            ))),
            Status::Stale | Status::Missing => self.download(r, None),
        }
    }

    /// [`Store::fetch`] for each of `resources`, their downloads several at a time (as many as the
    /// store allows: [`MAX_TRANSFERS`], [`MAX_PER_HOST`]). `each` is told the index and the result
    /// of every one as it finishes, from the thread that fetched it; the results come back in the
    /// order of `resources`. A path named twice is downloaded once: its later mentions wait for
    /// the first and then find the file in the store (or, if that failed, try again).
    // ponytail: one thread per file, parked until a transfer slot is free: fine for the tens of
    // files of a pack or an experiment; a pool of MAX_TRANSFERS workers if a list runs to thousands.
    pub fn fetch_all(
        &self,
        resources: &[Resource],
        each: &(dyn Fn(usize, &Result<PathBuf>) + Sync),
    ) -> Vec<Result<PathBuf>> {
        let one = |i: usize| {
            let done = self.fetch(&resources[i]);
            each(i, &done);
            done
        };
        let repeat = |i: usize| resources[..i].iter().any(|r| r.path == resources[i].path);
        let results = Mutex::new(Vec::from_iter(resources.iter().map(|_| None)));
        // (the scope joins its threads, and passes on the panic of one that panicked)
        std::thread::scope(|scope| {
            let (one, results) = (&one, &results);
            for i in (0..resources.len()).filter(|&i| !repeat(i)) {
                scope.spawn(move || {
                    let done = one(i);
                    results.lock().unwrap()[i] = Some(done);
                });
            }
        });
        let mut results = results.into_inner().unwrap();
        (0..resources.len()).map(|i| results[i].take().unwrap_or_else(|| one(i))).collect()
    }

    /// Put the copy of `r` that ships inside doppio ([`crate::bundled`]) into the store, recorded
    /// like a download: no network, the bytes are those of `r.urls[0]`.
    fn unpack(&self, r: &Resource) -> Result<PathBuf> {
        let b = bundled::find(&r.path).ok_or_else(|| Error::Missing(format!("bundled {}", r.path)))?;
        let bytes = b.bytes()?;
        let now = now_unix();
        let entry = Entry {
            path: r.path.clone(),
            url: format!("bundled with doppio {} (upstream: {})", env!("CARGO_PKG_VERSION"), r.urls[0]),
            size: bytes.len() as u64,
            sha256: b.sha256.to_string(),
            kind: r.kind,
            fetched_unix: now,
            fetched_utc: utc_string(now),
            inflated: None,
        };
        // Publish, then record (the reverse of `download`): a bundled file is never refreshed, so
        // one that lost its record is harmless, while a record without a file fails `verify`.
        let dest = self.root.join(&r.path);
        write_atomic(&dest, |file, _| Ok(file.write_all(&bytes)?))
            .and_then(|()| {
                self.update_manifest(|entries| {
                    entries.retain(|e| e.path != entry.path);
                    entries.push(entry);
                })
            })
            .map_err(|e| {
                Error::Other(format!("cannot unpack the bundled {} into {}: {e}", r.path, self.root.display()))
            })?;
        Ok(dest)
    }

    /// Download `r` again regardless of its age (e.g. EOP right before a run).
    pub fn refresh(&self, r: &Resource) -> Result<PathBuf> {
        if self.offline {
            return Err(Error::Other(format!("cannot refresh {}: offline", r.path)));
        }
        if self.status(r)? == Status::Unmanaged {
            return Err(Error::Other(format!(
                "{} was not downloaded by doppio: not overwriting it (move it away to refresh)",
                self.root.join(&r.path).display()
            )));
        }
        self.download(r, None)
    }

    /// As [`Store::refresh`], except that the new file must pass `check` before it takes the place
    /// of the old one. `check` is given the temporary sibling the download went to; on any failure
    /// (transfer, magic bytes, `check`) the old file and its manifest record stay as they were.
    pub fn refresh_checked(&self, r: &Resource, check: &Check) -> Result<PathBuf> {
        if self.offline {
            return Err(Error::Other(format!("cannot refresh {}: offline", r.path)));
        }
        if self.status(r)? == Status::Unmanaged {
            return Err(Error::Other(format!("{} was not downloaded by doppio: not overwriting it", r.path)));
        }
        self.download(r, Some(check))
    }

    /// Check that a source of `r` is alive without downloading it: fetch the first kilobyte of
    /// `url` (one of `r.urls`), verify the magic bytes, and return the total size if stated.
    pub fn probe(&self, r: &Resource, url: &str) -> Result<Option<u64>> {
        if self.offline {
            return Err(Error::Other(format!("cannot probe {url}: offline")));
        }
        let (head, size) =
            self.with_retries(|| net::head(&self.agent, url, HEAD as u64).map_err(|e| e.into_error(url)))?;
        r.kind.check(&head).map_err(|why| Error::parse(url, why))?;
        Ok(size)
    }

    /// Run `transfer`, again after a pause while it fails with a transient (`Error::Io`) error.
    fn with_retries<T>(&self, mut transfer: impl FnMut() -> Result<T>) -> Result<T> {
        let mut attempt = 0;
        loop {
            match transfer() {
                Err(Error::Io(_)) if attempt < self.retries => {
                    attempt += 1;
                    std::thread::sleep(Duration::from_millis(500 * u64::from(attempt)));
                }
                done => return done,
            }
        }
    }

    fn download(&self, r: &Resource, check: Option<&Check>) -> Result<PathBuf> {
        let raw = self.root.join(&r.path);
        let previous = self.read_manifest()?.into_iter().find(|e| e.path == r.path);
        // take back the record of a download that did not make it into place
        let unrecord = || {
            let _ = self.update_manifest(|entries| {
                entries.retain(|e| e.path != r.path);
                entries.extend(previous.clone());
            });
        };
        let mut failures = Vec::new();
        for url in &r.urls {
            let mut recorded = None; // Some(false): the manifest could not be written
            let tell = |done, total, over| {
                if let Some(watch) = &self.progress {
                    watch(&Transfer { path: &r.path, url, done, total, over });
                }
            };
            let fetched = self.with_retries(|| {
                write_atomic(&raw, |file, tmp| {
                    let mut sink = Hashing { file, hash: Sha256::new(), head: Vec::new() };
                    let size = {
                        // The slot is for the transfer alone. Taken per attempt: the pause before
                        // a retry holds nobody else up. Given back before `check`, which may fetch
                        // in its turn (the check of an ESA listing fetches the kernels it names).
                        let _slot = self.slots.take(net::host(url));
                        tell(0, None, false);
                        let got = net::download(&self.agent, url, &mut sink, &|done, total| tell(done, total, false));
                        tell(0, None, true);
                        got.map_err(|e| e.into_error(url))?
                    };
                    r.kind.check(&sink.head).map_err(|why| Error::parse(url.as_str(), why))?;
                    // (a `File` has no buffer of its own: what was written is there to be read)
                    check.map_or(Ok(()), |check| check(tmp))?;
                    let now = now_unix();
                    let entry = Entry {
                        path: r.path.clone(),
                        url: url.clone(),
                        size,
                        sha256: hex(&sink.hash.finalize()),
                        kind: r.kind,
                        fetched_unix: now,
                        fetched_utc: utc_string(now),
                        inflated: r.inflate.then(|| r.usable_path().to_string()),
                    };
                    // Recorded before the rename publishes the file: a file without a record would
                    // pass for the user's and never be refreshed again, whereas a record without a
                    // file reads as Missing. ponytail: a refresh killed between here and the rename
                    // leaves the old file marked fresh for one max_age; upgrade = a pending flag in
                    // the record that is cleared after the rename.
                    let done = self.update_manifest(|entries| {
                        entries.retain(|e| e.path != entry.path);
                        entries.push(entry);
                    });
                    recorded = Some(done.is_ok());
                    // not Error::Io: downloading again does not help a manifest that cannot be written
                    done.map_err(|e| Error::Other(format!("manifest of {}: {e}", self.root.display())))
                })
            });
            if let Err(e) = fetched {
                match recorded {
                    Some(false) => return Err(e), // not the mirror's fault: do not try the next one
                    Some(true) => unrecord(),
                    None => {}
                }
                failures.push(e.to_string());
                continue;
            }
            let usable = self.path_of(r);
            if r.inflate
                && let Err(e) = inflate(&raw, &usable)
            {
                // served corrupt: drop it (it is ours and useless) and try the next mirror
                let _ = fs::remove_file(&raw);
                unrecord();
                failures.push(e.to_string());
                continue;
            }
            return Ok(usable);
        }
        Err(Error::Other(failures.join("; ")))
    }

    // -----------------------------------------------------------------------------------------
    // manifest

    fn read_manifest(&self) -> Result<Vec<Entry>> {
        let path = self.root.join(MANIFEST);
        if !path.exists() {
            return Ok(Vec::new());
        }
        let manifest: Manifest = serde_json::from_slice(&fs::read(&path)?)
            .map_err(|e| Error::parse(path.display().to_string(), e.to_string()))?;
        Ok(manifest.entries)
    }

    /// Read-modify-write under an exclusive file lock, so concurrent doppio processes sharing a
    /// store do not lose each other's records. Nor do the threads of one process (downloads that
    /// finish together, [`Store::fetch_all`]): the lock file is opened anew by every call and the
    /// lock (`flock`, `LockFileEx`) belongs to that open file, not to the process.
    fn update_manifest(&self, edit: impl FnOnce(&mut Vec<Entry>)) -> Result<()> {
        fs::create_dir_all(&self.root)?;
        let lock = File::create(self.root.join(".manifest.lock"))?;
        lock.lock()?;
        let mut entries = self.read_manifest()?;
        edit(&mut entries);
        entries.sort_by(|a, b| a.path.cmp(&b.path));
        let json = serde_json::to_vec_pretty(&Manifest { version: 1, entries })
            .map_err(|e| Error::Other(format!("manifest: {e}")))?;
        write_atomic(&self.root.join(MANIFEST), |file, _| Ok(file.write_all(&json)?))
    }

    // -----------------------------------------------------------------------------------------
    // report

    /// Everything doppio downloaded into this store, sorted by path, with ages and disk sizes.
    pub fn list(&self) -> Result<Vec<Cached>> {
        let now = now_unix();
        let size = |rel: &str| fs::metadata(self.root.join(rel)).map_or(0, |m| m.len());
        Ok(self
            .read_manifest()?
            .into_iter()
            .map(|entry| Cached {
                age: now.saturating_sub(entry.fetched_unix),
                disk_bytes: size(&entry.path) + entry.inflated.as_deref().map_or(0, size),
                entry,
            })
            .collect())
    }

    /// Bytes on disk of everything in the manifest.
    pub fn total_size(&self) -> Result<u64> {
        Ok(self.list()?.iter().map(|c| c.disk_bytes).sum())
    }

    /// Re-hash every file in the manifest: (path, verdict), sorted by path. The inflated sibling
    /// of a file that matches is what a run reads, and the manifest has no hash of it: it is
    /// compared with what the file inflates to, and gets a row of its own (after its archive,
    /// `Corrupt` with its present SHA-256) only if it differs.
    pub fn verify(&self) -> Result<Vec<(String, Verdict)>> {
        let sha256 = |mut from: Box<dyn Read>| -> Result<String> {
            let mut hash = Sha256::new();
            std::io::copy(&mut from, &mut hash)?;
            Ok(hex(&hash.finalize()))
        };
        let mut out = Vec::new();
        for e in self.read_manifest()? {
            let file = self.root.join(&e.path);
            let verdict = if !file.exists() {
                Verdict::Missing
            } else {
                let sha = sha256(Box::new(File::open(&file)?))?;
                if sha == e.sha256 { Verdict::Ok } else { Verdict::Corrupt(sha) }
            };
            let sibling = e.inflated.filter(|rel| verdict == Verdict::Ok && self.root.join(rel).exists());
            out.push((e.path, verdict));
            if let Some(rel) = sibling {
                let found = sha256(Box::new(File::open(self.root.join(&rel))?))?;
                if found != sha256(inflated(&file)?)? {
                    out.push((rel, Verdict::Corrupt(found)));
                }
            }
        }
        Ok(out)
    }

    /// Delete the cached files of `pack` (and their inflated siblings) that doppio downloaded;
    /// returns the bytes freed. Files that are not in the manifest are left alone.
    pub fn prune(&self, pack: &[Resource]) -> Result<u64> {
        let mut freed = 0;
        let mut gone = Vec::new();
        for e in self.read_manifest()? {
            let Some(r) = pack.iter().find(|r| r.path == e.path) else { continue };
            // both paths from the validated resource: the manifest's own strings (`inflated`) could
            // name a file outside the store. Without inflation the two are the same file.
            r.validate()?;
            for file in [self.root.join(&r.path), self.path_of(r)] {
                if let Ok(meta) = fs::metadata(&file) {
                    fs::remove_file(&file)?;
                    freed += meta.len();
                }
            }
            gone.push(e.path);
        }
        if !gone.is_empty() {
            self.update_manifest(|entries| entries.retain(|e| !gone.contains(&e.path)))?;
        }
        Ok(freed)
    }
}

// ---------------------------------------------------------------------------------------------

fn resolve_root(data: Option<PathBuf>, home: Option<PathBuf>) -> Result<PathBuf> {
    match data {
        Some(dir) if !dir.as_os_str().is_empty() => Ok(dir),
        _ => home
            .map(|h| h.join(".doppio"))
            .ok_or_else(|| Error::Missing("home directory (set DOPPIO_DATA to choose a data directory)".into())),
    }
}

/// Whether a value of `DOPPIO_OFFLINE` switches the network off: any but nothing, `0`, `false`,
/// `no`, `off`, `n` and `f`, which is how the command line reads it too.
pub fn offline_flag(value: Option<&str>) -> bool {
    value.is_some_and(|v| !matches!(v.to_ascii_lowercase().as_str(), "" | "0" | "false" | "no" | "off" | "n" | "f"))
}

pub(crate) fn now_unix() -> u64 {
    SystemTime::now().duration_since(UNIX_EPOCH).map_or(0, |d| d.as_secs())
}

/// Gregorian (year, month, day) of a Unix time; MJD 40587 is 1970-01-01.
pub(crate) fn unix_ymd(unix: u64) -> (i32, u32, u32) {
    ymd_from_mjd(40_587 + (unix / 86_400) as i32)
}

/// `YYYY-MM-DDThh:mm:ssZ` of a Unix time (which, like UTC labels, ignores leap seconds).
fn utc_string(unix: u64) -> String {
    let (y, mo, d) = unix_ymd(unix);
    let s = unix % 86_400;
    format!("{y:04}-{mo:02}-{d:02}T{:02}:{:02}:{:02}Z", s / 3600, s % 3600 / 60, s % 60)
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

/// A file that hashes what passes through it and remembers its first bytes.
struct Hashing<'a> {
    file: &'a mut File,
    hash: Sha256,
    head: Vec<u8>,
}

impl Write for Hashing<'_> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        let n = self.file.write(buf)?;
        self.hash.update(&buf[..n]);
        let room = HEAD.saturating_sub(self.head.len());
        self.head.extend_from_slice(&buf[..n.min(room)]);
        Ok(n)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.file.flush()
    }
}

/// Let `fill` write a temporary sibling of `dest` (it is given the file and its path), then rename it into place (atomic on one
/// file system): readers see either the old complete file or the new one, never a partial one.
/// The temporary file is removed if anything fails.
pub(crate) fn write_atomic<T>(dest: &Path, fill: impl FnOnce(&mut File, &Path) -> Result<T>) -> Result<T> {
    let dir = dest.parent().ok_or_else(|| Error::Other(format!("{} has no parent", dest.display())))?;
    fs::create_dir_all(dir)?;
    let prefix = format!(".{}.part-", dest.file_name().unwrap_or_default().to_string_lossy());
    // temporary files a killed run left behind (nothing else ever reclaims them)
    for old in fs::read_dir(dir)?.flatten() {
        let age = old.metadata().and_then(|m| m.modified()).ok().and_then(|t| t.elapsed().ok());
        if age.is_some_and(|a| a > ABANDONED) && old.file_name().to_string_lossy().starts_with(&prefix) {
            let _ = fs::remove_file(old.path());
        }
    }
    // Created exclusively: the name is unique per PID namespace only, and two containers on one
    // store may well run doppio under the same PID, so an existing name is someone's live transfer.
    let (tmp, mut file) = loop {
        let tmp = dir.join(format!("{prefix}{}-{}", std::process::id(), SEQ.fetch_add(1, Ordering::Relaxed)));
        match File::create_new(&tmp) {
            Ok(file) => break (tmp, file),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {}
            Err(e) => return Err(e.into()),
        }
    };
    let result = fill(&mut file, &tmp).and_then(|value| {
        file.sync_all()?;
        fs::rename(&tmp, dest)?;
        Ok(value)
    });
    if result.is_err() {
        let _ = fs::remove_file(&tmp);
    }
    result
}

/// What `raw` (`.gz` or `.Z`) holds, decompressed as it is read.
fn inflated(raw: &Path) -> Result<Box<dyn Read>> {
    let file = BufReader::new(File::open(raw)?);
    Ok(match raw.extension().and_then(|e| e.to_str()) {
        Some("gz") => Box::new(flate2::bufread::MultiGzDecoder::new(file)),
        Some("Z") => Box::new(lzw_z::Decoder::new(file)),
        _ => return Err(Error::Other(format!("cannot inflate {}: not .gz or .Z", raw.display()))),
    })
}

/// Decompress `raw` (`.gz` or `.Z`) into `out`, atomically.
fn inflate(raw: &Path, out: &Path) -> Result<()> {
    let mut reader = inflated(raw)?;
    write_atomic(out, |sink, _| {
        std::io::copy(&mut reader, sink).map_err(|e| Error::parse(raw.display().to_string(), e.to_string()))?;
        Ok(())
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_bundled_file_needs_no_network() {
        let root = std::env::temp_dir().join(format!("doppio-bundled-{}", std::process::id()));
        let mut store = Store::at(&root);
        store.offline = true;
        let grid = crate::media::gpt3_grid(true);
        assert_eq!(store.status(&grid).unwrap(), Status::Missing);
        let path = store.fetch(&grid).unwrap();
        assert_eq!(fs::metadata(&path).unwrap().len(), 1_146_104);
        assert_eq!(store.status(&grid).unwrap(), Status::Fresh);
        let listed = store.list().unwrap();
        assert!(listed[0].entry.url.starts_with("bundled with doppio"), "{:?}", listed[0].entry);
        assert_eq!(store.verify().unwrap(), [(grid.path.clone(), Verdict::Ok)]);
        // what is not bundled is still missing offline
        assert!(store.fetch(&crate::eop::leap_seconds()).is_err());
        fs::remove_dir_all(root).ok();
    }

    #[test]
    fn root_and_offline_resolution() {
        let home = Some(PathBuf::from("/home/u"));
        assert_eq!(resolve_root(Some("/data".into()), home.clone()).unwrap(), PathBuf::from("/data"));
        assert_eq!(resolve_root(None, home.clone()).unwrap(), PathBuf::from("/home/u/.doppio"));
        assert_eq!(resolve_root(Some("".into()), home).unwrap(), PathBuf::from("/home/u/.doppio"));
        assert!(resolve_root(None, None).is_err());
        assert!(offline_flag(Some("1")) && offline_flag(Some("true")));
        assert!(!offline_flag(None) && !offline_flag(Some("")) && !offline_flag(Some("0")));
        assert!(!offline_flag(Some("false")) && !offline_flag(Some("OFF")) && !offline_flag(Some("n")));
    }

    #[test]
    fn temporary_files_of_other_runs() {
        let dir = std::env::temp_dir().join(format!("doppio-store-part-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        // left by a run that was killed long ago: swept
        let old = dir.join(".f.part-1-0");
        fs::write(&old, b"abandoned").unwrap();
        File::options().write(true).open(&old).unwrap().set_modified(SystemTime::now() - 2 * ABANDONED).unwrap();
        // recent, under the names this process takes next (the live transfer of a process with our
        // PID in another container): neither truncated nor renamed away
        let next = SEQ.load(Ordering::Relaxed);
        let live: Vec<PathBuf> =
            (next..next + 8).map(|seq| dir.join(format!(".f.part-{}-{seq}", std::process::id()))).collect();
        for p in &live {
            fs::write(p, b"theirs").unwrap();
        }
        write_atomic(&dir.join("f"), |file, _| Ok(file.write_all(b"ours")?)).unwrap();
        assert_eq!(fs::read(dir.join("f")).unwrap(), b"ours");
        assert!(!old.exists() && live.iter().all(|p| fs::read(p).unwrap() == b"theirs"));
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn unix_time_as_utc() {
        // oracle: `date -u -r 1795222923` and Python datetime.fromtimestamp(.., timezone.utc)
        assert_eq!(utc_string(0), "1970-01-01T00:00:00Z");
        assert_eq!(utc_string(1_795_222_923), "2026-11-21T01:02:03Z");
        assert_eq!(utc_string(951_782_400), "2000-02-29T00:00:00Z");
    }
}
