//! Offline tests of the download cache against in-process HTTP and FTP servers on 127.0.0.1.

mod common;

use std::collections::HashMap;
use std::fs;
use std::io::Write;

use common::{Http, Route, Scratch, fixture, ftp_server, read_data, tree};
use doppio_core::{Epoch, Utc};
use doppio_data::eop::load_leap_seconds;
use doppio_data::{Kind, MAX_PER_HOST, MAX_TRANSFERS, Resource, Status, Store, USER_AGENT, Verdict, host};
use sha2::{Digest, Sha256};

fn sha256_hex(bytes: &[u8]) -> String {
    Sha256::digest(bytes).iter().map(|b| format!("{b:02x}")).collect()
}

fn manifest(store: &Store) -> serde_json::Value {
    serde_json::from_slice(&fs::read(store.root().join("manifest.json")).unwrap()).unwrap()
}

/// Move the recorded fetch time of every manifest entry `seconds` into the past.
fn age_manifest(store: &Store, seconds: u64) {
    let mut m = manifest(store);
    for e in m["entries"].as_array_mut().unwrap() {
        e["fetched_unix"] = (e["fetched_unix"].as_u64().unwrap() - seconds).into();
    }
    fs::write(store.root().join("manifest.json"), serde_json::to_vec(&m).unwrap()).unwrap();
}

#[test]
fn download_cache_hit_and_manifest() {
    let (http, dir) = (Http::start(), Scratch::new("hit"));
    http.body("/a/abc.txt", b"abc");
    let store = Store::at(dir.path());
    let r = Resource::new(http.url("/a/abc.txt"), "text/abc.txt", Kind::Text);
    assert_eq!(store.status(&r).unwrap(), Status::Missing);

    let path = store.fetch(&r).unwrap();
    assert_eq!(path, dir.path().join("text/abc.txt"));
    assert_eq!(path, store.path_of(&r));
    assert_eq!(fs::read(&path).unwrap(), b"abc");
    assert_eq!(store.status(&r).unwrap(), Status::Fresh);
    // second fetch: served from the cache, the server is not contacted again
    assert_eq!(store.fetch(&r).unwrap(), path);
    assert_eq!(http.hits("/a/abc.txt"), 1);

    // manifest content. SHA-256("abc") is the FIPS 180-2 appendix B.1 test vector.
    let m = manifest(&store);
    assert_eq!(m["version"], 1);
    let e = &m["entries"][0];
    assert_eq!(e["path"], "text/abc.txt");
    assert_eq!(e["url"], http.url("/a/abc.txt"));
    assert_eq!(e["size"], 3);
    assert_eq!(e["sha256"], "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    assert_eq!(e["kind"], "text");
    assert!(e.get("inflated").is_none());
    let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap().as_secs();
    let fetched = e["fetched_unix"].as_u64().unwrap();
    assert!(fetched <= now && now - fetched < 60, "fetch time {fetched} vs now {now}");
    let utc = e["fetched_utc"].as_str().unwrap();
    assert!(utc.len() == 20 && utc.ends_with('Z') && &utc[10..11] == "T", "{utc}");

    // nothing but the file, the manifest and its lock in the store: no temporary leftovers
    assert_eq!(tree(dir.path()), [".manifest.lock", "manifest.json", "text/abc.txt"]);

    // the request identifies the program and nothing else about the user
    let headers = http.last_headers("/a/abc.txt");
    let get = |name: &str| headers.iter().find(|(n, _)| n == name).map(|(_, v)| v.as_str());
    assert_eq!(USER_AGENT, concat!("doppio/", env!("CARGO_PKG_VERSION")));
    assert_eq!(get("user-agent"), Some(USER_AGENT));
    assert_eq!(get("accept-encoding"), Some("identity"));
    let mut names: Vec<&str> = headers.iter().map(|(n, _)| n.as_str()).collect();
    names.sort();
    assert_eq!(names, ["accept", "accept-encoding", "host", "user-agent"]);
}

#[test]
fn html_page_served_as_a_kernel_is_rejected() {
    let (http, dir) = (Http::start(), Scratch::new("magic"));
    let login = b"<!DOCTYPE html>\n<html><head><title>Earthdata Login</title></head></html>";
    http.body("/kernels/de440s.bsp", login);
    let store = Store::at(dir.path());
    let r = Resource::new(http.url("/kernels/de440s.bsp"), "kernels/de440s.bsp", Kind::Daf);
    let err = store.fetch(&r).unwrap_err().to_string();
    assert!(err.contains("HTML page") && err.contains("de440s.bsp"), "{err}");
    // nothing was cached: no file, no temporary file, no manifest entry
    assert_eq!(store.status(&r).unwrap(), Status::Missing);
    assert!(tree(dir.path()).is_empty(), "{:?}", tree(dir.path()));
    assert!(store.list().unwrap().is_empty());

    // the same page is fine where an HTML index is expected, and wrong for every other kind
    assert!(store.fetch(&Resource::new(http.url("/kernels/de440s.bsp"), "x/index.html", Kind::Html)).is_ok());
    for kind in [Kind::Text, Kind::Gzip, Kind::Compress] {
        assert!(store.fetch(&Resource::new(http.url("/kernels/de440s.bsp"), "x/y", kind)).is_err(), "{kind:?}");
    }

    // a mirror with the real thing rescues the download; the manifest says where it came from
    let spk = read_data("ESTRACK_V07.BSP");
    http.body("/mirror/estrack.bsp", &spk);
    let r = r.mirror(http.url("/mirror/estrack.bsp"));
    assert_eq!(fs::read(store.fetch(&r).unwrap()).unwrap(), spk);
    let entry = &store.list().unwrap().into_iter().find(|c| c.entry.path == r.path).unwrap().entry;
    assert_eq!(entry.url, http.url("/mirror/estrack.bsp"));
    assert_eq!((entry.size, entry.kind), (spk.len() as u64, Kind::Daf));
}

#[test]
fn failed_downloads_leave_nothing_behind() {
    let (http, dir) = (Http::start(), Scratch::new("atomic"));
    let mut store = Store::at(dir.path());
    store.retries = 0; // these failures are permanent: do not wait for retries
    http.set("/missing", Route::Status(404));
    http.set("/broken", Route::Status(503));
    http.set("/short", Route::Truncated(b"only half of the announced body".to_vec()));
    for path in ["/missing", "/broken", "/short", "/unrouted"] {
        let r = Resource::new(http.url(path), "d/file.txt", Kind::Text);
        let err = store.fetch(&r).unwrap_err().to_string();
        assert!(err.contains(path), "{err}");
        assert!(tree(dir.path()).is_empty(), "{path}: {:?}", tree(dir.path()));
    }
    // a dead host (nothing listens on port 1) is an error too, not a hang
    let dead = Resource::new("http://127.0.0.1:1/x", "d/file.txt", Kind::Text);
    assert!(store.fetch(&dead).is_err());

    // redirects are followed
    http.set("/moved", Route::Redirect("/new/place.txt".into()));
    http.body("/new/place.txt", b"redirected content");
    let r = Resource::new(http.url("/moved"), "d/file.txt", Kind::Text);
    assert_eq!(fs::read(store.fetch(&r).unwrap()).unwrap(), b"redirected content");

    // a failed refresh keeps the previous complete file in place
    let r = r.max_age_days(0.0);
    http.set("/new/place.txt", Route::Truncated(b"partial new version".to_vec()));
    assert!(store.fetch(&r).is_err());
    assert_eq!(fs::read(store.cached(&r).unwrap()).unwrap(), b"redirected content");
    assert_eq!(tree(dir.path()), [".manifest.lock", "d/file.txt", "manifest.json"]);
}

/// While a download is in flight the destination does not exist (or still holds the previous
/// version): only a temporary sibling grows. The file appears complete, in one rename.
#[test]
fn files_appear_atomically() {
    let (http, dir) = (Http::start(), Scratch::new("inflight"));
    let body: Vec<u8> = (0..300_000u32).map(|i| b'0' + (i % 10) as u8).collect();
    let (go, gate) = std::sync::mpsc::channel();
    http.set("/big.txt", Route::Paused(body.clone(), std::sync::Arc::new(std::sync::Mutex::new(gate))));
    let store = Store::at(dir.path());
    let r = Resource::new(http.url("/big.txt"), "d/big.txt", Kind::Text);
    let dest = dir.path().join("d/big.txt");
    std::thread::scope(|scope| {
        let fetch = scope.spawn(|| store.fetch(&r));
        // wait until the first half is on disk in the temporary file
        let part_size = || {
            let files = tree(dir.path());
            assert!(files.iter().all(|f| f.starts_with("d/.big.txt.part-")), "{files:?}");
            files.first().map_or(0, |f| fs::metadata(dir.path().join(f)).map_or(0, |m| m.len()))
        };
        let started = std::time::Instant::now();
        while part_size() < 100_000 {
            assert!(started.elapsed().as_secs() < 20, "no progress");
            std::thread::sleep(std::time::Duration::from_millis(10));
        }
        assert!(!dest.exists(), "a half-downloaded file must not be visible under its final name");
        assert_eq!(store.status(&r).unwrap(), Status::Missing);
        go.send(()).unwrap();
        assert_eq!(fetch.join().unwrap().unwrap(), dest);
    });
    assert_eq!(fs::read(&dest).unwrap(), body);
    assert_eq!(tree(dir.path()), [".manifest.lock", "d/big.txt", "manifest.json"]);
}

#[test]
fn transient_failures_are_retried() {
    let (http, dir) = (Http::start(), Scratch::new("retry"));
    let store = Store::at(dir.path());
    assert_eq!(store.retries, 2);
    // the connection drops mid-body twice, then the transfer goes through
    http.set("/flaky", Route::Flaky(2, b"complete at the third attempt\n".to_vec()));
    let r = Resource::new(http.url("/flaky"), "f/flaky.txt", Kind::Text);
    let started = std::time::Instant::now();
    assert_eq!(fs::read(store.fetch(&r).unwrap()).unwrap(), b"complete at the third attempt\n");
    assert_eq!(http.hits("/flaky"), 3);
    assert!(started.elapsed().as_secs_f64() > 1.4, "pauses of 0.5 s and 1 s between attempts");
    assert_eq!(tree(dir.path()), [".manifest.lock", "f/flaky.txt", "manifest.json"]);

    // three drops exhaust the two retries; a mirror is then tried
    http.set("/worse", Route::Flaky(3, b"never reached\n".to_vec()));
    http.body("/mirror", b"from the mirror\n");
    let r = Resource::new(http.url("/worse"), "f/worse.txt", Kind::Text);
    let err = store.fetch(&r).unwrap_err().to_string();
    assert!(err.contains("/worse"), "{err}");
    assert_eq!(http.hits("/worse"), 3);
    http.set("/worse", Route::Flaky(3, b"never reached\n".to_vec()));
    assert_eq!(fs::read(store.fetch(&r.mirror(http.url("/mirror"))).unwrap()).unwrap(), b"from the mirror\n");

    // a definitive answer is not retried: 404, or a page where a kernel should be
    http.body("/page.bsp", b"<html>login</html>");
    for (path, kind) in [("/absent", Kind::Text), ("/page.bsp", Kind::Daf)] {
        assert!(store.fetch(&Resource::new(http.url(path), "f/x", kind)).is_err());
        assert_eq!(http.hits(path), 1, "{path}");
    }
}

#[test]
fn gzip_is_inflated_to_a_sibling() {
    let (http, dir) = (Http::start(), Scratch::new("gzip"));
    // two gzip members back to back, as `cat a.gz b.gz` produces: both must come out
    let mut gz = Vec::new();
    for part in ["first member\n", "second member\n"] {
        let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        enc.write_all(part.as_bytes()).unwrap();
        gz.extend(enc.finish().unwrap());
    }
    http.body("/grid.txt.gz", &gz);
    let store = Store::at(dir.path());
    let r = Resource::new(http.url("/grid.txt.gz"), "catalogs/grid.txt.gz", Kind::Gzip).inflated();
    let path = store.fetch(&r).unwrap();
    assert_eq!(path, dir.path().join("catalogs/grid.txt"));
    assert_eq!(fs::read_to_string(&path).unwrap(), "first member\nsecond member\n");
    assert_eq!(fs::read(dir.path().join("catalogs/grid.txt.gz")).unwrap(), gz);
    let listed = store.list().unwrap();
    assert_eq!(listed[0].entry.inflated.as_deref(), Some("catalogs/grid.txt"));
    assert_eq!(listed[0].entry.sha256, sha256_hex(&gz));
    assert_eq!(listed[0].disk_bytes, gz.len() as u64 + 27);
    assert_eq!(store.total_size().unwrap(), gz.len() as u64 + 27);

    // the sibling is rebuilt from the cached file if it goes missing, without a download
    fs::remove_file(&path).unwrap();
    assert_eq!(fs::read_to_string(store.fetch(&r).unwrap()).unwrap(), "first member\nsecond member\n");
    assert_eq!(http.hits("/grid.txt.gz"), 1);

    // plain text announced as gzip is refused; a corrupt gzip body fails at inflation
    http.body("/plain.gz", b"lon lat value\n");
    assert!(store.fetch(&Resource::new(http.url("/plain.gz"), "c/plain.gz", Kind::Gzip).inflated()).is_err());
    let mut corrupt = gz.clone();
    corrupt.truncate(20);
    http.body("/corrupt.gz", &corrupt);
    let r = Resource::new(http.url("/corrupt.gz"), "c/corrupt.gz", Kind::Gzip).inflated();
    assert!(store.fetch(&r).is_err());
    // neither the unusable download nor a partial inflation is kept (it would pass for a user
    // file and block every later attempt); a mirror with a sound copy is used instead
    assert_eq!(store.status(&r).unwrap(), Status::Missing);
    assert!(!dir.path().join("c/corrupt").exists() && !dir.path().join("c/corrupt.gz").exists());
    let r = r.mirror(http.url("/grid.txt.gz"));
    assert_eq!(fs::read_to_string(store.fetch(&r).unwrap()).unwrap(), "first member\nsecond member\n");
    assert_eq!(store.list().unwrap().iter().find(|c| c.entry.path == r.path).unwrap().entry.url, r.urls[1]);
}

/// A real IONEX file in Unix-compress format, inflated through the store, must be byte-identical
/// to what the system `gzip -dc` (an independent LZW decoder) produces: sizes and SHA-256 from
/// `tools/oracle/data_inflate.py`. Tolerance: none, it is a lossless codec.
#[test]
fn unix_compress_is_inflated_like_gzip_does() {
    let (http, dir) = (Http::start(), Scratch::new("lzw"));
    let oracle = fixture("inflate.json");
    let store = Store::at(dir.path());
    for name in ["CODG3620.13I.Z", "igsg3620.13i.Z"] {
        let raw = read_data(name);
        assert_eq!(sha256_hex(&raw), oracle[name]["compressed_sha256"].as_str().unwrap());
        http.body(&format!("/ionex/{name}"), &raw);
        let r =
            Resource::new(http.url(&format!("/ionex/{name}")), format!("ionex/2013/{name}"), Kind::Compress).inflated();
        let path = store.fetch(&r).unwrap();
        assert_eq!(path, dir.path().join(format!("ionex/2013/{}", name.strip_suffix(".Z").unwrap())));
        let inflated = fs::read(&path).unwrap();
        assert_eq!(inflated.len() as u64, oracle[name]["size"].as_u64().unwrap());
        assert_eq!(sha256_hex(&inflated), oracle[name]["sha256"].as_str().unwrap());
        assert!(inflated.starts_with(b"     1.0            IONOSPHERE MAPS"));
    }
    // a gzip file under a .Z name is not LZW
    http.body("/ionex/fake.Z", &[0x1f, 0x8b, 8, 0, 0, 0, 0, 0]);
    let fake = Resource::new(http.url("/ionex/fake.Z"), "ionex/fake.Z", Kind::Compress).inflated();
    assert!(store.fetch(&fake).unwrap_err().to_string().contains("expected Compress"));
}

#[test]
fn offline_mode_never_touches_the_network() {
    let (http, dir) = (Http::start(), Scratch::new("offline"));
    http.body("/eop/finals", b"finals v1\n");
    let r = Resource::new(http.url("/eop/finals"), "eop/finals2000A.daily", Kind::Text).max_age_days(1.0);
    let mut store = Store::at(dir.path());
    store.offline = true;
    let err = store.fetch(&r).unwrap_err();
    assert!(matches!(err, doppio_core::Error::Missing(_)), "{err}");
    assert!(err.to_string().contains("DOPPIO_OFFLINE") && err.to_string().contains("/eop/finals"));
    assert!(store.refresh(&r).is_err());
    assert!(store.probe(&r, &r.urls[0]).is_err());
    assert_eq!(http.total_hits(), 0);

    // online: fetch; then offline again: the cached copy is served even when stale
    store.offline = false;
    store.fetch(&r).unwrap();
    store.offline = true;
    age_manifest(&store, 10 * 86_400);
    assert_eq!(store.status(&r).unwrap(), Status::Stale);
    assert_eq!(fs::read(store.fetch(&r).unwrap()).unwrap(), b"finals v1\n");
    assert_eq!(http.hits("/eop/finals"), 1);
}

#[test]
fn stale_products_are_refreshed() {
    let (http, dir) = (Http::start(), Scratch::new("stale"));
    http.body("/eop/finals", b"finals v1\n");
    let store = Store::at(dir.path());
    let r = Resource::new(http.url("/eop/finals"), "eop/finals2000A.daily", Kind::Text).max_age_days(1.0);
    assert_eq!(fs::read(store.fetch(&r).unwrap()).unwrap(), b"finals v1\n");

    // the server has a new version, but the copy is younger than max_age: no request
    http.body("/eop/finals", b"finals v2\n");
    assert_eq!(fs::read(store.fetch(&r).unwrap()).unwrap(), b"finals v1\n");
    assert_eq!(http.hits("/eop/finals"), 1);

    // 23 h old: still fresh. 25 h old: stale, refreshed on the next fetch.
    age_manifest(&store, 23 * 3600);
    assert_eq!(store.status(&r).unwrap(), Status::Fresh);
    age_manifest(&store, 2 * 3600);
    assert_eq!(store.status(&r).unwrap(), Status::Stale);
    assert_eq!(fs::read(store.fetch(&r).unwrap()).unwrap(), b"finals v2\n");
    assert_eq!((http.hits("/eop/finals"), store.status(&r).unwrap()), (2, Status::Fresh));
    assert_eq!(store.list().unwrap().len(), 1, "the manifest entry is replaced, not duplicated");
    assert!(store.list().unwrap()[0].age < 60);

    // refresh on demand, whatever the age
    http.body("/eop/finals", b"finals v3\n");
    assert_eq!(fs::read(store.refresh(&r).unwrap()).unwrap(), b"finals v3\n");
    assert_eq!(http.hits("/eop/finals"), 3);

    // a product without max_age never goes stale
    let fixed = Resource::new(http.url("/eop/finals"), "eop/frozen", Kind::Text);
    store.fetch(&fixed).unwrap();
    age_manifest(&store, 5000 * 86_400);
    assert_eq!(store.status(&fixed).unwrap(), Status::Fresh);
}

#[test]
fn user_files_are_used_and_never_touched() {
    let (http, dir) = (Http::start(), Scratch::new("user"));
    http.body("/k/de440s.bsp", &read_data("ESTRACK_V07.BSP"));
    let store = Store::at(dir.path());
    let r = Resource::new(http.url("/k/de440s.bsp"), "kernels/de440s.bsp", Kind::Daf).max_age_days(0.0);
    // the user put a kernel there by hand
    fs::create_dir_all(dir.path().join("kernels")).unwrap();
    fs::write(dir.path().join("kernels/de440s.bsp"), b"DAF/SPK user copy").unwrap();
    assert_eq!(store.status(&r).unwrap(), Status::Unmanaged);
    // used as is (even though max_age is zero), no request, no manifest entry
    assert_eq!(fs::read(store.fetch(&r).unwrap()).unwrap(), b"DAF/SPK user copy");
    assert_eq!(http.total_hits(), 0);
    assert!(store.list().unwrap().is_empty());
    // not overwritten by refresh, not deleted by prune
    assert!(store.refresh(&r).unwrap_err().to_string().contains("not downloaded by doppio"));
    assert_eq!(store.prune(std::slice::from_ref(&r)).unwrap(), 0);
    assert_eq!(fs::read(dir.path().join("kernels/de440s.bsp")).unwrap(), b"DAF/SPK user copy");
    // but a user file of the wrong kind is reported, not silently used
    fs::write(dir.path().join("kernels/de440s.bsp"), b"<html>saved login page</html>").unwrap();
    assert!(store.fetch(&r).unwrap_err().to_string().contains("HTML page"));
}

#[test]
fn report_verify_and_prune() {
    let (http, dir) = (Http::start(), Scratch::new("report"));
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    gz.write_all(&[b'x'; 1000]).unwrap();
    let gz = gz.finish().unwrap();
    http.body("/a", b"aaaa");
    http.body("/b", b"bbbbbbbb");
    http.body("/c.gz", &gz);
    let store = Store::at(dir.path());
    let a = Resource::new(http.url("/a"), "core/a.txt", Kind::Text);
    let b = Resource::new(http.url("/b"), "core/b.txt", Kind::Text);
    let c = Resource::new(http.url("/c.gz"), "extra/c.gz", Kind::Gzip).inflated();
    for r in [&a, &b, &c] {
        store.fetch(r).unwrap();
    }
    let listed = store.list().unwrap();
    let summary: Vec<(&str, u64, u64)> =
        listed.iter().map(|c| (c.entry.path.as_str(), c.entry.size, c.disk_bytes)).collect();
    let gz_len = gz.len() as u64;
    assert_eq!(summary, [("core/a.txt", 4, 4), ("core/b.txt", 8, 8), ("extra/c.gz", gz_len, gz_len + 1000)]);
    assert_eq!(store.total_size().unwrap(), 12 + gz_len + 1000);
    assert!(listed.iter().all(|c| c.age < 60));

    // verify: all good; then one file is altered and one deleted behind doppio's back
    assert!(store.verify().unwrap().iter().all(|(_, v)| *v == Verdict::Ok));
    fs::write(dir.path().join("core/a.txt"), b"aaab").unwrap();
    fs::remove_file(dir.path().join("core/b.txt")).unwrap();
    let verdicts = store.verify().unwrap();
    assert_eq!(verdicts[0], ("core/a.txt".to_string(), Verdict::Corrupt(sha256_hex(b"aaab"))));
    assert_eq!(verdicts[1], ("core/b.txt".to_string(), Verdict::Missing));
    assert_eq!((verdicts[2].1.clone(), verdicts.len()), (Verdict::Ok, 3));
    // The inflated sibling is the file a run reads. Regression: one that no longer was what its
    // archive holds passed, since only the archive has a hash in the manifest.
    fs::write(dir.path().join("extra/c"), [b'y'; 1000]).unwrap();
    assert_eq!(store.verify().unwrap()[3], ("extra/c".to_string(), Verdict::Corrupt(sha256_hex(&[b'y'; 1000]))));

    // prune a pack: its files and inflated siblings go, the rest stays
    let freed = store.prune(std::slice::from_ref(&c)).unwrap();
    assert_eq!(freed, gz_len + 1000);
    assert_eq!(tree(dir.path()), [".manifest.lock", "core/a.txt", "manifest.json"]);
    let left: Vec<String> = store.list().unwrap().into_iter().map(|c| c.entry.path).collect();
    assert_eq!(left, ["core/a.txt", "core/b.txt"]);
    assert_eq!(store.status(&c).unwrap(), Status::Missing);
    // pruning again, or pruning something never fetched, frees nothing
    assert_eq!(store.prune(&[c, Resource::new(http.url("/z"), "z", Kind::Text)]).unwrap(), 0);
    assert_eq!(store.prune(&[a, b]).unwrap(), 4);
    assert!(store.list().unwrap().is_empty());
}

/// A download is recorded in the manifest before it is published. If the record cannot be
/// written, nothing stays behind that would later pass for a file the user placed there (such a
/// file is never refreshed: an EOP series would silently run on old predictions).
#[test]
fn unrecorded_downloads_are_not_published() {
    let (http, dir) = (Http::start(), Scratch::new("unrecorded"));
    http.body("/finals", b"version 1");
    fs::create_dir(dir.path().join(".manifest.lock")).unwrap(); // the lock file cannot be opened
    let store = Store::at(dir.path());
    let r = Resource::new(http.url("/finals"), "eop/finals.txt", Kind::Text).max_age_days(1.0);
    assert!(store.fetch(&r).unwrap_err().to_string().contains("manifest"));
    assert_eq!(http.hits("/finals"), 1, "no retry: the server is not at fault");
    assert!(tree(dir.path()).is_empty(), "{:?}", tree(dir.path()));
    assert_eq!(store.status(&r).unwrap(), Status::Missing);
    // once the manifest can be written the file is fetched and managed
    fs::remove_dir(dir.path().join(".manifest.lock")).unwrap();
    assert_eq!(fs::read(store.fetch(&r).unwrap()).unwrap(), b"version 1");
    assert_eq!(store.status(&r).unwrap(), Status::Fresh);
}

/// `prune` deletes the files of the resource, never a path the manifest names: the manifest of a
/// shared or copied store is somebody else's text.
#[test]
fn prune_ignores_paths_named_in_the_manifest() {
    let (http, dir, outside) = (Http::start(), Scratch::new("prune"), Scratch::new("victim"));
    http.body("/a", b"aaaa");
    let store = Store::at(dir.path());
    let a = Resource::new(http.url("/a"), "core/a.txt", Kind::Text);
    store.fetch(&a).unwrap();
    let victim = outside.path().join("victim.txt");
    fs::write(&victim, b"not doppio's").unwrap();
    let mut m = manifest(&store);
    m["entries"][0]["inflated"] = victim.to_str().unwrap().into();
    fs::write(store.root().join("manifest.json"), serde_json::to_vec(&m).unwrap()).unwrap();
    assert_eq!(store.prune(&[a]).unwrap(), 4);
    assert!(victim.exists() && !dir.path().join("core/a.txt").exists());
}

#[test]
fn probe_reads_only_the_head() {
    let (http, dir) = (Http::start(), Scratch::new("probe"));
    let spk = read_data("ESTRACK_V07.BSP");
    http.body("/big.bsp", &spk);
    http.body("/login.bsp", b"<html>login</html>");
    let store = Store::at(dir.path());
    let r = Resource::new(http.url("/big.bsp"), "k/big.bsp", Kind::Daf);
    assert_eq!(store.probe(&r, &r.urls[0]).unwrap(), Some(spk.len() as u64));
    let range = http.last_headers("/big.bsp").into_iter().find(|(n, _)| n == "range").unwrap().1;
    assert_eq!(range, "bytes=0-1023");
    assert!(store.probe(&r, &http.url("/login.bsp")).unwrap_err().to_string().contains("HTML page"));
    assert!(store.probe(&r, &http.url("/nowhere")).is_err());
    assert!(tree(dir.path()).is_empty(), "a probe caches nothing");
}

#[test]
fn concurrent_fetches_share_one_store() {
    let (http, dir) = (Http::start(), Scratch::new("threads"));
    let big: Vec<u8> = (0..400_000u32).map(|i| b'a' + (i % 23) as u8).collect();
    http.body("/same", &big);
    for i in 0..8 {
        http.body(&format!("/own/{i}"), format!("content {i}\n").as_bytes());
    }
    let store = Store::at(dir.path());
    std::thread::scope(|scope| {
        for i in 0..8 {
            let (store, http, big) = (&store, &http, &big);
            scope.spawn(move || {
                let same = Resource::new(http.url("/same"), "shared/same.txt", Kind::Text);
                assert_eq!(&fs::read(store.fetch(&same).unwrap()).unwrap(), big);
                let own = Resource::new(http.url(&format!("/own/{i}")), format!("own/{i}.txt"), Kind::Text);
                assert_eq!(fs::read(store.fetch(&own).unwrap()).unwrap(), format!("content {i}\n").as_bytes());
            });
        }
    });
    // every record survived the concurrent manifest updates, and no temporary file is left
    let paths: Vec<String> = store.list().unwrap().into_iter().map(|c| c.entry.path).collect();
    let mut expected: Vec<String> = (0..8).map(|i| format!("own/{i}.txt")).collect();
    expected.push("shared/same.txt".into());
    assert_eq!(paths, expected);
    assert_eq!(tree(dir.path()).len(), 9 + 2);
    assert!(store.verify().unwrap().iter().all(|(_, v)| *v == Verdict::Ok));
}

/// `fetch_all`: several files at once, never more than two transfers from one host nor four in
/// all (seen at the servers and in the progress reports), every download in the manifest, a path
/// named twice downloaded once, and afterwards only what went stale is asked for again.
#[test]
fn parallel_fetches_are_bounded_recorded_and_watched() {
    let (a, b, c, dir) = (Http::start(), Http::start(), Http::start(), Scratch::new("parallel"));
    let body = |n: usize| format!("file {n}\n").repeat(20_000).into_bytes();
    // three files on each of two servers and a seventh on a third, each sent half-way and then
    // held back until the test lets go
    let (go, gate) = std::sync::mpsc::channel();
    let gate = std::sync::Arc::new(std::sync::Mutex::new(gate));
    let mut files = Vec::new();
    for n in 0..7 {
        let server = [&a, &b, &c][n / 3];
        server.set(&format!("/f{n}"), Route::Paused(body(n), gate.clone()));
        files.push(Resource::new(server.url(&format!("/f{n}")), format!("p/f{n}.txt"), Kind::Text).max_age_days(1.0));
    }
    files.push(files[0].clone());
    let mut store = Store::at(dir.path());
    // every progress report: (path, host, bytes so far, announced size, over)
    let seen = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
    let log = seen.clone();
    store.progress = Some(Box::new(move |t| {
        log.lock().unwrap().push((t.path.to_string(), host(t.url).to_string(), t.done, t.total, t.over));
    }));
    let finished = std::sync::Mutex::new(Vec::new());
    let results = std::thread::scope(|scope| {
        // (owned here: if an assertion below fails, the servers are let go and the test ends)
        let go = go;
        let all = scope.spawn(|| store.fetch_all(&files, &|i, done| finished.lock().unwrap().push((i, done.is_ok()))));
        // four transfers get under way (which four is up to the threads) and stop half-way: the
        // other three wait, so no server sees more than two requests and nothing is finished
        let hits = || [a.total_hits(), b.total_hits(), c.total_hits()];
        let started = std::time::Instant::now();
        while hits().iter().sum::<usize>() < 4 {
            assert!(started.elapsed().as_secs() < 20, "the downloads did not start");
            std::thread::sleep(std::time::Duration::from_millis(10));
        }
        std::thread::sleep(std::time::Duration::from_millis(300));
        assert!(hits().iter().sum::<usize>() == 4 && hits().iter().all(|n| *n <= 2), "{:?}", hits());
        assert!(store.list().unwrap().is_empty() && finished.lock().unwrap().is_empty());
        (0..7).for_each(|_| go.send(()).unwrap());
        all.join().unwrap()
    });

    // every file arrived whole; the second mention of the first one cost no second request
    for (r, path) in files.iter().zip(&results) {
        assert_eq!(path.as_ref().unwrap(), &store.path_of(r));
    }
    for n in 0..7 {
        assert_eq!(fs::read(dir.path().join(format!("p/f{n}.txt"))).unwrap(), body(n));
        assert_eq!([&a, &b, &c][n / 3].hits(&format!("/f{n}")), 1);
    }
    let mut told = finished.into_inner().unwrap();
    told.sort();
    assert_eq!(told, Vec::from_iter((0..8).map(|i| (i, true))));
    // the manifest has every record, and each matches its file
    let paths: Vec<String> = store.list().unwrap().into_iter().map(|c| c.entry.path).collect();
    assert_eq!(paths, Vec::from_iter((0..7).map(|n| format!("p/f{n}.txt"))));
    assert!(store.verify().unwrap().iter().all(|(_, v)| *v == Verdict::Ok));
    assert_eq!(tree(dir.path()).len(), 7 + 2);

    // what the watcher was told. Per file: a beginning, bytes that only grow up to the announced
    // size, an end. Across files: never more transfers in flight than the store allows.
    let seen = seen.lock().unwrap();
    for n in 0..7 {
        let of: Vec<_> = seen.iter().filter(|t| t.0 == format!("p/f{n}.txt")).collect();
        let size = body(n).len() as u64;
        assert_eq!((of[0].2, of[0].3, of[0].4), (0, None, false), "{n}");
        assert!(of.last().unwrap().4 && of.iter().filter(|t| t.4).count() == 1, "{n}");
        let bytes: Vec<_> = of[1..of.len() - 1].iter().map(|t| (t.2, t.3)).collect();
        assert!(bytes.len() >= 2 && bytes.windows(2).all(|w| w[0].0 <= w[1].0), "{n}: {bytes:?}");
        assert_eq!((bytes[0], bytes.last()), ((0, Some(size)), Some(&(size, Some(size)))), "{n}");
    }
    let (mut flying, mut most, mut most_of_one) = (Vec::new(), 0, 0);
    for t in seen.iter().filter(|t| t.4 || (t.2, t.3) == (0, None)) {
        match t.4 {
            false => flying.push(&t.1),
            true => drop(flying.swap_remove(flying.iter().position(|h| *h == &t.1).unwrap())),
        }
        most = most.max(flying.len());
        most_of_one = most_of_one.max(flying.iter().filter(|h| **h == &t.1).count());
    }
    assert_eq!((most, most_of_one), (MAX_TRANSFERS, MAX_PER_HOST));
    assert_eq!((MAX_TRANSFERS, MAX_PER_HOST), (4, 2));
    drop(seen);

    // two days on, with the servers answering at once: all seven are stale and fetched again in
    // one go; right after that they are fresh and nothing is asked
    for n in 0..7 {
        [&a, &b, &c][n / 3].body(&format!("/f{n}"), format!("version 2 of {n}\n").as_bytes());
    }
    age_manifest(&store, 2 * 86_400);
    assert!(store.fetch_all(&files, &|_, _| ()).iter().all(|r| r.is_ok()));
    assert_eq!(fs::read(dir.path().join("p/f6.txt")).unwrap(), b"version 2 of 6\n");
    assert_eq!((a.total_hits(), b.total_hits(), c.total_hits()), (6, 6, 2));
    assert!(store.fetch_all(&files, &|_, _| ()).iter().all(|r| r.is_ok()));
    assert_eq!((a.total_hits(), b.total_hits(), c.total_hits()), (6, 6, 2));
    assert!(store.verify().unwrap().iter().all(|(_, v)| *v == Verdict::Ok) && store.list().unwrap().len() == 7);
}

#[test]
fn anonymous_ftp() {
    let dir = Scratch::new("ftp");
    let z = read_data("igsg3620.13i.Z");
    let files = HashMap::from([("/gnss/products/ionex/2013/362/igsg3620.13i.Z".to_string(), z.clone())]);
    let store = Store::at(dir.path());
    let oracle = fixture("inflate.json");
    // with EPSV, and with a server that only knows PASV and advertises an unroutable address
    for (epsv, tag) in [(true, "epsv"), (false, "pasv")] {
        let (addr, log) = ftp_server(files.clone(), epsv);
        let url = format!("ftp://{addr}/gnss/products/ionex/2013/362/igsg3620.13i.Z");
        let r = Resource::new(&url, format!("{tag}/igsg3620.13i.Z"), Kind::Compress).inflated();
        assert_eq!(store.probe(&r, &url).unwrap(), None, "FTP does not state the size");
        let path = store.fetch(&r).unwrap();
        assert_eq!(fs::read(dir.path().join(format!("{tag}/igsg3620.13i.Z"))).unwrap(), z);
        assert_eq!(sha256_hex(&fs::read(path).unwrap()), oracle["igsg3620.13i.Z"]["sha256"].as_str().unwrap());
        let log = log.lock().unwrap().join("|");
        assert!(log.contains("USER anonymous|PASS anonymous@|TYPE I|EPSV"), "{log}");
        assert_eq!(log.contains("PASV"), !epsv, "{log}");
        // a missing file is an error and caches nothing
        let gone = Resource::new(format!("ftp://{addr}/nope.Z"), format!("{tag}/nope.Z"), Kind::Compress);
        assert!(store.fetch(&gone).unwrap_err().to_string().contains("550"));
        assert!(!dir.path().join(format!("{tag}/nope.Z")).exists());
    }
}

/// The leap-second table through the store: fetched, kept when the server goes away, refreshed
/// when the cached copy has expired for the epoch at hand.
#[test]
fn leap_seconds_survive_outages_and_refresh_on_expiry() {
    let (http, dir) = (Http::start(), Scratch::new("leapstore"));
    let real = String::from_utf8(read_data("leap-seconds.list")).unwrap();
    http.body("/leap-seconds.list", real.as_bytes());
    let mut store = Store::at(dir.path());
    store.retries = 0;
    let r = Resource::new(http.url("/leap-seconds.list"), "time/leap-seconds.list", Kind::Text).max_age_days(30.0);
    let gr035 = Epoch::<Utc>::from_ymd(2013, 12, 29, 0.0);
    let table = load_leap_seconds(&store, &r, gr035).unwrap();
    assert_eq!((table.table.len(), table.tai_minus_utc(gr035.day())), (28, 35.0));

    // 40 days later the server is down: the stale copy still covers a 2013 experiment
    age_manifest(&store, 40 * 86_400);
    http.set("/leap-seconds.list", Route::Status(503));
    assert_eq!(store.status(&r).unwrap(), Status::Stale);
    assert!(load_leap_seconds(&store, &r, gr035).is_ok());
    // but not an epoch beyond its expiry (2027-06-28), and no newer file can be had
    let late = Epoch::<Utc>::from_ymd(2027, 9, 1, 0.0);
    assert!(load_leap_seconds(&store, &r, late).is_err());

    // the server is back with the next issue (expiring 2027-12-28, a leap second on 2027-07-01):
    // the cached copy is fresh by age but expired for `late`, so it is refreshed
    let next = real.replace("#@\t4023129600", "#@\t4038940800") + "4023388800\t38\t# 1 Jul 2027\n";
    http.body("/leap-seconds.list", next.as_bytes());
    load_leap_seconds(&store, &r, gr035).unwrap(); // refreshes the stale copy
    let hits = http.hits("/leap-seconds.list");
    let table = load_leap_seconds(&store, &r, late).unwrap();
    assert_eq!(http.hits("/leap-seconds.list"), hits, "the fresh copy already covers it");
    assert_eq!(table.expires, Epoch::from_ymd(2027, 12, 28, 0.0));
    assert_eq!(table.table.last(), Some(&(61_587, 38.0)));
    // put the real table back for the other tests of this process
    http.body("/leap-seconds.list", real.as_bytes());
    load_leap_seconds(&store, &r.max_age_days(0.0), gr035).unwrap();
    assert_eq!(doppio_core::time::tai_minus_utc(61_587), 37.0);
}
