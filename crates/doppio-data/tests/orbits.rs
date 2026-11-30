//! Orbits kept fresh, offline against an in-process HTTP server: two revisions of a data sheet,
//! a table that changed with it, the daily limit, the swap, and what a failed refresh leaves.

mod common;

use std::cell::Cell;
use std::fs;

use common::{Http, Route, Scratch, read_data};
use doppio_core::Body;
use doppio_data::esa::{Mission, refresh_listing};
use doppio_data::horizons::table_span;
use doppio_data::orbits::{Ledger, Outcome, Refresh, When, refresh_tables};
use doppio_data::{Kind, Resource, Status, Store, Verdict};

const DIR: &str = "horizons/sc28";
/// A day of JUICE that was a prediction on 2026-11-24, one in 2030, and one from before the
/// prediction began (the sheet: fitted to tracking data through October 22).
const NOW: &str = "vec_20261124T0000_20261125T0000_60m.txt";
const FAR: &str = "vec_20300113T0000_20300114T0000_60m.txt";
const PAST: &str = "vec_20260901T0000_20260902T0000_60m.txt";

struct Upstream {
    http: Http,
    store: Store,
    _dir: Scratch,
    /// How often a refresh said it was about to fetch a table again.
    warned: Cell<u32>,
}

impl Upstream {
    fn table(&self, name: &str) -> Resource {
        Resource::new(self.http.url(&format!("/{name}")), format!("{DIR}/{name}"), Kind::Text)
    }
    /// A refresh while the span of [`NOW`] is being looked at.
    fn refresh(&self, when: When) -> Outcome {
        let (a, b, _) = table_span(NOW).unwrap();
        let sheet = Resource::new(self.http.url("/sheet"), format!("{DIR}/object.txt"), Kind::Text);
        let table = |name: &str| Some(self.table(name));
        refresh_tables(&self.store, DIR, &sheet, &table, (a, b), when, &mut |_| self.warned.set(self.warned.get() + 1))
    }
    fn ledger(&self) -> Ledger {
        Ledger::load(&self.store, DIR)
    }
    fn on_disk(&self, name: &str) -> Vec<u8> {
        fs::read(self.store.root().join(DIR).join(name)).unwrap()
    }
    /// Moves the time of the last check `seconds` into the past.
    fn age(&self, seconds: u64) {
        let mut ledger = self.ledger();
        ledger.checked_unix -= seconds;
        ledger.save(&self.store, DIR).unwrap();
    }
}

/// The sheet of JUICE as served on 2026-11-24 and its table for that day; the other two tables
/// hold whatever (they are never fetched again here).
fn upstream(tag: &str) -> (Upstream, Vec<u8>, Vec<u8>) {
    let (http, dir) = (Http::start(), Scratch::new(tag));
    let (sheet, table) = (read_data("horizons_object_juice.txt"), read_data(&format!("horizons_{NOW}")));
    http.body("/sheet", &sheet);
    http.body(&format!("/{NOW}"), &table);
    http.body(&format!("/{FAR}"), b"a table of 2030\n");
    http.body(&format!("/{PAST}"), b"a table of September\n");
    let mut store = Store::at(dir.path());
    store.orbit_refresh = Refresh::Daily; // whatever DOPPIO_ORBIT_REFRESH says where the test runs
    let up = Upstream { http, store, _dir: dir, warned: Cell::new(0) };
    // first fetches, as `horizons::orbit_table` makes them
    for name in [NOW, FAR, PAST] {
        up.store.fetch(&up.table(name)).unwrap();
    }
    (up, sheet, table)
}

/// What upstream has after a new navigation solution: the sheet says so, and the day moved.
fn revised(sheet: &[u8], table: &[u8]) -> (Vec<u8>, Vec<u8>) {
    let sheet = String::from_utf8_lossy(sheet)
        .replace("Revised: Nov 03, 2026", "Revised: Nov 24, 2026")
        .replace("juice_orbc_000117", "juice_orbc_000120");
    let table = String::from_utf8_lossy(table).replace("E+07, ", "E+07,  ");
    (sheet.into_bytes(), table.into_bytes())
}

#[test]
fn a_revision_upstream_is_seen_once_a_day_and_fetched_for_what_is_in_use() {
    let (up, sheet, table) = upstream("revision");
    let hits = |path: &str| up.http.hits(&format!("/{path}"));

    // the first look asks upstream: the tables are of today, the sheet of three weeks ago, so
    // they are under its revision and nothing is fetched again
    let first = up.refresh(When::Policy);
    assert!(first.checked && first.refetched.is_empty() && first.error.is_none(), "{first:?}");
    assert!(first.revision.starts_with("2026-11-03/"), "{}", first.revision);
    let ledger = up.ledger();
    assert_eq!(ledger.tables.len(), 3);
    assert!(ledger.tables.values().all(|t| t.revision == first.revision));
    // 2026-11-25 and 2030 lie in predicted time, 2026-09-02 before it
    let predicted = |name: &str| ledger.tables[name].predicted;
    assert!(predicted(NOW) && predicted(FAR) && !predicted(PAST));
    assert_eq!(up.on_disk("object.txt"), sheet);

    // upstream revises; within the day nobody asks, so nothing is seen
    let (sheet2, table2) = revised(&sheet, &table);
    up.http.body("/sheet", &sheet2);
    up.http.body(&format!("/{NOW}"), &table2);
    assert_eq!(up.refresh(When::Policy), Outcome { revision: first.revision.clone(), ..Default::default() });
    // a minute short of a day, not a second: the suite may run slowly and real time passes too
    up.age(86_340);
    assert!(!up.refresh(When::Policy).checked);
    assert_eq!((hits("sheet"), hits(NOW), up.warned.get()), (1, 1, 0));

    // a day after the last look: one request sees the revision, and the table in use is fetched
    // again, beside the old one and then in its place
    up.age(60);
    let second = up.refresh(When::Policy);
    assert!(second.checked && second.revision.starts_with("2026-11-24/") && second.error.is_none(), "{second:?}");
    assert_eq!(second.refetched, [(NOW.to_string(), first.revision.clone())]);
    assert_eq!((hits("sheet"), hits(NOW), up.warned.get()), (2, 2, 1));
    assert_eq!(up.on_disk(NOW), table2);
    assert_eq!(up.ledger().tables[NOW].revision, second.revision);
    // the manifest follows the swap, and no temporary file is left beside the table
    assert!(up.store.verify().unwrap().iter().all(|(_, verdict)| *verdict == Verdict::Ok));
    assert!(common::tree(&up.store.root().join(DIR)).iter().all(|f| !f.contains(".part-")));
    // not in use: the day of 2030 keeps its revision until somebody looks at it; the day of
    // September was fitted to data when it was fetched and stays for good
    assert_eq!((hits(FAR), hits(PAST)), (1, 1));
    assert_eq!(up.ledger().tables[FAR].revision, first.revision);

    // somebody looks at 2030: its table is of the old revision, the ledger knows, and it is asked
    // for again without asking upstream (here it comes back as something that is no table, and stays)
    let far = table_span(FAR).unwrap();
    let sheet_at = |name: &str| Resource::new(up.http.url("/sheet"), format!("{DIR}/{name}"), Kind::Text);
    let look = || {
        let table = |name: &str| Some(up.table(name));
        refresh_tables(&up.store, DIR, &sheet_at("object.txt"), &table, (far.0, far.1), When::Policy, &mut |_| ())
    };
    let out = look();
    assert!(!out.checked && out.error.as_ref().is_some_and(|e| e.contains(FAR)), "{out:?}");
    assert_eq!((hits("sheet"), hits(FAR), up.on_disk(FAR)), (2, 2, b"a table of 2030\n".to_vec()));
    assert_eq!((look().error, hits(FAR)), (out.error, 2), "not tried again on every look");

    // on demand: upstream is asked at once; it has nothing new, so nothing is fetched
    let third = up.refresh(When::Now);
    assert!(third.checked && third.refetched.is_empty());
    assert_eq!((hits("sheet"), hits(NOW)), (3, 2));
    // ... unless it is told to fetch what is in use whatever upstream says
    assert_eq!(up.refresh(When::Force).refetched, [(NOW.to_string(), second.revision.clone())]);
    assert_eq!((hits("sheet"), hits(NOW), hits(FAR)), (4, 3, 2));
}

#[test]
fn a_failed_refresh_keeps_the_old_table_and_says_so() {
    let (up, sheet, table) = upstream("failed");
    let first = up.refresh(When::Policy);
    let (sheet2, _) = revised(&sheet, &table);
    up.http.body("/sheet", &sheet2);

    // the trajectory was revised and Horizons answers the request for the table with a message
    let ended = b"API VERSION: 1.2\n\nNo ephemeris for target \"JUICE (spacecraft)\" after A.D. 2026-NOV-24 12:00:00.0000 TDB\n";
    up.http.body(&format!("/{NOW}"), ended);
    let out = up.refresh(When::Now);
    assert!(out.checked && out.refetched.is_empty());
    assert!(out.error.as_ref().is_some_and(|e| e.contains(NOW) && e.contains("ends at")), "{out:?}");
    assert_eq!(up.on_disk(NOW), table);
    assert!(up.store.verify().unwrap().iter().all(|(_, verdict)| *verdict == Verdict::Ok));
    // the ledger knows the new revision, that the table is still of the old one, and what failed
    let ledger = up.ledger();
    assert!(ledger.revision.starts_with("2026-11-24/") && ledger.tables[NOW].revision == first.revision);
    assert_eq!(ledger.error, out.error);

    // so do a table cut short and a page that is not a table at all; then upstream recovers
    let cut: Vec<u8> =
        table.split_inclusive(|b| *b == b'\n').filter(|l| !l.starts_with(b"2461369.5")).flatten().copied().collect();
    for bad in [cut.as_slice(), b"<html><body>Horizons is busy</body></html>".as_slice()] {
        up.http.body(&format!("/{NOW}"), bad);
        assert!(up.refresh(When::Now).error.is_some());
        assert_eq!(up.on_disk(NOW), table);
    }
    // in passing, what failed is not tried on every use: when upstream is next asked, or on demand
    up.http.body(&format!("/{NOW}"), &table);
    let tries = up.http.hits(&format!("/{NOW}"));
    let out = up.refresh(When::Policy);
    assert!(!out.checked && out.refetched.is_empty() && out.error.is_some(), "{out:?}");
    assert_eq!(up.http.hits(&format!("/{NOW}")), tries);
    let out = up.refresh(When::Now);
    assert!(out.error.is_none() && out.refetched.len() == 1, "{out:?}");
    assert_eq!(up.ledger().error, None);

    // upstream answers the question itself with an error: the last good sheet stays, and the
    // attempt counts as the look of the day
    up.http.body("/sheet", b"API VERSION: 1.2\n\nNo such record, positive values only\n");
    let out = up.refresh(When::Now);
    assert!(!out.checked && out.error.as_ref().is_some_and(|e| e.contains("No such record")), "{out:?}");
    assert_eq!(up.on_disk("object.txt"), sheet2);
    assert!(up.ledger().revision.starts_with("2026-11-24/") && !up.refresh(When::Policy).checked);
}

#[test]
fn offline_and_never_ask_nothing() {
    let (mut up, _, _) = upstream("quiet");
    up.store.orbit_refresh = Refresh::Never;
    assert_eq!(up.refresh(When::Policy), Outcome::default());
    up.store.offline = true;
    let out = up.refresh(When::Now);
    assert!(!out.checked && out.error.is_some_and(|e| e.contains("offline")));
    assert_eq!(up.http.hits("/sheet"), 0);
    assert_eq!(up.ledger(), Ledger::default());
    // never, but asked for by name: asked
    up.store.offline = false;
    assert!(up.refresh(When::Now).checked);
    // always: every look asks
    up.store.orbit_refresh = Refresh::Always;
    assert!(up.refresh(When::Policy).checked && up.refresh(When::Policy).checked);
    assert_eq!(up.http.hits("/sheet"), 3);
}

/// A meta-kernel of dataset version `skd` that names a planetary kernel, an orbit kernel for
/// 2018 to 2020 and `orbit`.
fn meta_kernel(skd: &str, orbit: &str) -> String {
    format!(
        "KPL/MK\n\n   SKD_VERSION = '{skd}'\n\n\\begindata\n  PATH_VALUES = ( '..' )\n  PATH_SYMBOLS = ( 'KERNELS' )\n  \
         KERNELS_TO_LOAD = (\n    '$KERNELS/spk/de432s.bsp'\n    '$KERNELS/spk/orb_20180101_20201231_v01.bsp'\n    \
         '$KERNELS/spk/{orbit}'\n  )\n\\begintext\n"
    )
}

/// The ESA route: orbit kernels are versioned by name. A meta-kernel that names the successor of a
/// kernel of the store takes the place of the old one only once the successor is in the store;
/// then the superseded kernel goes. A listing whose kernels cannot be had changes nothing.
#[test]
fn a_new_meta_kernel_brings_the_successors_and_drops_the_superseded() {
    let (http, dir) = (Http::start(), Scratch::new("esa"));
    let store = Store::at(dir.path());
    let mission = Mission {
        name: "X",
        dir: "X",
        mk: "x_ops.tm",
        body: Body(-999),
        orbit_prefixes: &["orb_"],
        orbit_from_index: false,
    };
    let list = Resource::new(http.url("/mk"), "esa/X/mk/x_ops.tm", Kind::Text);
    let spk = |name: &str| Ok(Resource::new(http.url(&format!("/{name}")), format!("esa/X/spk/{name}"), Kind::Daf));
    let mk = meta_kernel;
    let (old, new, early) =
        ("orb_20210101_20301231_v01.bsp", "orb_20210101_20310615_v02.bsp", "orb_20180101_20201231_v01.bsp");
    // (any DAF will do: nothing is evaluated here)
    let daf = read_data("ESTRACK_V07.BSP");
    [old, new, early].iter().for_each(|name| http.body(&format!("/{name}"), &daf));
    http.body("/mk", mk("v001", old).as_bytes());
    // the store as a run left it: the listing and its two orbit kernels
    store.fetch(&list).unwrap();
    [old, early].iter().for_each(|name| drop(store.fetch(&spk(name).unwrap()).unwrap()));
    let has = |name: &str| store.status(&spk(name).unwrap()).unwrap() != Status::Missing;
    let refresh = || refresh_listing(&store, &mission, &list, &spk, None);

    // nothing new upstream: asked, nothing fetched, nothing dropped
    let same = refresh().unwrap();
    assert_eq!((same.revision.as_str(), same.refetched.len(), same.dropped.len()), ("v001", 0, 0));

    // a listing whose new kernel cannot be had: the old listing and the old kernel stay, and the ledger says why
    http.body("/mk", mk("v002", "orb_20210101_20310615_v03.bsp").as_bytes());
    let e = refresh().unwrap_err().to_string();
    assert!(e.contains("orb_20210101_20310615_v03.bsp"), "{e}");
    assert!(std::fs::read_to_string(store.cached(&list).unwrap()).unwrap().contains("v001") && has(old));
    let ledger = Ledger::load(&store, "esa/X");
    assert!(ledger.revision == "v001" && ledger.error.is_some_and(|e| e.contains("v03")));
    // so does a page that is not a meta-kernel
    http.body("/mk", b"<html><body>maintenance</body></html>");
    assert!(refresh().is_err() && has(old));

    // the successor of the kernel for 2021 on: fetched, the listing swapped, the superseded kernel
    // gone; the kernel both listings name is untouched
    http.body("/mk", mk("v003", new).as_bytes());
    let out = refresh().unwrap();
    assert_eq!(out.revision, "v003");
    assert_eq!(out.refetched, [(format!("esa/X/spk/{new}"), String::new())]);
    assert_eq!(out.dropped, [format!("esa/X/spk/{old}")]);
    assert!(has(new) && has(early) && !has(old));
    assert_eq!((http.hits(&format!("/{early}")), http.hits(&format!("/{new}"))), (1, 1));
    assert!(store.verify().unwrap().iter().all(|(_, verdict)| *verdict == Verdict::Ok));
    assert_eq!(Ledger::load(&store, "esa/X").error, None);
}

/// Two listings of one host refreshed at once on one store. The check of each fetches the
/// successor kernel its listing names, from that same host: a transfer gives its slot back before
/// its check runs, or the two listings would hold both slots of the host and wait for a third
/// for good.
#[test]
fn two_listings_of_one_host_refresh_at_once() {
    fn list(http: &Http, m: &str) -> Resource {
        Resource::new(http.url(&format!("/{m}/mk")), format!("esa/{m}/mk/ops.tm"), Kind::Text)
    }
    fn spk(http: &Http, m: &str, name: &str) -> Resource {
        Resource::new(http.url(&format!("/{m}/{name}")), format!("esa/{m}/spk/{name}"), Kind::Daf)
    }
    let (http, dir) = (Http::start(), Scratch::new("esa-two"));
    let store = std::sync::Arc::new(Store::at(dir.path()));
    let (old, new, early) =
        ("orb_20210101_20301231_v01.bsp", "orb_20210101_20310615_v02.bsp", "orb_20180101_20201231_v01.bsp");
    let daf = read_data("ESTRACK_V07.BSP");
    // two missions as a run left them: each its listing and the two orbit kernels it names
    for m in ["X", "Y"] {
        [old, new, early].iter().for_each(|name| http.body(&format!("/{m}/{name}"), &daf));
        http.body(&format!("/{m}/mk"), meta_kernel("v001", old).as_bytes());
        store.fetch(&list(&http, m)).unwrap();
        [old, early].iter().for_each(|name| drop(store.fetch(&spk(&http, m, name)).unwrap()));
    }
    // both listings now name a successor, and the server holds each half-way until the test lets
    // go: both transfers are under way before the check of either runs
    let (go, gate) = std::sync::mpsc::channel();
    let gate = std::sync::Arc::new(std::sync::Mutex::new(gate));
    let (done, results) = std::sync::mpsc::channel();
    for m in ["X", "Y"] {
        http.set(&format!("/{m}/mk"), Route::Paused(meta_kernel("v002", new).into_bytes(), gate.clone()));
        let (store, http, done) = (store.clone(), http.clone(), done.clone());
        // (not a scoped thread: two that wait for each other would never let the test end)
        std::thread::spawn(move || {
            let mission = Mission {
                name: m,
                dir: m,
                mk: "ops.tm",
                body: Body(-999),
                orbit_prefixes: &["orb_"],
                orbit_from_index: false,
            };
            let refreshed = refresh_listing(&store, &mission, &list(&http, m), &|name| Ok(spk(&http, m, name)), None);
            let _ = done.send(refreshed.map(|out| out.refetched).map_err(|e| e.to_string()));
        });
    }
    let started = std::time::Instant::now();
    while http.hits("/X/mk") + http.hits("/Y/mk") < 4 {
        assert!(started.elapsed().as_secs() < 20, "the listings were not asked for");
        std::thread::sleep(std::time::Duration::from_millis(10));
    }
    (0..2).for_each(|_| go.send(()).unwrap());
    for _ in 0..2 {
        let refetched = results.recv_timeout(std::time::Duration::from_secs(10)).expect("a refresh that never returns");
        assert_eq!(refetched.map(|files| files.len()), Ok(1));
    }
    for m in ["X", "Y"] {
        assert_eq!(http.hits(&format!("/{m}/{new}")), 1);
        assert_eq!(store.status(&spk(&http, m, old)).unwrap(), Status::Missing);
    }
    assert!(store.verify().unwrap().iter().all(|(_, verdict)| *verdict == Verdict::Ok));
}
