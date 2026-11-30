//! `Store::open` and the environment. One test only: this binary is its own process, so the
//! environment can be changed without racing other tests.

mod common;

use common::{Http, Scratch};
use doppio_data::{Kind, Resource, Store};

#[test]
fn store_open_honours_doppio_data_and_doppio_offline() {
    let (http, dir) = (Http::start(), Scratch::new("env"));
    http.body("/file.txt", b"content\n");
    let r = Resource::new(http.url("/file.txt"), "sub/file.txt", Kind::Text);
    // SAFETY: the only test of this process; nothing else reads the environment concurrently.
    let set = |key: &str, value: Option<&str>| unsafe {
        match value {
            Some(v) => std::env::set_var(key, v),
            None => std::env::remove_var(key),
        }
    };

    set("DOPPIO_DATA", dir.path().to_str());
    set("DOPPIO_OFFLINE", Some("1"));
    let store = Store::open().unwrap();
    assert_eq!(store.root(), dir.path());
    assert!(store.offline);
    assert!(matches!(store.fetch(&r), Err(doppio_core::Error::Missing(_))));
    assert_eq!(http.total_hits(), 0, "DOPPIO_OFFLINE=1: no request was made");

    set("DOPPIO_OFFLINE", Some("0"));
    let store = Store::open().unwrap();
    assert!(!store.offline);
    assert_eq!(std::fs::read(store.fetch(&r).unwrap()).unwrap(), b"content\n");
    assert!(dir.path().join("sub/file.txt").exists());

    // without DOPPIO_DATA the store is ~/.doppio (only named here, nothing is written to it)
    set("DOPPIO_DATA", None);
    set("DOPPIO_OFFLINE", None);
    let store = Store::open().unwrap();
    assert_eq!(store.root(), std::env::home_dir().unwrap().join(".doppio"));
    assert!(!store.offline);
}
