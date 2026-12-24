//! Live checks of the registry against the real servers. All `#[ignore]`: run with
//! `cargo test -p doppio-data --test live -- --ignored --nocapture --test-threads 1`.
//! They use a scratch store, probe (first kilobyte only) everything large, and download in full
//! only small files: about 16 MB in total.

mod common;

use std::collections::BTreeSet;
use std::fs;

use common::{Scratch, fixture};
use doppio_core::{Epoch, Utc};
use doppio_data::catalogs::{Icrf3Band, ItrfFile, ItrfRelease, icrf3, itrf2020, ocean_pole_tide_grid};
use doppio_data::daf::spk_segments;
use doppio_data::eop::{C04Series, c04, finals_all, finals_daily, leap_seconds, update_leap_seconds};
use doppio_data::esa::{MISSIONS, meta_kernel, mission, orbit_spks, select_by_name, spk_index};
use doppio_data::kernels::{DE_NAMES, de, earth_stations, gm_de440, lsk, mars_satellites, pck00011};
use doppio_data::media::{
    IonexCenter, gpt3_grid, ionex, legacy_ionex, legacy_vmf1_site, v3gr_grid, v3gr_site, vmf3_grid, vmf3_orography,
    vmf3_site, vmf3_site_year,
};
use doppio_data::obsdata::{mars_l2, mars_l2_file, vgosdb};
use doppio_data::packs::{PACKS, pack};
use doppio_data::{Resource, Status, Store, parse_meta_kernel};
use sha2::{Digest, Sha256};

fn day(y: i32, m: u32, d: u32) -> Epoch<Utc> {
    Epoch::from_ymd(y, m, d, 0.0)
}

fn utc_now() -> Epoch<Utc> {
    let unix = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap().as_secs();
    Epoch::new(40_587 + (unix / 86_400) as i32, (unix % 86_400) as f64)
}

fn sha256_hex(bytes: &[u8]) -> String {
    Sha256::digest(bytes).iter().map(|b| format!("{b:02x}")).collect()
}

/// Every resource the registry can name (date-dependent ones at representative dates).
fn everything() -> Vec<Resource> {
    let mut all = Vec::new();
    for name in PACKS {
        all.extend(pack(name).unwrap());
    }
    all.extend(DE_NAMES.iter().map(|n| de(n).unwrap()));
    all.extend([lsk(), gm_de440(), pck00011(), mars_satellites(), earth_stations()]);
    all.extend([leap_seconds(), finals_all(), finals_daily()]);
    all.extend([C04Series::C20, C04Series::LegacyC14, C04Series::LegacyC08, C04Series::LegacyC05].map(c04));
    all.extend([Icrf3Band::Sx, Icrf3Band::K, Icrf3Band::XKa].map(icrf3));
    for release in [ItrfRelease::Itrf2020, ItrfRelease::U2023, ItrfRelease::U2024] {
        all.extend([ItrfFile::Ssc, ItrfFile::Psd, ItrfFile::Discontinuities].map(|f| itrf2020(release, f)));
    }
    all.push(ocean_pole_tide_grid());
    // IONEX on both sides of the naming switches, and a recent rapid map
    for (center, rapid, date) in [
        (IonexCenter::Code, false, day(1998, 6, 1)),
        (IonexCenter::Code, false, day(2013, 12, 28)),
        (IonexCenter::Code, true, day(2013, 12, 28)),
        (IonexCenter::Igs, false, day(2013, 12, 28)),
        (IonexCenter::Igs, true, day(2013, 12, 28)),
        (IonexCenter::Code, false, day(2022, 11, 26)),
        (IonexCenter::Code, false, day(2022, 11, 27)),
        (IonexCenter::Igs, true, day(2022, 11, 27)),
        (IonexCenter::Igs, false, day(2023, 1, 31)),
        (IonexCenter::Igs, false, day(2023, 2, 1)),
        (IonexCenter::Igs, false, day(2024, 6, 28)),
        (IonexCenter::Code, false, day(2024, 6, 28)),
        (IonexCenter::Code, false, day(2026, 10, 7)),
        // AIUB rotates the recent rapid maps. Leave time for publication and
        // avoid a fixed date that disappears from the top-level directory.
        (IonexCenter::Code, true, Epoch::new(utc_now().day() - 2, 0.0)),
        (IonexCenter::Igs, true, day(2026, 11, 15)),
    ] {
        all.push(ionex(center, rapid, date).unwrap());
    }
    all.push(legacy_ionex(day(2011, 3, 28)).unwrap());
    let gr035 = day(2013, 12, 29);
    all.extend([vmf3_site(gr035), vmf3_site(day(2026, 11, 19)), v3gr_site(gr035), legacy_vmf1_site(gr035)]);
    all.extend([vmf3_site_year(2013, false), vmf3_site_year(2013, true), vmf3_site_year(2026, false)]);
    all.extend([vmf3_grid(gr035, 6, true).unwrap(), vmf3_grid(gr035, 18, false).unwrap()]);
    all.push(v3gr_grid(gr035, 18).unwrap());
    all.extend([vmf3_orography(true), vmf3_orography(false), gpt3_grid(true), gpt3_grid(false)]);
    for m in &MISSIONS {
        all.extend([meta_kernel(m), spk_index(m)]);
    }
    all.push(vgosdb("20131229-i13363").unwrap());
    all.push(mars_l2_file("ext4", "mexmrs_3624", "closed_loop/ifms/dp1/m32icl1l02_d1x_133630203_00.lbl"));
    all
}

/// Probe every URL of every resource: first kilobyte, magic bytes, size. Prints one line per
/// URL; fails at the end listing the dead ones.
#[test]
#[ignore = "network"]
fn live_probe_every_url() {
    let dir = Scratch::new("live-probe");
    let store = Store::at(dir.path());
    let mut seen = BTreeSet::new();
    let (mut ok, mut dead) = (0, Vec::new());
    for r in everything() {
        for url in &r.urls {
            if !seen.insert(url.clone()) {
                continue;
            }
            match store.probe(&r, url) {
                Ok(size) => {
                    ok += 1;
                    println!("OK   {:>11}  {url}", size.map_or("?".into(), |s| s.to_string()));
                }
                Err(e) => {
                    println!("DEAD {url}\n     {e}");
                    dead.push(url.clone());
                }
            }
        }
    }
    println!("{ok} URLs alive, {} dead", dead.len());
    assert!(dead.is_empty(), "dead URLs: {dead:#?}");
}

/// Full downloads of small real files through every transport and codec.
#[test]
#[ignore = "network"]
fn live_small_downloads() {
    let dir = Scratch::new("live-small");
    let store = Store::at(dir.path());
    let now = utc_now();

    // leap seconds: fetched, parsed, not expired, installed
    let leap = update_leap_seconds(&store, now).unwrap();
    println!("leap-seconds.list: {} rows, updated {}, expires {}", leap.table.len(), leap.updated, leap.expires);
    assert_eq!(leap.table.last(), Some(&(57_754, 37.0)));
    assert_eq!(store.status(&leap_seconds()).unwrap(), Status::Fresh);

    // text over HTTPS
    for r in [finals_daily(), lsk(), gm_de440(), pck00011(), vmf3_site(day(2013, 12, 29))] {
        let text = fs::read_to_string(store.fetch(&r).unwrap()).unwrap();
        println!("{:<40} {:>8} bytes, first line {:?}", r.path, text.len(), text.lines().next().unwrap_or(""));
        assert!(text.len() > 5000, "{}", r.path);
    }
    let ssc = fs::read_to_string(store.fetch(&itrf2020(ItrfRelease::U2024, ItrfFile::Ssc)).unwrap()).unwrap();
    assert!(ssc.contains("ITRF2020-u2024 STATION POSITIONS AT EPOCH 2020.0") && ssc.contains("14201S004 Wettzell"));
    let icrf = fs::read_to_string(store.fetch(&icrf3(Icrf3Band::Sx)).unwrap()).unwrap();
    assert!(icrf.lines().filter(|l| l.starts_with("ICRF J")).count() == 4536, "ICRF3 S/X has 4536 sources");
    let lbl = mars_l2_file("ext4", "mexmrs_3624", "closed_loop/ifms/dp1/m32icl1l02_d1x_133630203_00.lbl");
    assert!(fs::read_to_string(store.fetch(&lbl).unwrap()).unwrap().contains("PDS_VERSION_ID"));

    // IONEX: CODE over HTTPS (redirect to the object store) and IGS over anonymous FTP, both
    // Unix-compressed; must be the files tests/data was made from, inflated as `gzip -dc` does.
    // The SHA-256 here (inflated, compressed) are those of the upstream files as downloaded on
    // 2026-11-21: the copies in tests/data have the contact line of the header masked.
    let gr035 = day(2013, 12, 28);
    for (r, inflated_sha256, compressed_sha256) in [
        (
            ionex(IonexCenter::Code, false, gr035).unwrap(),
            "26c29e4a3cb7b64060e8a0e5831ad317fbceee9d1d45f19d1cf6237257c87372",
            "a0ed43f0619c5fac92c2f1fa1eeda118562ebd96d5942b9d4734da0e0b60d241",
        ),
        (
            legacy_ionex(gr035).unwrap(),
            "faefcef30268e691e45d1fa4558b56f87c6901eb94ae4867df009c65370b230e",
            "ad1b895a570b4938b252b55d0285d4a98dddeceac106ae7b390661e9c33b9282",
        ),
    ] {
        let inflated = fs::read(store.fetch(&r).unwrap()).unwrap();
        assert_eq!(sha256_hex(&inflated), inflated_sha256, "{}", r.path);
        let entry = store.list().unwrap().into_iter().find(|c| c.entry.path == r.path).unwrap().entry;
        assert_eq!(entry.sha256, compressed_sha256);
        println!("{:<40} from {}", r.path, entry.url);
    }
    // the long-name gzip product
    let r = ionex(IonexCenter::Code, false, day(2024, 6, 28)).unwrap();
    let text = fs::read_to_string(store.fetch(&r).unwrap()).unwrap();
    assert!(text.starts_with("     1.0            IONOSPHERE MAPS") && text.contains("END OF FILE"));
    assert_eq!(text.matches("START OF TEC MAP").count(), 25, "hourly maps");

    // The pinned copy of the IERS grid must match the archived original.
    let grid = fs::read(store.fetch(&ocean_pole_tide_grid()).unwrap()).unwrap();
    assert_eq!(sha256_hex(&grid), "3b1d099df46af0c4a7b5d3fd58db609e1b59579fc4329d29f1150b8cf1375e64");
    assert_eq!(std::str::from_utf8(&grid).unwrap().lines().count(), 259_214);

    // a vgosDB tarball stays a tarball
    let tgz = fs::read(store.fetch(&vgosdb("20131229-i13363").unwrap()).unwrap()).unwrap();
    assert_eq!((tgz.len(), &tgz[..2]), (108_011, &[0x1f, 0x8b][..]));

    // every file is in the manifest and hashes back
    let verdicts = store.verify().unwrap();
    assert!(verdicts.len() >= 13 && verdicts.iter().all(|(_, v)| *v == doppio_data::Verdict::Ok));
    println!("{} files, {} bytes on disk", verdicts.len(), store.total_size().unwrap());
}

/// Orbit selection against the live ESA server: the meta-kernels of all missions parse; the
/// MEX meta-kernel yields the GR035 file by name; the VEX directory listing yields the EM081c
/// file, which is downloaded (5.4 MB) and confirmed by its DAF summary.
#[test]
#[ignore = "network"]
fn live_esa_orbit_selection() {
    let dir = Scratch::new("live-esa");
    let store = Store::at(dir.path());
    for m in &MISSIONS {
        let mk = parse_meta_kernel(&fs::read_to_string(store.fetch(&meta_kernel(m)).unwrap()).unwrap()).unwrap();
        let orbit: Vec<&str> =
            mk.names_in("spk").filter(|n| m.orbit_prefixes.iter().any(|p| n.starts_with(p))).collect();
        println!(
            "{:<8} {} ({} kernels, {} orbit SPKs in the meta-kernel)",
            m.name,
            mk.id.as_deref().unwrap_or("?"),
            mk.kernels.len(),
            orbit.len()
        );
        assert_eq!(orbit.is_empty(), m.orbit_from_index, "{}", m.name);
    }
    let mex = mission("MEX").unwrap();
    let mk = parse_meta_kernel(&fs::read_to_string(store.fetch(&meta_kernel(mex)).unwrap()).unwrap()).unwrap();
    let orbit: Vec<&str> = mk.names_in("spk").filter(|n| n.starts_with("ORMM_T19_")).collect();
    assert_eq!(
        select_by_name(&orbit, day(2013, 12, 28).day(), day(2013, 12, 29).day()),
        ["ORMM_T19_131201000000_01033.BSP"]
    );

    let vex = mission("VEX").unwrap();
    let t0 = Epoch::<Utc>::from_ymd_hms(2011, 3, 28, 6, 0, 0.0);
    let paths = orbit_spks(&store, vex, t0, t0.shift(6.0 * 3600.0)).unwrap();
    assert_eq!(paths, [dir.path().join("esa/VENUS-EXPRESS/spk/ORVV_T19_110301000000_00357.BSP")]);
    let segments = spk_segments(&paths[0]).unwrap();
    let want = &fixture("daf.json")["esa/VENUS-EXPRESS/spk/ORVV_T19_110301000000_00357.BSP"]["segments"][0];
    assert_eq!(segments.len(), 1);
    assert_eq!(segments[0].start_et, want["start_et"].as_f64().unwrap());
    assert_eq!(segments[0].stop_et, want["stop_et"].as_f64().unwrap());
    assert_eq!((segments[0].target, segments[0].data_type), (vex.body, 19));
    assert_eq!(fs::metadata(&paths[0]).unwrap().len(), 5_362_688);
    // outside the mission: an error, not an empty list
    assert!(orbit_spks(&store, vex, day(2016, 1, 1), day(2016, 1, 2)).is_err());
}

/// Walk the level-2 tree of a MaRS volume on the PDS Geosciences Node (listings only).
#[test]
#[ignore = "network"]
fn live_mars_volume_listing() {
    let dir = Scratch::new("live-pds");
    let store = Store::at(dir.path());
    let files = mars_l2(&store, "ext4", "mexmrs_3648").unwrap();
    let paths: Vec<&str> = files.iter().map(|r| r.path.as_str()).collect();
    assert_eq!(
        paths,
        [
            "pds/mexmrs_3648/level02/closed_loop/dsn/dps/m63odfsl02_dps_133630348_00.lbl",
            "pds/mexmrs_3648/level02/closed_loop/dsn/dps/m63odfsl02_dps_133630348_00.tab",
            "pds/mexmrs_3648/level02/closed_loop/dsn/dpx/m63odfxl02_dpx_133630348_00.lbl",
            "pds/mexmrs_3648/level02/closed_loop/dsn/dpx/m63odfxl02_dpx_133630348_00.tab",
        ]
    );
    // the pack names one of them: same URL
    let packed = pack("mex-gr035").unwrap();
    assert!(packed.iter().any(|r| r.urls == files[3].urls && r.path == files[3].path));
    assert_eq!(store.probe(&files[3], &files[3].urls[0]).unwrap(), Some(3_486_144));
}
