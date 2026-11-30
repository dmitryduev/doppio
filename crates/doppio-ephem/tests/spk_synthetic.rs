//! SPK reader against CSPICE on synthetic kernels of every supported type (offline).
//! Oracle: `tools/oracle/ephem_synthetic_spk.py` (spiceypy `spkgeo`, geometric, J2000).

mod common;

use common::{diff, epoch, fixture, samples, test_data};
use doppio_core::Body;
use doppio_ephem::{Kernels, Spk};

fn pool(files: &[&str]) -> Kernels {
    let mut k = Kernels::new();
    for f in files {
        k.load(test_data(f)).unwrap();
    }
    k
}

/// Every type, window parity, edge, directory, boundary-flag, precedence and chain case.
///
/// Tolerance: the synthetic orbit has |r| < 3e7 m (f64 spacing 4e-9 m) and |v| < 1e4 m/s, and the
/// epochs are exactly representable, so a correct reader must agree with CSPICE to rounding of the
/// two (different but equivalent) polynomial evaluation schemes: 5e-7 m and 5e-9 m/s is about five
/// times the worst deviation measured (9e-8 m, 5e-10 m/s). The node spacing is so coarse that
/// picking a wrong window, record or interval would show as metres to kilometres.
#[test]
fn all_types_match_cspice() {
    let fx = fixture("synthetic_spk.json");
    let per_s = fx["ticks_per_second"].as_i64().unwrap();
    let k = pool(&["synthetic.bsp", "synthetic19.bsp"]);
    let mut total = 0;
    for case in fx["cases"].as_array().unwrap() {
        let (target, center) =
            (Body(case["target"].as_i64().unwrap() as i32), Body(case["center"].as_i64().unwrap() as i32));
        let (mut dp, mut dv) = (0f64, 0f64);
        let rows = samples(&case["samples"], per_s);
        for &(t, expected) in &rows {
            let got = k.state(target, center, t).unwrap_or_else(|e| panic!("{}: {e}", case["name"]));
            let (p, v) = diff(got, expected);
            (dp, dv) = (dp.max(p), dv.max(v));
        }
        eprintln!(
            "{:55} {:3} states  max |dpos| {dp:.2e} m  |dvel| {dv:.2e} m/s",
            case["name"].as_str().unwrap(),
            rows.len()
        );
        assert!(dp < 5e-7 && dv < 5e-9, "{}: |dpos| {dp:e} m, |dvel| {dv:e} m/s", case["name"]);
        total += rows.len();
    }
    assert!(total > 1000);
}

/// The two highest-degree cases (Lagrange degree 9, Hermite degree 11, with one-sided windows at the
/// segment ends) against exact rational-arithmetic interpolation of the same nodes: the reader is as
/// close to the true interpolating polynomial as CSPICE is (both ~1e-7 m = 30 ulp of |r|).
#[test]
fn high_degree_cases_match_exact_arithmetic() {
    let fx = fixture("synthetic_spk.json");
    let per_s = fx["ticks_per_second"].as_i64().unwrap();
    let k = pool(&["synthetic.bsp"]);
    let mut n = 0;
    for case in fx["cases"].as_array().unwrap().iter().filter(|c| c.get("exact").is_some()) {
        let target = Body(case["target"].as_i64().unwrap() as i32);
        let (mut dp, mut dv) = (0f64, 0f64);
        for (t, expected) in samples(&case["exact"], per_s) {
            let (p, v) = diff(k.state(target, Body::EARTH, t).unwrap(), expected);
            (dp, dv) = (dp.max(p), dv.max(v));
        }
        let cspice = &case["cspice_minus_exact_max"];
        eprintln!(
            "{}: |doppio - exact| {dp:.2e} m {dv:.2e} m/s; |CSPICE - exact| {} m {} m/s",
            case["name"], cspice[0], cspice[1]
        );
        assert!(dp < 2e-7 && dv < 2e-9, "{}: {dp:e} m, {dv:e} m/s", case["name"]);
        n += 1;
    }
    assert_eq!(n, 2);
}

/// Big-endian and pre-N0052 (`NAIF/DAF`, no format word) encodings of the same segments decode to
/// bit-identical states.
#[test]
fn byte_order_and_old_header() {
    let fx = fixture("synthetic_spk.json");
    let per_s = fx["ticks_per_second"].as_i64().unwrap();
    let native = pool(&["synthetic.bsp", "synthetic19.bsp"]);
    for variant in ["synthetic_be.bsp", "synthetic_old.bsp"] {
        let other = pool(&[variant]);
        let targets: Vec<i64> =
            fx["variants"][variant].as_array().unwrap().iter().map(|t| t.as_i64().unwrap()).collect();
        assert_eq!(targets.len(), 9, "one segment of each of the nine CSPICE-writable layouts");
        for case in fx["cases"].as_array().unwrap().iter().filter(|c| targets.contains(&c["target"].as_i64().unwrap()))
        {
            let target = Body(case["target"].as_i64().unwrap() as i32);
            for (t, _) in samples(&case["samples"], per_s) {
                assert_eq!(native.state(target, Body::EARTH, t).unwrap(), other.state(target, Body::EARTH, t).unwrap());
            }
        }
    }
}

#[test]
fn summaries() {
    let spk = Spk::open(test_data("synthetic.bsp")).unwrap();
    let s = &spk.segments()[0];
    assert_eq!((s.target, s.center, s.frame, s.data_type), (Body(-1002), Body::EARTH, 1, 2));
    assert_eq!((s.start, s.stop, s.name.as_str()), (410_000_000.0, 410_021_600.0, "type 2"));
    assert_eq!(s.coverage().0, epoch(410_000_000, 1));
    let types: Vec<i32> = spk.segments().iter().map(|s| s.data_type).collect();
    for t in [2, 3, 5, 8, 9, 12, 13, 18] {
        assert!(types.contains(&t), "type {t}");
    }
    assert_eq!(spk.segments().len(), 24);
    assert!(Spk::open(test_data("synthetic19.bsp")).unwrap().segments().iter().all(|s| s.data_type == 19));
}

/// Things that must fail loudly instead of returning numbers.
#[test]
fn refusals() {
    let k = pool(&["synthetic.bsp"]);
    let t = epoch(410_000_500, 1);
    let msg = |r: doppio_core::Result<doppio_core::State>| r.unwrap_err().to_string();
    // stored in the GALACTIC frame (NAIF id 13)
    assert!(msg(k.state(Body(-1400), Body::EARTH, t)).contains("frame 13"));
    // SPK type 5 (two-body propagation) is not implemented
    assert!(msg(k.state(Body(-1500), Body::EARTH, t)).contains("type 5"));
    // outside coverage: no extrapolation
    let e = k.state(Body(-1002), Body::EARTH, epoch(409_999_999, 1)).unwrap_err();
    assert!(matches!(e, doppio_core::Error::OutOfRange { .. }), "{e}");
    // unknown body, and a centre without any ephemeris (the Earth is not in this pool)
    assert!(matches!(k.state(Body(-7), Body::EARTH, t).unwrap_err(), doppio_core::Error::Missing(_)));
    assert!(matches!(k.state(Body(-1002), Body::SSB, t).unwrap_err(), doppio_core::Error::Missing(_)));
    // not an SPK at all
    assert!(Spk::from_bytes("junk", &[0u8; 4096]).is_err());
    assert!(Spk::open(test_data("no_such_file.bsp")).is_err());
}

/// (first, last) 1-based DAF addresses of every segment of a little-endian SPK image with a single
/// summary record (true for the synthetic kernels), read straight from the bytes.
fn segment_addresses(bytes: &[u8]) -> Vec<(usize, usize)> {
    let i32_at = |o: usize| i32::from_le_bytes(bytes[o..o + 4].try_into().unwrap()) as usize;
    let at = (i32_at(76) - 1) * 1024;
    let nsum = f64::from_le_bytes(bytes[at + 16..at + 24].try_into().unwrap()) as usize;
    (0..nsum).map(|i| (i32_at(at + 24 + 40 * i + 32), i32_at(at + 24 + 40 * i + 36))).collect()
}

/// An odd window size in a type 18 trailer (`subtype, window, N`): CSPICE refuses the segment;
/// evaluating it would silently interpolate through `window - 1` packets.
#[test]
fn odd_packet_window_is_refused() {
    let clean = std::fs::read(test_data("synthetic.bsp")).unwrap();
    let spk = Spk::from_bytes("clean", &clean).unwrap();
    let addresses = segment_addresses(&clean);
    let (seg, &(_, last)) = spk.segments().iter().zip(&addresses).find(|(s, _)| s.data_type == 18).unwrap();
    let t = doppio_ephem::epoch_from_et(0.5 * (seg.start + seg.stop));
    for (window, ok) in [(4.0f64, true), (5.0, false), (3.0, false)] {
        let mut bytes = clean.clone();
        bytes[(last - 2) * 8..(last - 1) * 8].copy_from_slice(&window.to_le_bytes());
        let r = Spk::from_bytes("odd", &bytes).unwrap().state(seg.target, t);
        assert_eq!(r.is_ok(), ok, "window {window}: {r:?}");
    }
}

/// A little-endian file with a pre-N0052 header (`NAIF/DAF`, no format word, no FTP string), like
/// NAIF's old MGS kernels: the byte order is inferred from ND/NI.
#[test]
fn old_header_little_endian() {
    let mut bytes = std::fs::read(test_data("synthetic.bsp")).unwrap();
    let native = Spk::from_bytes("native", &bytes).unwrap();
    bytes[..8].copy_from_slice(b"NAIF/DAF");
    bytes[88..1024].fill(0);
    let old = Spk::from_bytes("old", &bytes).unwrap();
    assert_eq!(old.segments(), native.segments());
    let t = epoch(410_000_777, 1);
    assert_eq!(old.state(Body(-1013), t).unwrap(), native.state(Body(-1013), t).unwrap());
    // neither byte order gives ND = 2, NI = 6: refused
    bytes[8..16].fill(7);
    assert!(Spk::from_bytes("bad", &bytes).is_err());
}

/// Kernels come from the network: damaged files must produce errors, never panics or silent
/// garbage from out-of-bounds trailers. Every segment of the synthetic kernels is evaluated with
/// its trailer words overwritten by hostile values.
#[test]
fn corrupt_segments_do_not_panic() {
    for file in ["synthetic.bsp", "synthetic19.bsp"] {
        let clean = std::fs::read(test_data(file)).unwrap();
        let spk = Spk::from_bytes(file, &clean).unwrap();
        let addresses = segment_addresses(&clean);
        assert_eq!(addresses.len(), spk.segments().len());
        for (seg, &(_, last)) in spk.segments().iter().zip(&addresses) {
            let t = doppio_ephem::epoch_from_et(0.5 * (seg.start + seg.stop));
            for back in 0..4 {
                for bad in [f64::NAN, -1.0, 0.0, 0.5, 3.0, 1e6, 1e12, f64::INFINITY] {
                    let mut bytes = clean.clone();
                    let o = (last - 1 - back) * 8;
                    bytes[o..o + 8].copy_from_slice(&bad.to_le_bytes());
                    // Ok (if the altered trailer happens to be self-consistent) or Err, but no panic
                    let _ = Spk::from_bytes(file, &bytes).unwrap().state(seg.target, t);
                }
            }
        }
        // truncated file: the summaries point outside
        assert!(Spk::from_bytes(file, &clean[..4096]).is_err());
        // damaged summary-record chain: FWARD (i32 at byte 76) and NEXT (first double of the summary record)
        for fward in [-1i32, 1, 7_000_000, i32::MAX] {
            let mut bytes = clean.clone();
            bytes[76..80].copy_from_slice(&fward.to_le_bytes());
            assert!(Spk::from_bytes(file, &bytes).is_err(), "FWARD = {fward}");
        }
        for next in [f64::NAN, -5.0, 2.0, 2.5, 1e300] {
            let mut bytes = clean.clone();
            bytes[1024..1032].copy_from_slice(&next.to_le_bytes());
            assert!(Spk::from_bytes(file, &bytes).is_err(), "NEXT = {next}");
        }
    }
}
