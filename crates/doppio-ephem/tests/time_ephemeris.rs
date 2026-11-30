//! TDB - TT: the Fairhead-Bretagnon series against ERFA, and the DE440 time ephemeris segment
//! (an excerpt of JPL's de440t.bsp) against CSPICE. Oracles: `tools/oracle/ephem_dtdb.py`,
//! `tools/oracle/ephem_excerpts.py`.

mod common;

use common::{epoch, fixture, test_data};
use doppio_core::{Ephemeris, Epoch, Tt};
use doppio_ephem::{Kernels, tdb_minus_tt_fb};

/// Same 787-term series, same two-part argument: only the summation rounding may differ.
/// TDB-TT is at most 1.7e-3 s (f64 spacing 2e-19 s); 1e-15 s is the assignment's bound and
/// 2e-16 s is what is measured.
#[test]
fn fairhead_bretagnon_matches_erfa() {
    let fx = fixture("dtdb.json");
    let mut worst = 0f64;
    for row in fx["rows"].as_array().unwrap() {
        let tt = Epoch::<Tt>::new(row[0].as_i64().unwrap() as i32, row[1].as_f64().unwrap());
        worst = worst.max((tdb_minus_tt_fb(tt) - row[2].as_f64().unwrap()).abs());
    }
    eprintln!("max |sofars dtdb - ERFA dtdb| = {worst:.1e} s over {} epochs", fx["rows"].as_array().unwrap().len());
    assert!(worst < 1e-15, "{worst:e}");
    // without a time-ephemeris kernel the pool uses the series
    let tt = Epoch::<Tt>::from_ymd(2013, 12, 29, 0.0);
    assert_eq!(Kernels::new().tdb_minus_tt(tt), tdb_minus_tt_fb(tt));
}

/// TT-TDB of DE440 (segment 1000000001 wrt 1000000000, type 2) against CSPICE on the same file:
/// values are < 2e-3 s, so 1e-15 s is a few ulp.
#[test]
fn kernel_time_ephemeris_matches_cspice() {
    let fx = fixture("excerpts.json");
    let per_s = fx["ticks_per_second"].as_i64().unwrap();
    let case = &fx["time_ephemeris"];
    let mut k = Kernels::new();
    k.load(test_data(case["kernel"].as_str().unwrap())).unwrap();
    let rows = case["samples"].as_array().unwrap();
    let mut worst = 0f64;
    for row in rows {
        let t = epoch(row[0].as_i64().unwrap(), per_s);
        let got = k.tt_minus_tdb_kernel(t).unwrap().expect("covered");
        worst = worst.max((got - row[1].as_f64().unwrap()).abs());
    }
    eprintln!("max |doppio - CSPICE| TT-TDB = {worst:.1e} s over {} epochs", rows.len());
    assert!(worst < 1e-15 && rows.len() > 60, "{worst:e}");
}

/// The pool's `tdb_minus_tt` uses the kernel (argument iterated to TDB), is consistent with the
/// TT <-> TDB conversions of the trait, and falls back to the series outside the segment.
/// Physics: DE440's numerically integrated TT-TDB and the Fairhead-Bretagnon series (as adjusted
/// in ERFA) differ by less than 2e-7 s over 2010-2014, almost all of it a constant offset (the
/// series' mean is tied to the IAU 2006 TDB0 convention, the kernel's to the DE440 integration);
/// the periodic part agrees to a few ns.
#[test]
fn pool_time_ephemeris() {
    let mut k = Kernels::new();
    k.load(test_data("de440t_ttmtdb_2010_2014.bsp")).unwrap();
    let (mut lo, mut hi, mut n, mut sum) = (f64::INFINITY, f64::NEG_INFINITY, 0.0, 0.0);
    for day in (55_350..56_810).step_by(3) {
        let tt = Epoch::<Tt>::new(day, 12_345.678);
        let d = k.tdb_minus_tt(tt);
        // the kernel is a function of TDB: evaluated at tt + d it must return -d
        let back = k.tt_minus_tdb_kernel(tt.to_tdb(d)).unwrap().unwrap();
        assert!((d + back).abs() < 1e-16, "{}", d + back);
        // trait round trip TT -> TDB -> TT (two-part epochs resolve 1.5e-11 s)
        assert!((k.tt(k.tdb(tt)) - tt).abs() < 3e-11);
        let diff = d - tdb_minus_tt_fb(tt);
        (lo, hi, n, sum) = (lo.min(diff), hi.max(diff), n + 1.0, sum + diff);
    }
    let mean = sum / n;
    eprintln!(
        "DE440 TT-TDB kernel minus Fairhead-Bretagnon (TDB-TT), 2010-06..2014-06: mean {:.2} ns, range {:.2} .. {:.2} ns",
        mean * 1e9,
        (lo - mean) * 1e9,
        (hi - mean) * 1e9
    );
    assert!(lo.abs().max(hi.abs()) < 2e-7, "kernel and series differ by more than 0.2 us: {lo:e} {hi:e}");
    assert!(hi - lo < 1e-8, "periodic part differs by more than 10 ns: {:e}", hi - lo);
    // known values (TT-TDB in ms at TDB 00:00, from de440t.bsp): 2011-03-28 -1.640416, 2013-12-29 +0.156013
    for ((y, m, d), ms) in [((2011, 3, 28), -1.640_416), ((2013, 12, 29), 0.156_013)] {
        let x = k.tt_minus_tdb_kernel(Epoch::from_ymd(y, m, d, 0.0)).unwrap().unwrap();
        assert!((x * 1e3 - ms).abs() < 1e-6, "{x}");
    }
    // outside the segment: silently the series (the trait method cannot fail)
    let outside = Epoch::<Tt>::from_ymd(2020, 1, 1, 0.0);
    assert_eq!(k.tt_minus_tdb_kernel(outside.to_tdb(0.0)).unwrap(), None);
    assert_eq!(k.tdb_minus_tt(outside), tdb_minus_tt_fb(outside));
}
