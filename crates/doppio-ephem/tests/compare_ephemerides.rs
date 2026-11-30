//! Re-deriving the planetary-ephemeris part of the offsets of Duev et al. 2012 / 2016: how far the
//! geocentric direction of Venus / Mars (and of the spacecraft themselves) moves between DE405,
//! DE421 and DE440, and with a mixed a priori. Needs de405.bsp, de421.bsp, de440s.bsp (and the ESA
//! kernels for the spacecraft cases) under `$DOPPIO_DATA/kernels`; skips otherwise.
//! Oracle: `tools/oracle/ephem_real_spk.py` (CSPICE states, offsets formed with atan2/asin).

mod common;

use common::{epoch, external, fixture};
use doppio_core::constants::MAS;
use doppio_core::{Body, Epoch, Tdb};
use doppio_ephem::Kernels;
use doppio_ephem::compare::{direction_offset, geocentric_direction, sky_offset};

fn de(name: &str) -> Option<Kernels> {
    let mut k = Kernels::new();
    k.load(external(&format!("kernels/{name}"))?).unwrap();
    Some(k)
}

/// All 27 combinations (3 epochs x planet from DE405/421/440 x Earth from DE405/421/440) against
/// the oracle. The oracle differences RA and Dec from atan2/asin, the crate projects on the tangent
/// plane: they agree to second order in the offset, 5e-5 mas for the 100 mas offsets of the
/// DE440-mixed cases and 1e-8 mas for the sub-mas ones. Tolerance 2e-4 mas.
#[test]
fn sky_offsets_match_oracle() {
    let (Some(de405), Some(de421), Some(de440)) = (de("de405.bsp"), de("de421.bsp"), de("de440s.bsp")) else { return };
    let pick = |name: &str| match name {
        "de405.bsp" => &de405,
        "de421.bsp" => &de421,
        _ => &de440,
    };
    let fx = fixture("real_spk.json");
    let per_s = fx["ticks_per_second"].as_i64().unwrap();
    let rows = fx["sky_offsets"].as_array().unwrap();
    for row in rows {
        let body = Body(row["body"].as_i64().unwrap() as i32);
        let t = epoch(row["ticks"].as_i64().unwrap(), per_s);
        let a = geocentric_direction(
            body,
            pick(row["body_eph"].as_str().unwrap()),
            pick(row["earth_eph"].as_str().unwrap()),
            t,
        )
        .unwrap();
        let b = geocentric_direction(body, &de440, &de440, t).unwrap();
        let (x, y) = sky_offset(a, b);
        let (ex, ey) = (row["offset_mas"][0].as_f64().unwrap(), row["offset_mas"][1].as_f64().unwrap());
        assert!((x / MAS - ex).abs() < 2e-4 && (y / MAS - ey).abs() < 2e-4, "{row}: got ({}, {})", x / MAS, y / MAS);
    }
    assert_eq!(rows.len(), 27);
}

/// The regression numbers of the field notes (section 2), to the precision they are quoted with.
#[test]
fn paper_epoch_offsets() {
    let (Some(de405), Some(de421), Some(de440)) = (de("de405.bsp"), de("de421.bsp"), de("de440s.bsp")) else { return };
    // GR035 (2016 paper): Mars 2013-12-29T03:00 TDB, DE440 minus DE405 = (-0.660, -0.530) mas
    let t: Epoch<Tdb> = Epoch::from_ymd_hms(2013, 12, 29, 3, 0, 0.0);
    let (x, y) = direction_offset(Body::MARS_BARYCENTER, &de440, &de405, t).unwrap();
    eprintln!("Mars 2013-12-29T03 TDB: DE440 - DE405 = ({:+.4}, {:+.4}) mas", x / MAS, y / MAS);
    assert!((x / MAS + 0.660).abs() < 1e-3 && (y / MAS + 0.530).abs() < 1e-3);
    let (x, y) = direction_offset(Body::MARS_BARYCENTER, &de440, &de421, t).unwrap();
    eprintln!("Mars 2013-12-29T03 TDB: DE440 - DE421 = ({:+.4}, {:+.4}) mas", x / MAS, y / MAS);
    assert!((x / MAS - 0.214).abs() < 1e-3 && (y / MAS - 0.219).abs() < 1e-3);

    // EM081c (2012 paper): Venus 2011-03-28T10:00 TDB, spacecraft/planet chain on DE405 with the Earth
    // of DE421, minus all-DE440 = (-0.15, +0.82) mas: an almost pure north-south a priori error
    let t: Epoch<Tdb> = Epoch::from_ymd_hms(2011, 3, 28, 10, 0, 0.0);
    let mixed = geocentric_direction(Body::VENUS_BARYCENTER, &de405, &de421, t).unwrap();
    let truth = geocentric_direction(Body::VENUS_BARYCENTER, &de440, &de440, t).unwrap();
    let (x, y) = sky_offset(mixed, truth);
    eprintln!(
        "Venus 2011-03-28T10 TDB: planet DE405 / Earth DE421 minus DE440 = ({:+.4}, {:+.4}) mas",
        x / MAS,
        y / MAS
    );
    assert!((x / MAS + 0.15).abs() < 5e-3 && (y / MAS - 0.82).abs() < 5e-3);
    let (x, y) = direction_offset(Body::VENUS_BARYCENTER, &de440, &de405, t).unwrap();
    eprintln!("Venus 2011-03-28T10 TDB: DE440 - DE405 = ({:+.4}, {:+.4}) mas", x / MAS, y / MAS);
    assert!((x / MAS + 0.577).abs() < 1e-3 && (y / MAS + 0.252).abs() < 1e-3);

    // the barycentre itself: Sun wrt SSB, DE405 minus DE440 = (+107.3, +47.4, +2.1) km, |d| = 117.3 km
    let t: Epoch<Tdb> = Epoch::from_ymd_hms(2013, 12, 29, 3, 0, 0.0);
    let d = de405.state(Body::SUN, Body::SSB, t).unwrap().pos - de440.state(Body::SUN, Body::SSB, t).unwrap().pos;
    eprintln!(
        "Sun wrt SSB, DE405 - DE440: ({:.3}, {:.3}, {:.3}) km, |d| = {:.3} km",
        d.x / 1e3,
        d.y / 1e3,
        d.z / 1e3,
        d.norm() / 1e3
    );
    assert!((d.norm() / 1e3 - 117.269).abs() < 0.01);
}

/// The spacecraft themselves (ESOC orbit about the planet + planet from the DE): the a priori
/// direction of MEX and VEX moves like the planet's, as it must for a planetocentric orbit at
/// 1.2-1.4 au (the orbit radius subtends < 20 arcsec, so the DE rotation acts on it at < 1e-4 mas).
/// DE405 carries 499 = 4; in DE440 the Mars centre comes from MAR097.
#[test]
fn spacecraft_a_priori_shift() {
    let (Some(mut de405), Some(mut de440)) = (de("de405.bsp"), de("de440s.bsp")) else { return };
    let (Some(mex), Some(vex), Some(mar097)) = (
        external("kernels/esa/ORMM_T19_131201000000_01033.BSP"),
        external("kernels/esa/ORVV_T19_110301000000_00357.BSP"),
        external("kernels/esa/MAR097_030101_300101_V0001.BSP"),
    ) else {
        return;
    };
    de440.load_targets(&mar097, &[Body::MARS]).unwrap();
    // de405.bsp carries its own `499 wrt 4` segment (identically zero): with DE405 the Mars "centre"
    // is the system barycentre, which is the convention ESOC's orbit determination used
    assert!(
        de405.state(Body::MARS, Body::MARS_BARYCENTER, Epoch::from_ymd(2013, 12, 29, 0.0)).unwrap().pos.norm() == 0.0
    );
    for k in [&mut de405, &mut de440] {
        k.load(&mex).unwrap();
        k.load(&vex).unwrap();
    }
    let t: Epoch<Tdb> = Epoch::from_ymd_hms(2013, 12, 29, 3, 0, 0.0);
    let (x, y) = direction_offset(Body::MEX, &de440, &de405, t).unwrap();
    eprintln!("MEX 2013-12-29T03 TDB: DE440 - DE405 = ({:+.4}, {:+.4}) mas", x / MAS, y / MAS);
    assert!((x / MAS + 0.660).abs() < 2e-3 && (y / MAS + 0.530).abs() < 2e-3);
    let t: Epoch<Tdb> = Epoch::from_ymd_hms(2011, 3, 28, 10, 0, 0.0);
    let (x, y) = direction_offset(Body::VEX, &de440, &de405, t).unwrap();
    eprintln!("VEX 2011-03-28T10 TDB: DE440 - DE405 = ({:+.4}, {:+.4}) mas", x / MAS, y / MAS);
    assert!((x / MAS + 0.577).abs() < 2e-3 && (y / MAS + 0.252).abs() < 2e-3);
}

/// Orbit-solution dependence for GR035: ROB's MEX orbit (type 13) minus ESOC's (type 19), both
/// about Mars in DE440, projected on the sky from the geocentre over 2013-12-28T18 .. 12-29T18 TDB.
/// Field notes (section 7.2): dRA* from +0.13 to -0.56 mas, dDec from -0.05 to +0.35 mas with the
/// 7 h orbital period, 24 h mean (-0.296, +0.185) mas, |dr| 120-660 m.
#[test]
fn rob_minus_esoc_orbit() {
    let (Some(de440), Some(mar097), Some(esoc), Some(rob)) = (
        external("kernels/de440s.bsp"),
        external("kernels/esa/MAR097_030101_300101_V0001.BSP"),
        external("kernels/esa/ORMM_T19_131201000000_01033.BSP"),
        external("kernels/esa/MEX_ROB_130101_131231_001.BSP"),
    ) else {
        return;
    };
    let build = |orbit: &std::path::Path| {
        let mut k = Kernels::new();
        k.load(&de440).unwrap();
        k.load_targets(&mar097, &[Body::MARS]).unwrap();
        k.load(orbit).unwrap();
        k
    };
    let (k_esoc, k_rob) = (build(&esoc), build(&rob));
    let t0: Epoch<Tdb> = Epoch::from_ymd(2013, 12, 28, 64_800.0);
    let (mut sx, mut sy, mut n) = (0.0, 0.0, 0.0);
    let (mut xr, mut yr, mut dr) =
        ((f64::INFINITY, f64::NEG_INFINITY), (f64::INFINITY, f64::NEG_INFINITY), (f64::INFINITY, 0f64));
    for i in 0..=48 {
        let t = t0 + 1800.0 * i as f64;
        let (x, y) = direction_offset(Body::MEX, &k_rob, &k_esoc, t).unwrap();
        let (x, y) = (x / MAS, y / MAS);
        let d = (k_rob.state(Body::MEX, Body::MARS, t).unwrap().pos
            - k_esoc.state(Body::MEX, Body::MARS, t).unwrap().pos)
            .norm();
        (sx, sy, n) = (sx + x, sy + y, n + 1.0);
        (xr, yr, dr) = ((xr.0.min(x), xr.1.max(x)), (yr.0.min(y), yr.1.max(y)), (dr.0.min(d), dr.1.max(d)));
    }
    eprintln!(
        "ROB - ESOC MEX orbit on the sky: dRA* {:+.2} .. {:+.2} mas, dDec {:+.2} .. {:+.2} mas, mean ({:+.3}, {:+.3}) mas; |dr| {:.0} .. {:.0} m",
        xr.0,
        xr.1,
        yr.0,
        yr.1,
        sx / n,
        sy / n,
        dr.0,
        dr.1
    );
    assert!((sx / n + 0.296).abs() < 0.01 && (sy / n - 0.185).abs() < 0.01);
    // extremes depend on the sampling phase: looser than the mean
    assert!(
        (xr.0 + 0.56).abs() < 0.05
            && (xr.1 - 0.13).abs() < 0.05
            && (yr.0 + 0.05).abs() < 0.05
            && (yr.1 - 0.35).abs() < 0.05
    );
    assert!(dr.0 > 50.0 && dr.1 < 700.0);
}
