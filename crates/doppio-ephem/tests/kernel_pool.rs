//! The kernel pool: mixing guards, legacy switches (with their measured sizes), two-part time,
//! and the doppio-core traits. Offline parts use the committed kernels; the parts that need DE440
//! and the ESA kernels look under `$DOPPIO_DATA/kernels` and skip when they are absent.

mod common;

use std::sync::Arc;

use common::{epoch, external, test_data};
use doppio_core::{Body, Ephemeris, Epoch, Error, State, Tdb, Worldline};
use doppio_ephem::{KernelBody, KernelOptions, Kernels, Spacecraft};

const T0: i64 = 410_000_000; // start of the synthetic kernels [TDB s past J2000]

fn pool(options: KernelOptions, files: &[&str]) -> Kernels {
    let mut k = Kernels::new();
    k.options = options;
    for f in files {
        k.load(test_data(f)).unwrap();
    }
    k
}

/// A spacecraft given directly relative to the SSB is refused (barycenters of DE versions differ by
/// ~117 km), and so is a second file defining barycentric planetary segments.
#[test]
fn ssb_mixing_guard() {
    let t = epoch(T0 + 1000, 1);
    let strict = pool(KernelOptions::default(), &["synthetic.bsp"]);
    for center in [Body::SSB, Body::EMB] {
        let e = strict.state(Body(-1600), center, t).unwrap_err();
        assert!(e.to_string().contains("barycenter"), "{e}");
    }
    // a planetary body centered on the SSB is of course fine
    assert!(strict.state(Body::EMB, Body::SSB, t).is_ok());

    let allow = KernelOptions { allow_ssb_mixing: true, ..Default::default() };
    let lax = pool(allow, &["synthetic.bsp"]);
    let s = lax.state(Body(-1600), Body::EMB, t).unwrap();
    // chain through the SSB: (-1600 wrt 0) - (3 wrt 0), both from the file
    let direct = lax.state(Body(-1600), Body::SSB, t).unwrap().pos - lax.state(Body::EMB, Body::SSB, t).unwrap().pos;
    assert!((s.pos - direct).norm() < 1e-3);

    // two files that both define SSB-centered planetary segments
    let mut k = pool(KernelOptions::default(), &["synthetic.bsp"]);
    let e = k.load(test_data("synthetic.bsp")).unwrap_err();
    assert!(e.to_string().contains("refusing to mix planetary ephemerides"), "{e}");
    assert_eq!(k.spks().len(), 1);
    // ... unless only non-barycentric targets are taken from the second one
    k.load_targets(test_data("synthetic.bsp"), &[Body(-1002), Body(-1003)]).unwrap();
    assert_eq!(k.spks()[1].segments().len(), 2);
    assert!(matches!(k.load_targets(test_data("synthetic.bsp"), &[Body(-9999)]).unwrap_err(), Error::Missing(_)));
    let mut lax = pool(allow, &["synthetic.bsp"]);
    lax.load(test_data("synthetic.bsp")).unwrap();
}

/// Two-part epochs reach the interpolation: moving the request by 1 us moves the position by
/// v * 1 us to within the rounding of two position evaluations (a few tens of ulp of |r| = 3e7 m:
/// 2e-7 m), for Chebyshev, Lagrange, Hermite and ESOC segments alike. A single double of TDB seconds
/// past J2000 resolves 6e-8 s, which would leave up to v * 3e-8 s = 2e-4 m, a thousand times more.
#[test]
fn two_part_time_reaches_the_interpolants() {
    let k = pool(KernelOptions::default(), &["synthetic.bsp", "synthetic19.bsp"]);
    for target in [-1002, -1003, -1009, -1013, -1012, -1018, -1019] {
        let mut worst = 0f64;
        for i in 0..50 {
            let t = epoch(T0 + 700 + 97 * i, 1) + 0.123_456_789;
            let (a, b) =
                (k.state(Body(target), Body::EARTH, t).unwrap(), k.state(Body(target), Body::EARTH, t + 1e-6).unwrap());
            worst = worst.max(((b.pos - a.pos) - a.vel * 1e-6).norm());
        }
        assert!(worst < 2e-7, "target {target}: {worst:e} m");
    }
}

/// `legacy_single_f64_jd` (pypride passed one double of Julian date to `pleph`): the epoch is
/// rounded to the 40.2 us grid of a double near JD 2.45e6, so states are evaluated up to 20 us off.
/// On the synthetic orbit (5-9 km/s) that is up to 0.18 m, exactly v * dt.
#[test]
fn legacy_single_f64_jd_offline() {
    let good = pool(KernelOptions::default(), &["synthetic.bsp"]);
    let legacy = pool(KernelOptions { legacy_single_f64_jd: true, ..Default::default() }, &["synthetic.bsp"]);
    let (mut worst, mut worst_dt) = (0f64, 0f64);
    for i in 0..500 {
        let t = epoch(T0 + 100 + 40 * i, 1) + 0.000_013 * i as f64;
        let (a, b) =
            (good.state(Body(-1002), Body::EARTH, t).unwrap(), legacy.state(Body(-1002), Body::EARTH, t).unwrap());
        let d = (b.pos - a.pos).norm();
        worst = worst.max(d);
        worst_dt = worst_dt.max(d / a.vel.norm());
    }
    eprintln!(
        "legacy_single_f64_jd on the synthetic orbit: max {worst:.3} m, max epoch error {:.1} us",
        worst_dt * 1e6
    );
    assert!((1.5e-5..2.1e-5).contains(&worst_dt), "epoch error up to half of 40.2 us, got {worst_dt:e} s");
    assert!((0.05..0.2).contains(&worst));
}

/// The same switch on the Earth's barycentric position (DE440): 0.6 m max, 0.35 m rms, as measured
/// on the legacy binaries (legacy notes, section 8.2: max 0.61 m, rms 0.35 m). 1-2 ns of white
/// noise per epoch on one-way light times; common-mode in VLBI delays.
#[test]
fn legacy_single_f64_jd_on_de440() {
    let Some(de440) = external("kernels/de440s.bsp") else { return };
    let mut good = Kernels::new();
    good.load(&de440).unwrap();
    let mut legacy = Kernels::new();
    legacy.options.legacy_single_f64_jd = true;
    legacy.load(&de440).unwrap();
    let t0: Epoch<Tdb> = Epoch::from_ymd(2013, 12, 29, 0.0);
    let (mut max, mut sum2, n) = (0f64, 0f64, 2000);
    for i in 0..n {
        let t = t0 + 43.2 * i as f64 + 0.000_007_3 * i as f64;
        let d = (legacy.state(Body::EARTH, Body::SSB, t).unwrap().pos
            - good.state(Body::EARTH, Body::SSB, t).unwrap().pos)
            .norm();
        (max, sum2) = (max.max(d), sum2 + d * d);
    }
    let rms = (sum2 / n as f64).sqrt();
    eprintln!("legacy_single_f64_jd, Earth wrt SSB (DE440), 2013-12-29: max {max:.3} m, rms {rms:.3} m");
    assert!((0.5..0.65).contains(&max) && (0.3..0.4).contains(&rms), "max {max} rms {rms}");
}

/// `legacy_planet_center_is_barycenter`, offline: an orbit about Mars (499) cannot be tied to the
/// Mars barycenter (4) without a 499 segment, unless the legacy shortcut is switched on, which
/// then adds exactly nothing.
#[test]
fn legacy_planet_center_offline() {
    let t: Epoch<Tdb> = Epoch::from_ymd(2013, 12, 29, 0.0);
    let good = pool(KernelOptions::default(), &["mex_t19_excerpt.bsp"]);
    let e = good.state(Body::MEX, Body::MARS_BARYCENTER, t).unwrap_err();
    assert!(matches!(e, Error::Missing(_)) && e.to_string().contains("Mars"), "{e}");
    let legacy = pool(
        KernelOptions { legacy_planet_center_is_barycenter: true, ..Default::default() },
        &["mex_t19_excerpt.bsp"],
    );
    assert_eq!(
        legacy.state(Body::MEX, Body::MARS_BARYCENTER, t).unwrap(),
        good.state(Body::MEX, Body::MARS, t).unwrap()
    );
    // only planet centers get the shortcut
    assert!(legacy.state(Body::MEX, Body::PHOBOS, t).is_err());
}

/// The size of that shortcut for Mars Express during GR035 (2013-12-28T18 .. 12-29T18 TDB): Mars'
/// center (MAR097, type 3) is 0.10-0.21 m from the system barycenter (Phobos 0.155 m with a 7.65 h
/// period, Deimos 0.053 m with 30.3 h) and moves at up to 39 um/s, i.e. up to +-2.2 mHz of two-way
/// X-band Doppler (2 v f / c), the size of the 2 mHz Doppler noise of the experiment; in direction
/// it is 0.2 uas (irrelevant).
#[test]
fn legacy_planet_center_on_mex() {
    let (Some(de440), Some(mar097), Some(mex)) = (
        external("kernels/de440s.bsp"),
        external("kernels/esa/MAR097_030101_300101_V0001.BSP"),
        external("kernels/esa/ORMM_T19_131201000000_01033.BSP"),
    ) else {
        return;
    };
    let mut good = Kernels::new();
    good.load(&de440).unwrap();
    good.load_targets(&mar097, &[Body::MARS, Body::PHOBOS, Body(402)]).unwrap();
    good.load(&mex).unwrap();
    let mut legacy = Kernels::new();
    legacy.options.legacy_planet_center_is_barycenter = true;
    legacy.load(&de440).unwrap();
    legacy.load(&mex).unwrap();
    // without the switch (and without a Mars-center kernel) the chain MEX -> 499 -> ? is an error
    let mut strict = Kernels::new();
    strict.load(&de440).unwrap();
    strict.load(&mex).unwrap();
    let t0: Epoch<Tdb> = Epoch::from_ymd(2013, 12, 28, 64_800.0);
    assert!(matches!(strict.state(Body::MEX, Body::EARTH, t0).unwrap_err(), Error::Missing(_)));

    let (mut rmin, mut rmax, mut vmax, mut chain) = (f64::INFINITY, 0f64, 0f64, 0f64);
    for i in 0..=288 {
        let t = t0 + 300.0 * i as f64;
        // the offset itself, and its effect on the full chain to the geocenter
        let offset = good.state(Body::MARS, Body::MARS_BARYCENTER, t).unwrap();
        (rmin, rmax, vmax) = (rmin.min(offset.pos.norm()), rmax.max(offset.pos.norm()), vmax.max(offset.vel.norm()));
        let (a, b) = (good.state(Body::MEX, Body::EARTH, t).unwrap(), legacy.state(Body::MEX, Body::EARTH, t).unwrap());
        chain = chain.max(((a.pos - b.pos) - offset.pos).norm());
    }
    let doppler = 2.0 * vmax * 8.4e9 / doppio_core::constants::C;
    eprintln!(
        "legacy_planet_center_is_barycenter, MEX during GR035: |dr| {rmin:.3} .. {rmax:.3} m, |dv| <= {:.1} um/s (two-way X-band: {:.2} mHz)",
        vmax * 1e6,
        doppler * 1e3
    );
    assert!((0.09..0.11).contains(&rmin) && (0.20..0.22).contains(&rmax), "{rmin} {rmax}");
    assert!((3.7e-5..4.1e-5).contains(&vmax), "{vmax}");
    // the switch changes the geocentric spacecraft position by exactly that offset (to the rounding of 2e11 m vectors)
    assert!(chain < 2e-4, "{chain}");
}

/// Real kernels that would silently mix planetary ephemerides under SPICE's "last loaded wins":
/// DE440 + DE421, and DE440 + MAR097. MAR097 carries its own Sun, Earth, EMB and Mars-barycenter
/// segments from DE424 (stated in its comment area), which equal DE421's to < 1 m and sit 117 km
/// from DE440's. ESA's `MEX_OPS.TM` loads `DE405.BSP` and then `MAR097_030101_300101_V0001.BSP`,
/// so a SPICE user of that meta-kernel gets the Earth and Mars of DE424, not of DE405.
#[test]
fn real_ephemerides_do_not_mix() {
    let (Some(de440), Some(de421), Some(mar097)) = (
        external("kernels/de440s.bsp"),
        external("kernels/de421.bsp"),
        external("kernels/esa/MAR097_030101_300101_V0001.BSP"),
    ) else {
        return;
    };
    let mut k = Kernels::new();
    k.load(&de440).unwrap();
    assert!(k.load(&de421).is_err());
    assert!(k.load(&mar097).is_err());
    k.load_targets(&mar097, &[Body::MARS, Body::PHOBOS]).unwrap();
    // what the guard prevents
    let mut embedded = Kernels::new();
    embedded.load(&mar097).unwrap();
    let mut k421 = Kernels::new();
    k421.load(&de421).unwrap();
    let t: Epoch<Tdb> = Epoch::from_ymd_hms(2013, 12, 29, 3, 0, 0.0);
    let earth = |p: &Kernels| p.state(Body::EARTH, Body::SSB, t).unwrap().pos;
    let (vs440, vs421) = ((earth(&embedded) - earth(&k)).norm(), (earth(&embedded) - earth(&k421)).norm());
    eprintln!("Earth wrt SSB, MAR097's embedded DE424: {:.1} km from DE440, {:.2} m from DE421", vs440 / 1e3, vs421);
    assert!((1.10e5..1.25e5).contains(&vs440) && vs421 < 1.0, "{vs440} {vs421}");
}

/// doppio-core traits: `Ephemeris` (state wrt SSB, GM set, overriding GMs), `Worldline` wrappers.
#[test]
#[allow(clippy::excessive_precision)] // digits exactly as printed in gm_de440.tpc
fn core_traits() {
    let mut k = pool(KernelOptions { allow_ssb_mixing: true, ..Default::default() }, &["synthetic.bsp"]);
    let t = epoch(T0 + 2000, 1);
    // DE440 GMs [m^3/s^2]; SSB has none
    assert_eq!(k.gm(Body::EARTH).unwrap(), 3.986_004_355_070_226_6e5 * 1e9);
    assert_eq!(k.gm(Body::MARS_BARYCENTER).unwrap(), 4.282_837_581_575_610_2e4 * 1e9);
    assert!(matches!(k.gm(Body::SSB).unwrap_err(), Error::Missing(_)));
    assert!(matches!(k.gm(Body::MEX).unwrap_err(), Error::Missing(_)));
    // a GM set consistent with another DE replaces the defaults (DE442's Earth; km^3/s^2 with a D exponent)
    k.load_gm("\\begindata\n BODY399_GM = ( 3.98600435544D+05 )\n\\begintext\n").unwrap();
    assert_eq!(k.gm(Body::EARTH).unwrap(), 3.986_004_355_44e5 * 1e9);
    assert_eq!(k.gm(Body::MOON).unwrap(), 4.902_800_118_457_549_6e3 * 1e9);
    assert!(k.load_gm("no data here").is_err());

    let k = Arc::new(k);
    let eph: Arc<dyn Ephemeris> = k.clone();
    assert_eq!(eph.state(Body::SSB, t).unwrap(), State::default());
    assert_eq!(eph.state(Body(-1600), t).unwrap(), k.state(Body(-1600), Body::SSB, t).unwrap());
    let sc: Spacecraft = KernelBody::new(k.clone(), Body(-1600));
    let line: &dyn Worldline = &sc;
    assert_eq!(line.state(t).unwrap(), eph.state(Body(-1600), t).unwrap());
    // a body relative to itself
    assert_eq!(k.state(Body(-1002), Body(-1002), t).unwrap(), State::default());
}
