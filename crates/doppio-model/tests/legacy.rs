//! Every `legacy_*` switch: the size of the pypride defect it reproduces, on Mars-Express-like
//! (GR035, 2013-12-29) and Venus-Express-like (EM081c, 2011-03-28) analytic geometries.

mod common;
use common::*;
use doppio_core::constants::C;
use doppio_core::{Body, Ephemeris, Vec3};
use doppio_model::*;

const X_BAND: f64 = 8.42e9;

/// Largest |legacy - correct| near-field delay over a day, geocenter -> station, and the epoch
/// values for printing.
fn nf_effect(
    switch: impl Fn(&mut ModelOptions),
    eph: &doppio_model::mock::MockEphemeris,
    sc: Body,
    lat: f64,
) -> (f64, f64, f64) {
    let good = options(eph);
    let mut bad = good.clone();
    switch(&mut bad);
    let st = site(lat, 60.0);
    let tgt = EphemerisBody { eph, body: sc };
    let (mut lo, mut hi, mut rms) = (f64::MAX, f64::MIN, 0.0);
    for i in 0..48 {
        let tt = epoch_tt() + 1800.0 * i as f64;
        let d = |o: &ModelOptions| {
            near_field_delay(&tgt, &Terrestrial::new(&GeocenterSite, eph, o), &Terrestrial::new(&st, eph, o), tt)
                .unwrap()
                .total
        };
        let e = d(&bad) - d(&good);
        (lo, hi, rms) = (lo.min(e), hi.max(e), rms + e * e / 48.0);
    }
    (lo, hi, rms.sqrt())
}

/// legacy_double_shapiro: the gravitational delay difference of the two legs counted twice.
/// The audit notes quote -416 ps (MEX) / -476 ps (VEX) for one station and epoch and a maximum of
/// 476 ps (MEX) / 601 ps (VEX) for a baseline of one Earth radius aligned with the gradient;
/// diurnal. Here: the extreme over a day and over station latitudes, which must be that maximum
/// class, and the identity of the added term with the Shapiro difference already in the delay.
#[test]
fn double_shapiro() {
    for (name, eph, sc, range) in
        [("MEX", mex_system(), Body::MEX, 420.0..500.0), ("VEX", vex_system(), Body::VEX, 540.0..640.0)]
    {
        let mut peak = 0.0f64;
        for lat in [-60.0, -30.0, 0.0, 30.0, 60.0] {
            let (lo, hi, rms) = nf_effect(|o| o.legacy_double_shapiro = true, &eph, sc, lat);
            println!(
                "legacy_double_shapiro, {name} geocenter-station (lat {lat:+}): {:+.1} .. {:+.1} ps over a day (rms {:.1} ps)",
                lo / PS,
                hi / PS,
                rms / PS
            );
            peak = peak.max(lo.abs().max(hi.abs()) / PS);
        }
        assert!(range.contains(&peak), "{name}: {peak} ps");
        // the spurious term is the non-Earth part of the Shapiro difference already in the delay
        let mut bad = options(&eph);
        bad.legacy_double_shapiro = true;
        let st = site(52.0, 60.0);
        let tgt = EphemerisBody { eph: &eph, body: sc };
        let nf = near_field_delay(
            &tgt,
            &Terrestrial::new(&GeocenterSite, &eph, &bad),
            &Terrestrial::new(&st, &eph, &bad),
            epoch_tt() + 5e4,
        )
        .unwrap();
        let non_earth: f64 = nf.shapiro.iter().filter(|x| x.0 != Body::EARTH).map(|x| x.1).sum();
        assert!((nf.legacy_double_shapiro - non_earth).abs() < 1e-17 + 2e-8 * non_earth.abs());
        // equivalent sky shift: c * T_g21 / |b|, a couple of mas
        println!(
            "    at one epoch: T_g21 = {:+.1} ps = {:.2} mas on a 6371-km baseline",
            non_earth / PS,
            non_earth.abs() * C / 6.371e6 / 4.848e-9
        );
    }
}

/// legacy_no_simultaneity: station 2 taken at the GCRS epoch of station 1. Effect
/// -(V_E.b)(K.w2)/c^3, at most 3.3 ps for a geocenter-station baseline.
#[test]
fn no_simultaneity() {
    for (name, eph, sc) in [("MEX", mex_system(), Body::MEX), ("VEX", vex_system(), Body::VEX)] {
        let (lo, hi, _) = nf_effect(|o| o.legacy_no_simultaneity = true, &eph, sc, 52.0);
        println!("legacy_no_simultaneity, {name} geocenter-station: {:+.3} .. {:+.3} ps over a day", lo / PS, hi / PS);
        assert!(lo.abs().max(hi.abs()) < 3.4 * PS && hi - lo > 0.5 * PS);
        // closed form at one epoch
        let (good, st) = (options(&eph), site(52.0, 60.0));
        let mut bad = good.clone();
        bad.legacy_no_simultaneity = true;
        let tt = epoch_tt() + 3.0e4;
        let tgt = EphemerisBody { eph: &eph, body: sc };
        let d = |o: &ModelOptions| {
            near_field_delay(&tgt, &Terrestrial::new(&GeocenterSite, &eph, o), &Terrestrial::new(&st, &eph, o), tt)
                .unwrap()
                .total
        };
        let ev = Terrestrial::new(&st, &eph, &good).at_tt(tt).unwrap();
        let k = (eph.state(sc, ev.tdb - 650.0).unwrap().pos - ev.earth.pos).unit();
        let predicted = -ev.earth.vel.dot(ev.gcrs.pos) * k.dot(ev.gcrs.vel) / (C * C * C);
        assert!(
            (d(&bad) - d(&good) - predicted).abs() < 0.005 * PS,
            "{name}: {} vs {} ps",
            (d(&bad) - d(&good)) / PS,
            predicted / PS
        );
    }
}

/// legacy_earth_shapiro: the three inconsistent treatments of the Earth's own gravitational delay.
#[test]
fn earth_shapiro() {
    let eph = mex_system();
    let good = options(&eph);
    let mut bad = good.clone();
    bad.legacy_earth_shapiro = true;
    let (sa, sb) = (site(52.0, 60.0), site(-31.0, 116.0));
    let tt = epoch_tt() + 2.0e4;
    let term = |o: &ModelOptions, a: &dyn doppio_core::GroundSite, b: &dyn doppio_core::GroundSite, k: Vec3| {
        far_field_delay(k, &Terrestrial::new(a, &eph, o), &Terrestrial::new(b, &eph, o), tt).unwrap()
    };
    // far field, a source 60 deg above the horizon of station a
    let zenith = sa.gcrs_state_unwrap(tt).unit();
    let east = Vec3::new(0.0, 0.0, 1.0).cross(zenith).unit();
    let k = (zenith * (60.0f64).to_radians().sin() + east * (60.0f64).to_radians().cos()).unit();
    let (g, l) = (term(&good, &GeocenterSite, &sa, k), term(&bad, &GeocenterSite, &sa, k));
    let earth = |d: &FarFieldDelay| d.gravitational.iter().find(|x| x.0 == Body::EARTH).unwrap().1;
    // correct: (1+gamma) GM_E/c^3 ln[R_EARTH / (r (1 + sin el))]; legacy: dropped
    let expect = 2.0 * 3.986_004_356e14 / (C * C * C) * (6.378_136_6e6 / (6.371e6 * (1.0 + 0.75f64.sqrt()))).ln();
    println!(
        "legacy_earth_shapiro, far field geocenter-station at 60 deg elevation: correct {:+.2} ps, legacy {:+.2} ps",
        earth(&g) / PS,
        earth(&l) / PS
    );
    assert!((earth(&g) - expect).abs() < 1e-3 * PS && earth(&l) == 0.0);
    assert!((g.total - l.total - expect).abs() < 0.01 * PS);
    // closure: with the correct convention (gc->b) - (gc->a) = (a->b) for the Earth term; pypride's
    // geocentric delays miss the station terms, its station-station delay does not
    let (ga, gb, ab) = (
        earth(&term(&good, &GeocenterSite, &sa, k)),
        earth(&term(&good, &GeocenterSite, &sb, k)),
        earth(&term(&good, &sa, &sb, k)),
    );
    assert!((gb - ga - ab).abs() < 1e-18);
    assert_eq!(earth(&term(&bad, &sa, &sb, k)), ab);
    // near field (light-time model): the geocenter leg gets no Earth term in pypride, the
    // station leg an unregularized one: +2GM_E/c^3 ln(2 rho / R_EARTH) = +327 ps, nearly constant
    let tgt = EphemerisBody { eph: &eph, body: Body::MEX };
    let d = |o: &ModelOptions| {
        near_field_delay(&tgt, &Terrestrial::new(&GeocenterSite, &eph, o), &Terrestrial::new(&sa, &eph, o), tt).unwrap()
    };
    let (g, l) = (d(&good), d(&bad));
    let offset = l.total - g.total;
    let expect = 2.0 * 3.986_004_356e14 / (C * C * C) * (2.0 * g.leg1.geometric * C / 6.378_136_6e6).ln();
    println!("legacy_earth_shapiro, near field geocenter-station: legacy - correct = {:+.2} ps", offset / PS);
    // 0.05 ps: station 2 moves while the extra 328 ps elapse (1e-4 of the term)
    assert!((offset - expect).abs() < 0.05 * PS && (offset / PS - 327.0).abs() < 3.0);
    // Sekido-Fukushima in pypride: no Earth term at all
    let sf = |o: &ModelOptions| {
        sekido_fukushima_delay(&tgt, &Terrestrial::new(&GeocenterSite, &eph, o), &Terrestrial::new(&sa, &eph, o), tt)
            .unwrap()
    };
    let e = g.shapiro.iter().find(|x| x.0 == Body::EARTH).unwrap().1;
    println!(
        "    Sekido-Fukushima: correct - legacy = {:+.2} ps (the Earth term of the station)",
        (sf(&good) - sf(&bad)) / PS
    );
    assert!((sf(&good) - sf(&bad) - e).abs() < 0.01 * PS);
}

trait Unwrap {
    fn gcrs_state_unwrap(&self, tt: doppio_core::Epoch<doppio_core::Tt>) -> Vec3;
}
impl Unwrap for doppio_model::mock::MockSite {
    fn gcrs_state_unwrap(&self, tt: doppio_core::Epoch<doppio_core::Tt>) -> Vec3 {
        doppio_core::GroundSite::gcrs_state(self, tt).unwrap().pos
    }
}

/// Doppler switches at the GR035-like and EM081c-like geometries, three-way X band:
/// New-Norcia-like transmitter (lat -31), Metsahovi-like receiver (lat 60).
#[test]
fn doppler_switches() {
    for (name, eph, sc, bracket_mhz) in
        [("MEX", mex_system(), Body::MEX, 1.5..2.1), ("VEX", vex_system(), Body::VEX, 4.5..6.5)]
    {
        let good = options(&eph);
        // sites on the GRS80 ellipsoid (geocentric radius at the geocentric latitude) so that the
        // point-mass clock error is the pure J2 term
        let on_ellipsoid = |lat: f64, lon: f64| {
            let (a, f) = (6_378_137.0, 1.0 / 298.257_222_101);
            let (s, c) = lat.to_radians().sin_cos();
            let b = a * (1.0 - f);
            doppio_model::mock::MockSite {
                radius: a * b / ((b * c).powi(2) + (a * s).powi(2)).sqrt(),
                ..site(lat, lon)
            }
        };
        let (srx, stx) = (on_ellipsoid(60.0, 24.0), on_ellipsoid(-31.0, 116.0));
        let tt = epoch_tt() + 6.0 * 3600.0;
        let tgt = EphemerisBody { eph: &eph, body: sc };
        let ratio = |o: &ModelOptions, two_way: bool| {
            let (rx, tx) = (Terrestrial::new(&srx, &eph, o), Terrestrial::new(&stx, &eph, o));
            three_way(if two_way { &rx } else { &tx }, &tgt, &rx, tt).unwrap()
        };
        let base = ratio(&good, false);

        // (1) misplaced 2GM/c^2 in the Shapiro rate: closed form 8 GM^2/c^5 r01/((r0+r1)^2 - r01^2) per leg
        let mut o = good.clone();
        o.legacy_shapiro_rate_bracket = true;
        let d = ratio(&o, false).ratio - base.ratio;
        let sun = |t| eph.state(Body::SUN, t).unwrap().pos;
        let leg = |l: &LightTime| {
            let (r0, r1) = ((l.emitter.pos - sun(l.t_emit)).norm(), (l.receiver.pos - sun(l.t_recv)).norm());
            let r01 = (l.receiver.pos - l.emitter.pos).norm();
            8.0 * eph.gm(Body::SUN).unwrap().powi(2) / C.powi(5) * r01 / ((r0 + r1).powi(2) - r01 * r01)
        };
        let closed = leg(&base.up) + leg(&base.down);
        println!(
            "legacy_shapiro_rate_bracket, {name} 3-way: {:+.3e} = {:+.2} mHz at X band (closed form {:+.3e})",
            d,
            d * X_BAND * 1e3,
            closed
        );
        assert!((d - closed).abs() < 0.02 * closed, "{name}");
        assert!(bracket_mhz.contains(&(d * X_BAND * 1e3)), "{name}: {} mHz", d * X_BAND * 1e3);

        // (2) point-mass Earth proper-time clocks: -7.55e-13 P2(sin lat) per station (these two
        // are on the ellipsoid; a real station adds g H/c^2, 1.09e-13 per km above the geoid)
        let mut o = good.clone();
        o.legacy_point_mass_earth_clock = true;
        let d = ratio(&o, false).ratio / base.ratio - 1.0;
        let p2 = |lat: f64| 1.5 * lat.to_radians().sin().powi(2) - 0.5;
        let j2 = 3.986_004_356e14 * 1.082_635_9e-3 * 6_378_136.6f64.powi(2) / C.powi(2);
        let err = |r: f64, lat: f64| -j2 / r.powi(3) * p2(lat);
        let expect = err(stx.radius, -31.0) - err(srx.radius, 60.0);
        println!(
            "legacy_point_mass_earth_clock, {name} 3-way lat -31 -> lat 60: {:+.3e} = {:+.2} mHz at X band (J2 term {:+.3e})",
            d,
            d * X_BAND * 1e3,
            expect
        );
        // J4 and the difference between the GRS80 and IERS figures leave 3e-15
        assert!((d - expect).abs() < 4e-15, "{name}: {d:e} vs {expect:e}");
        assert!((d * X_BAND * 1e3 - 4.6).abs() < 0.3);
        // exactly nothing in two-way
        let d2 = ratio(&o, true).ratio - ratio(&good, true).ratio;
        assert!(d2.abs() < 6e-16, "{name}: two-way {d2:e}");

        // (3) receiver velocity scale: -1e-8 of the receiver's rotational Doppler, <= 0.13 mHz
        let mut o = good.clone();
        o.legacy_receiver_velocity = true;
        let d = ratio(&o, false).ratio - base.ratio;
        let n = (base.down.receiver.pos - base.down.emitter.pos).unit();
        let rotational = -n.dot(base.rx.gcrs.vel) / C;
        println!(
            "legacy_receiver_velocity, {name} 3-way: {:+.3e} = {:+.4} mHz at X band (rotational Doppler {:+.3e})",
            d,
            d * X_BAND * 1e3,
            rotational
        );
        assert!(d.abs() < 1.6e-14 && (d + 0.99e-8 * rotational).abs() < 0.03e-8 * rotational.abs() + 2e-16);
    }
}
