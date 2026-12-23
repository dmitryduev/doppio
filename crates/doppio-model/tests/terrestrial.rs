//! Station event transformation, velocities, clock rates and the light-time solver.

mod common;
use common::*;
use doppio_core::constants::{C, GRS80_A, GRS80_INV_F, L_G};
use doppio_core::{Body, Ephemeris, Epoch, Error, Tdb, Worldline};
use doppio_model::clock::{clock_rate, proper_rate_height_m1, proper_rate_j2_m1};
use doppio_model::mock::MockSite;
use doppio_model::*;

/// 5-point central difference with step `h`.
fn diff5(f: impl Fn(f64) -> f64, h: f64) -> f64 {
    (8.0 * (f(h) - f(-h)) - (f(2.0 * h) - f(-2.0 * h))) / (12.0 * h)
}

/// TT -> BCRS -> TT round trip; the BCRS velocity and the clock rate are the exact time
/// derivatives of the position and of TDB - TT along the worldline.
#[test]
fn event_mapping_and_its_derivatives() {
    let eph = mex_system();
    let opts = options(&eph);
    for (lat, lon) in [(57.0, 20.0), (-31.0, 116.0), (0.0, 250.0)] {
        let st = site(lat, lon);
        let sta = Terrestrial::new(&st, &eph, &opts);
        for hour in [0.5, 9.0, 17.3] {
            let tt = epoch_tt() + hour * 3600.0;
            let ev = sta.at_tt(tt).unwrap();
            // sizes: TDB-TT ~ 1.3e-4 s (mock offset), simultaneity term up to 2.1e-6 s
            assert!(
                ev.simult.abs() < 2.2e-6
                    && (ev.tdb_minus_tt - ev.simult - eph.tdb_minus_tt(tt + ev.simult)).abs() < 1e-19
            );
            // round trip: the TT is recovered to the resolution of an Epoch, the small parts to
            // the corresponding rates times that (1e-10 * 1.5e-11 s; 465 m/s * 1.5e-11 s)
            let back = sta.at_tdb(ev.tdb).unwrap();
            assert!((back.tt - tt).abs() < 3e-11);
            assert!((back.tdb_minus_tt - ev.tdb_minus_tt).abs() < 1e-19);
            assert!((back.offset - ev.offset).norm() < 2e-8);
            // BCRS velocity = d(position)/dTDB: Earth part from the ephemeris, small part by
            // finite differences (h = 5 s: truncation 3e-13 m/s, rounding 1e-9 m / h).
            // The relativistic terms being tested are 1e-5 m/s (scale) and 7e-8 m/s (V.v/c^2).
            let h = 5.0;
            let off = |dt: f64| sta.at_tdb(ev.tdb + dt).unwrap().offset;
            let fd = (off(h) - off(-h)) * (8.0 / (12.0 * h)) - (off(2.0 * h) - off(-2.0 * h)) / (12.0 * h);
            assert!((fd - ev.vel_offset).norm() < 2e-9, "{:e}", (fd - ev.vel_offset).norm());
            // clock rate: dTT/dTDB - 1 = -d(TDB - TT)/dTDB along the worldline
            let fd = diff5(|dt| sta.at_tdb(ev.tdb + dt).unwrap().tdb_minus_tt, h);
            assert!((ev.tt_rate_m1 + fd).abs() < 1e-18, "{:e} vs {:e}", ev.tt_rate_m1, -fd);
            // ... and its anatomy at 1PN
            let g = &ev.earth;
            let pn = -(g.pot + 0.5 * g.vel.norm2()) / (C * C) + doppio_core::constants::L_C
                - (g.acc.dot(ev.gcrs.pos) + g.vel.dot(ev.gcrs.vel)) / (C * C);
            assert!((ev.tt_rate_m1 - pn).abs() < 1e-17 && ev.tt_rate_m1.abs() < 1e-9);
            // Worldline impl
            let s = sta.state(ev.tdb).unwrap();
            assert!((s.pos - ev.state().pos).norm() < 1e-4 && (s.vel - ev.state().vel).norm() < 1e-9);
        }
    }
    // the Earth's acceleration is the derivative of the ephemeris velocity (2e-3 % of 6e-3 m/s^2
    // away from the Newtonian pull of the mock's bodies, which do not obey Newton's laws)
    let t = epoch_tdb() + 4.0e4;
    let g = geocenter(&eph, &opts, t).unwrap();
    let v = |dt: f64| eph.state(Body::EARTH, t + dt).unwrap().vel;
    assert!((g.acc - (v(1.0) - v(-1.0)) / 2.0).norm() < 1e-10 && (g.acc.norm() - 6.1e-3).abs() < 2e-4);
    let pot = |dt: f64| geocenter(&eph, &opts, t + dt).unwrap().pot;
    assert!((g.pot_rate - diff5(pot, 50.0)).abs() < 1e-7 * g.pot_rate.abs() + 1e-8);
    // the geocenter: no offset, TDB - TT is the ephemeris value
    let gc = Terrestrial::new(&GeocenterSite, &eph, &opts).at_tt(epoch_tt() + 777.0).unwrap();
    assert!(gc.is_geocenter() && gc.offset.norm() == 0.0 && gc.tdb_minus_tt == eph.tdb_minus_tt(epoch_tt() + 777.0));
    assert!((gc.tt_rate_m1 - gc.earth.tt_rate_m1()).abs() < 1e-24);
}

/// The mock time ephemeris is the integral of the 1PN rate of the mock's own bodies.
#[test]
fn mock_time_ephemeris_is_consistent() {
    let eph = mex_system();
    let opts = options(&eph);
    for hour in [1.0, 20.0, 47.0] {
        let tt = epoch_tt() + hour * 3600.0;
        let fd = diff5(|dt| eph.tdb_minus_tt(tt + dt), 100.0);
        let g = geocenter(&eph, &opts, eph.tdb(tt)).unwrap();
        // d(TDB-TT)/dTT = -m/(1+m), m = dTT/dTDB - 1
        assert!((fd + g.tt_rate_m1() / (1.0 + g.tt_rate_m1())).abs() < 1e-20, "{fd:e} {:e}", g.tt_rate_m1());
        assert!((eph.tt(eph.tdb(tt)) - tt).abs() < 3e-11);
    }
}

fn on_ellipsoid(lat_deg: f64, height: f64) -> MockSite {
    let (a, b) = (GRS80_A, GRS80_A * (1.0 - 1.0 / GRS80_INV_F));
    let (s, c) = lat_deg.to_radians().sin_cos();
    MockSite { radius: a * b / ((b * c).powi(2) + (a * s).powi(2)).sqrt() + height, ..site(lat_deg, 30.0) }
}

/// Proper-time clocks. Physical oracle: the geoid is an equipotential (W0 = c^2 L_G), so an ideal
/// clock on the reference ellipsoid runs at the TT rate. The J2 geopotential reproduces that to
/// 2.5e-15 (what J4 and the 1 m difference between the GRS80 and IERS figures leave); the legacy
/// point-mass potential misses it by -7.55e-13 P2(sin lat).
#[test]
fn proper_time_clocks() {
    let eph = mex_system();
    let opts = options(&eph);
    let gm = eph.gm(Body::EARTH).unwrap();
    for lat in [0.0f64, 20.0, 35.0, 50.0, 65.0, 89.0] {
        let st = on_ellipsoid(lat, 0.0);
        let s = doppio_core::GroundSite::gcrs_state(&st, epoch_tt()).unwrap();
        let j2 = proper_rate_j2_m1(&s, gm);
        assert!(j2.abs() < 2.5e-15, "lat {lat}: {j2:e}");
        let point_mass = L_G - (gm / st.radius + 0.5 * s.vel.norm2()) / (C * C);
        let p2 = 1.5 * lat.to_radians().sin().powi(2) - 0.5;
        assert!((point_mass + 7.55e-13 * p2).abs() < 6e-15, "lat {lat}: {point_mass:e}");
        // 1000 m up: g H/c^2 = 1.09e-13, both models (the J2 one sees the true potential drop)
        let up = doppio_core::GroundSite::gcrs_state(&on_ellipsoid(lat, 1000.0), epoch_tt()).unwrap();
        let (by_potential, by_height) = (proper_rate_j2_m1(&up, gm) - j2, proper_rate_height_m1(&s, 1000.0));
        assert!((by_potential - by_height).abs() < 4e-16, "lat {lat}: {by_potential:e} {by_height:e}");
        assert!((by_height - 1.09e-13).abs() < 1e-15);
    }
    // clock_rate composes the model with dTT/dTDB and the measured rate offset
    let st = on_ellipsoid(40.0, 0.0);
    let sta = Terrestrial::new(&st, &eph, &opts);
    let ev = sta.at_tt(epoch_tt() + 5000.0).unwrap();
    let tt = clock_rate(&ev, &Clock::default(), &eph, &opts).unwrap();
    assert_eq!(tt, 1.0 + ev.tt_rate_m1);
    let y = clock_rate(&ev, &Clock { model: ClockModel::Tt, rate_offset: 2.3e-13 }, &eph, &opts).unwrap();
    assert!((y / tt - 1.0 - 2.3e-13).abs() < 2.3e-16);
    let high =
        clock_rate(&ev, &Clock { model: ClockModel::ProperHeight(1572.0), rate_offset: 0.0 }, &eph, &opts).unwrap();
    assert!((high / tt - 1.0 - 1.714e-13).abs() < 1e-15, "{:e}", high / tt - 1.0); // Malargue: 1.7e-13
}

/// Light-time solver: both directions agree, the breakdown adds up, missing data is an error.
#[test]
fn light_time_solver() {
    let eph = mex_system();
    let opts = options(&eph);
    let st = site(-31.0, 116.0);
    let sta = Terrestrial::new(&st, &eph, &opts);
    let sc = EphemerisBody { eph: &eph, body: Body::MEX };
    let ev = sta.at_tt(epoch_tt() + 3.0e4).unwrap();
    let down = solve_emission(&sc, ev.state(), ev.tdb, &eph, &opts).unwrap();
    assert!((down.total - down.geometric - down.relativistic()).abs() < 2e-13); // ulp(690 s)
    assert!(((ev.tdb - down.t_emit) - down.total).abs() < 3e-11); // Epoch resolution
    // the same leg solved forward from the emission event
    let fwd = solve_reception(down.emitter, down.t_emit, &sta, &eph, &opts).unwrap();
    assert!((fwd.total - down.total).abs() < 4e-13, "{:e}", fwd.total - down.total);
    assert!((fwd.t_recv - ev.tdb).abs() < 3e-11 && (fwd.receiver.pos - ev.state().pos).norm() < 1e-3);
    // up-leg, then back down along the same path: reciprocity of the light-time equation
    let up = solve_emission(&sta, down.emitter, down.t_emit, &eph, &opts).unwrap();
    let back = solve_reception(up.emitter, up.t_emit, &sc, &eph, &opts).unwrap();
    assert!((back.total - up.total).abs() < 4e-13 && (back.t_recv - down.t_emit).abs() < 3e-11);
    // sizes at this geometry (1.39 AU, 87 deg from the Sun): 690 s, solar term ~12 us, Earth 0.3 ns
    let term = |b: Body| down.shapiro.iter().find(|x| x.0 == b).unwrap().1;
    println!(
        "down-leg: {:.6} s, Sun {:.3} us, Earth {:.1} ps, Mars {:.1} ps, Jupiter {:.1} ps",
        down.total,
        term(Body::SUN) * 1e6,
        term(Body::EARTH) / PS,
        term(Body::MARS_BARYCENTER) / PS,
        term(Body::JUPITER_BARYCENTER) / PS
    );
    assert!((down.total - 691.0).abs() < 3.0 && (term(Body::SUN) - 1.2e-5).abs() < 2e-6);
    assert!((term(Body::EARTH) - 310e-12).abs() < 20e-12 && term(Body::MARS_BARYCENTER) > 0.0);
    // convergence statement: one more Newton step moves the solution by less than the tolerance
    let again =
        solve_emission(&sc, ev.state(), ev.tdb, &eph, &ModelOptions { light_time_tol: 1e-15, ..opts.clone() }).unwrap();
    assert!((again.total - down.total).abs() < 3e-13);
    // a body the ephemeris does not have is an error, never a silent zero
    let full = ModelOptions::default(); // includes Mercury, Saturn, ... which the mock lacks
    match solve_emission(&sc, ev.state(), ev.tdb, &eph, &full) {
        Err(Error::Missing(_)) => {}
        other => panic!("expected a missing-body error, got {other:?}"),
    }
    assert!(Terrestrial::new(&st, &eph, &full).at_tt(epoch_tt()).is_err());
    let _: Epoch<Tdb> = down.t_emit;
}
