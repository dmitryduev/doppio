//! Doppler: instantaneous ratios against the 40-digit oracle and against finite differences of
//! the crate's own light-time solution; count-interval averages; ramps; redshift; symmetries.

mod common;
use common::*;
use doppio_core::constants::{AU, C};
use doppio_core::{Body, Epoch, Ramp, RampSegment, State, Tt, Utc, Vec3};
use doppio_model::clock::proper_time_rate;
use doppio_model::doppler::{leg_rate, one_way, one_way_averaged, ramp_cycles};
use doppio_model::mock::{MockBody, MockEphemeris, MockFixed};
use doppio_model::*;

const X_BAND: f64 = 8.42e9;
const M2: f64 = 880.0 / 749.0;

/// Instantaneous 1/2/3-way ratios vs the derivative of the transmit-clock reading computed at 40
/// digits. Tolerance 6e-16 (5 uHz at X band): the ratio is a product of four factors of order 1,
/// each rounded to 1-2e-16.
#[test]
fn instantaneous_ratio_matches_mpmath() {
    let doc = fixture("nearfield.json");
    let mut worst = [0.0f64; 3];
    for case in doc["doppler"].as_array().unwrap() {
        let name = case["name"].as_str().unwrap();
        let eph = fixture_system(&doc, case["system"].as_str().unwrap());
        let opts = options(&eph);
        let (stx, srx) = (fixture_site(&doc, &case["tx"]), fixture_site(&doc, &case["rx"]));
        let (tx, rx) = (Terrestrial::new(stx.as_ref(), &eph, &opts), Terrestrial::new(srx.as_ref(), &eph, &opts));
        let sc = EphemerisBody { eph: &eph, body: Body(case["sc"].as_i64().unwrap() as i32) };
        let tt = Epoch::<Tt>::new(56655, f(&case["tt_rx"]));
        let exp = &case["expect"];
        let three = three_way(&tx, &sc, &rx, tt).unwrap();
        let two = three_way(&rx, &sc, &rx, tt).unwrap();
        let one = one_way(&sc, &rx, tt).unwrap();
        let errs = [
            three.ratio - 1.0 - f(&exp["ratio3_m1"]),
            two.ratio - 1.0 - f(&exp["ratio2_m1"]),
            one.ratio - 1.0 - f(&exp["ratio1_m1"]),
        ];
        for (w, e) in worst.iter_mut().zip(errs) {
            *w = w.max(e.abs());
            assert!(e.abs() < 6e-16, "{name}: ratio error {e:e}");
        }
        // round-trip time in station time: two light times of ~700 s, each good to 2e-13 s
        assert!((three.round_trip() - f(&exp["round_trip"])).abs() < 6e-13, "{name}: round trip");
        // transmit epoch on the transmitter's clock (Epoch resolution 1.5e-11 s)
        let tt_tx = three.tx.tt - Epoch::<Tt>::new(56655, 0.0);
        assert!((tt_tx - f(&exp["tt_tx"])).abs() < 3e-11, "{name}: transmit epoch");
    }
    println!("ratio - mpmath, worst: 3-way {:.1e}, 2-way {:.1e}, 1-way {:.1e}", worst[0], worst[1], worst[2]);
}

fn stations(eph: &MockEphemeris) -> (ModelOptions, [doppio_model::mock::MockSite; 2]) {
    // receiver at Metsahovi-like latitude, transmitter at New-Norcia-like latitude
    (options(eph), [site(60.0, 24.0), site(-31.0, 116.0)])
}

/// Instantaneous ratio vs a 6th-order central difference of the crate's own round-trip time in
/// station time, `dT_tx/dT_rx = 1 - d(RT)/dT_rx`. A light time of 700 s is granular at 1e-13 s,
/// so the difference quotient carries ~3e-13/h of noise; its truncation error grows as h^6.
/// The comparison is therefore limited by the finite difference: it converges as 1/h down to
/// ~1e-15 near h = 200-400 s. Required: <= 2e-14 (0.17 mHz at X band).
#[test]
fn instantaneous_ratio_matches_finite_difference() {
    for (name, eph, sc) in [("MEX", mex_system(), Body::MEX), ("VEX", vex_system(), Body::VEX)] {
        let (opts, sites) = stations(&eph);
        let (rx, tx) = (Terrestrial::new(&sites[0], &eph, &opts), Terrestrial::new(&sites[1], &eph, &opts));
        let sc = EphemerisBody { eph: &eph, body: sc };
        let tt = epoch_tt() + 7.3 * 3600.0;
        let ratio = three_way(&tx, &sc, &rx, tt).unwrap().ratio;
        let rt = |dt: f64| three_way(&tx, &sc, &rx, tt + dt).unwrap().round_trip();
        let mut errs = Vec::new();
        for h in [6.25, 12.5, 25.0, 50.0, 100.0, 200.0, 400.0] {
            let d = (45.0 * (rt(h) - rt(-h)) - 9.0 * (rt(2.0 * h) - rt(-2.0 * h)) + (rt(3.0 * h) - rt(-3.0 * h)))
                / (60.0 * h);
            errs.push((h, ratio - (1.0 - d)));
        }
        println!("{name}: 3-way ratio - 1 = {:+.6e}; analytic minus finite difference:", ratio - 1.0);
        for (h, e) in &errs {
            println!("    h = {h:6.2} s: {e:+.2e}  ({:+.3} mHz at X band)", e * X_BAND * 1e3);
        }
        // noise-limited at small h, converged at large h
        assert!(errs[0].1.abs() < 4e-13 && errs[1].1.abs() < 2e-13);
        let best = errs.iter().map(|e| e.1.abs()).fold(f64::MAX, f64::min);
        assert!(best < 5e-15, "{name}: best agreement {best:e}");
        assert!(errs[4].1.abs() < 2e-14 && errs[5].1.abs() < 2e-14, "{name}: {errs:?}");
    }
}

/// Count-interval average vs instantaneous frequency, unramped carrier: the mean over
/// [t - T/2, t + T/2] exceeds the mid-point value by f'' T^2/24 (+ O(T^4)); and the quadrature is
/// converged with 3 nodes (identical to 8 nodes to 1e-15 relative).
#[test]
fn average_vs_instantaneous_curved() {
    let eph = mex_system();
    let (opts, sites) = stations(&eph);
    let (rx, tx) = (Terrestrial::new(&sites[0], &eph, &opts), Terrestrial::new(&sites[1], &eph, &opts));
    let sc = EphemerisBody { eph: &eph, body: Body::MEX };
    let carrier = Ramp::constant(7.166e9);
    let up = Uplink { ramp: &carrier, turnaround: M2 };
    let tt = epoch_tt() + 4.1 * 3600.0;
    let inst = |dt: f64| received_frequency(&three_way(&tx, &sc, &rx, tt + dt).unwrap(), &up).unwrap();
    let f0 = inst(0.0);
    // second derivative of the frequency from a 10-s stencil (rounding 1e-6 Hz -> 4e-8 Hz/s^2)
    let f2 = (inst(10.0) - 2.0 * f0 + inst(-10.0)) / 100.0;
    println!("MEX 3-way: f = {f0:.3} Hz, f'' = {f2:+.3e} Hz/s^2");
    for count in [10.0, 60.0] {
        let avg3 = three_way_averaged(&tx, &sc, &rx, tt, count, 3, &up).unwrap();
        let avg8 = three_way_averaged(&tx, &sc, &rx, tt, count, 8, &up).unwrap();
        let predicted = f2 * count * count / 24.0;
        println!("    T = {count:4} s: mean - instantaneous = {:+.4e} Hz, f'' T^2/24 = {predicted:+.4e} Hz", avg8 - f0);
        assert!((avg3 - avg8).abs() < 1e-15 * f0, "3 vs 8 nodes: {:e}", avg3 - avg8);
        // 1 % of the effect plus the 2e-6 Hz rounding of an 8.4e9 Hz number
        assert!((avg8 - f0 - predicted).abs() < 0.01 * predicted.abs() + 4e-6, "T = {count}");
    }
    // one-way: same statement for the ratio
    let r = |dt: f64| one_way(&sc, &rx, tt + dt).unwrap().ratio;
    let r2 = (r(10.0) - 2.0 * r(0.0) + r(-10.0)) / 100.0;
    let avg = one_way_averaged(&sc, &rx, tt, 60.0, 4).unwrap();
    assert!((avg - r(0.0) - r2 * 150.0).abs() < 0.01 * (r2 * 150.0).abs() + 5e-16);
}

/// Ramped uplink. (i) A linear ramp: the average over the count interval must equal a brute-force
/// 16-node quadrature of the instantaneous received frequency (smooth integrand). (ii) A count
/// interval that straddles a retune (frequency jump + change of slope): the brute-force
/// quadrature has to be split at the reception time of the jump, the averaged model needs no
/// such care because it integrates the piecewise-linear ramp exactly.
/// Tolerance 2e-5 Hz: the instantaneous frequency (8.4e9 Hz) is itself rounded to 2e-6 Hz.
#[test]
fn ramped_uplink_is_exact() {
    let eph = mex_system();
    let (opts, sites) = stations(&eph);
    let (rx, tx) = (Terrestrial::new(&sites[0], &eph, &opts), Terrestrial::new(&sites[1], &eph, &opts));
    let sc = EphemerisBody { eph: &eph, body: Body::MEX };
    let tt = epoch_tt() + 9.0 * 3600.0;
    let mid = three_way(&tx, &sc, &rx, tt).unwrap();
    let u = mid.utc_tx();
    let seg = |a: f64, b: f64, f0: f64, rate: f64| RampSegment { start: u.shift(a), end: u.shift(b), f0, rate };
    // -500 Hz/s sweep, then a retune 3.2 s after the mid-point transmit epoch, then +250 Hz/s
    let ramp = Ramp::new(vec![seg(-600.0, 3.2, 7.1665e9, -500.0), seg(3.2, 600.0, 7.16654e9, 250.0)]).unwrap();
    let up = Uplink { ramp: &ramp, turnaround: M2 };
    let brute = |a: f64, b: f64| -> f64 {
        doppio_model::quad::gauss_legendre(16)
            .iter()
            .map(|&(x, w)| {
                let t = tt + (0.5 * (a + b) + 0.5 * (b - a) * x);
                0.5 * (b - a) * w * received_frequency(&three_way(&tx, &sc, &rx, t).unwrap(), &up).unwrap()
            })
            .sum()
    };
    // (i) 2-s count ending before the retune reaches the receiver
    let avg = three_way_averaged(&tx, &sc, &rx, tt - 5.0, 2.0, 4, &up).unwrap();
    let want = brute(-6.0, -4.0) / 2.0;
    println!("linear ramp: averaged - brute force = {:+.2e} Hz (f = {want:.3} Hz)", avg - want);
    assert!((avg - want).abs() < 2e-5);
    // a linear ramp seen through a linear Doppler history: the mean differs from the mid-point
    // value only by the curvature term, here below 1 mHz
    let at_mid = received_frequency(&three_way(&tx, &sc, &rx, tt - 5.0).unwrap(), &up).unwrap();
    assert!((avg - at_mid).abs() < 1e-3, "{}", avg - at_mid);
    // (ii) 10-s count across the retune: reception time of the jump from T = T_tx + RT(T)
    let jump_tx = mid.tx.tt + 3.2;
    let mut t_jump = tt + 3.2;
    for _ in 0..5 {
        t_jump = jump_tx + three_way(&tx, &sc, &rx, t_jump).unwrap().round_trip();
    }
    let split = t_jump - tt;
    assert!(split > 3.19 && split < 3.21);
    let avg = three_way_averaged(&tx, &sc, &rx, tt, 10.0, 4, &up).unwrap();
    // Gauss nodes are interior, so none sits on the boundary; the split is known to the 1.5e-11 s
    // of an Epoch, i.e. to 1e-7 Hz on the 10-s mean of a 47-kHz jump
    let want = (brute(-5.0, split) + brute(split, 5.0)) / 10.0;
    println!("across a retune: averaged - split brute force = {:+.2e} Hz", avg - want);
    assert!((avg - want).abs() < 2e-5, "{:e}", avg - want);
    // and the plain cycle integral: exact against the closed form
    let n = ramp_cycles(&ramp, u.shift(-1.0), 6.0).unwrap();
    let closed = 7.1665e9 * 4.2 - 500.0 * (4.2 * 599.0 + 0.5 * 4.2 * 4.2) + 7.16654e9 * 1.8 + 250.0 * 0.5 * 1.8 * 1.8;
    assert!((n - closed).abs() < 1e-4, "{n} {closed}"); // cycles; ulp(4.3e10) = 8e-6
    assert!(ramp_cycles(&ramp, u.shift(590.0), 20.0).is_err(), "running off the table must fail loudly");
}

/// Two-way link between clocks at rest in the field of one static mass: every kinematic factor
/// is exactly 1 and the ratio is the gravitational redshift. Closed form: the exact static
/// redshift in harmonic coordinates, sqrt(g00(T)/g00(R)) with -g00 = (r - m)/(r + m), m = GM/c^2;
/// it agrees with the 1PN rate to O(m^2/r^2) = 1e-16.
#[test]
fn static_two_way_redshift() {
    let gm = 1.327_124_400_41e20;
    let sun = MockBody { body: Body::SUN, gm, parent: None, radius: 0.0, rate: 0.0, phase: 0.0, incl: 0.0, node: 0.0 };
    let eph = MockEphemeris::new(vec![sun], epoch_tdb(), 0.0);
    let opts = ModelOptions { bodies: vec![Body::SUN], ..ModelOptions::default() };
    let t = epoch_tdb() + 1000.0;
    let at = |x: f64, y: f64, z: f64| State { pos: Vec3::new(x, y, z) * AU, vel: Vec3::ZERO };
    let (tx, sc, rx) = (at(0.4, 0.1, 0.0), at(-0.9, 1.2, 0.3), at(0.2, -1.5, 0.1));
    let down = solve_emission(&MockFixed(sc.pos), rx, t, &eph, &opts).unwrap();
    let up = solve_emission(&MockFixed(tx.pos), sc, down.t_emit, &eph, &opts).unwrap();
    assert_eq!(leg_rate(&down, &eph, &opts).unwrap(), 1.0);
    assert_eq!(leg_rate(&up, &eph, &opts).unwrap(), 1.0);
    let ratio = proper_time_rate(&tx, up.t_emit, &eph, &opts).unwrap() / proper_time_rate(&rx, t, &eph, &opts).unwrap();
    let m = gm / (C * C);
    let g00 = |s: &State| (s.pos.norm() - m) / (s.pos.norm() + m);
    let exact = (g00(&tx) / g00(&rx)).sqrt();
    println!("static 2-way redshift: ratio - 1 = {:+.6e}, closed form {:+.6e}", ratio - 1.0, exact - 1.0);
    assert!((ratio - exact).abs() < 5e-16);
    assert!((ratio - 1.0 - m * (1.0 / rx.pos.norm() - 1.0 / tx.pos.norm())).abs() < 1e-15);
    // the solar Shapiro delay of the down leg, against the textbook logarithm
    let (a, b, rho) = (sc.pos.norm(), rx.pos.norm(), (rx.pos - sc.pos).norm());
    let shapiro = 2.0 * m / C * ((a + b + rho + 2.0 * m) / (a + b - rho + 2.0 * m)).ln();
    assert!((down.relativistic() - shapiro).abs() < 1e-19 && (down.total - rho / C - shapiro).abs() < 3e-13);
}

/// Symmetries and clock options.
#[test]
fn clocks_and_symmetries() {
    let eph = mex_system();
    let (opts, sites) = stations(&eph);
    let (rx, tx) = (Terrestrial::new(&sites[0], &eph, &opts), Terrestrial::new(&sites[1], &eph, &opts));
    let sc = EphemerisBody { eph: &eph, body: Body::MEX };
    let tt = epoch_tt() + 16.0 * 3600.0;
    // T = R: a fast or slow station clock cancels in two-way (1e-9 here, i.e. 8 Hz if it did not)
    let fast = rx.with_clock(Clock { model: ClockModel::Tt, rate_offset: 1e-9 });
    let (a, b) = (three_way(&rx, &sc, &rx, tt).unwrap(), three_way(&fast, &sc, &fast, tt).unwrap());
    assert!((a.ratio - b.ratio).abs() < 3e-16);
    // ... and so does the choice between TT and proper time (the station's potential is constant)
    let proper = rx.with_clock(Clock { model: ClockModel::ProperJ2, rate_offset: 0.0 });
    assert!((three_way(&proper, &sc, &proper, tt).unwrap().ratio - a.ratio).abs() < 3e-16);
    // three-way: a receiver maser fast by y = 1e-12 lowers the measured frequency by 8.42 mHz
    let three = three_way(&tx, &sc, &rx, tt).unwrap();
    let y = rx.with_clock(Clock { model: ClockModel::Tt, rate_offset: 1e-12 });
    let shift = (three_way(&tx, &sc, &y, tt).unwrap().ratio - three.ratio) * X_BAND;
    assert!((shift + 8.42e-3).abs() < 2e-5, "{shift}");
    // ... and a receiver clock 1000 m above the geoid runs fast by g H/c^2 = 1.09e-13 (0.92 mHz)
    let high = rx.with_clock(Clock { model: ClockModel::ProperHeight(1000.0), rate_offset: 0.0 });
    let shift = 1.0 - three_way(&tx, &sc, &high, tt).unwrap().ratio / three.ratio;
    assert!((shift - 9.82 * 1000.0 / (C * C)).abs() < 2e-16, "{shift:e}");
    // the transmit epoch is earlier than the reception by the round-trip time, on the UTC clocks
    let utc_rx: Epoch<Utc> = tt.to_utc();
    assert!((utc_rx.since(three.utc_tx()) - three.round_trip()).abs() < 3e-11);
    // the geocenter as receiver: its clock is TT at the geocenter
    let gc = Terrestrial::new(&GeocenterSite, &eph, &opts);
    let g = three_way(&tx, &sc, &gc, tt).unwrap();
    assert!(g.rx.is_geocenter() && (g.ratio - three.ratio).abs() < 1e-5 && g.ratio != three.ratio);
    // ... whatever clock model is asked for (r = 0 has no geopotential: it used to give -inf, 0 Hz)
    let gp = gc.with_clock(Clock { model: ClockModel::ProperJ2, rate_offset: 0.0 });
    let (one, one_p) = (one_way(&sc, &gc, tt).unwrap().ratio, one_way(&sc, &gp, tt).unwrap().ratio);
    assert!(one == one_p && (one - 1.0).abs() < 1e-3, "{one} {one_p}");
}
