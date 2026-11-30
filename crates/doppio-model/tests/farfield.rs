//! Far-field consensus model against Calc 11 on real IVS sessions (vgosDB a priori quantities),
//! fixture from tools/oracle/model_consensus.py.

mod common;
use common::*;
use doppio_core::{Body, State, Vec3};
use doppio_model::*;

/// (d) IERS consensus delay vs Calc 11: sessions 13DEC29XU (Kokee-Wettzell intensive, 31 obs) and
/// 13DEC30XA (R1618, 7 stations; the 110 observations of the fixture include the 27 with the
/// strongest gravitational delay, up to 4.2 ns).
///
/// Tolerances:
/// * gravitational delay (per-body eq. 11.1-11.5 with the retarded body position): 5e-16 s
///   against Calc's `Cal-BendSun` and `Cal-Bend`: rounding of nanosecond-size logarithms.
/// * total delay: 3e-13 s per observation and 7e-14 s rms. This is the level at which Calc's own
///   stored contributions add up to its theoretical delay (the tidal displacement contributions
///   are removed linearly), not a property of the model.
#[test]
fn consensus_matches_calc11() {
    let doc = fixture("consensus_calc.json");
    for s in doc["sessions"].as_array().unwrap() {
        let (mut n, mut sum2, mut worst, mut worst_bend) = (0.0, 0.0, 0.0f64, 0.0f64);
        for o in s["obs"].as_array().unwrap() {
            let mut bodies: Vec<(Body, f64, State)> = o["bodies"]
                .as_array()
                .unwrap()
                .iter()
                .map(|b| {
                    let v: Vec<f64> = b.as_array().unwrap().iter().map(f).collect();
                    let state = State { pos: Vec3::new(v[2], v[3], v[4]), vel: Vec3::new(v[5], v[6], v[7]) };
                    (Body(v[0] as i32), v[1], state)
                })
                .collect();
            bodies.push((Body::EARTH, f(&doc["gm_earth"]), State::default()));
            let earth = Geocenter {
                pos: vec3(&o["earth_pos"]),
                vel: vec3(&o["earth_vel"]),
                acc: Vec3::ZERO,
                pot: f(&o["potential"]),
                pot_rate: 0.0,
            };
            let out = consensus_delay(&FarFieldInput {
                k: vec3(&o["k"]),
                x1: vec3(&o["x1"]),
                x2: vec3(&o["x2"]),
                w2: vec3(&o["w2"]),
                a2: Vec3::ZERO,
                earth,
                bodies,
                gamma: 1.0,
                legacy_earth_shapiro: false,
            });
            let sun = out.gravitational.iter().find(|g| g.0 == Body::SUN).unwrap().1;
            let all: f64 = out.gravitational.iter().map(|g| g.1).sum();
            let label = format!("{} {} {}", s["session"], o["baseline"], o["source"]);
            assert!((sun - f(&o["bend_sun"])).abs() < 5e-16, "{label}: Sun term {:e}", sun - f(&o["bend_sun"]));
            assert!((all - f(&o["bend"])).abs() < 5e-16, "{label}: bending {:e}", all - f(&o["bend"]));
            worst_bend = worst_bend.max(f(&o["bend"]).abs());
            let err = out.consensus - f(&o["delay"]);
            assert!(err.abs() < 3e-13, "{label}: delay {err:e}");
            // with zero accelerations only the c^-4 simultaneity term is left in the extension
            // (2U V.b/c^4 <= 8e-14 s on an Earth diameter)
            assert!((out.total - out.consensus).abs() < 8e-14);
            (n, sum2, worst) = (n + 1.0, sum2 + err * err, worst.max(err.abs()));
        }
        let rms = (sum2 / n).sqrt();
        println!(
            "{}: {n} obs, consensus - Calc 11: rms {:.3} ps, max {:.3} ps (largest bending {:.2} ns)",
            s["session"],
            rms / PS,
            worst / PS,
            worst_bend * 1e9
        );
        assert!(rms < 7e-14, "{rms:e}");
    }
}

/// The retarded-position rule and the stable logarithm: a ray grazing a moving planet.
#[test]
fn gravitational_delay_of_a_moving_body() {
    use doppio_core::constants::C;
    // Jupiter-like body 5 AU away along +x, moving 13 km/s along +y; source 1 arcmin off its centre
    let gm = 1.267e17;
    let sep = 2.9e-4_f64;
    let k = Vec3::new(sep.cos(), sep.sin(), 0.0);
    let body = State { pos: Vec3::new(7.5e11, 0.0, 0.0), vel: Vec3::new(0.0, 1.3e4, 0.0) };
    let inp = |state: State, vel_e: Vec3| FarFieldInput {
        k,
        x1: Vec3::new(0.0, 0.0, 6.0e6),
        x2: Vec3::new(0.0, 6.0e6, 0.0),
        w2: Vec3::ZERO,
        a2: Vec3::ZERO,
        earth: Geocenter { pos: Vec3::ZERO, vel: vel_e, acc: Vec3::ZERO, pot: 0.0, pot_rate: 0.0 },
        bodies: vec![(Body::JUPITER_BARYCENTER, gm, state)],
        gamma: 1.0,
        legacy_earth_shapiro: false,
    };
    let moving = consensus_delay(&inp(body, Vec3::ZERO)).gravitational[0].1;
    // the same with the body frozen where it was when the ray passed it, 2500 s before reception
    let dt = -k.dot(body.pos - Vec3::new(0.0, 0.0, 6.0e6)) / C;
    let frozen = State { pos: body.pos + body.vel * dt, vel: Vec3::ZERO };
    let at_rest = consensus_delay(&inp(frozen, Vec3::ZERO)).gravitational[0].1;
    assert!((moving - at_rest).abs() < 1e-18 && dt < -2000.0);
    // ... and it matters: ignoring the retardation changes the delay by picoseconds
    let unretarded = consensus_delay(&inp(State { vel: Vec3::ZERO, ..body }, Vec3::ZERO)).gravitational[0].1;
    println!(
        "Jupiter at 1 arcmin: {:.2} ps; body at reception epoch instead of closest approach: {:+.2} ps",
        moving / PS,
        (unretarded - moving) / PS
    );
    assert!(moving.abs() > 40.0 * PS && (unretarded - moving).abs() > 1.0 * PS);
    // closed form of the small-angle limit: 2GM/c^3 * (b . d)/d^2 * ... sign: station closer to
    // the ray's body side is delayed more
    let d1 = Vec3::new(0.0, 0.0, 6.0e6) - frozen.pos;
    let d2 = Vec3::new(0.0, 6.0e6, 0.0) - frozen.pos;
    let imp = |d: Vec3| (d - k * k.dot(d)).norm();
    let approx = -2.0 * 2.0 * gm / (C * C * C) * (imp(d2) / imp(d1)).ln();
    assert!((moving - approx).abs() < 2e-4 * moving.abs(), "{moving:e} {approx:e}");
}
