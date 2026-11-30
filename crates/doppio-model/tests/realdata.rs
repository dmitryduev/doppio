//! Real data, real ephemerides: two-way X-band Doppler of Mars Express at New Norcia on
//! 2013-12-29 (GR035, the Phobos fly-by day), ESA MaRS level-2 closed-loop data.
//! Fixture from tools/oracle/model_doppler_mex.py: observed sky frequencies (ten 1-s counts
//! averaged), and the geometry tabulated from SPICE kernels (DE405, the ESOC orbit of MEX, ITRF93
//! Earth orientation) for cubic Hermite interpolation, so that no kernel is needed here.

mod common;
use common::*;
use doppio_core::{Body, Ephemeris, Epoch, Error, GroundSite, Ramp, Result, State, Tdb, Tt, Utc, Vec3, Worldline};
use doppio_model::*;
use serde_json::Value;

/// Equally spaced states [m, m/s], cubic Hermite interpolation.
struct Table {
    t0: f64,
    step: f64,
    states: Vec<[f64; 6]>,
}

impl Table {
    fn new(v: &Value) -> Self {
        let states = v["states"].as_array().unwrap().iter().map(|s| std::array::from_fn(|i| f(&s[i]))).collect();
        Table { t0: f(&v["t0"]), step: f(&v["step"]), states }
    }
    /// State at `whole + frac` seconds past J2000 (two-part, so that 4.4e8 s keeps its fraction).
    fn at(&self, (whole, frac): (f64, f64)) -> Result<State> {
        let x = ((whole - self.t0) + frac) / self.step;
        let i = x.floor();
        if i < 0.0 || i as usize + 1 >= self.states.len() {
            return Err(Error::out_of_range("fixture table", format!("{} s past J2000", whole + frac)));
        }
        let (a, b, s, h) = (&self.states[i as usize], &self.states[i as usize + 1], x - i, self.step);
        let (s2, s3) = (s * s, s * s * s);
        let (h00, h10, h01, h11) = (2.0 * s3 - 3.0 * s2 + 1.0, s3 - 2.0 * s2 + s, -2.0 * s3 + 3.0 * s2, s3 - s2);
        let (d00, d10, d01, d11) =
            (6.0 * s2 - 6.0 * s, 3.0 * s2 - 4.0 * s + 1.0, -6.0 * s2 + 6.0 * s, 3.0 * s2 - 2.0 * s);
        let p = |k: usize| h00 * a[k] + h10 * h * a[k + 3] + h01 * b[k] + h11 * h * b[k + 3];
        let v = |k: usize| (d00 * a[k] + d01 * b[k]) / h + d10 * a[k + 3] + d11 * b[k + 3];
        Ok(State { pos: Vec3::new(p(0), p(1), p(2)), vel: Vec3::new(v(0), v(1), v(2)) })
    }
}

struct TableEphemeris {
    bodies: Vec<(Body, f64, Table)>,
    spacecraft: Table,
    centre: Body,
}

impl Ephemeris for TableEphemeris {
    fn state(&self, body: Body, tdb: Epoch<Tdb>) -> Result<State> {
        let b = self.bodies.iter().find(|b| b.0 == body).ok_or_else(|| Error::Missing(format!("{body}")))?;
        b.2.at(tdb.j2000_split())
    }
    fn gm(&self, body: Body) -> Result<f64> {
        self.bodies.iter().find(|b| b.0 == body).map(|b| b.1).ok_or_else(|| Error::Missing(format!("GM of {body}")))
    }
    /// The one-term model of the SPICE toolkit (what the fixture's station table and oracle use).
    fn tdb_minus_tt(&self, tt: Epoch<Tt>) -> f64 {
        let m = 6.239_996 + 1.990_968_71e-7 * tt.j2000_seconds();
        1.657e-3 * (m + 1.671e-2 * m.sin()).sin()
    }
}

/// Mars Express: planet-centred table plus the planet (velocities stay smooth this way).
impl Worldline for TableEphemeris {
    fn state(&self, tdb: Epoch<Tdb>) -> Result<State> {
        let (rel, c) = (self.spacecraft.at(tdb.j2000_split())?, Ephemeris::state(self, self.centre, tdb)?);
        Ok(State { pos: c.pos + rel.pos, vel: c.vel + rel.vel })
    }
}

struct TableSite(Table);
impl GroundSite for TableSite {
    fn gcrs_state(&self, tt: Epoch<Tt>) -> Result<State> {
        self.0.at(tt.j2000_split())
    }
}

const MHZ: f64 = 1e-3;

#[test]
fn mex_two_way_doppler_at_new_norcia() {
    let doc = fixture("doppler_mex.json");
    let bodies = doc["bodies"]
        .as_array()
        .unwrap()
        .iter()
        .map(|b| (Body(b["id"].as_i64().unwrap() as i32), f(&b["gm"]), Table::new(b)))
        .collect();
    let eph = TableEphemeris {
        bodies,
        spacecraft: Table::new(&doc["spacecraft"]),
        centre: Body(doc["spacecraft"]["center"].as_i64().unwrap() as i32),
    };
    let site = TableSite(Table::new(&doc["station"]));
    let opts = ModelOptions::default(); // all eleven gravitating bodies, from the real ephemeris
    let nno = Terrestrial::new(&site, &eph, &opts);
    let m2 = f(&doc["turnaround"][0]) / f(&doc["turnaround"][1]);

    let obs = doc["obs"].as_array().unwrap();
    let predict = |o: &Value, opts: &ModelOptions| {
        let sta = Terrestrial::new(&site, &eph, opts);
        let tt = Epoch::<Utc>::parse(o["utc"].as_str().unwrap()).unwrap().to_tt();
        let carrier = Ramp::constant(f(&o["f_uplink"]));
        three_way_averaged(&sta, &eph, &sta, tt, f(&o["count"]), 4, &Uplink { ramp: &carrier, turnaround: m2 }).unwrap()
    };
    let stats = |x: &[f64]| {
        let mean = x.iter().sum::<f64>() / x.len() as f64;
        (mean, (x.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / x.len() as f64).sqrt())
    };
    let model: Vec<f64> = obs.iter().map(|o| predict(o, &opts)).collect();

    // (1) against the independent SPICE oracle (differenced round-trip light times, station proper
    // time, solar Shapiro delay only). The oracle differences light times obtained through
    // single-f64 ephemeris time (6e-8 s, i.e. ~1 mm of spacecraft motion): ~3e-12 s per light
    // time, so ~2 mHz of noise on a 10-s count. Hence 8 mHz per point and 1.5 mHz on the mean.
    let d: Vec<f64> = obs.iter().zip(&model).map(|(o, m)| m - f(&o["f_oracle"])).collect();
    let (mean, sd) = stats(&d);
    println!(
        "doppio - SPICE oracle: mean {:+.3} mHz, sd {:.3} mHz ({} ten-second counts)",
        mean / MHZ,
        sd / MHZ,
        d.len()
    );
    assert!(mean.abs() < 1.5 * MHZ && d.iter().all(|x| x.abs() < 8.0 * MHZ), "{mean} {sd}");

    // (2) against the observed sky frequency. No troposphere, ionosphere or tides in the
    // prediction: MaRS' own troposphere correction for these counts is -22 .. -45 mHz (New Norcia
    // setting), and the two independent predictors (MaRS, SPICE oracle) differ from the data by
    // +39 and -33 mHz. Required: |mean| < 60 mHz without, < 25 mHz with the MaRS troposphere term.
    let raw: Vec<f64> = obs.iter().zip(&model).map(|(o, m)| f(&o["f_observed"]) - m).collect();
    let corrected: Vec<f64> = obs.iter().zip(&raw).map(|(o, r)| r - f(&o["mars_troposphere"])).collect();
    let mars: Vec<f64> = obs.iter().map(|o| f(&o["f_observed"]) - f(&o["f_mars_predict"])).collect();
    let (raw, corrected, mars) = (stats(&raw), stats(&corrected), stats(&mars));
    println!("observed - doppio: mean {:+.2} mHz, sd {:.2} mHz", raw.0 / MHZ, raw.1 / MHZ);
    println!(
        "observed - doppio - MaRS troposphere term: mean {:+.2} mHz, sd {:.2} mHz",
        corrected.0 / MHZ,
        corrected.1 / MHZ
    );
    println!("observed - MaRS predict: mean {:+.2} mHz, sd {:.2} mHz", mars.0 / MHZ, mars.1 / MHZ);
    assert!(raw.0.abs() < 60.0 * MHZ && corrected.0.abs() < 25.0 * MHZ && corrected.1 < 10.0 * MHZ);

    // (3) term by term on the real GR035 geometry: what each piece of physics is worth
    let shift = |change: &dyn Fn(&mut ModelOptions)| {
        let mut o = opts.clone();
        change(&mut o);
        let d: Vec<f64> = obs.iter().zip(&model).map(|(ob, m)| predict(ob, &o) - m).collect();
        stats(&d)
    };
    let bracket = shift(&|o| o.legacy_shapiro_rate_bracket = true);
    let no_sun = shift(&|o| o.bodies.retain(|&b| b != Body::SUN));
    let velocity = shift(&|o| o.legacy_receiver_velocity = true);
    let clock = shift(&|o| o.legacy_point_mass_earth_clock = true);
    println!("legacy_shapiro_rate_bracket: {:+.3} mHz (sd {:.4})", bracket.0 / MHZ, bracket.1 / MHZ);
    println!("without the Sun (Shapiro rate and potential at the geocentre): {:+.2} mHz", no_sun.0 / MHZ);
    println!("legacy_receiver_velocity: {:+.4} mHz (sd {:.4})", velocity.0 / MHZ, velocity.1 / MHZ);
    println!("legacy_point_mass_earth_clock (two-way): {:+.5} mHz", clock.0 / MHZ);
    // +1.76 mHz in the audit notes for this date (heliocentric Keplerian geometry)
    assert!((bracket.0 / MHZ - 1.76).abs() < 0.1 && bracket.1 < 0.01 * MHZ);
    assert!(no_sun.0.abs() > 15.0 * MHZ && velocity.0.abs() < 0.14 * MHZ && clock.0.abs() < 0.01 * MHZ);

    // the instantaneous frequency at the centre of a 10-s count differs from its mean
    let o = &obs[0];
    let tt = Epoch::<Utc>::parse(o["utc"].as_str().unwrap()).unwrap().to_tt();
    let carrier = Ramp::constant(f(&o["f_uplink"]));
    let up = Uplink { ramp: &carrier, turnaround: m2 };
    let inst = received_frequency(&three_way(&nno, &eph, &nno, tt).unwrap(), &up).unwrap();
    println!(
        "10-s mean minus instantaneous frequency at the centre: {:+.2} mHz; round trip {:.3} s",
        (model[0] - inst) / MHZ,
        three_way(&nno, &eph, &nno, tt).unwrap().round_trip()
    );
}
