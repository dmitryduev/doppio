//! Shared analytic scenarios for the integration tests.
#![allow(dead_code)]

use doppio_core::constants::{AU, DEG, OMEGA_EARTH};
use doppio_core::{Body, Epoch, Tdb, Tt};
use doppio_model::ModelOptions;
use doppio_model::mock::{MockBody, MockEphemeris, MockSite};

pub const PS: f64 = 1e-12;

/// Reference epoch of the mock scenarios (the GR035 day).
pub fn epoch_tdb() -> Epoch<Tdb> {
    Epoch::from_ymd(2013, 12, 29, 0.0)
}
pub fn epoch_tt() -> Epoch<Tt> {
    Epoch::from_ymd(2013, 12, 29, 0.0)
}

/// Mars-Express-like geometry of GR035 (2013-12-29): Earth at 0.983 AU, Mars at 1.66 AU and
/// 1.39 AU from the Earth, solar elongation 87 deg (Earth-Sun-Mars angle 56.7 deg).
pub fn mex_system() -> MockEphemeris {
    MockEphemeris::solar_system(epoch_tdb(), 0.983 * AU, 56.7 * DEG, 200.0 * DEG)
}

/// Venus-Express-like geometry of EM081c (2011-03-28): Earth at 0.998 AU, Venus 1.24 AU away at
/// 36 deg elongation (Earth-Sun-Venus angle 90.4 deg).
pub fn vex_system() -> MockEphemeris {
    MockEphemeris::solar_system(epoch_tdb(), 0.998 * AU, 130.0 * DEG, 90.4 * DEG)
}

/// The mock system plus two Earth orbiters: `Body(-900)` GNSS-like (26 600 km) and `Body(-901)`
/// a lunar-distance orbiter (384 400 km).
pub fn with_earth_orbiters(mut eph: MockEphemeris) -> MockEphemeris {
    let orbiter = |id, radius: f64, phase, incl| MockBody {
        body: Body(id),
        gm: 0.0,
        parent: Some(Body::EARTH),
        radius,
        rate: (3.986_004_356e14 / (radius * radius * radius)).sqrt(),
        phase,
        incl,
        node: 1.0,
    };
    eph.bodies.push(orbiter(-900, 2.66e7, 0.4, 0.96));
    eph.bodies.push(orbiter(-901, 3.844e8, 2.9, 0.5));
    eph
}

pub fn options(eph: &MockEphemeris) -> ModelOptions {
    ModelOptions { bodies: eph.gravitating(), ..ModelOptions::default() }
}

/// A station at geocentric latitude/longitude [deg] on a 6371-km sphere.
pub fn site(lat_deg: f64, lon_deg: f64) -> MockSite {
    MockSite { radius: 6.371e6, lat: lat_deg * DEG, lon: lon_deg * DEG, omega: OMEGA_EARTH, epoch: epoch_tt() }
}

// ------------------------------------------------------------------------------------------------
// fixtures of tools/oracle/model_nearfield.py

use doppio_core::Vec3;
use serde_json::Value;

pub fn fixture(name: &str) -> Value {
    let path = format!("{}/tests/fixtures/{name}", env!("CARGO_MANIFEST_DIR"));
    serde_json::from_str(&std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))).unwrap()
}

pub fn f(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("not a number: {v}"))
}

pub fn vec3(v: &Value) -> Vec3 {
    Vec3::new(f(&v[0]), f(&v[1]), f(&v[2]))
}

/// The mock ephemeris of a fixture system (bodies with the exact f64 parameters of the oracle).
pub fn fixture_system(doc: &Value, system: &str) -> MockEphemeris {
    let bodies = doc["systems"][system]
        .as_array()
        .unwrap()
        .iter()
        .map(|b| MockBody {
            body: Body(b["id"].as_i64().unwrap() as i32),
            gm: f(&b["gm"]),
            parent: b["parent"].as_i64().map(|p| Body(p as i32)),
            radius: f(&b["radius"]),
            rate: f(&b["rate"]),
            phase: f(&b["phase"]),
            incl: f(&b["incl"]),
            node: f(&b["node"]),
        })
        .collect();
    MockEphemeris::new(bodies, Epoch::new(doc["epoch_mjd"].as_i64().unwrap() as i32, 0.0), f(&doc["p0"]))
}

/// A fixture station: `null` is the geocenter.
pub fn fixture_site(doc: &Value, v: &Value) -> Box<dyn doppio_core::GroundSite> {
    if v.is_null() {
        return Box::new(doppio_model::GeocenterSite);
    }
    Box::new(MockSite {
        radius: f(&v["radius"]),
        lat: f(&v["lat"]),
        lon: f(&v["lon"]),
        omega: f(&v["omega"]),
        epoch: Epoch::new(doc["epoch_mjd"].as_i64().unwrap() as i32, 0.0),
    })
}
