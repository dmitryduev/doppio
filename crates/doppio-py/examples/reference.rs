//! The Rust side of the bit-for-bit test of the Python bindings: a few observation-level results
//! computed by the `doppio` crate alone (no Python anywhere), written as JSON with every f64 as
//! its bit pattern. `tests/test_data.py` builds the same context from the configuration recorded
//! here, makes the same calls through the bindings and compares the bits.
//!
//!     DOPPIO_DATA=/path/to/data DOPPIO_OFFLINE=1 cargo run -p doppio-py --example reference \
//!         > crates/doppio-py/tests/fixtures/reference.json
//!
//! Regenerate whenever the physics or the data behind these numbers change.

use doppio::doppio_core::{Epoch, Ramp, Result, Utc};
use doppio::{Config, Context, Link, SpacecraftConfig, StationTerms};
use serde_json::{Map, Value, json};

const START: &str = "2013-12-29T01:30:00";
const STOP: &str = "2013-12-29T02:30:00";
/// Half a second off the grid, so that the nanosecond path of the bindings is exercised too.
const UTC: &str = "2013-12-29T02:00:00.5";
const FREQUENCY: f64 = 8.42e9;
const UPLINK: f64 = 7_166_445_042.992;
const TURNAROUND: f64 = 880.0 / 749.0;
const COUNT: f64 = 10.0;

/// `(name, value)` pairs as a JSON object of bit patterns; `None` (not modelled) and NaN (the
/// direction at the geocentre), which Python sees alike in an array, as null.
fn bits(fields: &[(&str, Option<f64>)]) -> Value {
    let hex = |x: f64| Value::String(format!("{:016x}", x.to_bits()));
    let value = |x: Option<f64>| x.filter(|x| !x.is_nan()).map_or(Value::Null, hex);
    Value::Object(fields.iter().map(|&(name, x)| (name.to_string(), value(x))).collect())
}

fn station(prefix: &str, s: &StationTerms) -> Vec<(String, Option<f64>)> {
    let t = s.troposphere;
    [
        ("az", Some(s.az)),
        ("el", Some(s.el)),
        ("troposphere", t.map(|t| t.total)),
        ("troposphere_hydrostatic", t.map(|t| t.hydrostatic)),
        ("troposphere_wet", t.map(|t| t.wet)),
        ("troposphere_gradient", t.map(|t| t.gradient)),
        ("ionosphere", s.ionosphere),
        ("stec", s.stec),
        ("solar_plasma", s.solar_plasma),
        ("axis_offset", s.axis_offset),
        ("thermal", s.thermal),
        ("antenna_gravity", s.antenna_gravity),
        ("clock", Some(s.clock)),
    ]
    .into_iter()
    .map(|(name, x)| (format!("{prefix}_{name}"), x))
    .collect()
}

fn delay(d: &doppio::Delay) -> Value {
    let mut fields: Vec<(String, Option<f64>)> = [
        ("total", d.total),
        ("geometric", d.geometric),
        ("troposphere", d.troposphere),
        ("atmosphere_coupling", d.atmosphere_coupling),
        ("ionosphere", d.ionosphere),
        ("solar_plasma", d.solar_plasma),
        ("axis_offset", d.axis_offset),
        ("thermal", d.thermal),
        ("antenna_gravity", d.antenna_gravity),
        ("clock", d.clock),
        ("phase_delay", d.phase_delay()),
        ("u", d.uvw.x),
        ("v", d.uvw.y),
        ("w", d.uvw.z),
    ]
    .into_iter()
    .map(|(name, x)| (name.to_string(), Some(x)))
    .collect();
    fields.push(("d_range".into(), d.partials.map(|p| p.d_range)));
    fields.extend(station("station1", &d.station1));
    fields.extend(station("station2", &d.station2));
    bits(&fields.iter().map(|(name, x)| (name.as_str(), *x)).collect::<Vec<_>>())
}

fn leg(prefix: &str, l: &doppio::LegTerms) -> Vec<(String, Option<f64>)> {
    [
        ("carrier", Some(l.carrier)),
        ("az", Some(l.az)),
        ("el", Some(l.el)),
        ("az_rate", Some(l.az_rate)),
        ("el_rate", Some(l.el_rate)),
        ("troposphere", l.troposphere),
        ("ionosphere", l.ionosphere),
        ("solar_plasma", l.solar_plasma),
        ("axis_offset", l.axis_offset),
        ("total", Some(l.total())),
        ("light_time", Some(l.light_time)),
    ]
    .into_iter()
    .map(|(name, x)| (format!("{prefix}_{name}"), x))
    .collect()
}

fn main() -> Result<()> {
    let mut config = Config::default();
    config.data.offline = true;
    config.spacecraft.push(SpacecraftConfig { name: "mex".into(), mission: Some("mex".into()), ..Default::default() });
    let ctx = Context::new(config, Epoch::parse(START)?, Epoch::parse(STOP)?)?;
    let utc: Epoch<Utc> = Epoch::parse(UTC)?;
    let (geocentre, hart, onsala, nno) =
        (ctx.geocentre(), ctx.observer("HARTRAO")?, ctx.observer("ONSALA60")?, ctx.observer("NWNORCIA")?);
    let (mex, quasar) = (ctx.target("mex")?, ctx.target("0923+392")?);

    let mut cases = Map::new();
    cases.insert("delay_near_field".into(), delay(&ctx.delay(&geocentre, &hart, &mex, utc, Some(FREQUENCY))?));
    cases.insert("delay_far_field".into(), delay(&ctx.delay(&onsala, &hart, &quasar, utc, Some(FREQUENCY))?));

    let b = ctx.uvw(&onsala, &hart, &mex, utc)?;
    cases.insert("uvw".into(), bits(&[("u", Some(b.x)), ("v", Some(b.y)), ("w", Some(b.z))]));

    let uplink = Ramp::constant(UPLINK);
    let link = Link::ThreeWay { tx: &nno, uplink: &uplink, turnaround: TURNAROUND };
    let f = ctx.doppler(&hart, &mex, &link, utc, Some(COUNT))?;
    let mut fields = vec![
        ("frequency".to_string(), Some(f.frequency)),
        ("vacuum".to_string(), Some(f.vacuum)),
        ("ratio".to_string(), Some(f.ratio)),
    ];
    fields.extend(leg("downlink", &f.downlink));
    fields.extend(leg("uplink", &f.uplink.expect("three-way has an up leg")));
    cases.insert("doppler_three_way".into(), bits(&fields.iter().map(|(n, x)| (n.as_str(), *x)).collect::<Vec<_>>()));
    let sent = f.utc_tx.expect("three-way has a transmission epoch");

    let p = ctx.pointing(&hart, &mex, utc, true)?;
    cases.insert(
        "pointing".into(),
        bits(&[
            ("ra", Some(p.ra)),
            ("dec", Some(p.dec)),
            ("ra_apparent", Some(p.ra_apparent)),
            ("dec_apparent", Some(p.dec_apparent)),
            ("az", Some(p.az)),
            ("el", Some(p.el)),
            ("refraction", p.refraction),
            ("light_time", p.light_time),
        ]),
    );

    let reference = json!({
        "generator": "cargo run -p doppio-py --example reference",
        "doppio_version": env!("CARGO_PKG_VERSION"),
        "config": ctx.config().to_toml(),
        "config_sha256": ctx.config().sha256(),
        "start": START,
        "stop": STOP,
        "utc": UTC,
        "mjd": utc.day(),
        "sec": utc.sec(),
        "frequency": FREQUENCY,
        "uplink": UPLINK,
        "turnaround": TURNAROUND,
        "count": COUNT,
        "utc_tx": [sent.day(), format!("{:016x}", sent.sec().to_bits())],
        "cases": cases,
    });
    println!("{}", serde_json::to_string_pretty(&reference).expect("plain JSON"));
    Ok(())
}
