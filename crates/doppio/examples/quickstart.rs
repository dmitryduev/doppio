//! Quickstart: one delay, one Doppler prediction and one pointing for Mars Express on the day of
//! its Phobos fly-by. Data are fetched into `$DOPPIO_DATA` (else `~/.doppio`) on first use.
//!
//!     cargo run -p doppio --example quickstart

use doppio::{Config, Context, Link, SpacecraftConfig};
use doppio_core::{Epoch, Ramp, Result, Utc};

fn main() -> Result<()> {
    let mut config = Config::default();
    config.spacecraft.push(SpacecraftConfig { name: "mex".into(), mission: Some("mex".into()), ..Default::default() });
    let t: Epoch<Utc> = Epoch::parse("2013-12-29T02:00:00")?;
    let ctx = Context::new(config, t.shift(-1800.0), t.shift(1800.0))?;
    let (geocentre, hart, nno) = (ctx.geocentre(), ctx.observer("HARTRAO")?, ctx.observer("NWNORCIA")?);
    let mex = ctx.target("mex")?;

    let d = ctx.delay(&geocentre, &hart, &mex, t, Some(8.42e9))?;
    let ps = |x: f64| x * 1e12;
    println!("delay geocentre -> Hartebeesthoek {:.6} ms: geometric {:.6} ms", d.total * 1e3, d.geometric * 1e3);
    println!(
        "  troposphere {:.1} ps, ionosphere {:.1} ps, axis offset {:.1} ps",
        ps(d.troposphere),
        ps(d.ionosphere),
        ps(d.axis_offset)
    );
    let uplink = Ramp::constant(7_166_445_042.992);
    let link = Link::ThreeWay { tx: &nno, uplink: &uplink, turnaround: 880.0 / 749.0 };
    let f = ctx.doppler(&hart, &mex, &link, t, Some(10.0))?;
    println!(
        "three-way Doppler New Norcia -> MEX -> Hartebeesthoek: {:.4} Hz (media {:+.4} Hz)",
        f.frequency,
        f.frequency - f.vacuum
    );
    let p = ctx.pointing(&hart, &mex, t, true)?;
    println!(
        "pointing: az {:.4} deg, el {:.4} deg, refraction {:.1} arcsec",
        p.az.to_degrees(),
        p.el.to_degrees(),
        p.refraction.unwrap_or(0.0).to_degrees() * 3600.0
    );
    Ok(())
}
