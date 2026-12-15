//! Fetch into the data store everything the GR035 (Mars Express, 2013-12-28/29) and EM081c
//! (Venus Express, 2011-03-28) jobs need, for the default and for the legacy configuration and
//! for the troposphere with gradients, so that they run offline afterwards:
//!
//!     DOPPIO_DATA=/path/to/data cargo run -p doppio --example fetch

use doppio::config::TroposphereModel;
use doppio::{Config, Context, SpacecraftConfig};
use doppio_core::{Epoch, Result, Utc};
use doppio_data::eop::{C04Series, c04};
use doppio_data::obsdata::mars_l2_file;
use doppio_data::{Store, kernels};

fn main() -> Result<()> {
    let jobs = [
        ("GR035", "mex", "2013-12-28T17:40:00", "2013-12-29T18:30:00"),
        ("EM081c", "vex", "2011-03-28T08:45:00", "2011-03-28T11:29:10"),
    ];
    for (name, mission, start, stop) in jobs {
        let (t0, t1) = (Epoch::<Utc>::parse(start)?, Epoch::<Utc>::parse(stop)?);
        let mut gradients = Config::default();
        gradients.media.troposphere = TroposphereModel::V3gr;
        for (label, mut config) in
            [("default", Config::default()), ("legacy", Config::legacy()), ("gradients", gradients)]
        {
            config.spacecraft.push(SpacecraftConfig {
                name: mission.into(),
                mission: Some(mission.into()),
                ..Default::default()
            });
            let ctx = Context::new(config, t0, t1)?;
            // stations of GR035 and of its uplink table that the troposphere site product lacks: their
            // first use fetches the gridded product (VMF1, the legacy input, has no such stand-in)
            for station in ["YAMAGU32", "CEBREROS", "MALARGUE"].iter().filter(|_| name == "GR035") {
                ctx.observer(station)?;
            }
            let provenance = ctx.provenance();
            println!("{name} ({label}): ephemeris {}, EOP rows {:?}", provenance.ephemeris, provenance.eop_kinds);
            for f in &provenance.files {
                println!("  {:38} {}  {}", f.role, &f.sha256[..12], f.path);
            }
            for note in &provenance.notes {
                println!("  note: {note}");
            }
        }
    }
    // the alternatives of the legacy registry that Config::legacy() does not end on
    let store = Store::open()?;
    // and the MaRS level-2 two-way Doppler of New Norcia on the GR035 day (validation data)
    let mars = |stem: &str| mars_l2_file("ext4", "mexmrs_3624", &format!("closed_loop/ifms/dp1/{stem}.tab"));
    for r in [
        c04(C04Series::LegacyC05),
        c04(C04Series::LegacyC08),
        kernels::de("de421")?,
        mars("m32icl1l02_d1x_133630120_00"),
        mars("m32icl1l02_d1x_133630203_00"),
    ] {
        println!("also: {}", store.fetch(&r)?.display());
    }
    println!("store {}: {:.0} MB downloaded by doppio", store.root().display(), store.total_size()? as f64 / 1e6);
    Ok(())
}
