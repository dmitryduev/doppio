//! Named packs: lists of resources that a CLI can fetch ahead of a run (or prune after it).

use doppio_core::{Epoch, Error, Result, Utc};

use crate::catalogs::{planner_stations, rfc};
use crate::eop::{C04Series, c04, finals_all, leap_seconds};
use crate::esa::{kernel, mission};
use crate::horizons::major_bodies;
use crate::kernels::{de, mars_satellites};
use crate::media::{
    IonexCenter, gpt3_grid, ionex, legacy_ionex, legacy_vmf1_site, vmf3_grid, vmf3_orography, vmf3_site,
};
use crate::obsdata::{mars_l2_file, vgosdb};
use crate::resource::Resource;

/// Names accepted by [`pack`].
pub const PACKS: [&str; 6] = ["core", "legacy-de", "mex-gr035", "vex-em081", "vgosdb", "plan"];

/// The resources of a named pack (sizes are download sizes on 2026-11-21).
///
/// * `core` (42 MB): what every run needs: DE440s, leap seconds, EOP (finals2000A.all and
///   20 C04), and the 5-degree GPT3 grid (bundled: unpacked, not downloaded). ICRF3, ITRF2020
///   and the station tables are compiled in and need no file at all.
/// * `legacy-de` (147 MB): DE405, DE421 and DE430, to reproduce old results.
/// * `mex-gr035` (260 MB): the Mars Express Phobos fly-by of 2013-12-28/29 (Duev et al. 2016):
///   ESOC and ROB orbits, MAR097 and mar099s, CODE and IGS ionosphere maps, VMF3 (site-wise, and
///   the grid for the stations the site files lack) and VMF1, the MaRS level-2 X-band Doppler of
///   New Norcia, DSS-63 and DSS-14, and the legacy 08/14 C04.
/// * `vex-em081` (26 MB): Venus Express on 2010-08-23, 2010-09-20 and 2011-03-28 (Duev et al.
///   2012): monthly ESOC orbits, ionosphere and troposphere products, the legacy 05/08/14 C04.
/// * `vgosdb` (16 MB): IVS sessions around those dates (and two of November 2026) carrying the
///   Calc 11 theoreticals: the far-field validation set.
/// * `plan` (4 MB): what observation planning adds to `core`: the Horizons list of spacecraft,
///   the EVN Observation Planner station catalogue (dishes, mounts, SEFDs), finals2000A (EOP
///   predictions), and the Radio Fundamental Catalogue (calibrators with flux densities;
///   bundled: no download).
///
/// A file may belong to several packs; pruning one pack removes it for the others too (it is
/// fetched again on demand).
pub fn pack(name: &str) -> Result<Vec<Resource>> {
    let day = |y, m, d| Epoch::<Utc>::from_ymd(y, m, d, 0.0);
    // ionosphere (default and legacy product) and troposphere (ditto) for one UTC day
    let media = |out: &mut Vec<Resource>, date: Epoch<Utc>| -> Result<()> {
        out.push(ionex(IonexCenter::Code, false, date)?);
        out.push(legacy_ionex(date)?);
        out.push(vmf3_site(date));
        out.push(legacy_vmf1_site(date));
        Ok(())
    };
    let mut out = Vec::new();
    match name {
        "core" => {
            out.extend([de("de440s")?, leap_seconds(), finals_all(), c04(C04Series::C20), gpt3_grid(true)]);
        }
        "legacy-de" => out.extend([de("de405")?, de("de421")?, de("de430")?]),
        "mex-gr035" => {
            let mex = mission("MEX")?;
            for spk in
                ["ORMM_T19_131201000000_01033.BSP", "MEX_ROB_130101_131231_001.BSP", "MAR097_030101_300101_V0001.BSP"]
            {
                out.push(kernel(mex, &format!("spk/{spk}"))?);
            }
            out.push(mars_satellites());
            // Yamaguchi, Cebreros and Malargue are not in the site files: the grid and its heights
            out.push(vmf3_orography(false));
            for date in [day(2013, 12, 28), day(2013, 12, 29)] {
                media(&mut out, date)?;
                for hour in [0, 6, 12, 18] {
                    out.push(vmf3_grid(date, hour, false)?);
                }
            }
            // GR035 ends after 18 UT on the 29th. Its final interval needs the next midnight
            // in both the site files and the grid, or an offline run would switch to GPT3.
            let next = day(2013, 12, 30);
            out.extend([vmf3_site(next), legacy_vmf1_site(next), vmf3_grid(next, 0, false)?]);
            // two-way X-band Doppler, level 2: New Norcia (IFMS 1), then DSS-63 and DSS-14
            for (volume, dir, stem) in [
                ("mexmrs_3619", "ifms/dp1", "m32icl1l02_d1x_133621819_00"),
                ("mexmrs_3619", "ifms/dp1", "m32icl1l02_d1x_133621904_00"),
                ("mexmrs_3624", "ifms/dp1", "m32icl1l02_d1x_133630120_00"),
                ("mexmrs_3624", "ifms/dp1", "m32icl1l02_d1x_133630203_00"),
                ("mexmrs_3624", "ifms/dp1", "m32icl1l02_d1x_133631902_00"),
                ("mexmrs_3648", "dsn/dpx", "m63odfxl02_dpx_133630348_00"),
                ("mexmrs_3649", "dsn/dpx", "m14odfxl02_dpx_133631130_00"),
            ] {
                for ext in ["tab", "lbl"] {
                    out.push(mars_l2_file("ext4", volume, &format!("closed_loop/{dir}/{stem}.{ext}")));
                }
            }
            out.extend([c04(C04Series::LegacyC08), c04(C04Series::LegacyC14)]);
        }
        "vex-em081" => {
            let vex = mission("VEX")?;
            for spk in [
                "ORVV_T19_100801000000_00320.BSP",
                "ORVV_T19_100901000000_00327.BSP",
                "ORVV_T19_110301000000_00357.BSP",
            ] {
                out.push(kernel(vex, &format!("spk/{spk}"))?);
            }
            for date in [day(2010, 8, 23), day(2010, 9, 20), day(2011, 3, 28)] {
                media(&mut out, date)?;
            }
            out.extend([c04(C04Series::LegacyC05), c04(C04Series::LegacyC08), c04(C04Series::LegacyC14)]);
        }
        "vgosdb" => {
            for session in [
                "20110325-i11084",
                "20110328-i11087",
                "20110328-r1476",
                "20131229-i13363",
                "20131230-r1618",
                "20261109-r11285",
                "20261120-i26324",
            ] {
                out.push(vgosdb(session)?);
            }
        }
        "plan" => out.extend([major_bodies(), rfc(), planner_stations(), finals_all()]),
        _ => return Err(Error::Missing(format!("pack {name:?} (known: {PACKS:?})"))),
    }
    Ok(out)
}

/// Every resource of the packs that goes stale (it has a `max_age`), once each: what
/// `doppio data update` fetches again when the store holds an old copy.
// ponytail: the packs are the registry. Two resources with a max age are in no pack and nothing
// in doppio fetches them (finals2000A.daily, the VMF3 file of the running year); orbit listings
// and Horizons coverage probes are looked after by `crate::orbits`. List them here if that changes.
pub fn aging() -> Result<Vec<Resource>> {
    let mut out: Vec<Resource> = Vec::new();
    for name in PACKS {
        for r in pack(name)? {
            if r.max_age.is_some() && out.iter().all(|o| o.path != r.path) {
                out.push(r);
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::resource::Kind;

    #[test]
    fn packs_are_well_formed() {
        let mut sizes = Vec::new();
        for name in PACKS {
            let resources = pack(name).unwrap();
            let mut paths: Vec<&str> = resources.iter().map(|r| r.path.as_str()).collect();
            paths.sort();
            paths.dedup();
            assert_eq!(paths.len(), resources.len(), "{name}: duplicate cache paths");
            for r in &resources {
                r.validate().unwrap();
                assert!(r.urls.iter().all(|u| u.starts_with("https://") || u.starts_with("ftp://")), "{r:?}");
                // the declared kind and inflation must agree with the file name
                let lower = r.path.to_ascii_lowercase();
                let ext = lower.rsplit('.').next().unwrap();
                let (kind, inflate) = match ext {
                    "bsp" => (Kind::Daf, false),
                    "z" => (Kind::Compress, true),
                    "gz" => (Kind::Gzip, true),
                    "tgz" => (Kind::Gzip, false),
                    _ => (Kind::Text, false),
                };
                assert_eq!((r.kind, r.inflate), (kind, inflate), "{name}: {}", r.path);
            }
            sizes.push(resources.len());
        }
        assert_eq!(sizes, [5, 3, 40, 18, 7, 4]);
        let end = Epoch::<Utc>::from_ymd(2013, 12, 30, 0.0);
        let mex = pack("mex-gr035").unwrap();
        for r in [vmf3_site(end), legacy_vmf1_site(end), vmf3_grid(end, 0, false).unwrap()] {
            assert!(mex.iter().any(|x| x.path == r.path), "missing closing epoch in {}", r.path);
        }
        assert!(pack("everything").is_err());
        // the time-varying members of the core pack, and only those, have a max age
        let aging: Vec<String> =
            pack("core").unwrap().into_iter().filter(|r| r.max_age.is_some()).map(|r| r.path).collect();
        assert_eq!(aging, ["time/leap-seconds.list", "eop/finals2000A.all", "eop/eopc04.1962-now"]);
        // every file of a pack that goes stale, once (finals2000A is in `core` and in `plan`)
        let paths: Vec<String> = super::aging().unwrap().into_iter().map(|r| r.path).collect();
        let plan = ["horizons/major_bodies.txt", "catalogs/planobs_stations_catalog.inp"];
        assert_eq!(paths, [&aging[..], &plan.map(String::from)].concat());
    }
}
