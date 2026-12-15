//! Propagation-media products by date: IONEX global ionosphere maps and the TU Wien troposphere
//! products (VMF3, GPT3). No source here needs a login. URLs answered on 2026-11-21 (see
//! `tests/live.rs`).
//!
//! Providers and what they ask of users (the full lines are in `REFERENCES.md` at the root of the
//! repository): the ionosphere maps of CODE are a product of the Astronomical Institute of the
//! University of Bern (Dach et al., "CODE final product series for the IGS"); the combined maps
//! are a product of the IGS (Johnston, Riddell & Hausler 2017); VMF3, its gradients (GRAD), VMF1
//! and GPT3 come from the VMF Data Server of TU Wien (Landskron & Boehm 2018, J. Geod. 92, 349
//! and 1387; Boehm, Werl & Schuh 2006, J. Geophys. Res. 111, doi:10.1029/2005JB003629), which
//! asks to be cited and to acknowledge the ECMWF.

use doppio_core::time::mjd_from_ymd;
use doppio_core::{Epoch, Error, Result, Utc};

use crate::resource::{Kind, Resource};
use crate::store::{now_unix, unix_ymd};

const AIUB: &str = "https://download.aiub.unibe.ch/CODE";
/// ESA GNSS Science Support Centre: the only open full mirror of the IGS ionosphere tree, and
/// only over anonymous FTP (CDDIS needs an Earthdata login, IGN was down on 2026-11-21).
const GSSC: &str = "ftp://gssc.esa.int/gnss/products/ionex";
const VMF: &str = "https://vmf.geo.tuwien.ac.at";

/// Who made the global ionosphere map.
// ponytail: CODE and IGS only (the default and the legacy product). JPL, ESA and UPC maps are
// on the same GSSC tree, each with its own date of switching to long names: add them here,
// with those dates, when someone wants to compare centres.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IonexCenter {
    /// CODE (AIUB Bern): the default. Hourly maps in recent years, two-hourly in 2013.
    Code,
    /// The IGS combination: two-hourly maps. This is what pypride used (see [`legacy_ionex`]).
    Igs,
}

/// The daily IONEX file of `center` for the UTC day of `day`: the final product, or the rapid
/// one (available a day later instead of one to two weeks). Inflated after download.
///
/// File names changed with GPS week 2238: `codgDDD0.YYi.Z` (Unix compress) until 2022-11-26,
/// `COD0OPSFIN_YYYYDDD0000_01D_01H_GIM.INX.gz` after. The IGS final kept its short name on the
/// GSSC mirror until 2023-01-31. The GSSC mirror has holes in 2025-2026 (no IGS or CODE final
/// on 2025-04-10, 2026-07-19, 2026-10-27, for instance): a missing day is a download error,
/// never an empty map.
pub fn ionex(center: IonexCenter, rapid: bool, day: Epoch<Utc>) -> Result<Resource> {
    let (year, ..) = day.ymd();
    let (doy, mjd) = (day.day_of_year(), day.day());
    if year < 1998 {
        return Err(Error::out_of_range("IONEX", format!("no global ionosphere maps before 1998 ({day})")));
    }
    let long_names_from = match (center, rapid) {
        (IonexCenter::Igs, false) => mjd_from_ymd(2023, 2, 1),
        _ => mjd_from_ymd(2022, 11, 27),
    };
    let gssc_dir = format!("{GSSC}/{year}/{doy:03}");
    if mjd < long_names_from {
        let prefix = match (center, rapid) {
            (IonexCenter::Code, false) => "codg",
            (IonexCenter::Code, true) => "corg",
            (IonexCenter::Igs, false) => "igsg",
            (IonexCenter::Igs, true) => "igrg",
        };
        let name = format!("{prefix}{doy:03}0.{:02}i.Z", year % 100);
        let gssc = format!("{gssc_dir}/{name}");
        let urls = match (center, rapid) {
            // AIUB spells the same file in upper case
            (IonexCenter::Code, false) => vec![format!("{AIUB}/{year}/{}", name.to_uppercase()), gssc],
            _ => vec![gssc],
        };
        return Ok(Resource {
            urls,
            path: format!("ionex/{year}/{name}"),
            kind: Kind::Compress,
            inflate: true,
            max_age: None,
        });
    }
    let (ac, sampling) = match center {
        IonexCenter::Code => ("COD", "01H"),
        IonexCenter::Igs => ("IGS", "02H"),
    };
    let latency = if rapid { "RAP" } else { "FIN" };
    let name = format!("{ac}0OPS{latency}_{year}{doy:03}0000_01D_{sampling}_GIM.INX.gz");
    let gssc = format!("{gssc_dir}/{name}");
    let urls = match (center, rapid) {
        (IonexCenter::Code, false) => vec![format!("{AIUB}/{year}/{name}"), gssc],
        // AIUB keeps only the most recent rapid maps, in its top directory
        (IonexCenter::Code, true) => vec![gssc, format!("{AIUB}/{name}")],
        (IonexCenter::Igs, _) => vec![gssc],
    };
    Ok(Resource { urls, path: format!("ionex/{year}/{name}"), kind: Kind::Gzip, inflate: true, max_age: None })
}

/// Legacy: the IONEX product pypride used, the IGS combined final map `igsgDDD0.YYi`
/// (`iono_model = igs` in inp.cfg:56; fetched from the long-closed anonymous CDDIS FTP at
/// vintlib.py:11887-11897). Against the CODE map of the same day (2013-12-28, GR035, 13 common
/// epochs, whole globe): mean +0.65 TECU, rms 1.68 TECU, maximum 10.9 TECU, i.e. 32 ps rms and
/// up to 208 ps of zenith group delay at 8.4 GHz, 13 times that at 2.3 GHz (quantified in
/// `tests/legacy.rs`).
pub fn legacy_ionex(day: Epoch<Utc>) -> Result<Resource> {
    ionex(IonexCenter::Igs, false, day)
}

fn year_doy(day: Epoch<Utc>) -> (i32, u32) {
    (day.ymd().0, day.day_of_year())
}

fn vmf(url_path: String, cache: String) -> Resource {
    Resource::new(format!("{VMF}{url_path}"), cache, Kind::Text)
}

/// VMF3 site-wise coefficients for the IVS/VLBI station list, operational series (2008 on):
/// `station mjd a_h a_w zhd[m] zwd[m] p[hPa] T[degC] e[hPa]` at 0, 6, 12, 18 UT of the UTC day.
/// ESTRACK and several EVN stations are not in the list: use [`vmf3_grid`] for those.
pub fn vmf3_site(day: Epoch<Utc>) -> Resource {
    let (year, doy) = year_doy(day);
    vmf(
        format!("/trop_products/VLBI/VMF3/VMF3_OP/daily/{year}/{year}{doy:03}.vmf3_r"),
        format!("vmf3/site/{year}/{year}{doy:03}.vmf3_r"),
    )
}

/// The same records with the horizontal gradients of the GRAD model appended (`Gn_h Ge_h Gn_w
/// Ge_w` [mm], for the Chen & Herring gradient mapping; Landskron & Boehm 2018, J. Geod. 92,
/// 1387): TU Wien's site-wise V3GR product, operational series (2008 on).
pub fn v3gr_site(day: Epoch<Utc>) -> Resource {
    let (year, doy) = year_doy(day);
    vmf(
        format!("/trop_products/VLBI/V3GR/V3GR_OP/daily/{year}/{year}{doy:03}.v3gr_r"),
        format!("vmf3/v3gr/{year}/{year}{doy:03}.v3gr_r"),
    )
}

/// One year of VMF3 site-wise coefficients (27-30 MB): the operational series (2008 on) or,
/// with `reanalysis`, the ERA-Interim one (1980-2019). The file of the running year grows
/// daily, so it is refreshed daily.
pub fn vmf3_site_year(year: i32, reanalysis: bool) -> Resource {
    let series = if reanalysis { "VMF3_EI" } else { "VMF3_OP" };
    let r = vmf(
        format!("/trop_products/VLBI/VMF3/{series}/yearly/y{year}.vmf3_r"),
        format!("vmf3/site/{series}/y{year}.vmf3_r"),
    );
    let (current_year, ..) = unix_ymd(now_unix());
    if year >= current_year && !reanalysis { r.max_age_days(1.0) } else { r }
}

/// VMF3 global grid (`lat lon a_h a_w zhd zwd`) for one epoch: `hour` is 0, 6, 12 or 18 UT;
/// `coarse` selects the 5x5 degree grid (135 kB) instead of 1x1 (3.4 MB). Heights refer to
/// [`vmf3_orography`]. The 1x1 grid is what a station missing from [`vmf3_site`] is read from.
pub fn vmf3_grid(day: Epoch<Utc>, hour: u32, coarse: bool) -> Result<Resource> {
    grid("VMF3", day, hour, if coarse { "5x5" } else { "1x1" })
}

/// The 1x1 degree grid with the gradients of the GRAD model appended (`Gn_h Ge_h Gn_w Ge_w`
/// [mm], 5.5 MB): the gridded V3GR product, for a station missing from [`v3gr_site`].
pub fn v3gr_grid(day: Epoch<Utc>, hour: u32) -> Result<Resource> {
    grid("V3GR", day, hour, "1x1")
}

fn grid(product: &str, day: Epoch<Utc>, hour: u32, res: &str) -> Result<Resource> {
    if ![0, 6, 12, 18].contains(&hour) {
        return Err(Error::out_of_range("VMF3 grid epoch", format!("{hour} h is not 0, 6, 12 or 18")));
    }
    let (year, month, dom) = day.ymd();
    let name = format!("{product}_{year}{month:02}{dom:02}.H{hour:02}");
    let dir = if product == "VMF3" { "vmf3" } else { "vmf3/v3gr" };
    Ok(vmf(
        format!("/trop_products/GRID/{res}/{product}/{product}_OP/{year}/{name}"),
        format!("{dir}/grid{res}/{year}/{name}"),
    ))
}

/// Ellipsoidal heights of the VMF3 grid points (needed to reduce zhd/zwd to the station height).
pub fn vmf3_orography(coarse: bool) -> Resource {
    let name = if coarse { "orography_ell_5x5" } else { "orography_ell_1x1" };
    vmf(format!("/station_coord_files/{name}"), format!("vmf3/{name}"))
}

/// The GPT3 empirical grid (TU Wien; Landskron & Boehm 2018, J. Geod. 92, 349): `coarse` is
/// 5 degrees (1.1 MB), else 1 degree (28.6 MB). The 5-degree grid ships inside doppio
/// ([`crate::bundled`]): the store unpacks it instead of downloading it.
pub fn gpt3_grid(coarse: bool) -> Resource {
    let name = if coarse { "gpt3_5.grd" } else { "gpt3_1.grd" };
    vmf(format!("/codes/{name}"), format!("vmf3/{name}"))
}

/// Legacy: VMF1 site-wise coefficients (TU Wien; Boehm, Werl & Schuh 2006), what pypride's
/// `tropo_wien` path read
/// (vintlib.py:11811-11820, from the dead host ggosatm.hg.tuwien.ac.at). The size of VMF1 versus
/// VMF3 is a property of the mapping functions and is quantified in doppio-media.
pub fn legacy_vmf1_site(day: Epoch<Utc>) -> Resource {
    let (year, doy) = year_doy(day);
    vmf(
        format!("/trop_products/VLBI/VMF1/VMF1_OP/daily/{year}/{year}{doy:03}.vmf1_r"),
        format!("vmf1/site/{year}/{year}{doy:03}.vmf1_r"),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn name(center: IonexCenter, rapid: bool, y: i32, m: u32, d: u32) -> String {
        let r = ionex(center, rapid, Epoch::from_ymd(y, m, d, 0.0)).unwrap();
        assert!(r.inflate && r.validate().is_ok());
        r.urls.join(" ")
    }

    /// Expected names are the ones listed by the servers on 2026-11-21 for these very days.
    #[test]
    fn ionex_names_across_the_2022_switch() {
        use IonexCenter::*;
        assert_eq!(
            name(Code, false, 2013, 12, 28),
            "https://download.aiub.unibe.ch/CODE/2013/CODG3620.13I.Z \
             ftp://gssc.esa.int/gnss/products/ionex/2013/362/codg3620.13i.Z"
        );
        assert!(name(Igs, false, 2013, 12, 28).ends_with("/2013/362/igsg3620.13i.Z"));
        assert!(name(Igs, true, 2013, 12, 28).ends_with("/2013/362/igrg3620.13i.Z"));
        assert!(name(Code, true, 2013, 12, 28).ends_with("/2013/362/corg3620.13i.Z"));
        // 2022-11-26 is day 330, the last with short names; day 331 is the first with long ones
        assert!(name(Code, false, 2022, 11, 26).contains("/CODE/2022/CODG3300.22I.Z"));
        assert!(name(Code, false, 2022, 11, 27).contains("/CODE/2022/COD0OPSFIN_20223310000_01D_01H_GIM.INX.gz"));
        assert!(name(Igs, true, 2022, 11, 27).ends_with("/2022/331/IGS0OPSRAP_20223310000_01D_02H_GIM.INX.gz"));
        // the IGS final kept its short name until the end of January 2023
        assert!(name(Igs, false, 2023, 1, 1).ends_with("/2023/001/igsg0010.23i.Z"));
        assert!(name(Igs, false, 2023, 2, 1).ends_with("/2023/032/IGS0OPSFIN_20230320000_01D_02H_GIM.INX.gz"));
        assert!(name(Code, true, 2026, 11, 20).ends_with("/CODE/COD0OPSRAP_20263240000_01D_01H_GIM.INX.gz"));
        assert!(ionex(Code, false, Epoch::from_ymd(1997, 6, 1, 0.0)).is_err());
        // leap year: 2012-12-31 is day 366
        assert!(name(Code, false, 2012, 12, 31).contains("CODG3660.12I.Z"));
    }

    #[test]
    fn vmf_names() {
        let day = Epoch::from_ymd(2013, 12, 29, 3600.0);
        assert!(vmf3_site(day).urls[0].ends_with("/VMF3_OP/daily/2013/2013363.vmf3_r"));
        assert!(v3gr_site(day).urls[0].ends_with("/VLBI/V3GR/V3GR_OP/daily/2013/2013363.v3gr_r"));
        assert!(legacy_vmf1_site(day).urls[0].ends_with("/VMF1_OP/daily/2013/2013363.vmf1_r"));
        assert!(vmf3_grid(day, 6, true).unwrap().urls[0].ends_with("/GRID/5x5/VMF3/VMF3_OP/2013/VMF3_20131229.H06"));
        assert!(vmf3_grid(day, 5, true).is_err());
        let gradients = v3gr_grid(day, 18).unwrap();
        assert!(gradients.urls[0].ends_with("/GRID/1x1/V3GR/V3GR_OP/2013/V3GR_20131229.H18"));
        assert_eq!(gradients.path, "vmf3/v3gr/grid1x1/2013/V3GR_20131229.H18");
        assert_eq!(vmf3_site_year(2999, false).max_age.map(|d| d.as_secs()), Some(86_400));
        assert_eq!(vmf3_site_year(2013, false).max_age, None);
        assert!(vmf3_site_year(2013, true).urls[0].ends_with("/VMF3_EI/yearly/y2013.vmf3_r"));
    }
}
