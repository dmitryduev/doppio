//! What an observation planner needs to know about an antenna beyond its position: dish
//! diameter, networks, mount, axis limits, slew rates, horizon mask and sensitivity (SEFD) per
//! band. Read from the station catalogue of the EVN Observation Planner (`vlbiplanobs`,
//! B. Marcote, JIVE; `stations_catalog.inp`, an INI file whose mount and slew fields follow the
//! conventions of the NRAO SCHED station catalogue). That file is GPL-3 and is not part of
//! doppio: `doppio_data::catalogs::planner_stations` fetches it into the data store.
//!
//! [`StationInfo`] sits next to [`crate::Station`] rather than inside it: the geodetic catalogue is
//! embedded and complete, this one is optional, external and covers the astronomical networks
//! only. [`join`] brings the two together.

use doppio_core::constants::{C, DEG};
use doppio_core::{Error, Result, Vec3};

use crate::station::Mount;

/// System temperature [K] and aperture efficiency assumed by [`StationInfo::sefd`] when the
/// catalogue has no value: round numbers for a cooled centimetre receiver on a Cassegrain dish.
/// With them a 32-m dish gets 343 Jy (catalogue values at 3.6 cm: Medicina 320, Noto 770,
/// Torun 250) and a 25-m dish 563 Jy; cryogenic deep-space dishes do 2 to 4 times better.
pub const ESTIMATE_TSYS: f64 = 50.0;
pub const ESTIMATE_EFFICIENCY: f64 = 0.5;

/// Boltzmann constant [J/K] (exact, SI 2019).
const K_B: f64 = 1.380_649e-23;
/// A tabulated band answers for a frequency whose wavelength is within this fraction of its own.
const BAND_TOLERANCE: f64 = 0.15;
/// [`join`]: an entry listed this close [m] to a station is that antenna; within the second
/// distance it is at least the same site.
const SAME_ANTENNA: f64 = 10.0;
const SAME_SITE: f64 = 5e3;

/// System equivalent flux density [Jy] of a dish of `diameter` [m]: `2 k Tsys / (eta A)`.
pub fn sefd_from_diameter(diameter: f64, tsys: f64, efficiency: f64) -> f64 {
    let area = std::f64::consts::PI * diameter * diameter / 4.0;
    2.0 * K_B * tsys / (efficiency * area) * 1e26
}

/// A system equivalent flux density and where it comes from.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sefd {
    pub jy: f64,
    /// Not a catalogue value: computed from the dish diameter with [`ESTIMATE_TSYS`] and
    /// [`ESTIMATE_EFFICIENCY`]. Says nothing about whether the antenna has a receiver there.
    pub estimated: bool,
}

/// Planning metadata of one antenna. Angles in rad, rates in rad/s, lengths in m; a field the
/// catalogue does not give is `None` / empty.
#[derive(Clone, Debug, PartialEq)]
pub struct StationInfo {
    /// Catalogue key (`Effelsberg`) and descriptive name.
    pub name: String,
    pub full_name: String,
    /// Station name in NRAO SCHED schedules and VEX files, upper case (`EFLSBERG`).
    pub sched_name: String,
    /// Station code used in schedules (`Ef`): EVN conventions, not always the IVS code.
    pub code: String,
    /// Networks the antenna observes with (`EVN`, `VLBA`, `LBA`, `KVN`, `VERA`, `EAVN`, `GMVA`,
    /// `EHT`, `eMERLIN`, ...), as listed.
    pub networks: Vec<String>,
    pub country: String,
    /// Dish size as written (`100 m`, `27 x 25 m`, `38x25 m`) and, for a single round dish,
    /// its diameter.
    pub diameter_text: String,
    pub diameter: Option<f64>,
    /// ITRF position [m] as listed (some are approximate): only used to identify the antenna.
    pub position: Vec3,
    pub mount: Option<Mount>,
    /// Travel of the first axis: azimuth (cable wrap, may exceed a turn) for an azimuth-elevation
    /// mount, hour angle for an equatorial one.
    pub axis1_limits: Option<(f64, f64)>,
    /// Travel of the second axis: elevation, or declination for an equatorial mount.
    pub axis2_limits: Option<(f64, f64)>,
    /// Slew rates of the two axes.
    pub axis1_rate: Option<f64>,
    pub axis2_rate: Option<f64>,
    /// Horizon mask: (azimuth, lowest usable elevation), ascending in azimuth; empty if none.
    pub horizon: Vec<(f64, f64)>,
    pub decommissioned: bool,
    /// (wavelength [m], SEFD [Jy]) per receiver band, as listed.
    pub sefds: Vec<(f64, f64)>,
}

impl StationInfo {
    /// The catalogue SEFD of the receiver band that `frequency` [Hz] falls in (the nearest
    /// tabulated wavelength, if within 15 %).
    pub fn tabulated_sefd(&self, frequency: f64) -> Option<f64> {
        let wavelength = C / frequency;
        let off = |w: f64| (w / wavelength - 1.0).abs();
        let nearest = self.sefds.iter().min_by(|a, b| off(a.0).total_cmp(&off(b.0)))?;
        (off(nearest.0) <= BAND_TOLERANCE).then_some(nearest.1)
    }

    /// SEFD at `frequency` [Hz]: the catalogue value, else an estimate from the dish diameter
    /// flagged as such, else `None`. Mind that a catalogue listing other bands but not this one
    /// usually means the antenna has no receiver there.
    pub fn sefd(&self, frequency: f64) -> Option<Sefd> {
        match self.tabulated_sefd(frequency) {
            Some(jy) => Some(Sefd { jy, estimated: false }),
            None => {
                let jy = sefd_from_diameter(self.diameter?, ESTIMATE_TSYS, ESTIMATE_EFFICIENCY);
                Some(Sefd { jy, estimated: true })
            }
        }
    }

    /// Elevation limits of an azimuth-elevation mount (`None` for other mounts: an equatorial
    /// antenna is limited in hour angle and declination, see the axis limits).
    pub fn elevation_limits(&self) -> Option<(f64, f64)> {
        self.axis2_limits.filter(|_| self.mount == Some(Mount::AzEl))
    }
}

/// Parse the planner's `stations_catalog.inp`: INI sections, one per antenna, with the keys
/// `station`, `sched_name`, `code`, `networks`, `country`, `diameter`, `position` (x, y, z in
/// m), and optionally `mount` (`ALTAZ`, `EQUAT`, `XYNS`, `XYEW`), `ax1lim` / `ax2lim` (degrees;
/// hours for the hour-angle axis of an equatorial mount), `ax1rate` / `ax2rate` (degrees per
/// minute), `horizon_az` / `horizon_el` (degrees), `decommissioned` and `sefd_<wavelength in
/// cm>` (Jy). Other keys are ignored.
pub fn parse(text: &str) -> Result<Vec<StationInfo>> {
    let what = "planner station catalogue";
    let mut out: Vec<StationInfo> = Vec::new();
    // values that need the mount, which may come after them
    let mut raw: Vec<[Option<Vec<f64>>; 6]> = Vec::new();
    for line in text.lines().map(str::trim).filter(|l| !l.is_empty() && !l.starts_with(['#', ';'])) {
        let bad = || Error::parse(what, line);
        if let Some(name) = line.strip_prefix('[').and_then(|l| l.strip_suffix(']')) {
            out.push(StationInfo {
                name: name.trim().to_string(),
                full_name: String::new(),
                sched_name: String::new(),
                code: String::new(),
                networks: Vec::new(),
                country: String::new(),
                diameter_text: String::new(),
                diameter: None,
                position: Vec3::ZERO,
                mount: None,
                axis1_limits: None,
                axis2_limits: None,
                axis1_rate: None,
                axis2_rate: None,
                horizon: Vec::new(),
                decommissioned: false,
                sefds: Vec::new(),
            });
            raw.push(Default::default());
            continue;
        }
        let (Some((key, value)), Some(st), Some(raw)) = (line.split_once('='), out.last_mut(), raw.last_mut()) else {
            return Err(bad());
        };
        let (key, value) = (key.trim().to_ascii_lowercase(), value.trim());
        let numbers =
            || value.split(',').map(|v| v.trim().parse::<f64>().map_err(|_| bad())).collect::<Result<Vec<_>>>();
        match key.as_str() {
            "station" => st.full_name = value.to_string(),
            "sched_name" => st.sched_name = value.to_ascii_uppercase(),
            "code" => st.code = value.to_string(),
            "country" => st.country = value.to_string(),
            "networks" => {
                st.networks = value.split(',').map(str::trim).filter(|n| !n.is_empty()).map(str::to_string).collect()
            }
            "diameter" => {
                st.diameter_text = value.to_string();
                // "100 m" is a dish; "27 x 25 m", "38x25 m", "32/16 m" are not one diameter
                st.diameter = value.strip_suffix('m').and_then(|v| v.trim().parse().ok());
            }
            "position" => match numbers()?[..] {
                [x, y, z] => st.position = Vec3::new(x, y, z),
                _ => return Err(bad()),
            },
            "mount" => {
                st.mount = Some(match value.to_ascii_uppercase().as_str() {
                    "ALTAZ" => Mount::AzEl,
                    "EQUAT" => Mount::Equatorial,
                    "XYNS" => Mount::XyNorth,
                    "XYEW" => Mount::XyEast,
                    _ => return Err(bad()),
                })
            }
            "decommissioned" => st.decommissioned = value.eq_ignore_ascii_case("yes"),
            "ax1lim" | "ax2lim" | "ax1rate" | "ax2rate" | "horizon_az" | "horizon_el" => {
                let slot = ["ax1lim", "ax2lim", "ax1rate", "ax2rate", "horizon_az", "horizon_el"];
                raw[slot.iter().position(|s| *s == key).unwrap_or(0)] = Some(numbers()?);
            }
            _ => {
                if let Some(cm) = key.strip_prefix("sefd_") {
                    // "3.6" cm -> 0.036 m, parsed as written so that the wavelength is the nearest double
                    let metres: f64 = format!("{cm}e-2").parse().map_err(|_| bad())?;
                    st.sefds.push((metres, value.parse().map_err(|_| bad())?));
                }
            }
        }
    }
    for (st, raw) in out.iter_mut().zip(raw) {
        let bad = |field: &str| Error::parse(what, format!("[{}] {field}", st.name));
        let [lim1, lim2, rate1, rate2, az, el] = raw;
        let pair = |v: Option<Vec<f64>>, unit: f64, field: &str| match v.as_deref() {
            None => Ok(None),
            // SCHED lists several travel regions for some mounts: the outer bounds are kept
            Some(&[a, .., b]) => Ok(Some((a * unit, b * unit))),
            Some(_) => Err(bad(field)),
        };
        let rate = |v: Option<Vec<f64>>, field: &str| match v.as_deref() {
            None => Ok(None),
            Some(&[r]) => Ok(Some(r * DEG / 60.0)),
            Some(_) => Err(bad(field)),
        };
        // the hour-angle axis of an equatorial mount is given in hours
        let unit1 = if st.mount == Some(Mount::Equatorial) { 15.0 * DEG } else { DEG };
        st.axis1_limits = pair(lim1, unit1, "ax1lim")?;
        st.axis2_limits = pair(lim2, DEG, "ax2lim")?;
        st.axis1_rate = rate(rate1, "ax1rate")?;
        st.axis2_rate = rate(rate2, "ax2rate")?;
        let (az, el) = (az.unwrap_or_default(), el.unwrap_or_default());
        if az.len() != el.len() {
            return Err(bad("horizon_az and horizon_el differ in length"));
        }
        st.horizon = az.iter().zip(&el).map(|(a, e)| (a * DEG, e * DEG)).collect();
        if st.sched_name.is_empty() || st.position == Vec3::ZERO {
            return Err(bad("no sched_name or position"));
        }
    }
    if out.is_empty() {
        return Err(Error::parse(what, "no stations"));
    }
    Ok(out)
}

/// Join the planning entries to a station catalogue: for each station (in the order of
/// `catalog.stations()`) the entry that describes it, or `None`.
///
/// An entry belongs to the station whose name or alias is its SCHED name, if that station lies
/// within 5 km of the listed position (the same site: several listed positions are approximate),
/// else to the station within 10 m of the listed position. SCHED's extra pads cannot displace a
/// builtin match. Where both name and position exist and differ, the dish
/// diameter decides (that of the entry against [`crate::catalog::dish_diameters`], within 10 %).
/// In a tie, a position within 10 m outweighs a more distant alias. A conflict with a canonical
/// name stays unresolved. In the catalogue of 2026-11-22 the diameter
/// settles three entries: Wettzell (the 20-m dish, listed at the position of the 13-m WETTZ13N),
/// Robledo 70 (listed at DSS65) and Tsukuba (the 32-m TSUKUB32; the station that schedules call
/// TSUKUBA is a 5-m dish 319 m away). Catalogue keys such as `Kashima` or `Yebes` are labels, not
/// station names, and are not used. The same antenna catalogued under a second name (within a
/// metre) shares the entry; of two entries for one station the first wins (the single dish
/// before the phased array). Station positions are those of the latest solution at its epoch.
pub fn join<'a>(infos: &'a [StationInfo], catalog: &crate::StationCatalog) -> Vec<Option<&'a StationInfo>> {
    let stations = catalog.stations();
    let pos: Vec<Option<Vec3>> = stations.iter().map(|st| st.solutions.last().map(|s| s.pos)).collect();
    let sched = |k: usize| stations[k].provenance.starts_with(crate::sched::PROVENANCE);
    let dishes = crate::catalog::dish_diameters().unwrap_or_default();
    let mut out = vec![None; stations.len()];
    for info in infos {
        let dist = |k: usize| pos[k].map_or(f64::INFINITY, |p| (info.position - p).norm());
        let by_position = (0..stations.len())
            .filter(|&k| dist(k) <= SAME_ANTENNA)
            .min_by(|&a, &b| sched(a).cmp(&sched(b)).then_with(|| dist(a).total_cmp(&dist(b))));
        let named = catalog.get(&info.sched_name).ok().and_then(|st| stations.iter().position(|s| s.name == st.name));
        let by_name = named.filter(|&k| dist(k) <= SAME_SITE);
        let same_dish = |k: usize| {
            let dish = dishes.iter().find(|d| d.0 == stations[k].name).map(|d| d.1);
            matches!((info.diameter, dish), (Some(a), Some(b)) if (a / b - 1.0).abs() < 0.1)
        };
        let target = match (by_name, by_position) {
            // The planner lists Westerbork at pad RT0 and VLA1 at the array centre. The extra
            // pad keys from SCHED must not take away the arrays' observing capabilities.
            (Some(n), Some(p)) if sched(n) != sched(p) => {
                if sched(n) {
                    p
                } else {
                    n
                }
            }
            (Some(n), Some(p)) if n == p || dist(n) <= SAME_ANTENNA => p,
            (Some(n), Some(p)) => match (same_dish(n), same_dish(p)) {
                (true, false) => n,
                (false, true) => p,
                // ASKAP is an alias for pad 32 in SCHED, but the planner describes pad 29.
                _ if !stations[n].name.eq_ignore_ascii_case(&info.sched_name) => p,
                _ => continue,
            },
            (Some(k), None) | (None, Some(k)) => k,
            (None, None) => continue,
        };
        let same = |k: usize| matches!((pos[k], pos[target]), (Some(a), Some(b)) if (a - b).norm() <= 1.0);
        (0..stations.len()).filter(|&k| k == target || same(k)).for_each(|k| {
            out[k].get_or_insert(info);
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::StationCatalog;

    /// A made-up catalogue in the planner's format, with made-up properties. The positions are
    /// filled in by the test: next to two stations of the built-in catalogue, for `find`.
    const SAMPLE: &str = "\
# synthetic test input, not catalogue data
[Testdish]
station = Test dish (32 m)
sched_name = medicina
code = Td
networks = EVN, GMVA
country = Nowhere
diameter = 32 m
position = {near MEDICINA}
real_time = yes
sefd_18 = 600.0
sefd_3.6 = 320
mount = ALTAZ
ax1lim = -90, 450
ax2lim = 5, 88.5
ax1rate = 48
ax2rate = 30
ax1acc = 0.4
horizon_az = 0, 180, 360
horizon_el = 5, 10, 5

[Polar pair]
station = Test array
sched_name = wstrbork
code = Tp
networks =
country = Nowhere
diameter = 14 x 25 m
position = {near WSTRBORK}
decommissioned = yes
mount = EQUAT
ax1lim = -6.0,6.0
ax2lim = -38,90
ax1rate = 18
";

    #[test]
    fn planner_catalogue() {
        let cat = StationCatalog::builtin().unwrap();
        // 5 m from Medicina; 1 km from Westerbork (found by its SCHED name only)
        let near = |name: &str, dx: f64| {
            let p = cat.get(name).unwrap().solutions.last().unwrap().pos;
            format!("{}, {}, {}", p.x + dx, p.y, p.z)
        };
        let text = SAMPLE.replace("{near WSTRBORK}", &near("WSTRBORK", 1000.0));
        let infos = parse(&text.replace("{near MEDICINA}", &near("MEDICINA", 5.0))).unwrap();
        assert_eq!(infos.len(), 2);
        let t = &infos[0];
        assert_eq!((t.name.as_str(), t.sched_name.as_str(), t.code.as_str()), ("Testdish", "MEDICINA", "Td"));
        assert_eq!(t.networks, ["EVN", "GMVA"]);
        assert_eq!((t.diameter, t.mount), (Some(32.0), Some(Mount::AzEl)));
        assert_eq!(t.axis1_limits, Some((-90.0 * DEG, 450.0 * DEG)));
        assert_eq!(t.elevation_limits(), Some((5.0 * DEG, 88.5 * DEG)));
        assert_eq!((t.axis1_rate, t.axis2_rate), (Some(48.0 * DEG / 60.0), Some(30.0 * DEG / 60.0)));
        assert_eq!(t.horizon, [(0.0, 5.0 * DEG), (180.0 * DEG, 10.0 * DEG), (360.0 * DEG, 5.0 * DEG)]);
        assert_eq!(t.sefds, [(0.18, 600.0), (0.036, 320.0)]);
        // 8.4 GHz is the 3.6-cm receiver, 1.66 GHz the 18-cm one; 32 GHz has none: an estimate
        assert_eq!(t.sefd(8.4e9), Some(Sefd { jy: 320.0, estimated: false }));
        assert_eq!(t.tabulated_sefd(1.66e9), Some(600.0));
        assert_eq!(t.tabulated_sefd(32e9), None);
        let e = t.sefd(32e9).unwrap();
        assert!(e.estimated && (e.jy - 343.3).abs() < 0.1, "{e:?}");
        // 2 k T / (eta A) by hand for a 25-m dish: 2 * 1.380649e-23 * 50 / (0.5 * 490.87 m^2)
        assert!((sefd_from_diameter(25.0, 50.0, 0.5) - 562.5).abs() < 0.1);

        let p = &infos[1];
        assert!(p.networks.is_empty() && p.decommissioned && p.horizon.is_empty());
        // an array is not one diameter: no estimate, and no table either
        assert_eq!((p.diameter_text.as_str(), p.diameter, p.sefd(8.4e9)), ("14 x 25 m", None, None));
        // equatorial: hour angle +-6 h, declination -38..90 deg, no elevation limits
        assert_eq!(p.axis1_limits, Some((-90.0 * DEG, 90.0 * DEG)));
        assert_eq!((p.axis2_limits, p.elevation_limits()), (Some((-38.0 * DEG, 90.0 * DEG)), None));
        assert_eq!((p.axis1_rate, p.axis2_rate), (Some(18.0 * DEG / 60.0), None));

        // joined to the built-in catalogue: by position (5 m from Medicina), by SCHED name at the
        // same site (1 km from Westerbork); every other station has no entry
        let joined = join(&infos, &cat);
        let of = |name: &str| {
            let k = cat.stations().iter().position(|s| s.name == cat.get(name).unwrap().name).unwrap();
            joined[k].map(|i| i.name.as_str())
        };
        assert_eq!((of("MEDICINA"), of("WSTRBORK"), of("ONSALA60")), (Some("Testdish"), Some("Polar pair"), None));
        assert_eq!(joined.iter().flatten().count(), 2);
        // The planner describes the array using the position of an individual pad. Adding the
        // pad must not take the network entry away from the named array.
        let mut expanded = cat.clone();
        let mut pad = *cat.get("WSTRBORK").unwrap().solutions.last().unwrap();
        pad.pos = infos[1].position;
        expanded.insert(crate::Station::new("PAD", pad, crate::sched::PROVENANCE)).unwrap();
        let extra = join(&infos, &expanded);
        assert_eq!(&extra[..joined.len()], &joined);
        assert!(extra.last().unwrap().is_none());
        // an entry named after one antenna of a site but listed at another (the real catalogue
        // lists the 20-m Wettzell dish at the position of the 13-m WETTZ13N): the dish diameter
        // decides, here against both (32 m), so the entry is joined to neither; as a 20-m dish it
        // goes to the station it is named after
        let swapped = text.replace("sched_name = medicina", "sched_name = wettzell");
        let swapped = swapped.replace("{near MEDICINA}", &near("WETTZ13N", 5.0));
        let infos = parse(&swapped).unwrap();
        let joined = join(&infos, &cat);
        assert_eq!(joined.iter().flatten().map(|i| i.name.as_str()).collect::<Vec<_>>(), ["Polar pair"]);
        let infos = parse(&swapped.replace("diameter = 32 m", "diameter = 20 m")).unwrap();
        let joined = join(&infos, &cat);
        let at = |name: &str| cat.stations().iter().position(|s| s.name == name).unwrap();
        assert!(joined[at("WETTZELL")].is_some() && joined[at("WETTZ13N")].is_none());
        assert!(crate::catalog::dish_diameters().unwrap().contains(&("WETTZELL".to_string(), 20.0)));

        assert!(parse("[A]\nsched_name = a\n").is_err()); // no position
        assert!(parse("[A]\nsched_name = a\nposition = 1, 2\n").is_err());
        assert!(parse("stray = 1\n").is_err());
    }
}
