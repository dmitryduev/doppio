//! Readers for L. Petrov's Radio Fundamental Catalogue (astrogeo.org; Petrov and Kovalev 2025,
//! ApJS 276, 38): the station files of a solution
//! (`rfc_*.sta`, `rfc_*.vel`: GETPAR format 1.1; `rfc_*.axof`: station description format) and
//! its source catalogue (`rfc_*_cat.txt`: positions and flux densities, the calibrator list).
//! The RFC covers many astronomical antennas that are not in the ITRF. Which files of release
//! rfc_2026c ship inside doppio, what was changed in them and how the catalogue asks to be cited:
//! `REFERENCES.md` at the root of the repository.
//!
//! Frame warning: an RFC solution realises its own terrestrial frame (no-net-translation/rotation
//! with respect to ITRF2000 for a station subset). rfc_2026c differs from ITRF2020-u2024 by 7 cm
//! in 2014 and 12 cm in 2026 (mostly a Z translation rate of 4.5 mm/yr): never mix raw RFC
//! coordinates with ITRF2020 ones in one experiment. The embedded fallback set is aligned to
//! ITRF2020 (see `tools/oracle/station_build_data.py`).

use std::collections::HashMap;

use doppio_core::constants::MAS;
use doppio_core::{Epoch, Error, Result, Vec3};

use crate::source::{SourceCatalog, parse_dec, parse_ra};
use crate::station::{Mount, Solution, Station, YEAR};

/// `X: <v> -+ <s>  Y: <v> ...  Z: <v> ...` of a GETPAR line -> (x, y, z).
fn xyz(tokens: &[&str], line: &str) -> Result<Vec3> {
    let get = |key: &str| -> Result<f64> {
        let i = tokens.iter().position(|t| *t == key).ok_or_else(|| Error::parse("RFC", line))?;
        tokens.get(i + 1).and_then(|t| t.parse().ok()).ok_or_else(|| Error::parse("RFC", line))
    };
    Ok(Vec3::new(get("X:")?, get("Y:")?, get("Z:")?))
}

/// Parse an RFC station solution: `STA_GCX:` lines of the `.sta` file (positions [mm] at the
/// "Position reference date" of its header) and `STA_GVX:` lines of the `.vel` file [mm/yr].
/// A station without a velocity is an error.
pub fn parse_stations(sta: &str, vel: &str) -> Result<Vec<Station>> {
    let header =
        |key: &str| sta.lines().take_while(|l| l.starts_with('#')).find_map(|l| l.split_once(key).map(|x| x.1.trim()));
    let solution = header("Solution ID:").unwrap_or("RFC");
    let date =
        header("Position reference date:").ok_or_else(|| Error::parse("RFC .sta", "no position reference date"))?;
    // "2000.01.01-00:00:00"
    let epoch = date
        .split_once('-')
        .and_then(|(day, time)| Epoch::parse(&format!("{}T{time}", day.replace('.', "-"))).ok())
        .ok_or_else(|| Error::parse("RFC .sta reference date", date))?;

    let mut vels = HashMap::new();
    for line in vel.lines().filter(|l| l.starts_with("STA_GVX:")) {
        let f: Vec<&str> = line.split_whitespace().collect();
        vels.insert(*f.get(1).ok_or_else(|| Error::parse("RFC .vel", line))?, xyz(&f, line)? * (1e-3 / YEAR));
    }
    let mut out = Vec::new();
    for line in sta.lines().filter(|l| l.starts_with("STA_GCX:")) {
        let f: Vec<&str> = line.split_whitespace().collect();
        let name = *f.get(1).ok_or_else(|| Error::parse("RFC .sta", line))?;
        let vel = *vels.get(name).ok_or_else(|| Error::Missing(format!("RFC velocity of {name}")))?;
        let s = Solution { pos: xyz(&f, line)? * 1e-3, vel, epoch, valid_from: None, valid_until: None };
        out.push(Station::new(name, s, format!("RFC {solution}")));
    }
    if out.is_empty() {
        return Err(Error::parse("RFC .sta", "no STA_GCX records"));
    }
    Ok(out)
}

/// Parse an RFC `.axof` file: (station, mount, adjusted axis offset [m]). GNSS markers are
/// skipped; Nasmyth and beam-waveguide antennas are azimuth-elevation mounts.
pub fn parse_axis_offsets(text: &str) -> Result<Vec<(String, Mount, f64)>> {
    let mut out = Vec::new();
    for line in text.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()) {
        let bad = || Error::parse("RFC .axof", line);
        let f: Vec<&str> = line.split_whitespace().collect();
        let mount = match *f.get(1).ok_or_else(bad)? {
            "GNSS" => continue,
            "AZEL" | "BWG" | "NASM" | "NASP" | "AXEL" => Mount::AzEl,
            "EQUA" => Mount::Equatorial,
            "X-YN" | "X_YN" => Mount::XyNorth,
            "X-YE" | "X_YE" => Mount::XyEast,
            "RICH" => Mount::Richmond,
            _ => return Err(bad()),
        };
        let adjusted: f64 = f.get(3).and_then(|t| t.parse().ok()).ok_or_else(bad)?;
        out.push((f[0].to_string(), mount, adjusted));
    }
    Ok(out)
}

/// Observing band of the RFC flux densities.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Band {
    /// 2.3 GHz
    S,
    /// 4-5 GHz
    C,
    /// 8.4 GHz
    X,
    /// 15 GHz
    U,
    /// 22-24 GHz
    K,
}

impl Band {
    pub const ALL: [Band; 5] = [Band::S, Band::C, Band::X, Band::U, Band::K];
}

/// Median correlated flux density of a source in one band [Jy]; `None` where the catalogue has
/// no estimate.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Flux {
    /// On projected baselines shorter than 1000 km: the total flux density of the compact
    /// structure (integrated over a VLBI image).
    pub total: Option<f64>,
    /// On projected baselines longer than 5000 km: the unresolved part, what a long baseline
    /// can count on.
    pub unresolved: Option<f64>,
}

/// A compact radio source of the RFC: a phase or fringe calibrator candidate.
#[derive(Clone, Debug, PartialEq)]
pub struct Calibrator {
    /// RFC J2000 designator, `J0854+2006`.
    pub name: String,
    /// Common (IVS) name: mostly the B1950 designation (`2357-006`), for some 450 sources a
    /// traditional name (`OJ287`, `3C273B`).
    pub ivs: String,
    /// ICRS right ascension and declination [rad]: RFC, or ICRF3 after [`adopt_icrf3`].
    pub ra: f64,
    pub dec: f64,
    /// RFC formal errors [rad]; that of the right ascension is without the cos(dec) factor,
    /// as in the catalogue.
    pub ra_err: f64,
    pub dec_err: f64,
    /// Observations used in the RFC solution.
    pub nobs: u32,
    /// Flux densities, indexed by `Band as usize` (see [`Calibrator::flux`]).
    pub fluxes: [Flux; 5],
    /// The position is that of ICRF3 S/X ([`adopt_icrf3`]); the errors stay the RFC ones.
    pub icrf3: bool,
}

impl Calibrator {
    pub fn flux(&self, band: Band) -> Flux {
        self.fluxes[band as usize]
    }
    /// ICRS unit vector towards the source.
    pub fn direction(&self) -> Vec3 {
        Vec3::from_lon_lat(self.ra, self.dec)
    }
}

/// Parse the RFC source catalogue (`rfc_*_cat.txt`, "format version of 2024.10.14": fixed
/// columns as in its byte-by-byte description; `-9.99` is "no estimate"). Of the three baseline
/// ranges per band the short one (total) and the long one (unresolved) are kept.
pub fn parse_calibrators(text: &str) -> Result<Vec<Calibrator>> {
    let mut out = Vec::new();
    for line in text.lines().filter(|l| l.starts_with("RFC ")) {
        let bad = || Error::parse("RFC source catalogue", line);
        // 1-based inclusive byte columns of the format description
        let field = |a: usize, b: usize| line.get(a - 1..b).map(str::trim).ok_or_else(bad);
        let num = |a: usize, b: usize| field(a, b)?.parse::<f64>().map_err(|_| bad());
        let jy = |a: usize| Ok::<_, Error>(Some(num(a, a + 5)?).filter(|&v| v > -9.0));
        let mut fluxes = [Flux::default(); 5];
        for (k, flux) in fluxes.iter_mut().enumerate() {
            // S at 105, then every 22 columns: short, middle, long baselines
            let short = 105 + 22 * k;
            *flux = Flux { total: jy(short)?, unresolved: jy(short + 14)? };
        }
        out.push(Calibrator {
            name: field(5, 14)?.to_string(),
            ivs: field(17, 24)?.to_string(),
            ra: parse_ra(field(27, 41)?)?,
            dec: parse_dec(field(43, 57)?)?,
            ra_err: num(60, 65)? * MAS,
            dec_err: num(67, 72)? * MAS,
            nobs: field(83, 89)?.parse().map_err(|_| bad())?,
            fluxes,
            icrf3: false,
        });
    }
    if out.is_empty() {
        return Err(Error::parse("RFC source catalogue", "no source records"));
    }
    Ok(out)
}

/// Keep ICRF3 as the position reference: a calibrator whose common name is an ICRF3 designation
/// and whose RFC position lies within an arcsecond of it (a guard against reused names) takes
/// the ICRF3 position. Returns how many did.
pub fn adopt_icrf3(calibrators: &mut [Calibrator], icrf3: &SourceCatalog) -> usize {
    let mut n = 0;
    for c in calibrators {
        let Ok(s) = icrf3.get(&c.ivs) else { continue };
        if s.direction().cross(c.direction()).norm() < 4.85e-6 {
            (c.ra, c.dec, c.icrf3) = (s.ra, s.dec, true);
            n += 1;
        }
    }
    n
}

/// Calibrators within `radius` [rad] of the ICRS direction (`ra`, `dec`) [rad] whose unresolved
/// flux density in `band` is at least `min_unresolved` [Jy] (sources without an estimate in the
/// band never match), with their separation [rad], nearest first.
// ponytail: a linear scan (24 k dot products, well under a millisecond); bin by declination if a
// caller ever searches in a loop over thousands of pointings.
pub fn cone_search(
    calibrators: &[Calibrator],
    ra: f64,
    dec: f64,
    radius: f64,
    band: Band,
    min_unresolved: f64,
) -> Vec<(&Calibrator, f64)> {
    let centre = Vec3::from_lon_lat(ra, dec);
    let mut found: Vec<(&Calibrator, f64)> = calibrators
        .iter()
        .filter(|c| c.flux(band).unresolved.is_some_and(|f| f >= min_unresolved))
        .map(|c| (c, centre.cross(c.direction()).norm().atan2(centre.dot(c.direction()))))
        .filter(|&(_, sep)| sep <= radius)
        .collect();
    found.sort_by(|a, b| a.1.total_cmp(&b.1));
    found
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The first records of the real rfc_2026c files (tests/data).
    #[test]
    fn native_files() {
        let st = parse_stations(
            include_str!("../tests/data/rfc_2026c_head.sta"),
            include_str!("../tests/data/rfc_2026c_head.vel"),
        )
        .unwrap();
        assert_eq!(st[0].name, "AGGO");
        assert_eq!(st[0].solutions[0].pos, Vec3::new(2_765_116_625.80, -4_449_233_653.68, -3_626_420_726.67) * 1e-3);
        assert!((st[0].solutions[0].vel.y * YEAR + 6.13e-3).abs() < 1e-15);
        assert_eq!(st[0].solutions[0].epoch, Epoch::from_ymd(2000, 1, 1, 0.0));
        assert_eq!(st[0].provenance, "RFC rfc_2026c");
        let ax = parse_axis_offsets(include_str!("../tests/data/rfc_2026c_head.axof")).unwrap();
        assert!(ax.iter().all(|a| a.0 != "85451")); // GNSS rows dropped
        assert_eq!(ax[0], ("AGGO".to_string(), Mount::AzEl, 0.0017));
        assert!(ax.contains(&("ALASKANO".to_string(), Mount::XyNorth, 7.2904)));
        assert!(
            parse_stations(
                "# Position reference date: 2000.01.01-00:00:00\nSTA_GCX: A X: 1 -+ 1 Y: 2 -+ 1 Z: 3 -+ 1\n",
                ""
            )
            .is_err()
        );
    }

    /// The head of the real rfc_2026c_cat.txt plus the rows of two well-known calibrators.
    #[test]
    fn source_catalogue() {
        use doppio_core::constants::{ARCSEC, DEG};
        let mut cal = parse_calibrators(include_str!("../tests/data/rfc_2026c_cat_excerpt.txt")).unwrap();
        assert_eq!(cal.len(), 15);
        let c = &cal[0];
        assert_eq!((c.name.as_str(), c.ivs.as_str(), c.nobs), ("J0000-0022", "2357-006", 28));
        // 00 00 01.659836  -00 22 10.02336: the sign of a declination between -1 and 0 deg survives
        assert!((c.ra - 1.659836 / 3600.0 * 15.0 * DEG).abs() < 1e-15);
        assert!((c.dec + (22.0 / 60.0 + 10.02336 / 3600.0) * DEG).abs() < 1e-15);
        assert!((c.ra_err - 1.26 * MAS).abs() < 1e-18 && (c.dec_err - 2.68 * MAS).abs() < 1e-18);
        assert_eq!(c.flux(Band::S), Flux { total: None, unresolved: None });
        assert_eq!(c.flux(Band::C), Flux { total: Some(0.071), unresolved: Some(0.026) });
        assert_eq!(c.flux(Band::X), Flux { total: Some(0.039), unresolved: Some(0.018) });
        // a row with a total but no unresolved estimate
        let b = cal.iter().find(|c| c.name == "J0000+5157").unwrap();
        assert_eq!(b.flux(Band::C), Flux { total: Some(0.037), unresolved: None });

        // ICRF3 becomes the position reference for the sources it has; the others stay RFC
        let icrf3 = SourceCatalog::icrf3().unwrap();
        let before = cal.iter().find(|c| c.name == "J0854+2006").unwrap().clone();
        let n = adopt_icrf3(&mut cal, &icrf3);
        let oj287 = cal.iter().find(|c| c.name == "J0854+2006").unwrap();
        // the RFC calls it OJ287, ICRF3 0851+202: found through the catalogue's common names
        let s = icrf3.get("0851+202").unwrap();
        assert!(oj287.icrf3 && (oj287.ra, oj287.dec) == (s.ra, s.dec));
        let moved = before.direction().cross(oj287.direction()).norm();
        assert!(moved > 0.0 && moved < 2.0 * MAS, "{} mas", moved / MAS);
        assert!(n >= 2 && cal.iter().filter(|c| c.icrf3).count() == n && !cal[0].icrf3);

        // cone search around OJ 287: itself first, then by separation; the flux cut applies to
        // the unresolved X-band value
        let all = cone_search(&cal, oj287.ra, oj287.dec, 180.0 * DEG, Band::X, 0.0);
        assert!(all[0].0.ivs == "OJ287" && all[0].1 < 1e-12);
        assert!(all.windows(2).all(|w| w[0].1 <= w[1].1));
        assert_eq!(all.len(), cal.iter().filter(|c| c.flux(Band::X).unresolved.is_some()).count());
        let bright = cone_search(&cal, oj287.ra, oj287.dec, 180.0 * DEG, Band::X, 1.0);
        assert!(!bright.is_empty() && bright.iter().all(|(c, _)| c.flux(Band::X).unresolved.unwrap() >= 1.0));
        assert!(cone_search(&cal, oj287.ra, oj287.dec, ARCSEC, Band::X, 0.0).len() == 1);
        assert!(parse_calibrators("# header only\n").is_err());
    }
}
