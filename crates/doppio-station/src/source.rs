//! Radio sources: the embedded ICRF3 S/X catalogue, alias lookup, sign-safe sexagesimal parsing
//! and the optional galactic-aberration proper motion.

use std::collections::HashMap;

use doppio_core::constants::{DEG, MAS};
use doppio_core::{Epoch, Error, Result, Tt, Vec3};

use crate::station::{YEAR, epoch_from_year};

/// ICRF3 S/X (Charlot et al. 2020, A&A 644, A159), from the IERS ICRS Centre at Paris Observatory
/// (`hpiers.obspm.fr/icrs-pc/icrf/icrf3sx.txt`), reformatted to one line per source. Origin, terms
/// and what was dropped: `REFERENCES.md` at the root of the repository.
const ICRF3_SX: &str = include_str!("../data/icrf3sx.txt");
/// Common names of ICRF3 sources, from L. Petrov's SOURCE-NAMES list (basis: solution rfc_2013b) as
/// shipped with pypride (`cats/source.names`). See `REFERENCES.md`.
const SOURCE_ALIASES: &str = include_str!("../data/source_aliases.txt");

/// Sexagesimal `a b c` -> `a + b/60 + c/3600` with the sign of the WHOLE value taken from a
/// leading `-` (so `-00 16 45.05` is negative). Fields may be separated by blanks, `:`, `_` or
/// the unit letters `h m s d ' "`; one to three fields.
fn sexagesimal(text: &str) -> Result<f64> {
    let s = text.trim();
    let (negative, body) = match s.strip_prefix('-') {
        Some(rest) => (true, rest),
        None => (false, s.strip_prefix('+').unwrap_or(s)),
    };
    let fields: Vec<f64> = body
        .split(|c: char| !(c.is_ascii_digit() || c == '.'))
        .filter(|f| !f.is_empty())
        .map(|f| f.parse().map_err(|_| Error::parse("sexagesimal angle", text)))
        .collect::<Result<_>>()?;
    if fields.is_empty() || fields.len() > 3 || fields[1..].iter().any(|&f| f >= 60.0) {
        return Err(Error::parse("sexagesimal angle", text));
    }
    let value = fields.iter().rev().fold(0.0, |acc, f| acc / 60.0 + f);
    Ok(if negative { -value } else { value })
}

/// Right ascension `hh mm ss.sss` (also `hh:mm:ss`, `12h29m06.7s`) -> radians.
pub fn parse_ra(text: &str) -> Result<f64> {
    let hours = sexagesimal(text)?;
    if !(0.0..24.0).contains(&hours) {
        return Err(Error::out_of_range("right ascension", text));
    }
    Ok(hours * 15.0 * DEG)
}

/// Declination `sdd mm ss.sss` (also `dd:mm:ss`, `-00d16'45.05"`) -> radians. The sign is that of
/// the leading character, so declinations between -1 deg and 0 keep it (pypride lost it:
/// vintlib.py:12887-12889 tested `float("-00") < 0`).
pub fn parse_dec(text: &str) -> Result<f64> {
    let degrees = sexagesimal(text)?;
    if degrees.abs() > 90.0 {
        return Err(Error::out_of_range("declination", text));
    }
    Ok(degrees * DEG)
}

/// A compact extragalactic radio source.
#[derive(Clone, Debug, PartialEq)]
pub struct Source {
    /// ICRF designation without the `ICRF ` prefix, e.g. `J085448.8+200630` (for catalogues
    /// without one: the same as `iers`).
    pub name: String,
    /// IERS (B1950) designation or IVS name, the usual VLBI working name, e.g. `0851+202`.
    pub iers: String,
    /// ICRS right ascension and declination [rad] at the catalogue epoch.
    pub ra: f64,
    pub dec: f64,
    /// ICRF3 defining source.
    pub defining: bool,
}

impl Source {
    /// ICRS unit vector towards the source at the catalogue epoch.
    pub fn direction(&self) -> Vec3 {
        Vec3::from_lon_lat(self.ra, self.dec)
    }

    /// ICRS unit vector at `tt` including the apparent proper motion caused by the acceleration
    /// of the solar-system barycentre towards the Galactic centre ("galactic aberration"),
    /// counted from `epoch` (2015.0 for ICRF3): amplitude 5.8 uas/yr towards the Galactic centre
    /// (l = b = 0: RA 266.40499 deg, Dec -28.93618 deg). At most 70 uas by 2027 - optional by design.
    pub fn direction_at(&self, tt: Epoch<Tt>, epoch: Epoch<Tt>) -> Vec3 {
        let s = self.direction();
        let g = Vec3::from_lon_lat(266.404_99 * DEG, -28.936_18 * DEG) * (5.8e-3 * MAS / YEAR);
        // proper motion = the component of the dipole perpendicular to the line of sight
        (s + (g - s * g.dot(s)) * (tt - epoch)).unit()
    }
}

/// Sources addressable by IERS designation, ICRF designation (with or without `ICRF `), the short
/// J2000 name derived from it (`J0854+2006`) or a registered common name (`OJ287`); exact,
/// case-insensitive.
#[derive(Clone, Debug, Default)]
pub struct SourceCatalog {
    sources: Vec<Source>,
    index: HashMap<String, usize>,
    /// Reference epoch of the positions (for [`Source::direction_at`]).
    pub epoch: Option<Epoch<Tt>>,
}

/// Index value of a short name shared by several sources.
const AMBIGUOUS: usize = usize::MAX;

fn key(s: &str) -> String {
    let s = s.trim().to_ascii_uppercase();
    s.strip_prefix("ICRF ").map(str::to_string).unwrap_or(s)
}

impl SourceCatalog {
    /// The embedded ICRF3 S/X catalogue (Charlot et al. 2020): 4536 sources, epoch 2015.0, with
    /// 90 common names (`3C273B`, `OJ287`, ...) from L. Petrov's SOURCE-NAMES list (the IVS names).
    pub fn icrf3() -> Result<Self> {
        let mut cat = SourceCatalog { epoch: Some(epoch_from_year(2015.0)), ..Default::default() };
        for line in ICRF3_SX.lines().filter(|l| !l.starts_with('#')) {
            // IERS name, ICRF name, RA h m s, Dec d ' ", optional D
            let f: Vec<&str> = line.split_whitespace().collect();
            if f.len() < 8 {
                return Err(Error::parse("embedded ICRF3", line));
            }
            cat.insert(Source {
                name: f[1].to_string(),
                iers: f[0].to_string(),
                ra: parse_ra(&f[2..5].join(" "))?,
                dec: parse_dec(&f[5..8].join(" "))?,
                defining: f.get(8) == Some(&"D"),
            })?;
        }
        for line in SOURCE_ALIASES.lines().filter(|l| !l.starts_with('#')) {
            if let Some((iers, alias)) = line.split_once(' ') {
                cat.add_alias(iers, alias)?;
            }
        }
        Ok(cat)
    }

    /// The legacy pypride source catalogue `glo.src` (L. Petrov's SOU-MODFILE, "pre-2000" format:
    /// name in columns 5-12, RA `hh mm ss.s` in 15-29, Dec `sdd mm ss.s` in 35-49; `$$` comments),
    /// for reproducing pypride runs: its RFC 2013 positions differ from ICRF3 by 0.1-0.5 mas for
    /// individual sources. Of duplicated names the first row wins, as in pypride.
    pub fn from_glo_src(text: &str) -> Result<Self> {
        let mut cat = SourceCatalog::default();
        for line in text.lines().filter(|l| !l.starts_with('$') && !l.starts_with('#')) {
            let (Some(name), Some(ra), Some(dec)) = (line.get(4..12), line.get(14..29), line.get(34..49)) else {
                continue;
            };
            let name = name.trim();
            if !cat.index.contains_key(&key(name)) {
                let (ra, dec) = (parse_ra(ra)?, parse_dec(dec)?);
                cat.insert(Source { name: name.to_string(), iers: name.to_string(), ra, dec, defining: false })?;
            }
        }
        if cat.sources.is_empty() {
            return Err(Error::parse("glo.src", "no source rows"));
        }
        Ok(cat)
    }

    /// Add a source. Its IERS and ICRF designations must not clash with keys already present; the
    /// derived short J2000 name (`JHHMM+DDMM`) is dropped when two sources share it (3 close
    /// pairs in ICRF3), so that such a lookup fails instead of picking one.
    pub fn insert(&mut self, source: Source) -> Result<()> {
        let mut keys = vec![key(&source.iers), key(&source.name)];
        keys.dedup();
        if let Some(k) = keys.iter().find(|k| self.index.contains_key(*k)) {
            return Err(Error::Other(format!("source key '{k}' of {} is already in the catalogue", source.iers)));
        }
        let i = self.sources.len();
        self.index.extend(keys.into_iter().map(|k| (k, i)));
        // JHHMMSS.s+DDMMSS -> JHHMM+DDMM
        if let (16, Some(hm), Some(dm)) = (source.name.len(), source.name.get(..5), source.name.get(9..14)) {
            self.index.entry(key(&format!("{hm}{dm}"))).and_modify(|j| *j = AMBIGUOUS).or_insert(i);
        }
        self.sources.push(source);
        Ok(())
    }

    /// Register another name for an existing source.
    pub fn add_alias(&mut self, source: &str, alias: &str) -> Result<()> {
        let i = *self.index.get(&key(source)).ok_or_else(|| Error::Missing(format!("source '{source}'")))?;
        match self.index.insert(key(alias), i) {
            Some(j) if j != i => Err(Error::Other(format!("source alias '{alias}' is already in use"))),
            _ => Ok(()),
        }
    }

    /// Look a source up by any of its names (exact, case-insensitive).
    pub fn get(&self, name: &str) -> Result<&Source> {
        match self.index.get(&key(name)) {
            Some(&AMBIGUOUS) => {
                Err(Error::Other(format!("source name '{name}' is ambiguous: use the IERS designation")))
            }
            Some(&i) => Ok(&self.sources[i]),
            None => Err(Error::Missing(format!("source '{name}' in the catalogue"))),
        }
    }

    /// All sources, in catalogue order.
    pub fn sources(&self) -> &[Source] {
        &self.sources
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sexagesimal_is_sign_safe() {
        let d = parse_dec("-00 16 45.05174").unwrap();
        assert!((d / DEG + (16.0 / 60.0 + 45.05174 / 3600.0)).abs() < 1e-14 && d < 0.0);
        assert!((parse_dec("+08_16_45.0527").unwrap() / DEG - (8.0 + 16.0 / 60.0 + 45.0527 / 3600.0)).abs() < 1e-13);
        assert_eq!(parse_dec("-00d16'45.05174\"").unwrap(), d);
        assert_eq!(parse_dec("-0:16:45.05174").unwrap(), d);
        assert!(
            (parse_ra("12h29m06.6997s").unwrap() - (12.0 + 29.0 / 60.0 + 6.6997 / 3600.0) * 15.0 * DEG).abs() < 1e-15
        );
        assert_eq!(parse_ra("06 00 00").unwrap(), std::f64::consts::FRAC_PI_2);
        for bad in ["", "abc", "24 00 00", "12 61 00", "1 2 3 4"] {
            assert!(parse_ra(bad).is_err(), "{bad}");
        }
        assert!(parse_dec("91 00 00").is_err());
    }

    #[test]
    fn catalogue_lookup() {
        let cat = SourceCatalog::icrf3().unwrap();
        assert_eq!(cat.sources().len(), 4536);
        assert_eq!(cat.sources().iter().filter(|s| s.defining).count(), 303);
        let s = cat.get("0851+202").unwrap();
        assert_eq!(s.name, "J085448.8+200630");
        for alias in ["oj287", "J085448.8+200630", "ICRF J085448.8+200630", "j0854+2006"] {
            assert_eq!(cat.get(alias).unwrap().iers, "0851+202", "{alias}");
        }
        assert_eq!(cat.get("3C273B").unwrap().iers, "1226+023");
        assert!(cat.get("0851+20").is_err()); // no substring matching
        assert!(cat.get("J0635-2620").is_err()); // shared by 0633-26B and 0633-263
        assert_eq!(cat.get("J063519.4-262055").unwrap().iers, "0633-26B");
        // 42 ICRF3 sources lie between -1 deg and 0: all must come out negative
        let band: Vec<_> = cat.sources().iter().filter(|s| s.name.contains("-00")).collect();
        assert_eq!(band.len(), 42);
        assert!(band.iter().all(|s| s.dec < 0.0 && s.dec > -DEG));
    }

    /// Rows of the real pypride glo.src: the 12 sampled sources between -1 deg and 0 keep their
    /// sign (pypride mirrored them to positive declinations), and the legacy positions sit within
    /// a few mas of ICRF3.
    #[test]
    fn legacy_glo_src() {
        let legacy = SourceCatalog::from_glo_src(include_str!("../tests/data/glo_src_sample.src")).unwrap();
        assert!(legacy.sources().len() > 50 && legacy.epoch.is_none());
        let s = legacy.get("0003-003").unwrap(); // -00 04 24.45764
        assert!((s.dec / DEG + (4.0 / 60.0 + 24.45764 / 3600.0)).abs() < 1e-13);
        assert_eq!(legacy.sources().iter().filter(|s| s.dec < 0.0 && s.dec > -DEG).count(), 12);
        let icrf = SourceCatalog::icrf3().unwrap();
        for (old, new) in [("OJ287", "0851+202"), ("3C273B", "1226+023"), ("2136+141", "2136+141")] {
            let sep = (legacy.get(old).unwrap().direction() - icrf.get(new).unwrap().direction()).norm();
            assert!(sep < 5.0 * MAS, "{old}: {} mas", sep / MAS);
        }
        assert!(SourceCatalog::from_glo_src("$$ nothing\n").is_err());
    }

    #[test]
    fn galactic_aberration_size() {
        let cat = SourceCatalog::icrf3().unwrap();
        let t0 = cat.epoch.unwrap();
        let t = epoch_from_year(2027.0);
        let mut worst: f64 = 0.0;
        for s in cat.sources().iter().step_by(50) {
            let shift = (s.direction_at(t, t0) - s.direction()).norm();
            worst = worst.max(shift);
            assert!((s.direction_at(t0, t0) - s.direction()).norm() < 1e-15);
        }
        // 12 years at up to 5.8 uas/yr = 69.6 uas
        assert!(worst > 60e-3 * MAS && worst < 69.7e-3 * MAS, "{} uas", worst / MAS * 1e3);
    }
}
