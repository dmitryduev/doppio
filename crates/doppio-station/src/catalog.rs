//! The station catalogue: exact, case-insensitive lookup by name, alias or two-letter code, and
//! the embedded default built from ITRF2020-u2024 (+ RFC and legacy fallbacks) and the IVS
//! antenna files.

use std::collections::HashMap;

use doppio_core::{Error, Result};

use crate::ivs::AntennaInfo;
use crate::ocean_loading::parse_blq;
use crate::station::{Mount, Station};
use crate::{itrf, ivs, legacy, rfc};

// The embedded files, built by `tools/oracle/station_build_data.py`. Who made each of them, where it
// was taken from, under which terms and what was changed: `REFERENCES.md` at the root of the
// repository ("Data shipped inside doppio").

/// ITRF2020-u2024, VLBI stations: positions at 2020.0 and velocities per solution interval (IGN
/// and IERS; Altamimi et al. 2023, J. Geod. 97, 47), verbatim from the IERS data centre.
const SSC: &str = include_str!("../data/itrf2020-u2024_vlbi.ssc");
/// ITRF2020-u2024 post-seismic deformation models of the VLBI stations, verbatim (same origin).
const PSD: &str = include_str!("../data/itrf2020-u2024_psd_vlbi.dat");
/// IVS network station codes (`ns-codes.txt`, maintained by the IVS Coordinating Center; retrieved
/// 2026-11-21), without comments and descriptions.
const NS_CODES: &str = include_str!("../data/ns-codes.txt");
/// IVS antenna information file (A. Nothnagel, content version 2025-10-26, DOI
/// 10.48436/b00xg-3vg05, CC-BY-4.0; Nothnagel 2009, J. Geod. 83, 787), records only.
const ANTENNA_INFO: &str = include_str!("../data/antenna-info.txt");
/// IVS gravitational deformation models, version 2023-01-24 (compiled by J. Gipson from the
/// published models of the individual antennas, which `REFERENCES.md` lists), without comments.
const GRAVITY: &str = include_str!("../data/gravity_deform.txt");
/// Radio Fundamental Catalogue, station solution of release rfc_2026c (L. Petrov; Petrov and
/// Kovalev 2025, ApJS 276, 38): the stations absent from ITRF2020, transformed to ITRF2020.
const RFC_STA: &str = include_str!("../data/rfc_fallback.sta");
/// Velocities of the same stations (same origin and transformation).
const RFC_VEL: &str = include_str!("../data/rfc_fallback.vel");
/// Axis offsets and diameters of rfc_2026c (L. Petrov) for the antennas absent from the IVS antenna
/// file, plus two rows added by doppio (WSTRBORK, DSS14).
const RFC_AXOF: &str = include_str!("../data/rfc_fallback.axof");
/// Rows of pypride's `cats/glo.sit` (generated from the VLBI solution 2005d; by its format and its
/// modification log a station file of L. Petrov's VLBI analysis, with rows added later, some by the
/// author of pypride) for stations in neither catalogue.
const LEGACY_SIT: &str = include_str!("../data/legacy_fallback.sit");
/// The velocities of those rows, from pypride's `cats/glo.vel`.
const LEGACY_VEL: &str = include_str!("../data/legacy_fallback.vel");
/// Other names of stations in VEX files and schedules: doppio's own list (pypride
/// `cats/station.names` plus agency mnemonics).
const ALIASES: &str = include_str!("../data/station_aliases.txt");

/// Lookup key: trimmed, upper case, inner blanks as `_` (`NRAO85 3` = `nrao85_3`).
fn key(s: &str) -> String {
    s.trim().to_ascii_uppercase().replace(' ', "_")
}

/// Dish diameters [m] by station name, from the embedded IVS antenna-info file (content version
/// 2025-10-26; 210 antennas): what planning has for an antenna that no planner catalogue covers.
pub fn dish_diameters() -> Result<Vec<(String, f64)>> {
    Ok(ivs::parse_antenna_info(ANTENNA_INFO)?.into_iter().filter_map(|a| Some((a.name, a.diameter?))).collect())
}

/// A set of stations addressable by canonical name, alias or two-letter code. Keys are matched
/// exactly (never by substring) and case-insensitively; a key maps to exactly one station.
#[derive(Clone, Debug, Default)]
pub struct StationCatalog {
    stations: Vec<Station>,
    index: HashMap<String, usize>,
}

impl StationCatalog {
    /// An empty catalogue.
    pub fn new() -> Self {
        Self::default()
    }

    /// A catalogue of the given stations; fails on any duplicate name, alias or code.
    pub fn from_stations(stations: impl IntoIterator<Item = Station>) -> Result<Self> {
        let mut cat = Self::new();
        stations.into_iter().try_for_each(|s| cat.insert(s))?;
        Ok(cat)
    }

    /// The embedded default catalogue (238 antennas). Per station, in order of preference:
    ///
    /// 1. ITRF2020-u2024 VLBI solution (positions at 2020.0, all solution intervals,
    ///    post-seismic deformation), named through the IVS `ns-codes`;
    /// 2. RFC 2026c (L. Petrov) for antennas absent from the ITRF, aligned to ITRF2020 by a
    ///    14-parameter similarity (leave-one-out accuracy 7 mm median on well-observed stations;
    ///    the RFC accuracy itself is 1-30 cm for these mostly astronomical dishes);
    /// 3. rows of the pypride `glo.sit` for the rest (ESTRACK, DSS14, Westerbork array, ...):
    ///    decimetre-to-metre quality, uncertain epochs (the ESA SPICE kernel ESTRACK_V07 puts
    ///    New Norcia 3.2 m away at 2000.0 and 3.85 m at the end of 2013, Malargue 22.7 m) - check
    ///    `Station::provenance` before trusting them.
    ///
    /// Below these the pipeline puts the locations catalogue of SCHED where its data store has
    /// it ([`crate::sched`]); that file is not embedded.
    ///
    /// Mount, axis offset and thermal parameters: IVS antenna-info (2025-10-26), else the RFC
    /// axis-offset file; gravitational deformation: IVS models v2023-01-24. No ocean-loading
    /// coefficients are embedded (see [`StationCatalog::apply_blq`]).
    // ponytail: parses ~130 kB of embedded text on every call (~1 ms); cache it in a LazyLock
    // if a caller ever builds catalogues in a loop.
    pub fn builtin() -> Result<Self> {
        let codes = ivs::parse_ns_codes(NS_CODES);
        let mut stations = itrf::parse_ssc(SSC)?;
        itrf::attach_psd(&mut stations, itrf::parse_psd(PSD)?);
        ivs::name_stations(&mut stations, &codes);
        let mut cat = Self::from_stations(stations)?;
        for mut tier in [rfc::parse_stations(RFC_STA, RFC_VEL)?, legacy::parse_stations(LEGACY_SIT, LEGACY_VEL, false)?]
        {
            ivs::name_stations(&mut tier, &codes);
            for st in tier {
                if !cat.contains(&st.name) {
                    cat.insert(st)?;
                }
            }
        }
        // before the antenna tables: they name some antennas by what is an alias here (the
        // YAMAGUCH of the IVS and the RFC is the YAMAGU32 of the schedules)
        for line in ALIASES.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()) {
            let mut words = line.split_whitespace();
            let name = words.next().unwrap_or_default();
            words.try_for_each(|alias| cat.add_alias(name, alias))?;
        }
        cat.apply_antenna_info(&ivs::parse_antenna_info(ANTENNA_INFO)?, "IVS antenna-info 2025-10-26");
        cat.apply_axis_offsets(&rfc::parse_axis_offsets(RFC_AXOF)?, "RFC 2026c axof");
        cat.apply_gravity_deformation(GRAVITY)?;
        Ok(cat)
    }

    /// Add a station. Its name, aliases and code must not clash with keys already present.
    pub fn insert(&mut self, station: Station) -> Result<()> {
        let keys: Vec<String> =
            std::iter::once(&station.name).chain(&station.aliases).chain(&station.code).map(|k| key(k)).collect();
        if let Some(k) = keys.iter().find(|k| self.index.contains_key(*k)) {
            return Err(Error::Other(format!("station key '{k}' of {} is already in the catalogue", station.name)));
        }
        let i = self.stations.len();
        self.index.extend(keys.into_iter().map(|k| (k, i)));
        self.stations.push(station);
        Ok(())
    }

    /// Register another name for an existing station.
    pub fn add_alias(&mut self, station: &str, alias: &str) -> Result<()> {
        let i = self.position(station)?;
        match self.index.get(&key(alias)) {
            Some(&j) if j == i => {}
            Some(&j) => {
                return Err(Error::Other(format!(
                    "alias '{alias}' of {station} already names {}",
                    self.stations[j].name
                )));
            }
            None => {
                self.index.insert(key(alias), i);
                self.stations[i].aliases.push(alias.to_string());
            }
        }
        Ok(())
    }

    fn position(&self, name: &str) -> Result<usize> {
        self.index.get(&key(name)).copied().ok_or_else(|| Error::Missing(format!("station '{name}' in the catalogue")))
    }

    /// Whether `name` (canonical name, alias or code) is a key of the catalogue.
    pub fn contains(&self, name: &str) -> bool {
        self.index.contains_key(&key(name))
    }

    /// Look a station up by canonical name, alias or two-letter code (exact, case-insensitive).
    pub fn get(&self, name: &str) -> Result<&Station> {
        self.position(name).map(|i| &self.stations[i])
    }

    /// Mutable access, e.g. to attach coefficients. Renaming through this reference does not
    /// update the lookup keys: use [`StationCatalog::add_alias`].
    pub fn get_mut(&mut self, name: &str) -> Result<&mut Station> {
        self.position(name).map(|i| &mut self.stations[i])
    }

    /// All stations, in insertion order.
    pub fn stations(&self) -> &[Station] {
        &self.stations
    }

    /// Set mount, axis offset and thermal parameters from antenna-info records. A record named
    /// after an alias only fills a station that has no mount yet. Returns the number applied.
    pub fn apply_antenna_info(&mut self, records: &[AntennaInfo], source: &str) -> usize {
        let mut n = 0;
        for rec in records {
            let Ok(st) = self.get_mut(&rec.name) else { continue };
            if st.mount.is_some() && key(&st.name) != key(&rec.name) {
                continue;
            }
            (st.mount, st.axis_offset, st.thermal) = (Some(rec.mount), Some(rec.axis_offset), rec.thermal);
            st.provenance.push_str(&format!("; antenna: {source}"));
            n += 1;
        }
        n
    }

    /// Set mount and axis offset [m] for stations that have none yet. Returns the number applied.
    pub fn apply_axis_offsets(&mut self, offsets: &[(String, Mount, f64)], source: &str) -> usize {
        let mut n = 0;
        for (name, mount, offset) in offsets {
            if let Ok(st) = self.get_mut(name)
                && st.mount.is_none()
            {
                (st.mount, st.axis_offset) = (Some(*mount), Some(*offset));
                st.provenance.push_str(&format!("; antenna: {source}"));
                n += 1;
            }
        }
        n
    }

    /// Attach IVS gravitational-deformation models (file text) to the stations they name.
    pub fn apply_gravity_deformation(&mut self, text: &str) -> Result<usize> {
        let mut n = 0;
        for (name, model) in ivs::parse_gravity_deformation(text)? {
            if let Ok(st) = self.get_mut(&name) {
                st.gravity = Some(model);
                n += 1;
            }
        }
        Ok(n)
    }

    /// Attach ocean-loading coefficients from the text of a BLQ file (e.g. from the Chalmers/
    /// Onsala loading provider; FES2014b or TPXO9 recommended) to the stations it names; blocks
    /// for unknown stations are ignored. Returns the number of stations that received
    /// coefficients. No BLQ file is embedded: the provider's results are not ours to redistribute.
    pub fn apply_blq(&mut self, text: &str) -> Result<usize> {
        let mut n = 0;
        for (name, blq) in parse_blq(text)? {
            if let Ok(st) = self.get_mut(&name) {
                st.ocean_loading = Some(blq);
                n += 1;
            }
        }
        Ok(n)
    }
}
