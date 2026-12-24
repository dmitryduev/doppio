//! The run configuration: plain data, serde + TOML. [`Config::default`] is the correct modern
//! physics; every deviation is an explicit field. `config.example.toml` at the crate root lists
//! every key with its default (a test keeps it equal to `Config::default()`).

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use doppio_core::{Body, Error, Result};
use doppio_data::esa;
use doppio_earth::{EarthOptions, NutationModel, OceanTideModel};
use doppio_ephem::KernelOptions;
use doppio_media::{IonoMapping, IonoOptions};
use doppio_model::{ClockModel, ModelOptions};
use doppio_station::DisplacementOptions;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::legacy;

/// What a run computes with: models, data choices, legacy switches. Serialized as TOML (without
/// `[data]`, see [`Config::recorded_toml`]) into the provenance of every product. What a table was
/// computed for (experiment, plan, reference station, link, count) is not here: it is the
/// `doppio.product` metadata of the table. The VEX and uplink files themselves are not recorded.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Config {
    pub data: DataConfig,
    pub ephemeris: EphemerisConfig,
    pub eop: EopConfig,
    pub stations: StationsConfig,
    pub media: MediaConfig,
    pub model: ModelConfig,
    pub legacy: LegacyConfig,
    /// `[[spacecraft]]` tables: the near-field targets of the run.
    pub spacecraft: Vec<SpacecraftConfig>,
}

/// `[data]`: where external data live.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct DataConfig {
    /// Root of the data store. Empty: `$DOPPIO_DATA`, else `~/.doppio`.
    pub dir: String,
    /// Never touch the network: a file missing from the store is an error naming it and its URL.
    /// `DOPPIO_OFFLINE=1` in the environment has the same effect.
    pub offline: bool,
}

/// `[ephemeris]`: ONE planetary ephemeris per run (never mix barycenters of different DE versions).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct EphemerisConfig {
    /// Planetary ephemeris: a name known to `doppio_data::kernels::de` (`de440s`, `de440`,
    /// `de440t`, `de442s`, `de442`, `de432s`, `de430`, `de421`, `de405`), fetched into `kernels/`, or a path
    /// to an SPK file (absolute, or relative to the data store).
    pub planets: String,
    /// Further SPK files loaded after the planets, in order (later files take precedence):
    /// satellite ephemerides, extra bodies. Paths as for `planets`. A file that also carries
    /// barycentric planetary segments is refused unless `allow_ssb_mixing` is set.
    pub extra: Vec<String>,
    /// Accept SSB-centered spacecraft segments and more than one file with barycentric planets.
    pub allow_ssb_mixing: bool,
    /// LEGACY `single-f64-jd`: ephemeris epoch as one f64 Julian date (40 us quantization).
    pub legacy_single_f64_jd: bool,
    /// LEGACY `planet-centre-barycentre`: a planet center without a segment is its barycenter.
    pub legacy_planet_center_is_barycenter: bool,
    /// LEGACY `lagrange-tables`: 9-point Lagrange on each component of tabulated orbits
    /// (`horizons` / `oem` spacecraft) instead of Hermite interpolation.
    pub legacy_lagrange_tables: bool,
}

impl Default for EphemerisConfig {
    fn default() -> Self {
        EphemerisConfig {
            planets: "de440s".into(),
            extra: Vec::new(),
            allow_ssb_mixing: false,
            legacy_single_f64_jd: false,
            legacy_planet_center_is_barycenter: false,
            legacy_lagrange_tables: false,
        }
    }
}

impl EphemerisConfig {
    pub fn kernel_options(&self) -> KernelOptions {
        KernelOptions {
            allow_ssb_mixing: self.allow_ssb_mixing,
            legacy_single_f64_jd: self.legacy_single_f64_jd,
            legacy_planet_center_is_barycenter: self.legacy_planet_center_is_barycenter,
        }
    }
}

/// One `[[spacecraft]]`: a name, a NAIF id and exactly one orbit source
/// (`kernels`, `mission`, `horizons` or `oem`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct SpacecraftConfig {
    /// Name under which `Context::target` (and VEX source names, case-insensitively) find it.
    pub name: String,
    /// NAIF id (negative for spacecraft). Optional with `mission` (taken from the mission; if
    /// given it must be the mission's own) and with `horizons` / `oem` (the table is the orbit).
    pub id: Option<i32>,
    /// Orbit source 1: SPK files, loaded in order (absolute paths, or relative to the data store).
    pub kernels: Vec<String>,
    /// Orbit source 2: an ESA SPICE Service mission (`mex`, `vex`, `juice`, `mpo`, `tgo`,
    /// `rosetta`): the orbit SPKs covering the time span are selected and fetched.
    pub mission: Option<String>,
    /// Orbit source 3: a JPL Horizons vector table (CSV, TDB, ICRF, geometric, about a body center).
    pub horizons: Option<String>,
    /// Orbit source 4: a CCSDS OEM file (KVN).
    pub oem: Option<String>,
}

/// Which daily EOP series.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum EopSource {
    /// IERS 20 C04, extended with finals2000A where C04 has not arrived yet (recent dates,
    /// predictions). finals2000A is fetched only when the span needs it.
    #[default]
    #[serde(rename = "auto")]
    Auto,
    /// IERS 20 C04 only.
    #[serde(rename = "c04")]
    C04,
    /// IERS finals2000A.all only (Bulletin A/B: rapid values and predictions).
    #[serde(rename = "finals")]
    Finals,
    /// LEGACY `eop-c04-14`: 14 C04, the series shipped with pypride.
    #[serde(rename = "c04-14")]
    LegacyC14,
    /// LEGACY `eop-c04-08`: 08 C04.
    #[serde(rename = "c04-08")]
    LegacyC08,
    /// LEGACY `eop-c04-05`: 05 C04 (ends 2012-01-03).
    #[serde(rename = "c04-05")]
    LegacyC05,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Nutation {
    /// IAU 2006/2000A.
    #[default]
    #[serde(rename = "iau2006a")]
    Iau2006A,
    /// LEGACY `nutation-iau2000a`: IAU 2000A X, Y, s.
    #[serde(rename = "iau2000a")]
    Iau2000A,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum OceanTides {
    /// Desai & Sibois (2016).
    #[default]
    #[serde(rename = "desai-sibois-2016")]
    DesaiSibois2016,
    /// IERS Conventions 2010 (what pypride used; a model choice, `ocean-tides-iers2010`).
    Iers2010,
    None,
}

/// `[eop]`: Earth orientation.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct EopConfig {
    pub series: EopSource,
    /// An EOP file to use instead of `series` (C04 or finals2000A layout, detected). Absolute
    /// path, or relative to the data store. Empty: use `series`.
    pub file: String,
    /// Rows without dX, dY (finals2000A predictions beyond the nutation forecast) are an error
    /// unless this is set, in which case their pole offsets are taken as zero.
    pub allow_missing_pole_offsets: bool,
    pub nutation: Nutation,
    /// Sub-daily ocean-tide model of polar motion and UT1.
    pub ocean_tides: OceanTides,
    /// Libration in polar motion and UT1.
    pub libration: bool,
    /// LEGACY `no-ut1-libration`: libration in polar motion only.
    pub legacy_no_ut1_libration: bool,
    /// LEGACY `frozen-eop-rate`: rotation rate by finite difference with EOP frozen.
    pub legacy_frozen_eop_rate: bool,
    /// LEGACY `ut1-utc-interpolation`: UT1-UTC interpolated across leap seconds, no zonal tides.
    pub legacy_ut1_utc_interpolation: bool,
}

impl Default for EopConfig {
    fn default() -> Self {
        EopConfig {
            series: EopSource::Auto,
            file: String::new(),
            allow_missing_pole_offsets: false,
            nutation: Nutation::Iau2006A,
            ocean_tides: OceanTides::DesaiSibois2016,
            libration: true,
            legacy_no_ut1_libration: false,
            legacy_frozen_eop_rate: false,
            legacy_ut1_utc_interpolation: false,
        }
    }
}

impl EopConfig {
    pub fn earth_options(&self) -> EarthOptions {
        EarthOptions {
            nutation: match self.nutation {
                Nutation::Iau2006A => NutationModel::Iau2006A,
                Nutation::Iau2000A => NutationModel::Iau2000A,
            },
            ocean_tides: match self.ocean_tides {
                OceanTides::DesaiSibois2016 => OceanTideModel::DesaiSibois2016,
                OceanTides::Iers2010 => OceanTideModel::Iers2010,
                OceanTides::None => OceanTideModel::None,
            },
            libration: self.libration,
            legacy_no_ut1_libration: self.legacy_no_ut1_libration,
            legacy_frozen_eop_rate: self.legacy_frozen_eop_rate,
            legacy_ut1_utc_interpolation: self.legacy_ut1_utc_interpolation,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum StationCatalogKind {
    /// The embedded catalog of doppio-station (ITRF2020-u2024, RFC and legacy fallbacks). Where
    /// the data store has the SCHED locations catalog (it is fetched, not shipped), that one
    /// supplies positions missing from all three tiers, ahead of VEX coordinates. It also
    /// replaces the map position of Dwingeloo in the legacy rows.
    #[default]
    Builtin,
    /// Coordinates from the SCHED locations catalog for matching station names (the entry
    /// valid at the epoch), for a like-for-like run against software that reads that catalog;
    /// antenna parameters stay those of the builtin catalog. The file must be in the store.
    Sched,
    /// Coordinates from the pypride `glo.sit` / `glo.vel` (bundled) wherever they have the
    /// station; antenna parameters stay those of the builtin catalog.
    LegacyGlo,
}

/// `[[stations.override]]`: coordinates that replace the catalog's for one station.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StationOverride {
    /// Catalog name, alias or code. An unknown name adds a new station (no antenna terms).
    pub name: String,
    /// ITRS position [m] at `epoch`.
    pub position: [f64; 3],
    /// ITRS velocity [m/s].
    #[serde(default)]
    pub velocity: [f64; 3],
    /// Reference epoch of `position` (`2020-01-01`, TT).
    #[serde(default = "j2000_date")]
    pub epoch: String,
}

/// A recorded key with the other spelling a file may use for it (the serde aliases of this file).
fn spellings(key: &str) -> [&str; 2] {
    [key, if key == "catalogue" { "catalog" } else { key }]
}

fn j2000_date() -> String {
    "2000-01-01".into()
}

/// `[stations]`: catalog, coordinate overrides and site displacements.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct StationsConfig {
    /// Which station catalog: `catalog` or `catalogue` in a file. It is recorded as `catalogue`,
    /// as up to 0.4.0, so that the hash of a configuration is the one earlier products carry.
    #[serde(rename = "catalogue", alias = "catalog")]
    pub catalog: StationCatalogKind,
    /// LEGACY `site-epoch-2000` (with `catalog = "legacy-glo"`): every `glo.sit` row at 2000.0.
    pub legacy_site_epoch_2000: bool,
    /// Solid Earth tides (IERS 2010).
    pub solid_tide: bool,
    /// Pole tide (IERS 2018 secular pole).
    pub pole_tide: bool,
    /// Ocean tide loading for the stations that have BLQ coefficients; the others run without
    /// and are listed in the provenance.
    pub ocean_loading: bool,
    /// BLQ file with ocean-loading coefficients (absolute, or relative to the data store).
    /// Empty: the bundled TPXO7.2 file of pypride (225 stations).
    pub blq: String,
    /// LEGACY `pole-tide`: pypride's pole tide (latitude as co-latitude, sign of m2, 2010 mean pole).
    pub legacy_pole_tide: bool,
    /// LEGACY `otl-en-swap`: east and north ocean-loading components swapped.
    pub legacy_otl_en_swap: bool,
    /// LEGACY `frozen-tide-rate`: solid tide frozen in the station velocity.
    pub legacy_frozen_tide_rate: bool,
    /// LEGACY `thermal-sign`: thermal deformation with the opposite sign.
    pub legacy_thermal_sign: bool,
    /// SPK kernels with ground stations (center 399; frame ITRF93, or its alias EARTH_FIXED): the
    /// DSN and ESTRACK station kernels. `earthstns` is NAIF's generic DSN kernel, fetched into
    /// `kernels/`; anything else is a path (absolute, or relative to the data store). A later file
    /// takes precedence. A kernel adds the stations the catalog lacks and leaves the others as
    /// the catalog has them. (These options are recorded only when set: a configuration
    /// without them keeps the SHA-256 it had before they existed.)
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub kernels: Vec<String>,
    /// Stations whose catalog coordinates the kernels replace (catalog name, alias or code).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub prefer_kernel: Vec<String>,
    /// Acknowledge that the supplied frame kernels bind EARTH_FIXED to ITRF93.
    /// Without this, reject that ambiguous alias. No frame kernel is loaded here.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub earth_fixed_is_itrf93: bool,
    /// Extra names: alias -> catalog name (e.g. a VEX `site_name` the catalog does not know).
    pub aliases: BTreeMap<String, String>,
    /// Coordinate overrides.
    #[serde(rename = "override")]
    pub overrides: Vec<StationOverride>,
}

impl Default for StationsConfig {
    fn default() -> Self {
        StationsConfig {
            catalog: StationCatalogKind::Builtin,
            legacy_site_epoch_2000: false,
            solid_tide: true,
            pole_tide: true,
            ocean_loading: true,
            blq: String::new(),
            legacy_pole_tide: false,
            legacy_otl_en_swap: false,
            legacy_frozen_tide_rate: false,
            legacy_thermal_sign: false,
            kernels: Vec::new(),
            prefer_kernel: Vec::new(),
            earth_fixed_is_itrf93: false,
            aliases: BTreeMap::new(),
            overrides: Vec::new(),
        }
    }
}

impl StationsConfig {
    /// Displacement switches; `has_blq` says whether the station carries loading coefficients.
    pub fn displacement_options(&self, has_blq: bool) -> DisplacementOptions {
        DisplacementOptions {
            solid_tide: self.solid_tide,
            pole_tide: self.pole_tide,
            ocean_loading: self.ocean_loading && has_blq,
            legacy_pole_tide: self.legacy_pole_tide,
            legacy_otl_en_swap: self.legacy_otl_en_swap,
            legacy_frozen_tide_rate: self.legacy_frozen_tide_rate,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum TroposphereModel {
    /// VMF3 site-wise product; a station it does not list is read from TU Wien's gridded VMF3
    /// (an epoch that neither covers: from the GPT3 climatology), and is listed in the provenance.
    #[default]
    Vmf3,
    /// The same product with the horizontal gradients of TU Wien's GRAD model (site-wise V3GR).
    /// Not the default, because it moves every delay: on GR035 by 16.6 ps rms (1.4 ps above
    /// 40 deg elevation, 74 ps below 10 deg; docs/CLI.md has the table).
    V3gr,
    /// GPT3 climatology for every station.
    Gpt3,
    /// LEGACY `tropo-vmf1`: VMF1 site-wise product, GPT3 for stations it does not cover.
    Vmf1,
    Off,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum IonosphereModel {
    /// CODE global ionosphere maps (final).
    #[default]
    Code,
    /// LEGACY `ionex-igs`: the IGS combined final maps.
    Igs,
    Off,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum IonosphereMapping {
    /// Geometric single layer at the shell height of the IONEX header.
    #[default]
    SingleLayer,
    /// CODE's modified single-layer mapping (alpha 0.9782, H 506.7 km).
    Modified,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum SolarPlasma {
    #[default]
    Off,
    /// Leblanc et al. (1998) mean electron density.
    Leblanc,
    /// `N_e = plasma_density_1au * (1 au / r)^2`.
    InverseSquare,
}

/// `[media]`: propagation media.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct MediaConfig {
    pub troposphere: TroposphereModel,
    pub ionosphere: IonosphereModel,
    pub iono_mapping: IonosphereMapping,
    pub solar_plasma: SolarPlasma,
    /// Electron density at 1 au [m^-3] of the `inverse-square` plasma model.
    pub plasma_density_1au: f64,
    /// LEGACY `iono-pierce-point`: pypride's pierce-point geometry.
    pub legacy_pierce_point: bool,
    /// LEGACY `iono-no-map-rotation`: maps interpolated at fixed geographic longitude.
    pub legacy_no_map_rotation: bool,
    /// LEGACY `iono-group-sign-for-phase`: carrier phase / Doppler get the group-delay sign.
    pub legacy_group_sign_for_phase: bool,
}

impl Default for MediaConfig {
    fn default() -> Self {
        MediaConfig {
            troposphere: TroposphereModel::Vmf3,
            ionosphere: IonosphereModel::Code,
            iono_mapping: IonosphereMapping::SingleLayer,
            solar_plasma: SolarPlasma::Off,
            plasma_density_1au: 5.0e6,
            legacy_pierce_point: false,
            legacy_no_map_rotation: false,
            legacy_group_sign_for_phase: false,
        }
    }
}

impl MediaConfig {
    pub fn iono_options(&self) -> IonoOptions {
        IonoOptions {
            mapping: match self.iono_mapping {
                IonosphereMapping::SingleLayer => IonoMapping::SingleLayer,
                IonosphereMapping::Modified => IonoMapping::Modified,
            },
            legacy_pierce_point: self.legacy_pierce_point,
            legacy_no_map_rotation: self.legacy_no_map_rotation,
            legacy_group_sign_for_phase: self.legacy_group_sign_for_phase,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum StationClock {
    /// Station clocks realize TT (masers steered to UTC).
    #[default]
    Tt,
    /// Ideal proper-time clocks in the geopotential with J2.
    ProperJ2,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum FarField {
    /// IERS consensus model plus the three terms it omits (<= 0.1 ps): consistent with the
    /// light-time (near-field) model to 1e-14 s.
    #[default]
    Total,
    /// IERS Conventions (2010) eq. 11.9 exactly (what Calc implements).
    Consensus,
}

/// `[model]`: the relativistic models.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ModelConfig {
    /// PPN gamma.
    pub gamma: f64,
    /// Convergence threshold of the light-time iteration [s].
    pub light_time_tol: f64,
    /// NAIF ids of the gravitating bodies (potential at the geocenter, Shapiro terms, proper time).
    pub bodies: Vec<i32>,
    /// What the station frequency standards realize (Doppler only).
    pub clock: StationClock,
    /// Which far-field delay is the geometric term of natural sources.
    pub far_field: FarField,
    /// LEGACY `double-shapiro`.
    pub legacy_double_shapiro: bool,
    /// LEGACY `shapiro-rate-bracket`.
    pub legacy_shapiro_rate_bracket: bool,
    /// LEGACY `point-mass-earth-clock`.
    pub legacy_point_mass_earth_clock: bool,
    /// LEGACY `no-simultaneity`.
    pub legacy_no_simultaneity: bool,
    /// LEGACY `earth-shapiro`.
    pub legacy_earth_shapiro: bool,
    /// LEGACY `receiver-velocity`.
    pub legacy_receiver_velocity: bool,
}

impl Default for ModelConfig {
    fn default() -> Self {
        let m = ModelOptions::default();
        ModelConfig {
            gamma: m.gamma,
            light_time_tol: m.light_time_tol,
            bodies: m.bodies.iter().map(|b| b.0).collect(),
            clock: StationClock::Tt,
            far_field: FarField::Total,
            legacy_double_shapiro: false,
            legacy_shapiro_rate_bracket: false,
            legacy_point_mass_earth_clock: false,
            legacy_no_simultaneity: false,
            legacy_earth_shapiro: false,
            legacy_receiver_velocity: false,
        }
    }
}

impl ModelConfig {
    pub fn model_options(&self) -> ModelOptions {
        ModelOptions {
            bodies: self.bodies.iter().map(|&id| Body(id)).collect(),
            gamma: self.gamma,
            light_time_tol: self.light_time_tol,
            legacy_double_shapiro: self.legacy_double_shapiro,
            legacy_shapiro_rate_bracket: self.legacy_shapiro_rate_bracket,
            legacy_point_mass_earth_clock: self.legacy_point_mass_earth_clock,
            legacy_no_simultaneity: self.legacy_no_simultaneity,
            legacy_earth_shapiro: self.legacy_earth_shapiro,
            legacy_receiver_velocity: self.legacy_receiver_velocity,
        }
    }
    pub fn clock_model(&self) -> ClockModel {
        match self.clock {
            StationClock::Tt => ClockModel::Tt,
            StationClock::ProperJ2 => ClockModel::ProperJ2,
        }
    }
}

/// `[legacy]`: pypride defects by id (see [`crate::legacy::DEFECTS`]), plus the switches of the
/// defects that live in the product layer rather than in a model.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct LegacyConfig {
    /// Defect ids in force, in the order they were applied (of mutually exclusive ids the last one
    /// wins). Applied to the other sections when the configuration is loaded
    /// ([`Config::from_toml`]) or through [`Config::enable_legacy`], and nowhere else: a switch
    /// changed afterward against its id is refused by [`Config::validate`].
    pub enable: Vec<String>,
    /// LEGACY `dec-sign`: VEX source declinations in (-1 deg, 0) lose their sign.
    pub dec_sign: bool,
    /// LEGACY `mode-frequency`: one observing frequency per VEX mode (first channel of the first
    /// `$FREQ`) for the ionosphere of every station.
    pub mode_frequency: bool,
    /// LEGACY `ramp-first-match`: the first uplink-table row covering the epoch wins silently.
    pub ramp_first_match: bool,
    /// LEGACY `del-negate-phase`: the phase column of `.del` files is written negated.
    pub del_negate_phase: bool,
}

impl Config {
    /// The commented reference configuration: every key with its default (`config.example.toml`).
    pub const REFERENCE_TOML: &'static str = include_str!("../config.example.toml");

    /// The options of the relativistic models. With `legacy_single_f64_jd` the ephemeris is a
    /// staircase in time (40 us steps, up to 5 ns of light time), on which a light-time iteration
    /// cannot settle to 1e-13 s: the tolerance is then at least 1e-8 s.
    pub fn model_options(&self) -> ModelOptions {
        let mut options = self.model.model_options();
        if self.ephemeris.legacy_single_f64_jd {
            options.light_time_tol = options.light_time_tol.max(1e-8);
        }
        options
    }

    /// The configuration that reproduces pypride: every defect of [`crate::legacy::DEFECTS`]
    /// enabled, in table order (of mutually exclusive choices the last one wins: 14 C04, DE405).
    pub fn legacy() -> Config {
        let mut c = Config::default();
        for d in &legacy::DEFECTS {
            c.enable_legacy(d.id).expect("ids of the registry");
        }
        c
    }

    /// Enable one legacy defect by id: set what it stands for and record it last in
    /// `legacy.enable`, so that the list stays the order of application.
    pub fn enable_legacy(&mut self, id: &str) -> Result<()> {
        let d = legacy::defect(id)?;
        (d.apply)(self);
        self.legacy.enable.retain(|e| e != d.id && e != id);
        self.legacy.enable.push(d.id.to_string());
        Ok(())
    }

    /// Parse TOML, apply `legacy.enable` and validate. A key the text sets itself is never
    /// overridden by an id: `legacy_double_shapiro = false` beside `enable = ["double-shapiro"]`
    /// is an error that names both.
    pub fn from_toml(text: &str) -> Result<Config> {
        let bad = |e: toml::de::Error| Error::parse("configuration (TOML)", e.to_string());
        let file: toml::Table = toml::from_str(text).map_err(bad)?;
        let config: Config = toml::from_str(text).map_err(bad)?;
        config.apply_legacy(|section, key| {
            let table = file.get(section)?;
            spellings(key).into_iter().find(|k| table.get(k).is_some()).map(str::to_string)
        })
    }

    /// [`Config::from_toml`] for the same structure as JSON (how a Python mapping arrives).
    pub fn from_json(text: &str) -> Result<Config> {
        let bad = |e: serde_json::Error| Error::parse("configuration", e.to_string());
        let given: serde_json::Value = serde_json::from_str(text).map_err(bad)?;
        let config: Config = serde_json::from_str(text).map_err(bad)?;
        config.apply_legacy(|section, key| {
            let table = given.get(section)?;
            spellings(key).into_iter().find(|k| table.get(k).is_some()).map(str::to_string)
        })
    }

    /// Apply `legacy.enable` to a freshly parsed configuration and validate. `explicit(section,
    /// key)` gives the spelling under which the source set a key itself, and `None` when it did
    /// not; an error then names the key as its author wrote it.
    fn apply_legacy(mut self, explicit: impl Fn(&str, &str) -> Option<String>) -> Result<Config> {
        let asked = self.clone();
        for id in self.legacy.enable.clone() {
            self.enable_legacy(&id)?;
        }
        // Check the values before comparing their TOML representations. NaN
        // differs from itself and would look like a change made by a legacy id.
        self.validate()?;
        let clash = differing(&asked, &self)
            .into_iter()
            .find_map(|(s, k, v)| explicit(&s, &k).map(|written| (s, k, v, written)));
        if let Some((section, key, value, written)) = clash {
            // the id behind it: the last one in the list that touches this key
            let touches = |id: &&String| {
                let mut c = Config::default();
                legacy::defect(id).is_ok_and(|d| {
                    (d.apply)(&mut c);
                    differing(&Config::default(), &c).iter().any(|(s, k, _)| *s == section && *k == key)
                })
            };
            let id = self.legacy.enable.iter().rev().find(touches).map_or("?", String::as_str);
            return Err(Error::parse(
                "configuration",
                format!(
                    "[{section}] {written} is set, but the legacy id {id:?} in [legacy] enable sets it to {value}: \
                     drop the key or the id"
                ),
            ));
        }
        Ok(self)
    }

    /// [`Config::from_toml`] of a file.
    pub fn load(path: impl AsRef<Path>) -> Result<Config> {
        let path = path.as_ref();
        let text = std::fs::read_to_string(path)
            .map_err(|e| Error::Missing(format!("configuration file {} ({e})", path.display())))?;
        Config::from_toml(&text)
    }

    /// The configuration as TOML (what the provenance of a product carries).
    pub fn to_toml(&self) -> String {
        toml::to_string(self).expect("Config is plain data")
    }

    /// The configuration as the provenance of a product records it: [`Config::to_toml`] with
    /// `[data]` at its defaults. Where the files are found (store path, offline) does not change
    /// what is computed; the files themselves are in the provenance with their hashes.
    pub fn recorded_toml(&self) -> String {
        Config { data: DataConfig::default(), ..self.clone() }.to_toml()
    }

    /// SHA-256 (hex) of [`Config::recorded_toml`]: the same for every data store.
    pub fn sha256(&self) -> String {
        sha256_hex(self.recorded_toml().as_bytes())
    }

    /// Consistency checks that the types cannot express.
    pub fn validate(&self) -> Result<()> {
        let bad = |what: String| Err(Error::parse("configuration", what));
        let mut names = BTreeSet::new();
        for sc in &self.spacecraft {
            let sources = usize::from(!sc.kernels.is_empty())
                + usize::from(sc.mission.is_some())
                + usize::from(sc.horizons.is_some())
                + usize::from(sc.oem.is_some());
            if sc.name.trim().is_empty() || sources != 1 {
                return bad(format!(
                    "[[spacecraft]] {:?}: needs a name and exactly one of kernels, mission, horizons, oem",
                    sc.name
                ));
            }
            // Context::target looks up configured names without regard to ASCII case.
            if !names.insert(sc.name.to_ascii_lowercase()) {
                return bad(format!("[[spacecraft]] name {:?} occurs more than once (case insensitive)", sc.name));
            }
            if !sc.kernels.is_empty() && sc.id.is_none() {
                return bad(format!("[[spacecraft]] {:?}: kernels need the NAIF id", sc.name));
            }
            // the id wins over the mission when the orbit is looked up: one that is not the
            // mission's own would be searched for, and at best found, in the wrong kernels
            // (an unknown mission is named where its kernels are asked for)
            if let (Some(mission), Some(id)) = (&sc.mission, sc.id)
                && let Ok(known) = esa::mission(mission)
                && known.body.0 != id
            {
                return bad(format!(
                    "[[spacecraft]] {:?}: id {id} is not the NAIF id of mission {mission:?} ({}): leave id out, or name \
                     the kernels of that body with kernels",
                    sc.name, known.body.0
                ));
            }
        }
        if !self.model.gamma.is_finite() {
            return bad("[model] gamma must be finite".into());
        }
        if !self.model.light_time_tol.is_finite() || self.model.light_time_tol <= 0.0 {
            return bad("[model] light_time_tol must be finite and positive".into());
        }
        if self.model.bodies.is_empty() {
            return bad("[model] bodies must not be empty".into());
        }
        let mut bodies = BTreeSet::new();
        for &id in &self.model.bodies {
            if !bodies.insert(id) {
                return bad(format!("[model] bodies repeats NAIF id {id} and would count its gravity twice"));
            }
        }
        if !self.media.plasma_density_1au.is_finite() || self.media.plasma_density_1au < 0.0 {
            return bad("[media] plasma_density_1au must be finite and nonnegative".into());
        }
        for station in &self.stations.overrides {
            for (key, xyz) in [("position", station.position), ("velocity", station.velocity)] {
                if !xyz.into_iter().all(f64::is_finite) {
                    return bad(format!("[[stations.override]] {:?} {key} must contain finite numbers", station.name));
                }
            }
        }
        if self.stations.legacy_site_epoch_2000 && self.stations.catalog != StationCatalogKind::LegacyGlo {
            return bad("[stations]: legacy_site_epoch_2000 needs catalog = \"legacy-glo\"".into());
        }
        if self.stations.kernels.is_empty() && !self.stations.prefer_kernel.is_empty() {
            return bad(
                "[stations]: prefer_kernel names stations, but kernels names no kernel to take them from".into()
            );
        }
        // every enabled id is in force: applying the list again, in order, changes nothing
        let mut again = self.clone();
        for id in &self.legacy.enable {
            (legacy::defect(id)?.apply)(&mut again);
        }
        match differing(self, &again).first() {
            Some((section, key, value)) => bad(format!(
                "[{section}] {key} was changed after a legacy id that sets it to {value} was enabled: remove that \
                 id from [legacy] enable"
            )),
            None => Ok(()),
        }
    }
}

/// `(section, key, value in b)` wherever `b` differs from `a`, the id list itself aside (legacy
/// ids set nothing deeper than `section.key`).
fn differing(a: &Config, b: &Config) -> Vec<(String, String, String)> {
    let table = |c: &Config| toml::Table::try_from(c).expect("Config is plain data");
    let (a, b) = (table(a), table(b));
    let mut out = Vec::new();
    for (section, keys) in b.iter().filter_map(|(s, v)| Some((s, v.as_table()?))) {
        for (key, value) in keys {
            if a[section.as_str()].get(key.as_str()) != Some(value)
                && (section.as_str(), key.as_str()) != ("legacy", "enable")
            {
                out.push((section.clone(), key.clone(), value.to_string()));
            }
        }
    }
    out
}

/// Lower-case digest for file and configuration provenance.
pub fn sha256_hex(bytes: &[u8]) -> String {
    Sha256::digest(bytes).iter().map(|b| format!("{b:02x}")).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn example_is_the_default_and_round_trips() {
        let example = Config::from_toml(include_str!("../config.example.toml")).unwrap();
        assert_eq!(example, Config::default());
        // every key of the default appears in the example (so the reference is complete)
        let example_text = include_str!("../config.example.toml");
        for line in Config::default().to_toml().lines().filter(|l| l.contains(" = ")) {
            let key = line.split(" = ").next().unwrap();
            assert!(spellings(key).iter().any(|k| example_text.contains(k)), "example lacks `{key}`");
        }
        let mut c = Config::legacy();
        c.spacecraft.push(SpacecraftConfig { name: "mex".into(), mission: Some("mex".into()), ..Default::default() });
        c.stations.overrides.push(StationOverride {
            name: "NWNORCIA".into(),
            position: [-2414067.0, 4907869.0, -3270605.0],
            velocity: [0.0; 3],
            epoch: "2010-01-01".into(),
        });
        c.stations.aliases.insert("WARK".into(), "WARK12M".into());
        // the station kernels are in the record when set, and only then: the hash of every
        // configuration without them is what products written before the keys existed carry
        assert!(example_text.contains("\nkernels = []") && !Config::default().to_toml().contains("kernel"));
        c.stations.earth_fixed_is_itrf93 = true;
        (c.stations.kernels, c.stations.prefer_kernel) = (vec!["earthstns".into()], vec!["DSS14".into()]);
        let back = Config::from_toml(&c.to_toml()).unwrap();
        assert_eq!(back, c);
        assert_eq!(back.sha256(), c.sha256());
        assert_ne!(c.sha256(), Config::default().sha256());
        // the gradient product is a choice, under the name the reference gives it
        let gradients = Config::from_toml("[media]\ntroposphere = \"v3gr\"").unwrap();
        assert_eq!(gradients.media.troposphere, TroposphereModel::V3gr);
        assert!(example_text.contains("| v3gr "));
    }

    #[test]
    fn rejects_nonsense() {
        assert!(Config::from_toml("[model]\ngama = 1.0").is_err()); // unknown key
        assert!(Config::from_toml("[legacy]\nenable = [\"no-such-defect\"]").is_err());
        assert!(Config::from_toml("[[spacecraft]]\nname = \"x\"").is_err()); // no orbit source
        assert!(Config::from_toml("[[spacecraft]]\nname = \"x\"\nmission = \"mex\"\noem = \"a.oem\"").is_err());
        // a mission and the id of another body; the mission's own id may be spelled out
        assert!(Config::from_toml("[[spacecraft]]\nname = \"mex\"\nmission = \"mex\"\nid = -28").is_err());
        assert!(Config::from_toml("[[spacecraft]]\nname = \"mex\"\nmission = \"mex\"\nid = -41").is_ok());
        assert!(Config::from_toml("[stations]\nlegacy_site_epoch_2000 = true").is_err());
        assert!(Config::from_toml("[stations]\nprefer_kernel = [\"DSS14\"]").is_err()); // no kernel
        let c = Config::from_toml("[legacy]\nenable = [\"double-shapiro\", \"eop-c04-14\"]").unwrap();
        assert!(c.model.legacy_double_shapiro && c.eop.series == EopSource::LegacyC14);
    }

    #[test]
    fn config_checks_physical_values_before_comparing_legacy_switches() {
        for (text, key) in [
            ("[model]\ngamma = nan", "gamma"),
            ("[model]\ngamma = -inf", "gamma"),
            ("[model]\nlight_time_tol = inf", "light_time_tol"),
            ("[media]\nplasma_density_1au = +inf", "plasma_density_1au"),
            ("[[stations.override]]\nname='AA'\nposition=[1,2,nan]", "position"),
            ("[[stations.override]]\nname='AA'\nposition=[1,2,3]\nvelocity=[0,-inf,0]", "velocity"),
        ] {
            let error = Config::from_toml(text).unwrap_err().to_string();
            assert!(error.contains(key) && error.contains("finite") && !error.contains("legacy id"), "{error}");
        }
        let mut config = Config::default();
        config.model.gamma = f64::NAN;
        assert!(config.validate().unwrap_err().to_string().contains("finite"));
        let bad = Config::from_json(r#"{"media":{"plasma_density_1au":-1.0}}"#).unwrap_err();
        assert!(bad.to_string().contains("plasma_density_1au"));
        let zero =
            Config::from_json(r#"{"media":{"solar_plasma":"inverse-square","plasma_density_1au":0.0}}"#).unwrap();
        assert_eq!(Config::from_toml(&zero.to_toml()).unwrap(), zero);
    }

    #[test]
    fn config_rejects_repeated_gravity_terms_and_ambiguous_targets() {
        let repeated = Config::from_json(r#"{"model":{"bodies":[10,399,10]}}"#).unwrap_err().to_string();
        assert!(repeated.contains("bodies") && repeated.contains("10"), "{repeated}");
        let two = "[[spacecraft]]\nname='Probe'\nmission='mex'\n[[spacecraft]]\nname='PROBE'\noem='other.oem'";
        let repeated = Config::from_toml(two).unwrap_err().to_string();
        assert!(repeated.contains("spacecraft") && repeated.contains("PROBE"), "{repeated}");
        assert!(Config::from_toml(&two.replace("PROBE", "PROBE2")).is_ok());
        assert!(Config::from_toml("[[spacecraft]]\nname='  '\nmission='mex'").is_err());
    }

    /// Regression: ids were re-applied on every load and build and silently won over keys the
    /// user had set (a legacy dump edited to `legacy_double_shapiro = false` loaded as true).
    #[test]
    fn legacy_ids_never_override_a_key() {
        let dump = Config::legacy().to_toml();
        assert_eq!(Config::from_toml(&dump).unwrap(), Config::legacy());
        for (key, edit, id) in [
            ("legacy_double_shapiro = true", "legacy_double_shapiro = false", "double-shapiro"),
            ("planets = \"de405\"", "planets = \"de440s\"", "ephemeris-de405"),
            ("ionosphere = \"igs\"", "ionosphere = \"off\"", "ionex-igs"),
        ] {
            assert!(dump.contains(key), "{key}");
            let Err(Error::Parse { detail, .. }) = Config::from_toml(&dump.replace(key, edit)) else {
                panic!("{edit} beside the id {id} must not load")
            };
            assert!(detail.contains(edit.split(' ').next().unwrap()) && detail.contains(id), "{detail}");
        }
        // JSON (a Python mapping) likewise; the id alone sets its switch
        let json = |text: &str| Config::from_json(text);
        assert!(json(r#"{"legacy": {"enable": ["double-shapiro"]}}"#).unwrap().model.legacy_double_shapiro);
        assert!(
            json(r#"{"legacy": {"enable": ["double-shapiro"]}, "model": {"legacy_double_shapiro": false}}"#).is_err()
        );
        assert!(json(r#"{"model": {"gama": 1.0}}"#).is_err());
        // in code: a switch edited against its id is refused until the id goes
        let mut c = Config::legacy();
        c.media.ionosphere = IonosphereModel::Off;
        assert!(c.validate().is_err());
        c.legacy.enable.retain(|id| id != "ionex-igs");
        assert_eq!(Config::from_toml(&c.to_toml()).unwrap(), c);
        // of exclusive ids the one enabled last wins, and the list says so
        let mut c = Config::legacy();
        c.enable_legacy("ephemeris-de421").unwrap();
        assert_eq!(
            (c.ephemeris.planets.as_str(), c.legacy.enable.last().unwrap().as_str()),
            ("de421", "ephemeris-de421")
        );
        assert_eq!(Config::from_toml(&c.to_toml()).unwrap(), c);
    }

    /// `[stations] catalog` and `catalogue` are one key. The record keeps the spelling of 0.4.0, and
    /// with it the hash that products of 0.4.0 carry for the same configuration.
    #[test]
    fn catalog_in_either_spelling() {
        let load = |key: &str| Config::from_toml(&format!("[stations]\n{key} = \"sched\""));
        let (new, old) = (load("catalog").unwrap(), load("catalogue").unwrap());
        assert_eq!((new.stations.catalog, &new), (StationCatalogKind::Sched, &old));
        assert!(new.to_toml().contains("\ncatalogue = \"sched\"\n") && !new.to_toml().contains("catalog = "));
        assert!(Config::from_toml("[stations]\ncatalog = \"sched\"\ncatalogue = \"sched\"").is_err());
        let json = Config::from_json(r#"{"stations": {"catalog": "legacy-glo"}}"#).unwrap();
        assert_eq!(json.stations.catalog, StationCatalogKind::LegacyGlo);
        // beside the legacy id that sets it, the key is refused under either name
        for key in ["catalog", "catalogue"] {
            let text = format!("[stations]\n{key} = \"builtin\"\n[legacy]\nenable = [\"site-epoch-2000\"]");
            let Err(Error::Parse { detail, .. }) = Config::from_toml(&text) else { panic!("{key} beside the id") };
            assert!(detail.contains("site-epoch-2000"), "{detail}");
            // and the message names it as the file wrote it
            assert!(detail.starts_with(&format!("[stations] {key} is set")), "{detail}");
            let json = format!(r#"{{"stations":{{"{key}":"builtin"}},"legacy":{{"enable":["site-epoch-2000"]}}}}"#);
            let Err(Error::Parse { detail: mapping, .. }) = Config::from_json(&json) else { panic!("{key} in JSON") };
            assert_eq!(mapping, detail);
        }
        assert_eq!(
            Config::default().sha256(),
            "7038d5de6b3197a9b04c73187a6b6fb0291564b564d8aad117ab9069d86c1d1d",
            "the default configuration no longer has the hash of 0.4.0"
        );
    }

    /// Regression: the hash depended on the store path and on `offline`.
    #[test]
    fn hash_and_record_ignore_where_the_data_are() {
        let mut c = Config::default();
        (c.data.dir, c.data.offline) = ("/somewhere/else/".into(), true);
        assert_eq!(c.sha256(), Config::default().sha256());
        assert_eq!(c.recorded_toml(), Config::default().to_toml());
        assert_ne!(c.to_toml(), Config::default().to_toml());
        c.model.gamma = 0.5;
        assert_ne!(c.sha256(), Config::default().sha256());
    }
}
