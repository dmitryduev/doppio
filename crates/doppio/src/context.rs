//! The run context: everything a job needs for a UTC time span, resolved through the data store
//! (leap seconds first, then EOP, kernels, catalogues, media tables per day) or injected by the
//! caller. The gridded troposphere files are read when building an [`Observer`] for an unlisted
//! station. With both in hand, the observation computations are pure and thread-safe.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use doppio_core::{Body, EarthOrientation, Ephemeris, Epoch, Error, Result, State, Tdb, Tt, Utc, Vec3, Worldline};
use doppio_data::catalogs::sched_locations;
use doppio_data::eop::{C04Series, c04, finals_all, leap_seconds, load_leap_seconds};
use doppio_data::media::{
    IonexCenter, gpt3_grid, ionex, legacy_vmf1_site, v3gr_grid, v3gr_site, vmf3_grid, vmf3_orography, vmf3_site,
};
use doppio_data::{LeapSeconds, Resource, Store, esa, kernels};
use doppio_earth::{EarthModel, EopKind, EopSeries};
use doppio_ephem::{
    FRAME_EARTH_FIXED, FRAME_ITRF93, Interp, KernelBody, Kernels, Segment, Spk, TableOptions, TabulatedOrbit,
    epoch_from_et,
};
use doppio_media::vmf_grid::parse_orography;
use doppio_media::{ElectronDensity, Geodetic, Gpt3Grid, GridSite, Ionex, VmfSite};
use doppio_model::ModelOptions;
use doppio_station::itrf::itrf93_to_itrf2020;
use doppio_station::station::{Solution, Station};
use doppio_station::{Site, SourceCatalog, StationCatalog, sched};
use serde::{Deserialize, Serialize};

use crate::config::{
    Config, EopSource, IonosphereModel, SolarPlasma, StationCatalogue, StationsConfig, TroposphereModel, sha256_hex,
};
use crate::observe::{Observer, Target};

/// TPXO7.2 ocean-loading coefficients for 225 VLBI stations, as shipped with pypride
/// (`cats/tpxo72.blq`; computed with OLFG/OLMPP of H.-G. Scherneck, Onsala Space Observatory,
/// 2012-2015), verbatim. Origin and terms of the three files: `REFERENCES.md` at the root of the
/// repository.
const BLQ_TPXO72: &str = include_str!("../data/tpxo72.blq");
/// pypride `cats/glo.sit` and `cats/glo.vel` (the `legacy-glo` catalogue): generated from the VLBI
/// solution 2005d (ITRF2000 era); by their format and modification log station files of L. Petrov's
/// VLBI analysis (the headers name no author), with rows added later, some by the author of pypride.
/// Verbatim but for personal data masked in a few row comments.
const GLO_SIT: &str = include_str!("../data/glo.sit");
const GLO_VEL: &str = include_str!("../data/glo.vel");

/// Margin [s] before the start of the span for which data are loaded as well: up-leg epochs of
/// 2/3-way Doppler precede the reception by the round-trip light time.
// ponytail: 6 h covers a round trip out to Uranus; make it a function of the target for Neptune
// and beyond.
const LEAD: f64 = 6.0 * 3600.0;

/// One external file a run used.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FileUse {
    /// What it was used for (`planetary ephemeris`, `EOP`, `ionosphere`, ...).
    pub role: String,
    /// Path as used: relative to the data store for files inside it, absolute otherwise.
    pub path: String,
    /// SHA-256 (hex) of the file at `path`: as the store manifest recorded it for a file read as
    /// it was downloaded, else of the file as read (one placed by hand; the inflated copy of a
    /// `.Z`/`.gz` product, which is not the archive that `url` delivered).
    pub sha256: String,
    /// The URL that delivered the file, or the archive it was inflated from (from the store
    /// manifest).
    pub url: Option<String>,
}

/// How many daily EOP rows of each kind lie in the interpolation window of the span.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct EopKinds {
    pub r#final: u32,
    pub rapid: u32,
    pub predicted: u32,
}

/// Where the numbers of a product come from. Written as JSON into the metadata of every Parquet
/// file (key `doppio.provenance`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Provenance {
    pub doppio_version: String,
    /// The configuration in force, as TOML without `[data]` ([`Config::recorded_toml`]: the same
    /// record whatever the store path), and its SHA-256.
    pub config_toml: String,
    pub config_sha256: String,
    /// The UTC span the context was built for.
    pub span: [String; 2],
    /// The planetary ephemeris (name or path; `injected` if the caller supplied one).
    pub ephemeris: String,
    /// Every data file read, in load order.
    pub files: Vec<FileUse>,
    /// EOP row kinds used (final / rapid / predicted); all zero for an injected Earth orientation.
    pub eop_kinds: EopKinds,
    /// Stations that ran WITHOUT ocean loading because no BLQ coefficients were available.
    pub stations_without_ocean_loading: Vec<String>,
    /// Stations whose troposphere is TU Wien's gridded product because the site product lacks them.
    #[serde(default)]
    pub stations_on_grid: Vec<String>,
    /// Stations whose troposphere is the GPT3 climatology because the site product lacks them
    /// and the gridded product is not in use (VMF1, an injected site product).
    pub stations_on_gpt3: Vec<String>,
    /// Stations without a mount type / axis offset (no axis-offset and thermal terms).
    pub stations_without_axis_offset: Vec<String>,
    /// Coordinate provenance of every station used: name -> catalogue note.
    pub station_coordinates: BTreeMap<String, String>,
    /// Providers supplied by the caller instead of the data store.
    pub injected: Vec<String>,
    /// Anything else worth knowing (fallbacks taken while loading).
    pub notes: Vec<String>,
}

pub(crate) struct Tropo {
    pub site: Option<VmfSite>,
    pub gpt3: Gpt3Grid,
    /// Where the gridded product is read from for a station that `site` lacks: the store, if the
    /// VMF3 or V3GR site product came from it. Not for VMF1 (another mapping function) and not for
    /// an injected product (the caller chose its records).
    pub grid: Option<Store>,
}

/// The name under which the troposphere site product has a station: its catalogue name, else one
/// of its aliases (the product goes by IVS names: the YAMAGU32 of the schedules is its YAMAGUCH).
pub(crate) fn site_product_name<'a>(product: &VmfSite, station: &'a Station) -> Option<&'a str> {
    let has = |name: &&str| product.stations().binary_search(&name.trim().to_ascii_uppercase()).is_ok();
    std::iter::once(&station.name).chain(&station.aliases).map(String::as_str).find(has)
}

/// Everything a job needs, loaded once. `Sync`: share it between threads.
pub struct Context {
    pub(crate) config: Config,
    pub(crate) span: (Epoch<Utc>, Epoch<Utc>),
    pub(crate) eph: Arc<dyn Ephemeris>,
    pub(crate) earth: Arc<dyn EarthOrientation>,
    pub(crate) stations: StationCatalog,
    pub(crate) sources: SourceCatalog,
    pub(crate) spacecraft: Vec<(String, Arc<dyn Worldline>)>,
    pub(crate) tropo: Option<Tropo>,
    pub(crate) ionex: Option<Ionex>,
    pub(crate) plasma: Option<ElectronDensity>,
    pub(crate) opts: ModelOptions,
    pub(crate) provenance: Mutex<Provenance>,
}

/// Builds a [`Context`]: whatever is not injected is loaded through the data store.
pub struct ContextBuilder {
    config: Config,
    store: Option<Store>,
    leap: Option<LeapSeconds>,
    eph: Option<Arc<dyn Ephemeris>>,
    earth: Option<Arc<dyn EarthOrientation>>,
    eop: Option<EopSeries>,
    stations: Vec<Station>,
    targets: Vec<(String, Arc<dyn Worldline>)>,
    vmf: Option<VmfSite>,
    gpt3: Option<Gpt3Grid>,
    ionex: Option<Ionex>,
}

/// A body of the run's ephemeris as a worldline.
struct EphemerisTarget {
    eph: Arc<dyn Ephemeris>,
    body: Body,
}

impl Worldline for EphemerisTarget {
    fn state(&self, tdb: Epoch<Tdb>) -> Result<State> {
        self.eph.state(self.body, tdb)
    }
}

/// Files read while building, for the provenance.
#[derive(Default)]
struct Files(Vec<(String, PathBuf)>);

impl Files {
    fn read(&mut self, role: &str, path: &Path) -> Result<Vec<u8>> {
        let bytes =
            std::fs::read(path).map_err(|e| Error::Missing(format!("{role}: cannot read {} ({e})", path.display())))?;
        self.0.push((role.to_string(), path.to_path_buf()));
        Ok(bytes)
    }
    fn text(&mut self, role: &str, path: &Path) -> Result<String> {
        doppio_media::inflate_text(&self.read(role, path)?)
    }
}

/// The VMF3 parser accepts both kinds of daily records. A file put into the store by hand
/// must not switch the gradient term on or off behind the configuration's back.
fn vmf3_product(text: &str, gradients: bool) -> Result<VmfSite> {
    let site = VmfSite::parse_vmf3(text)?;
    if site.has_gradients() != gradients {
        let expected = if gradients { "V3GR with gradients" } else { "VMF3 without gradients" };
        return Err(Error::parse("troposphere site product", format!("expected {expected}; check the daily files")));
    }
    Ok(site)
}

#[test]
fn vmf3_columns_match_the_requested_product() {
    let plain = "ONSALA60 56654.00 0.0012 0.0005 2.3 0.05 1000 10 5";
    let with = format!("{plain} -0.7 0.3 0.1 -0.1");
    assert!(vmf3_product(plain, false).is_ok() && vmf3_product(&with, true).is_ok());
    assert!(vmf3_product(plain, true).unwrap_err().to_string().contains("V3GR with gradients"));
    assert!(vmf3_product(&with, false).unwrap_err().to_string().contains("VMF3 without gradients"));
}

/// `Store::fetch` with an error that names the resource and says how to get it.
fn fetch(store: &Store, r: &Resource, what: &str) -> Result<PathBuf> {
    store.fetch(r).map_err(|e| {
        Error::Missing(format!(
            "{what}: {} is not available in the data store {} ({e}). Download {} to that path, or run once \
             online (no DOPPIO_OFFLINE, [data] offline = false) so that doppio fetches it",
            r.usable_path(),
            store.root().display(),
            r.urls[0]
        ))
    })
}

/// A configured path: absolute as is, relative below the data store.
fn resolve(store: &Store, path: &str) -> PathBuf {
    let p = Path::new(path);
    if p.is_absolute() { p.to_path_buf() } else { store.root().join(p) }
}

impl ContextBuilder {
    /// Use this data store instead of `[data] dir` / `$DOPPIO_DATA` / `~/.doppio`.
    pub fn store(mut self, store: Store) -> Self {
        self.store = Some(store);
        self
    }
    /// Use this leap-second table instead of the store's `leap-seconds.list`.
    pub fn leap_seconds(mut self, table: LeapSeconds) -> Self {
        self.leap = Some(table);
        self
    }
    /// Use this solar-system ephemeris (no kernel is loaded; `[[spacecraft]]` entries with
    /// `kernels` or `mission` are then refused: inject their worldlines with [`Self::target`]).
    pub fn ephemeris(mut self, eph: Arc<dyn Ephemeris>) -> Self {
        self.eph = Some(eph);
        self
    }
    /// Use this Earth orientation (rotation and polar motion) as is.
    pub fn earth_orientation(mut self, earth: Arc<dyn EarthOrientation>) -> Self {
        self.earth = Some(earth);
        self
    }
    /// Use this daily EOP series with the `[eop]` options instead of a file of the store.
    pub fn eop(mut self, series: EopSeries) -> Self {
        self.eop = Some(series);
        self
    }
    /// Add a station, or replace the catalogue entry of the same name (its lookup keys are kept).
    pub fn station(mut self, station: Station) -> Self {
        self.stations.push(station);
        self
    }
    /// Add a near-field target (spacecraft, any BCRS worldline) under `name`.
    pub fn target(mut self, name: &str, worldline: Arc<dyn Worldline>) -> Self {
        self.targets.push((name.to_string(), worldline));
        self
    }
    /// Use this troposphere site product (VMF3 or VMF1) instead of the store's daily files.
    pub fn vmf(mut self, site: VmfSite) -> Self {
        self.vmf = Some(site);
        self
    }
    /// Use this GPT3 grid instead of the store's.
    pub fn gpt3(mut self, grid: Gpt3Grid) -> Self {
        self.gpt3 = Some(grid);
        self
    }
    /// Use these ionosphere maps instead of the store's daily IONEX files.
    pub fn ionex(mut self, maps: Ionex) -> Self {
        self.ionex = Some(maps);
        self
    }

    /// Resolve and load everything for the UTC span `[t0, t1]`.
    pub fn build(mut self, t0: Epoch<Utc>, t1: Epoch<Utc>) -> Result<Context> {
        if t1 < t0 {
            return Err(Error::out_of_range("time span", format!("{t1} is before {t0}")));
        }
        // the configuration is taken as it is: legacy ids were applied when it was loaded or by
        // `enable_legacy`, and `validate` refuses a switch edited against its id
        let config = self.config.clone();
        config.validate()?;
        let mut store = match self.store.take() {
            Some(store) => store,
            None => Store::configured(&config.data.dir, config.data.offline)?,
        };
        store.offline |= config.data.offline;
        let mut files = Files::default();
        let mut prov = Provenance {
            doppio_version: env!("CARGO_PKG_VERSION").to_string(),
            config_toml: config.recorded_toml(),
            config_sha256: config.sha256(),
            span: [format!("{t0}"), format!("{t1}")],
            ..Default::default()
        };

        // 1. leap seconds, before anything UTC-tagged is parsed
        match &self.leap {
            Some(table) => {
                table.ensure_covers(t1)?;
                table.install()?;
                prov.injected.push("leap seconds".into());
            }
            None => {
                let r = leap_seconds();
                load_leap_seconds(&store, &r, t1).map_err(|e| {
                    Error::Missing(format!(
                        "leap seconds: {} in the data store {} ({e}). Download {} to that path or run once online",
                        r.path,
                        store.root().display(),
                        r.urls[0]
                    ))
                })?;
                files.0.push(("leap seconds".into(), store.path_of(&r)));
            }
        }
        let lead = t0.shift(-LEAD);

        // 2. ephemeris and spacecraft
        let mut spacecraft = std::mem::take(&mut self.targets);
        let eph: Arc<dyn Ephemeris> = match self.eph.take() {
            Some(eph) => {
                if config.spacecraft.iter().any(|s| !s.kernels.is_empty() || s.mission.is_some()) {
                    return Err(Error::Other(
                        "an injected ephemeris cannot load [[spacecraft]] kernels: inject the worldline too".into(),
                    ));
                }
                prov.ephemeris = "injected".into();
                prov.injected.push("ephemeris".into());
                eph
            }
            None => {
                let pool = Arc::new(load_kernels(&config, &store, lead, t1, &mut files)?);
                prov.ephemeris = config.ephemeris.planets.clone();
                for sc in config.spacecraft.iter().filter(|s| !s.kernels.is_empty() || s.mission.is_some()) {
                    let body = spacecraft_body(sc)?;
                    spacecraft.push((sc.name.clone(), Arc::new(KernelBody::new(pool.clone(), body))));
                }
                pool
            }
        };
        let table = TableOptions {
            interp: if config.ephemeris.legacy_lagrange_tables { Interp::LegacyLagrange(9) } else { Interp::Auto },
            allow_ssb_center: config.ephemeris.allow_ssb_mixing,
        };
        for sc in &config.spacecraft {
            let orbit = match (&sc.horizons, &sc.oem) {
                (Some(p), _) => TabulatedOrbit::from_horizons(
                    &files.text("spacecraft orbit", &resolve(&store, p))?,
                    eph.clone(),
                    table,
                )?,
                (_, Some(p)) => {
                    TabulatedOrbit::from_oem(&files.text("spacecraft orbit", &resolve(&store, p))?, eph.clone(), table)?
                }
                _ => continue,
            };
            spacecraft.push((sc.name.clone(), Arc::new(orbit)));
        }

        // 3. Earth orientation
        let earth: Arc<dyn EarthOrientation> = match self.earth.take() {
            Some(earth) => {
                prov.injected.push("Earth orientation".into());
                earth
            }
            None => {
                let mut series = match self.eop.take() {
                    Some(series) => {
                        prov.injected.push("EOP series".into());
                        series
                    }
                    None => load_eop(&config, &store, t1, &mut files)?,
                };
                if config.eop.allow_missing_pole_offsets {
                    let n = series.zero_missing_pole_offsets();
                    if n > 0 {
                        prov.notes.push(format!("{n} EOP rows without dX, dY: pole offsets taken as zero"));
                    }
                }
                for t in [lead, t1] {
                    series.at(t).map_err(|e| {
                        Error::Missing(format!("EOP at {t} ({e}); choose another [eop] series or file"))
                    })?;
                }
                // rows inside the 4-point interpolation window of the span
                for (mjd, kind) in series.mjd().iter().zip(series.kind()) {
                    if (lead.day() - 1..=t1.day() + 2).contains(mjd) {
                        match kind {
                            EopKind::Final => prov.eop_kinds.r#final += 1,
                            EopKind::Rapid => prov.eop_kinds.rapid += 1,
                            EopKind::Predicted => prov.eop_kinds.predicted += 1,
                        }
                    }
                }
                Arc::new(EarthModel::new(series, config.eop.earth_options()))
            }
        };

        // 4. catalogues
        let mut stations = load_stations(&config, &store, &mut files, Some(&mut prov.notes))?;
        for st in std::mem::take(&mut self.stations) {
            prov.injected.push(format!("station {}", st.name));
            match stations.get_mut(&st.name) {
                Ok(old) => {
                    *old =
                        Station { name: old.name.clone(), code: old.code.clone(), aliases: old.aliases.clone(), ..st }
                }
                Err(_) => stations.insert(st)?,
            }
        }
        let sources = SourceCatalog::icrf3()?;

        // 5. media, per UTC day of the span
        let days: Vec<Epoch<Utc>> = (lead.day()..=t1.day()).map(|d| Epoch::new(d, 0.0)).collect();
        let mut gridded = false;
        let mut tropo = match config.media.troposphere {
            TroposphereModel::Off => None,
            model => {
                let gpt3 = match self.gpt3.take() {
                    Some(g) => {
                        prov.injected.push("GPT3 grid".into());
                        g
                    }
                    None => {
                        let path = fetch(&store, &gpt3_grid(true), "GPT3 grid (troposphere climatology)")?;
                        Gpt3Grid::parse(&files.text("troposphere (GPT3)", &path)?)?
                    }
                };
                let site = match (model, self.vmf.take()) {
                    (TroposphereModel::Gpt3, _) => None,
                    (_, Some(site)) => {
                        prov.injected.push("troposphere site product".into());
                        Some(site)
                    }
                    (_, None) => {
                        let vmf1 = model == TroposphereModel::Vmf1;
                        let mut text = String::new();
                        // the day after the span closes the last 6-hour interval
                        for day in lead.day()..=t1.day() + 1 {
                            let date = Epoch::new(day, 0.0);
                            let r = match model {
                                TroposphereModel::Vmf1 => legacy_vmf1_site(date),
                                TroposphereModel::V3gr => v3gr_site(date),
                                _ => vmf3_site(date),
                            };
                            match fetch(&store, &r, "troposphere site product") {
                                Ok(path) => text.push_str(&files.text("troposphere (site product)", &path)?),
                                Err(e) if day > t1.day() => prov.notes.push(format!(
                                    "no troposphere site product for the day after the span: epochs after 18 UT of \
                                     its last day use GPT3 ({e})"
                                )),
                                Err(e) => return Err(e),
                            }
                        }
                        gridded = !vmf1;
                        Some(if vmf1 {
                            VmfSite::parse_vmf1(&text)?
                        } else {
                            vmf3_product(&text, model == TroposphereModel::V3gr)?
                        })
                    }
                };
                Some(Tropo { site, gpt3, grid: None })
            }
        };
        let ionex_maps = match config.media.ionosphere {
            IonosphereModel::Off => None,
            _ if self.ionex.is_some() => {
                prov.injected.push("ionosphere maps".into());
                self.ionex.take()
            }
            model => {
                let center = if model == IonosphereModel::Igs { IonexCenter::Igs } else { IonexCenter::Code };
                let mut maps: Option<Ionex> = None;
                for &day in &days {
                    let path = fetch(&store, &ionex(center, false, day)?, "ionosphere maps (IONEX)")?;
                    let next = Ionex::from_bytes(&files.read("ionosphere (IONEX)", &path)?)?;
                    match &mut maps {
                        Some(m) => m.append(&next)?,
                        None => maps = Some(next),
                    }
                }
                maps
            }
        };
        let plasma = match config.media.solar_plasma {
            SolarPlasma::Off => None,
            SolarPlasma::Leblanc => Some(ElectronDensity::LEBLANC_1998),
            SolarPlasma::InverseSquare => Some(ElectronDensity::inverse_square(config.media.plasma_density_1au)),
        };

        prov.files = file_uses(&store, &files)?;
        if let (Some(tropo), true) = (&mut tropo, gridded) {
            tropo.grid = Some(store);
        }
        Ok(Context {
            opts: config.model_options(),
            config,
            span: (t0, t1),
            eph,
            earth,
            stations,
            sources,
            spacecraft,
            tropo,
            ionex: ionex_maps,
            plasma,
            provenance: Mutex::new(prov),
        })
    }
}

fn spacecraft_body(sc: &crate::config::SpacecraftConfig) -> Result<Body> {
    match (sc.id, &sc.mission) {
        (Some(id), _) => Ok(Body(id)),
        (None, Some(m)) => Ok(esa::mission(m)?.body),
        _ => Err(Error::Missing(format!("NAIF id of spacecraft {:?}", sc.name))),
    }
}

/// The kernel pool: planets, extras, spacecraft orbits, and the planet centre a planetocentric
/// orbit hangs on when the planetary ephemeris has only the system barycentre.
fn load_kernels(config: &Config, store: &Store, t0: Epoch<Utc>, t1: Epoch<Utc>, files: &mut Files) -> Result<Kernels> {
    let mut pool = Kernels::new();
    pool.options = config.ephemeris.kernel_options();
    let mut load = |pool: &mut Kernels, role: &str, path: PathBuf| -> Result<()> {
        pool.load(&path).map_err(|e| match e {
            Error::Io(e) => Error::Missing(format!("{role}: cannot read {} ({e})", path.display())),
            e => e,
        })?;
        files.0.push((role.to_string(), path));
        Ok(())
    };
    let planets = &config.ephemeris.planets;
    let path = if kernels::DE_NAMES.contains(&planets.as_str()) {
        fetch(store, &kernels::de(planets)?, "planetary ephemeris")?
    } else {
        resolve(store, planets)
    };
    load(&mut pool, "planetary ephemeris", path)?;
    for extra in &config.ephemeris.extra {
        load(&mut pool, "ephemeris (extra)", resolve(store, extra))?;
    }
    let mut bodies = Vec::new();
    for sc in &config.spacecraft {
        let paths = match &sc.mission {
            Some(m) => esa::orbit_spks(store, esa::mission(m)?, t0, t1).map_err(|e| {
                Error::Missing(format!(
                    "orbit of {} from the ESA SPICE Service for {t0} .. {t1} ({e}); the kernels belong under \
                     esa/<MISSION>/spk/ of the data store {}",
                    sc.name,
                    store.root().display()
                ))
            })?,
            None => sc.kernels.iter().map(|k| resolve(store, k)).collect(),
        };
        if !paths.is_empty() {
            bodies.push(spacecraft_body(sc)?);
        }
        for path in paths {
            load(&mut pool, "spacecraft orbit", path)?;
        }
    }
    // a planetocentric orbit needs the planet centre relative to its system barycentre
    let has = |pool: &Kernels, b: Body| pool.spks().iter().any(|s| s.segments().iter().any(|g| g.target == b));
    let centres: Vec<Body> = pool
        .spks()
        .iter()
        .flat_map(|s| s.segments())
        .filter(|g| bodies.contains(&g.target) && g.center.0 % 100 == 99 && (199..=999).contains(&g.center.0))
        .map(|g| g.center)
        .collect();
    for centre in centres {
        if has(&pool, centre) || config.ephemeris.legacy_planet_center_is_barycenter {
            continue;
        }
        if centre != Body::MARS {
            return Err(Error::Missing(format!(
                "ephemeris of {centre} relative to its system barycentre: add a satellite kernel to [ephemeris] extra"
            )));
        }
        let path = fetch(store, &kernels::mars_satellites(), "Mars centre (satellite ephemeris mar099s)")?;
        pool.load_targets(&path, &[Body::MARS, Body::PHOBOS, Body::DEIMOS])?;
        files.0.push(("planet centre (satellite ephemeris)".into(), path));
    }
    Ok(pool)
}

/// The daily EOP series of `[eop]`.
fn load_eop(config: &Config, store: &Store, t1: Epoch<Utc>, files: &mut Files) -> Result<EopSeries> {
    let c04_series = |series: C04Series, files: &mut Files| -> Result<EopSeries> {
        let path = fetch(store, &c04(series), "EOP (IERS C04)")?;
        EopSeries::parse_c04(&files.text("EOP", &path)?)
    };
    let finals = |files: &mut Files| -> Result<EopSeries> {
        let path = fetch(store, &finals_all(), "EOP (IERS finals2000A)")?;
        EopSeries::parse_finals(&files.text("EOP", &path)?)
    };
    if !config.eop.file.is_empty() {
        let text = files.text("EOP", &resolve(store, &config.eop.file))?;
        return EopSeries::parse_c04(&text).or_else(|_| EopSeries::parse_finals(&text));
    }
    match config.eop.series {
        EopSource::C04 => c04_series(C04Series::C20, files),
        EopSource::Finals => finals(files),
        EopSource::LegacyC14 => c04_series(C04Series::LegacyC14, files),
        EopSource::LegacyC08 => c04_series(C04Series::LegacyC08, files),
        EopSource::LegacyC05 => c04_series(C04Series::LegacyC05, files),
        EopSource::Auto => {
            let series = c04_series(C04Series::C20, files)?;
            // the 4-point interpolation reaches two days past the epoch
            if series.mjd().last().is_some_and(|&last| last >= t1.day() + 2) {
                Ok(series)
            } else {
                series.merge(&finals(files)?)
            }
        }
    }
}

/// The motion of one station segment as a position solution in ITRF2020, valid over the coverage
/// of the segment.
// ponytail: one linear solution per segment, which is all PINPOINT writes ("a constant position
// or constant velocity", PINPOINT User's Guide) and all the DSN and ESTRACK kernels hold. A
// segment that is not a straight line to 1 mm over its coverage is refused; evaluate the SPK at
// each epoch if such a kernel ever turns up.
// ponytail: the transformation as published, all 14 parameters. On the antennas ITRF2020 has
// too, the DSN table is closer with the rotation alone (43 against 69 mm rms at 2003.0,
// docs/verification/gr035_doppler.md), both within the 0.1 m the DSN states for it. Apply the
// rotation alone to a DSN kernel if its positions ever have to be better than that.
fn kernel_solution(spk: &Spk, seg: &Segment) -> Result<Solution> {
    // SPK epochs are TDB: at 1e-9 m/s the 2 ms between TDB and TT do not matter
    let tt = |et: f64| Epoch::<Tt>::new(51_544, 43_200.0 + et);
    let at = |et: f64| spk.station_state(seg, epoch_from_et(et)).map(|s| itrf93_to_itrf2020(s, tt(et)));
    // Validate the coverage before clamping. A corrupt DAF summary may be reversed or NaN.
    let start = at(seg.start)?;
    let reference = 0.0f64.clamp(seg.start, seg.stop);
    let state = at(reference)?;
    for (end, sample) in [(seg.start, start), (seg.stop, at(seg.stop)?)] {
        let off = (sample.pos - (state.pos + state.vel * (end - reference))).norm();
        if !off.is_finite() || off > 1e-3 {
            return Err(Error::Other(format!(
                "{}: the station of segment '{}' ({}) does not move at a constant velocity ({off:.3} m off the \
                 straight line at an end of its coverage), which is all that is read from a station kernel: \
                 give its coordinates at the epoch with [[stations.override]]",
                spk.name(),
                seg.name,
                seg.target
            )));
        }
    }
    Ok(Solution {
        pos: state.pos,
        vel: state.vel,
        epoch: tt(reference),
        valid_from: Some(tt(seg.start)),
        valid_until: Some(tt(seg.stop)),
    })
}

/// The ground stations of the SPK kernels of `[stations] kernels`, in ITRF2020: one station per
/// name, one position solution per segment in load order, so that a later file or segment takes
/// precedence where it has coverage, as in SPICE.
///
/// A station is a segment about the centre of the Earth (399) in the frame ITRF93, or in
/// EARTH_FIXED with an explicit ITRF93 binding. NAIF uses that binding for accurate work,
/// and the DSN kernel holds the same numbers under either name. (The ESTRACK kernel does not say
/// which terrestrial frame its geodetic coordinates are in; they are good to metres.) The name is
/// `DSSnn`, with NAIF's own `DSS-nn` as an alias, for the ids 3990nn that NAIF assigns to the DSN
/// antennas (NAIF IDs Required Reading, "Ground Stations"). The ids of other stations are defined
/// in frame kernels, which doppio does not read: their name is the segment identifier, where
/// PINPOINT writes the name of the site.
fn kernel_stations(
    cfg: &StationsConfig,
    cat: &StationCatalog,
    store: &Store,
    files: &mut Files,
) -> Result<Vec<Station>> {
    let mut out: Vec<Station> = Vec::new();
    for kernel in &cfg.kernels {
        let path = match kernel.as_str() {
            "earthstns" => fetch(store, &kernels::earth_stations(), "DSN station kernel")?,
            path => resolve(store, path),
        };
        let bytes = files.read("station kernel", &path)?;
        let sha256 = sha256_hex(&bytes);
        let file = path.file_name().map_or_else(|| kernel.clone(), |f| f.to_string_lossy().into_owned());
        let spk = Spk::from_bytes(&path.display().to_string(), &bytes)?;
        let mut stations = 0;
        for seg in spk.segments() {
            if seg.center != Body::EARTH {
                continue;
            }
            let frame = match seg.frame {
                FRAME_ITRF93 => "ITRF93",
                FRAME_EARTH_FIXED if cfg.earth_fixed_is_itrf93 => "EARTH_FIXED taken as ITRF93",
                FRAME_EARTH_FIXED => {
                    return Err(Error::Other(format!(
                        "{file}: EARTH_FIXED is an alias. Check the frame kernel and set [stations] earth_fixed_is_itrf93 = true only for an ITRF93 binding"
                    )));
                }
                _ => continue,
            };
            stations += 1;
            let id = seg.target.0;
            let (name, naif) = match (id, seg.name.trim()) {
                (399_005..=399_099, _) => (format!("DSS{:02}", id - 399_000), format!("DSS-{:02}", id - 399_000)),
                (_, "") => (id.to_string(), id.to_string()),
                (_, site) => (site.to_ascii_uppercase().replace(' ', "_"), site.to_string()),
            };
            let provenance =
                format!("SPK kernel {file} (SHA-256 {sha256}): {naif}, NAIF id {id}, {frame}, brought to ITRF2020");
            let solution = kernel_solution(&spk, seg)?;
            // Canonicalize before grouping. Otherwise a later segment under another name
            // may be discarded, or an earlier file can win over the last one.
            let name = cat.get(&name).or_else(|_| cat.get(&naif)).map_or(name, |st| st.name.clone());
            match out.iter_mut().find(|st| st.name == name) {
                Some(st) => {
                    st.solutions.push(solution);
                    if naif.starts_with("DSS-") && !st.aliases.contains(&naif) {
                        st.aliases.push(naif);
                    }
                    if !st.provenance.contains(&provenance) {
                        st.provenance = format!("{}; {provenance}", st.provenance);
                    }
                }
                None => {
                    let mut st = Station::new(name, solution, provenance);
                    if naif.starts_with("DSS-") {
                        st.aliases.push(naif);
                    }
                    out.push(st);
                }
            }
        }
        if stations == 0 {
            return Err(Error::Other(format!(
                "{}: no ground station in this kernel: a station is a segment about the Earth (399) in the frame \
                 ITRF93 (13000) or EARTH_FIXED (10081)",
                path.display()
            )));
        }
    }
    Ok(out)
}

/// Names that SCHED's stations catalogue gives to antennas whose entry in its locations catalogue
/// goes by another `DBNAME`: (`DBNAME`, station name). The station name is what SCHED writes as
/// the VEX `site_name`. Only the antennas that the builtin catalogue lacks.
// ponytail: six names by hand (stations_RDBE.dat of 2026-12). The complete mapping is that
// catalogue: fetch and read it (keyin with array values) when schedules bring more names.
const SCHED_STATION_NAMES: [(&str, &str); 6] = [
    ("CAMB32", "CAMBG32M"),
    ("JODLMKI", "JB1_MERL"),
    ("JB_Mk_2", "JB2_MERL"),
    ("VLA_E8", "VLA1"),
    ("ASKAP32", "ASKAP"),
    ("KP12", "KITTPEAK"),
];

/// The SCHED locations catalogue as a tier of `cat`: its stations that `cat` lacks are added, and
/// ITRF2020, the RFC and the pypride rows stay as they are, with one exception: the pypride row
/// of Dwingeloo was read off a map (its tag says so; it is 32 m from the entry of SCHED, 27 m of
/// that in height) and yields. With `first` the coordinates of SCHED replace those of every
/// station it has under the same name. Antenna parameters stay; a mount comes from SCHED where
/// the antenna tables have none. Without the file (offline and never fetched, or no answer) the
/// tier is left out and `notes` says so, unless it was asked to come `first`.
fn sched_tier(
    cat: &mut StationCatalog,
    first: bool,
    store: &Store,
    files: &mut Files,
    notes: Option<&mut Vec<String>>,
) -> Result<()> {
    let role = "station positions (SCHED locations catalogue)";
    // a copy that could not be refreshed is still the catalogue
    // A catalogue-only query uses the cache. Only a full run fetches the optional tier.
    let source = if notes.is_some() {
        fetch(store, &sched_locations(), role).or_else(|e| store.cached(&sched_locations()).map_err(|_| e))
    } else {
        store.cached(&sched_locations()).map_err(|e| {
            Error::Missing(format!(
                "{role}: {e}. Run `doppio data fetch sched-locations` or download {} to that path",
                sched_locations().urls[0]
            ))
        })
    };
    let path = match source {
        Ok(path) => path,
        Err(e) if first => return Err(e),
        Err(_) => {
            if let Some(notes) = notes {
                notes.push(format!(
                    "the SCHED locations catalogue ({}) is not in the data store: a station that the builtin catalogue \
                 lacks runs on the coordinates of the VEX file, and Dwingeloo on a map position 32 m from SCHED's. A \
                 run with the network fetches it, and so does `doppio data fetch sched-locations`",
                    sched_locations().path
                ));
            }
            return Ok(());
        }
    };
    let mut codes = Vec::new();
    for mut st in sched::parse_locations(&files.text(role, &path)?)? {
        // A SCHED code can name a different antenna in the IVS. Register the codes last.
        for code in std::mem::take(&mut st.aliases) {
            codes.push((st.name.clone(), code));
        }
        if !cat.contains(&st.name) {
            // As in plan::select_stations, list one antenna once when two names are within a
            // metre. Keep both keys so that either spelling in a schedule still resolves.
            let here = st.solutions.last().expect("a SCHED entry has a position").pos;
            let same = |old: &&Station| old.solutions.last().is_some_and(|s| (s.pos - here).norm() <= 1.0);
            if let Some(name) = cat.stations().iter().find(same).map(|s| s.name.clone()) {
                cat.add_alias(&name, &st.name)?;
            } else {
                cat.insert(st)?;
            }
            continue;
        }
        let old = cat.get_mut(&st.name)?;
        // not where the name is an alias or the code of another station
        let map_position = old.name == "DWINGELO" && old.provenance.contains("GoogleMaps");
        if (first || map_position) && old.name.eq_ignore_ascii_case(&st.name) {
            let antenna = old.provenance.find("; antenna:").map_or("", |at| &old.provenance[at..]);
            (old.solutions, old.provenance) = (st.solutions, st.provenance + antenna);
            old.psd.clear();
            if let (None, Some(mount)) = (old.mount, st.mount) {
                (old.mount, old.axis_offset) = (Some(mount), st.axis_offset);
                old.provenance.push_str("; antenna: SCHED locations");
            }
        }
    }
    for (name, alias) in SCHED_STATION_NAMES {
        if cat.contains(name) && !cat.contains(alias) {
            cat.add_alias(name, alias)?;
        }
    }
    for (name, code) in codes {
        if !cat.contains(&code) {
            cat.add_alias(&name, &code)?;
        }
    }
    Ok(())
}

/// The station catalogue of `[stations]`: catalogue choice, loading coefficients, aliases,
/// station kernels, coordinate overrides.
fn load_stations(
    config: &Config,
    store: &Store,
    files: &mut Files,
    notes: Option<&mut Vec<String>>,
) -> Result<StationCatalog> {
    let cfg = &config.stations;
    let mut cat = StationCatalog::builtin()?;
    if cfg.catalogue == StationCatalogue::LegacyGlo {
        for st in doppio_station::legacy::parse_stations(GLO_SIT, GLO_VEL, cfg.legacy_site_epoch_2000)? {
            match cat.get_mut(&st.name) {
                Ok(old) => {
                    (old.solutions, old.provenance) = (st.solutions, st.provenance);
                    old.psd.clear();
                }
                Err(_) => cat.insert(st)?,
            }
        }
    } else {
        sched_tier(&mut cat, cfg.catalogue == StationCatalogue::Sched, store, files, notes)?;
    }
    // an alias of a catalogue station is in force before the kernels are read (it can say that a
    // kernel's name is a station the catalogue has); one of a station that only a kernel holds waits
    let (now, later): (Vec<_>, Vec<_>) = cfg.aliases.iter().partition(|(_, name)| cat.contains(name));
    for (alias, name) in now {
        cat.add_alias(name, alias)?;
    }
    // The catalogue first: a kernel fills in the stations it lacks. What the catalogue has (some
    // of it checked against tracking data) a kernel replaces only where `prefer_kernel` says so.
    let mut held: Vec<(String, Option<Station>)> = Vec::new();
    for st in kernel_stations(cfg, &cat, store, files)? {
        let known = std::iter::once(&st.name).chain(&st.aliases).find_map(|n| cat.get(n).ok());
        match known.map(|old| old.name.clone()) {
            Some(name) => {
                // Keep the NAIF spelling even when the position stays the catalogue's.
                // DSS65 and DSS65A are different pads. Never infer which one DSS-65 means.
                for alias in &st.aliases {
                    if alias != "DSS-65" {
                        cat.add_alias(&name, alias)?;
                    }
                }
                held.push((name, Some(st)));
            }
            None => {
                held.push((st.name.clone(), None));
                cat.insert(st)?;
            }
        }
    }
    // A cached SCHED fallback must not displace a requested kernel. If the user
    // put SCHED first, only an explicit preference overrides that choice.
    let fallback: Vec<_> = held
        .iter()
        .filter_map(|(name, _)| {
            let old = cat.get(name).ok()?;
            (cfg.catalogue == StationCatalogue::Builtin && old.provenance.starts_with(sched::PROVENANCE))
                .then(|| name.clone())
        })
        .collect();
    for wanted in cfg.prefer_kernel.iter().chain(&fallback) {
        let name = cat.get(wanted).map(|st| st.name.clone()).unwrap_or_default();
        let Some((_, from_kernel)) = held.iter_mut().find(|(n, _)| *n == name) else {
            let names: Vec<&str> = held.iter().map(|(n, _)| n.as_str()).collect();
            return Err(Error::Missing(format!(
                "station {wanted:?} of [stations] prefer_kernel in the kernels of [stations] kernels, which hold {}",
                names.join(", ")
            )));
        };
        if let Some(st) = from_kernel.take() {
            let old = cat.get_mut(&name)?;
            // the antenna parameters stay the catalogue's, and so does the note on them
            let antenna = old.provenance.find("; antenna").map_or(String::new(), |i| old.provenance[i..].to_string());
            (old.solutions, old.provenance) = (st.solutions, st.provenance + &antenna);
            old.psd.clear();
        }
    }
    for (alias, name) in later {
        cat.add_alias(name, alias)?;
    }
    for o in &cfg.overrides {
        let solution = Solution {
            pos: Vec3::from(o.position),
            vel: Vec3::from(o.velocity),
            epoch: Epoch::parse(&o.epoch)?,
            valid_from: None,
            valid_until: None,
        };
        match cat.get_mut(&o.name) {
            Ok(st) => {
                (st.solutions, st.provenance) = (vec![solution], "configuration override".into());
                st.psd.clear();
            }
            Err(_) => cat.insert(Station::new(o.name.clone(), solution, "configuration override"))?,
        }
    }
    // last: a BLQ block may be named by an alias, or belong to a station an override added
    if cfg.ocean_loading {
        if cfg.blq.is_empty() {
            cat.apply_blq(BLQ_TPXO72)?;
        } else {
            cat.apply_blq(&files.text("ocean loading (BLQ)", &resolve(store, &cfg.blq))?)?;
        }
    }
    Ok(cat)
}

/// The station catalogue a run with `config` uses (catalogue choice, loading coefficients,
/// aliases, station kernels, coordinate overrides), without building a [`Context`]: nothing is
/// fetched but NAIF's DSN station kernel, if `[stations] kernels` names it and the store lacks it.
/// The SCHED locations catalogue takes part if the store already has it.
pub fn station_catalogue(config: &Config) -> Result<StationCatalog> {
    let store = Store::configured(&config.data.dir, config.data.offline)?;
    load_stations(config, &store, &mut Files::default(), None)
}

/// Provenance records of the files read: the URL from the store manifest where it knows the file,
/// and the hash of the file. The manifest's hash is that of the download: of another file when
/// what was read is the inflated sibling, which is therefore hashed here, as a file placed by
/// hand is.
// ponytail: a file read as it was downloaded keeps the manifest's hash and is not read again, so
// one changed since goes unnoticed here (`doppio data verify` finds it). Hashing all nine files
// of a GR035 run (129 MB, mostly kernels) took a start from 0.10 s to 0.33 s, per context; hash
// them all once that is cheap (sha2 on the SHA instructions of the CPU, or a hash kept per mtime).
fn file_uses(store: &Store, files: &Files) -> Result<Vec<FileUse>> {
    let manifest = store.list()?;
    let mut out: Vec<FileUse> = Vec::new();
    for (role, path) in &files.0 {
        let rel = path.strip_prefix(store.root()).map(|p| p.to_string_lossy().replace('\\', "/"));
        let known = rel.as_ref().ok().and_then(|rel| {
            manifest.iter().map(|c| &c.entry).find(|e| &e.path == rel || e.inflated.as_ref() == Some(rel))
        });
        let sha256 = match known {
            Some(e) if Some(&e.path) == rel.as_ref().ok() => e.sha256.clone(),
            _ => sha256_hex(&std::fs::read(path)?),
        };
        let url = known.map(|e| e.url.clone());
        let path = rel.unwrap_or_else(|_| path.to_string_lossy().into_owned());
        if !out.iter().any(|f| f.path == path) {
            out.push(FileUse { role: role.clone(), path, sha256, url });
        }
    }
    Ok(out)
}

fn note(list: &mut Vec<String>, name: &str) {
    if !list.iter().any(|n| n == name) {
        list.push(name.to_string());
        list.sort();
    }
}

impl Context {
    /// Load everything for the UTC span `[t0, t1]` through the data store.
    pub fn new(config: Config, t0: Epoch<Utc>, t1: Epoch<Utc>) -> Result<Context> {
        Context::builder(config).build(t0, t1)
    }

    /// Start building a context, to inject providers (tests, validation, custom data).
    pub fn builder(config: Config) -> ContextBuilder {
        ContextBuilder {
            config,
            store: None,
            leap: None,
            eph: None,
            earth: None,
            eop: None,
            stations: Vec::new(),
            targets: Vec::new(),
            vmf: None,
            gpt3: None,
            ionex: None,
        }
    }

    /// The configuration in force.
    pub fn config(&self) -> &Config {
        &self.config
    }
    /// The UTC span the context was built for.
    pub fn span(&self) -> (Epoch<Utc>, Epoch<Utc>) {
        self.span
    }
    pub fn ephemeris(&self) -> &Arc<dyn Ephemeris> {
        &self.eph
    }
    pub fn earth_orientation(&self) -> &Arc<dyn EarthOrientation> {
        &self.earth
    }
    pub fn stations(&self) -> &StationCatalog {
        &self.stations
    }
    pub fn sources(&self) -> &SourceCatalog {
        &self.sources
    }
    pub fn model_options(&self) -> &ModelOptions {
        &self.opts
    }
    /// Names of the near-field targets known by name (configured and injected spacecraft).
    pub fn spacecraft(&self) -> Vec<&str> {
        self.spacecraft.iter().map(|(n, _)| n.as_str()).collect()
    }
    /// Where the numbers come from, including what was learnt since the context was built
    /// (stations that ran without loading coefficients, ...).
    pub fn provenance(&self) -> Provenance {
        self.provenance.lock().unwrap().clone()
    }

    /// Record in the provenance notes what a run did that its numbers do not show; once, however
    /// many products of the context do it.
    pub(crate) fn note(&self, text: String) {
        let mut p = self.provenance.lock().unwrap();
        if !p.notes.contains(&text) {
            p.notes.push(text);
        }
    }

    /// The geocentre as an observer: the phase centre of correlator delay tables.
    pub fn geocentre(&self) -> Observer {
        Observer::geocentre()
    }

    /// A station of the catalogue by name, alias or code.
    pub fn observer(&self, name: &str) -> Result<Observer> {
        self.observer_for(self.stations.get(name)?.clone())
    }

    /// An observer from station data that need not be in the catalogue (e.g. VEX coordinates).
    /// A station without ocean-loading coefficients runs without that term and is recorded in
    /// the provenance. A station that the troposphere site product lacks gets TU Wien's gridded
    /// product at its place: read from the store here, and fetched into it if need be.
    pub fn observer_for(&self, station: Station) -> Result<Observer> {
        station.itrs_state(self.span.0.to_tt())?;
        let has_blq = station.ocean_loading.is_some();
        let options = self.config.stations.displacement_options(has_blq);
        let site = Site::new(station, self.earth.clone(), self.eph.clone(), options)?;
        let station = site.station();
        let unlisted = |vmf: &VmfSite| !vmf.stations().iter().any(|s| s.eq_ignore_ascii_case(&station.name));
        let grid = match &self.tropo {
            Some(Tropo { site: Some(vmf), grid: Some(store), .. }) if unlisted(vmf) => {
                Some(Arc::new(self.grid_site(store, vmf.has_gradients(), &site)?))
            }
            _ => None,
        };
        {
            let mut p = self.provenance.lock().unwrap();
            if self.config.stations.ocean_loading && !has_blq {
                note(&mut p.stations_without_ocean_loading, &station.name);
            }
            if station.mount.is_none() || station.axis_offset.is_none() {
                note(&mut p.stations_without_axis_offset, &station.name);
            }
            if let Some(Tropo { site: Some(vmf), .. }) = &self.tropo
                && unlisted(vmf)
            {
                note(if grid.is_some() { &mut p.stations_on_grid } else { &mut p.stations_on_gpt3 }, &station.name);
            }
            p.station_coordinates.insert(station.name.clone(), station.provenance.clone());
        }
        Ok(Observer::station(site, grid))
    }

    /// The gridded troposphere product at a station: the epochs of the days the site product was
    /// loaded for, from `store`. The files join the provenance.
    fn grid_site(&self, store: &Store, gradients: bool, site: &Site) -> Result<GridSite> {
        let what = format!("troposphere grid for {} (not in the site product)", site.station().name);
        let mut files = Files::default();
        let path = fetch(store, &vmf3_orography(false), &what)?;
        let orography = parse_orography(&files.text("troposphere (grid heights)", &path)?)?;
        let (first, after) = (self.span.0.shift(-LEAD).day(), self.span.1.day() + 1);
        let mut late = None;
        let epochs = (first..=after)
            .flat_map(|day| [0, 6, 12, 18].map(|hour| (day, hour)))
            .filter(|&(day, hour)| day < after || hour == 0)
            .filter_map(|(day, hour)| {
                let date = Epoch::new(day, 0.0);
                let r = if gradients { v3gr_grid(date, hour) } else { vmf3_grid(date, hour, false) };
                match r.and_then(|r| fetch(store, &r, &what)) {
                    Ok(path) => Some(files.text("troposphere (grid)", &path)),
                    // as for the site product: 00 UT of the day after closes the last interval
                    Err(e) if day == after => {
                        late = Some(format!(
                            "no troposphere grid for the day after the span: epochs after 18 UT of its last day \
                             use GPT3 ({e})"
                        ));
                        None
                    }
                    Err(e) => Some(Err(e)),
                }
            });
        let g = site.geodetic();
        let gridded = GridSite::new(&Geodetic { lat: g.lat, lon: g.lon, height: g.height }, &orography, epochs)?;
        let read = file_uses(store, &files)?;
        let mut p = self.provenance.lock().unwrap();
        for file in read {
            if !p.files.iter().any(|f| f.path == file.path) {
                p.files.push(file);
            }
        }
        if let Some(late) = late.filter(|note| !p.notes.contains(note)) {
            p.notes.push(late);
        }
        Ok(gridded)
    }

    /// Resolve a target by name: configured/injected spacecraft, then solar-system bodies
    /// (`sun`, `moon`, planet names or a NAIF id; a planet whose centre the ephemeris lacks is
    /// its system barycentre), then radio sources of ICRF3 (any of their names).
    pub fn target(&self, name: &str) -> Result<Target> {
        if let Some((n, line)) = self.spacecraft.iter().find(|(n, _)| n.eq_ignore_ascii_case(name)) {
            return Ok(Target::body(n, line.clone()));
        }
        const BODIES: [(&str, Body); 12] = [
            ("sun", Body::SUN),
            ("mercury", Body::MERCURY),
            ("venus", Body::VENUS),
            ("moon", Body::MOON),
            ("mars", Body::MARS),
            ("phobos", Body::PHOBOS),
            ("deimos", Body::DEIMOS),
            ("jupiter", Body::JUPITER),
            ("saturn", Body::SATURN),
            ("uranus", Body(799)),
            ("neptune", Body(899)),
            ("pluto", Body(999)),
        ];
        let body = match BODIES.iter().find(|(n, _)| n.eq_ignore_ascii_case(name)) {
            Some(&(_, b)) => Some(b),
            None => name.parse::<i32>().ok().map(Body),
        };
        if let Some(body) = body {
            let tdb = self.eph.tdb(self.span.0.to_tt());
            let barycentre = Body(body.0 / 100);
            let body = match self.eph.state(body, tdb) {
                Ok(_) => body,
                Err(_) if body.0 % 100 == 99 && self.eph.state(barycentre, tdb).is_ok() => barycentre,
                Err(e) => return Err(e),
            };
            return Ok(Target::body(&body.to_string(), Arc::new(EphemerisTarget { eph: self.eph.clone(), body })));
        }
        // ponytail: catalogue-epoch direction; galactic aberration (<= 70 uas by 2027) is available
        // as `Source::direction_at` if someone needs it
        let source = self.sources.get(name)?;
        Ok(Target::source(&source.iers, source.ra, source.dec))
    }
}
