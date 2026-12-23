//! The legacy-defect registry: every place where pypride deviated from correct physics (or used
//! an input that has since been superseded) and for which the workspace has a switch.
//!
//! One static table, [`DEFECTS`], drives [`Config::legacy`], `[legacy] enable = [...]`, the CLI,
//! the TUI "bug museum" and the verification experiments that re-derive the residuals of the
//! 2012/2016 papers term by term. Sizes quoted in `effect` were measured by the tests of the crate
//! that owns the switch and by the experiments under `docs/verification`; none is measured here.

use doppio_core::{Error, Result};

use crate::config::{Config, EopSource, IonosphereModel, Nutation, OceanTides, StationCatalogKind, TroposphereModel};

/// Which observables a defect changes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Affects {
    Delay,
    Doppler,
    Both,
}

/// One pypride defect (or superseded input) with a switch.
#[derive(Clone, Copy, Debug)]
pub struct Defect {
    /// Stable id, as used in `[legacy] enable`.
    pub id: &'static str,
    pub title: &'static str,
    /// Where in the legacy code: `file:line` (`vintlib.py`, `classes.py`, `vispy.py` are under
    /// `src/pypride/`).
    pub location: &'static str,
    pub affects: Affects,
    /// Measured size, from the tests of the crate owning the switch.
    pub effect: &'static str,
    /// Sets what the defect stands for in a [`Config`].
    pub apply: fn(&mut Config),
}

use Affects::{Both, Delay, Doppler};

/// Every defect, grouped by subsystem. Mutually exclusive choices are adjacent and ordered so
/// that enabling all leaves the one pypride shipped with: `eop-c04-14` and `ephemeris-de405`.
pub static DEFECTS: [Defect; 33] = [
    // --- relativistic models (doppio-model)
    Defect {
        id: "double-shapiro",
        title: "Gravitational delay of all bodies but the Earth counted twice in the near-field (Moyer) delay",
        location: "vintlib.py:16923 (also 16561, 16894-16910)",
        affects: Delay,
        effect: "+-479 ps diurnal on a geocenter-station baseline at the GR035 (MEX) geometry, +-593 ps at EM081c (VEX)",
        apply: |c| c.model.legacy_double_shapiro = true,
    },
    Defect {
        id: "shapiro-rate-bracket",
        title: "2GM/c^2 added to range rates instead of distances in the Doppler relativistic term",
        location: "vintlib.py:17320-17324, 17633-17637",
        affects: Doppler,
        effect: "+1.80 mHz on 2/3-way X-band Doppler at GR035, +5.68 mHz at the EM081c geometry; constant over a pass",
        apply: |c| c.model.legacy_shapiro_rate_bracket = true,
    },
    Defect {
        id: "point-mass-earth-clock",
        title: "Station clocks as proper time in a point-mass Earth potential (no J2) instead of TT",
        location: "vintlib.py:17318-17331, 17631-17644",
        affects: Doppler,
        effect: "-7.55e-13 P2(sin lat) + g H/c^2 (1.09e-13 per km of height) per station, one-way and three-way: +4.66 mHz three-way at X band from latitude -31 to 60 deg at sea level; zero two-way",
        apply: |c| c.model.legacy_point_mass_earth_clock = true,
    },
    Defect {
        id: "no-simultaneity",
        title: "Station 2 taken at the GCRS epoch of station 1 (no relativity of simultaneity)",
        location: "vintlib.py:16622-16623 (also 15998, 16413)",
        affects: Delay,
        effect: "-0.71..+0.66 ps (MEX-like), -1.12..+0.14 ps (VEX-like) geocenter-station; bound 3.3 ps",
        apply: |c| c.model.legacy_no_simultaneity = true,
    },
    Defect {
        id: "earth-shapiro",
        title: "The Earth's own gravitational delay dropped or unregularized",
        location: "vintlib.py:15809-15810, 15867-15868, 16899, 17101",
        affects: Delay,
        effect: "far field with a geocentric station: -18.4 ps at 60 deg elevation; Moyer near field: +328 ps near-constant",
        apply: |c| c.model.legacy_earth_shapiro = true,
    },
    Defect {
        id: "receiver-velocity",
        title: "Receiver BCRS velocity with an element-wise v^2 and L_C/c^2",
        location: "vintlib.py:17172-17174",
        affects: Doppler,
        effect: "+0.096 mHz on the real GR035 geometry (-1e-8 of the receiver's rotational Doppler)",
        apply: |c| c.model.legacy_receiver_velocity = true,
    },
    // --- Earth orientation (doppio-earth, doppio-data)
    Defect {
        id: "ut1-utc-interpolation",
        title: "UT1-UTC interpolated across leap seconds, without zonal-tide regularization",
        location: "vintlib.py:2612, 2628",
        affects: Both,
        effect: "0.5 s of UT1 at noon of a leap-second day (356 m at the equator); 0.2-0.5 mm away from leap seconds",
        apply: |c| c.eop.legacy_ut1_utc_interpolation = true,
    },
    Defect {
        id: "frozen-eop-rate",
        title: "Earth-rotation rate matrix by +-1 s difference with EOP frozen (no LOD, no sub-daily rates)",
        location: "vintlib.py:5693-5714",
        affects: Doppler,
        effect: "9.0e-6 m/s at the equator on 2013-12-28/29 (0.25 mHz one-way X band); 7.8e-6 m/s on 2011-03-28",
        apply: |c| c.eop.legacy_frozen_eop_rate = true,
    },
    Defect {
        id: "nutation-iau2000a",
        title: "IAU 2000A X, Y, s combined with dX, dY referred to IAU 2006/2000A",
        location: "vintlib.py:5804",
        affects: Both,
        effect: "pole offset (-17, -58) uas in 2011-03, (-30, -69) uas in 2013-12: 1.9-2.3 mm at the surface",
        apply: |c| c.eop.nutation = Nutation::Iau2000A,
    },
    Defect {
        id: "no-ut1-libration",
        title: "Libration applied to polar motion but not to UT1",
        location: "vintlib.py:2576-2653, 2957",
        affects: Both,
        effect: "up to 2.71 us of UT1 = 1.26 mm at the equator; rate 1.8e-7 m/s",
        apply: |c| c.eop.legacy_no_ut1_libration = true,
    },
    Defect {
        id: "ocean-tides-iers2010",
        title: "Sub-daily EOP from the IERS 2010 model (a superseded model choice, not a bug)",
        location: "vintlib.py:2692",
        affects: Both,
        effect: "vs Desai-Sibois 2016: up to 76 uas in polar motion, 3.8 us in UT1; 2.0-2.1 mm at the paper epochs",
        apply: |c| c.eop.ocean_tides = OceanTides::Iers2010,
    },
    Defect {
        id: "eop-c04-05",
        title: "EOP series 05 C04 (ends 2012-01-03)",
        location: "vintlib.py:11925-11946 (cats/eopc04.cat)",
        affects: Both,
        effect: "UT1-UTC minus 20 C04: -44.2 / -49.9 / +6.0 us on 2010-08-23, 2010-09-20, 2011-03-28",
        apply: |c| c.eop.series = EopSource::LegacyC05,
    },
    Defect {
        id: "eop-c04-08",
        title: "EOP series 08 C04 (frozen 2020-03-13)",
        location: "vintlib.py:11925-11946 (cats/eopc04.cat)",
        affects: Both,
        effect: "UT1-UTC minus 20 C04: -21.9 us on 2011-03-28, +4.3 / +3.4 us on 2013-12-28/29",
        apply: |c| c.eop.series = EopSource::LegacyC08,
    },
    Defect {
        id: "eop-c04-14",
        title: "EOP series 14 C04 (final IERS file; pypride shipped an earlier vintage of it)",
        location: "vintlib.py:11925-11946 (cats/eopc04.cat)",
        affects: Both,
        effect: "UT1-UTC minus 20 C04 in the final IERS 14 C04: +139.8 us on 2011-03-28 (2.1 mas, 6.5 cm, 217 ps), -10.1 / -11.7 us on 2013-12-28/29. The copy pypride shipped (ends 2018-06-28) has -9.6 us on 2011-03-28",
        apply: |c| c.eop.series = EopSource::LegacyC14,
    },
    // --- ephemerides (doppio-ephem, doppio-data)
    Defect {
        id: "single-f64-jd",
        title: "Planetary ephemeris queried with the TDB Julian date in a single f64 (40 us quantization)",
        location: "vintflib.f:11838-11839 (call sites e.g. vintlib.py:1072-1091)",
        affects: Both,
        effect: "Earth wrt SSB: 0.61 m max, 0.35 m rms of white noise (DE440, 2013-12-29)",
        apply: |c| c.ephemeris.legacy_single_f64_jd = true,
    },
    Defect {
        id: "planet-centre-barycentre",
        title: "Planetocentric ESOC orbits attached to the planetary-system barycenter",
        location: "vintlib.py:1076-1084",
        affects: Both,
        effect: "MEX over GR035: 0.10-0.21 m, up to 39 um/s = +-2.19 mHz two-way X band; zero for Venus",
        apply: |c| c.ephemeris.legacy_planet_center_is_barycenter = true,
    },
    Defect {
        id: "lagrange-tables",
        title: "Independent 9-point Lagrange interpolation of each component of tabulated orbits",
        location: "vintlib.py:914-1176 (lagint: vintflib.f:1-76)",
        affects: Both,
        effect: "on ESOC nodes: <= 3.1e-4 m, 2.3e-7 m/s (5.4 uHz at MEX pericenter); applies to horizons/oem spacecraft only",
        apply: |c| c.ephemeris.legacy_lagrange_tables = true,
    },
    Defect {
        id: "ephemeris-de421",
        title: "Planetary ephemeris DE421 (written by ipy/inp.py)",
        location: "inp.cfg [Ephemerides] jpl_eph; vintlib.py:1076-1093",
        affects: Both,
        effect: "Mars on 2013-12-29: DE440 - DE421 = (+0.21, +0.22) mas in (RA cos Dec, Dec). The switch also changes the Mars-center convention: NAIF's de421.bsp carries a zero Mars-center offset, so a planetocentric orbit hangs on the Mars-system barycenter, as under planet-centre-barycentre. GR035 Doppler, arc means: -1.62..+1.66 mHz in all, of which the barycenter convention is -1.59..+1.48 mHz and the ephemeris itself at most 0.3 mHz (docs/verification/gr035_doppler.md)",
        apply: |c| c.ephemeris.planets = "de421".into(),
    },
    Defect {
        id: "ephemeris-de405",
        title: "Planetary ephemeris DE405 (pypride default until 2016-06-28; what ESOC orbits are tied to)",
        location: "inp.cfg [Ephemerides] jpl_eph; vintlib.py:1076-1093",
        affects: Both,
        effect: "Mars on 2013-12-29: DE440 - DE405 = (-0.66, -0.53) mas; Venus 2011-03-28 mixed DE405/DE421: (-0.15, +0.82) mas. The switch also changes the Mars-center convention: NAIF's de405.bsp carries a zero Mars-center offset, so a planetocentric orbit hangs on the Mars-system barycenter, as under planet-centre-barycentre. GR035 Doppler, arc means: -1.00..+1.42 mHz in all, of which the barycenter convention is -1.59..+1.48 mHz and the ephemeris itself at most 0.6 mHz (docs/verification/gr035_doppler.md)",
        apply: |c| c.ephemeris.planets = "de405".into(),
    },
    // --- stations (doppio-station)
    Defect {
        id: "site-epoch-2000",
        title: "Every glo.sit row taken at epoch 2000.0 (ITRF2000 rows are at 1997.0), first row of a name only",
        location: "cats/glo.sit:3; vintlib.py:12898-12908, 12978-12984",
        affects: Both,
        effect: "stations moved by 5.6 cm median, 21.3 cm max at 2013-12-29 (39 ITRF2000 stations); the catalog itself puts HART15M 1.6 m and KATH12M 246 m from ITRF2020",
        apply: |c| {
            c.stations.catalog = StationCatalogKind::LegacyGlo;
            c.stations.legacy_site_epoch_2000 = true;
        },
    },
    Defect {
        id: "frozen-tide-rate",
        title: "Step-1 solid tide frozen in the numerical station velocity",
        location: "vintlib.py:13795-13796, 13851-13885",
        affects: Doppler,
        effect: "1.7-2.9e-5 m/s on 2013-12-29: 0.47-0.81 mHz one-way at 8.4 GHz per station, almost purely radial",
        apply: |c| c.stations.legacy_frozen_tide_rate = true,
    },
    Defect {
        id: "pole-tide",
        title: "Pole tide with latitude as co-latitude, wrong sign of m2 and the 2010 mean pole",
        location: "vintlib.py:14863-14912",
        affects: Both,
        effect: "1.4-6.9 mm (4.6-23 ps) on 2011-03-28, 1.5-3.9 mm (5-13 ps) on 2013-12-29, quasi-constant",
        apply: |c| c.stations.legacy_pole_tide = true,
    },
    Defect {
        id: "otl-en-swap",
        title: "East and north ocean-loading components swapped",
        location: "vintlib.py:14728",
        affects: Both,
        effect: "horizontal error 0.9-8.4 mm rms, up to 16.6 mm = 55 ps (Sheshan); rate up to 1.6e-6 m/s",
        apply: |c| c.stations.legacy_otl_en_swap = true,
    },
    Defect {
        id: "thermal-sign",
        title: "Antenna thermal deformation applied with the opposite sign",
        location: "vintlib.py:14990-15016 with 12529-12533",
        affects: Delay,
        effect: "twice the effect: up to 11.95 mm = 39.9 ps (Effelsberg, 10 deg elevation, dT = +15 K)",
        apply: |c| c.stations.legacy_thermal_sign = true,
    },
    // --- propagation media (doppio-media, doppio-data)
    Defect {
        id: "iono-pierce-point",
        title: "Ionospheric pierce point: longitude never wrapped, division by sin(lat_station)",
        location: "vintlib.py:15493-15503; classes.py:1086-1088, 2242, 2328",
        affects: Both,
        effect: "slant TEC error rms/max at 8.4 GHz on 2013-12-28: 271/655 ps (Yebes), 629/1743 ps (SC-VLBA), 87/217 ps (New Norcia)",
        apply: |c| c.media.legacy_pierce_point = true,
    },
    Defect {
        id: "iono-group-sign-for-phase",
        title: "Ionospheric Doppler / carrier phase with the group-delay sign",
        location: "vintlib.py:12812; vispy.py:882-885",
        affects: Doppler,
        effect: "twice the true ionospheric Doppler: 0.36-1.64 mHz rms per downlink at 8.42 GHz on 2013-12-28. SFXC .del tables then carry the dispersive terms at the group sign unless told otherwise (pypride's delay_type = group; doppio leaves them out): (-0.39, +0.05) mas with 0.25 mas scatter on GR035 phase referencing (docs/verification/gr035_offsets.md)",
        apply: |c| c.media.legacy_group_sign_for_phase = true,
    },
    Defect {
        id: "iono-no-map-rotation",
        title: "TEC maps interpolated in time at fixed geographic longitude (no Sun-fixed rotation)",
        location: "vintlib.py:15514-15534",
        affects: Both,
        effect: "0.84-1.98 TECU rms (16-38 ps at 8.4 GHz), max 5.7 TECU (109 ps, HartRAO)",
        apply: |c| c.media.legacy_no_map_rotation = true,
    },
    Defect {
        id: "ionex-igs",
        title: "IGS combined ionosphere maps (superseded input; pypride's iono_model = igs)",
        location: "inp.cfg:56; vintlib.py:11887-11897",
        affects: Both,
        effect: "IGS minus CODE on 2013-12-28: mean +0.65, rms 1.68, max 10.9 TECU = 32 ps rms, 208 ps max zenith at 8.4 GHz",
        apply: |c| c.media.ionosphere = IonosphereModel::Igs,
    },
    Defect {
        id: "tropo-vmf1",
        title: "VMF1 site-wise troposphere (superseded input; pypride's tropo_model = wien)",
        location: "vintlib.py:11811-11820",
        affects: Both,
        effect: "VMF1 vs VMF3 mapping: within 4e-3 relative at 5 deg elevation; phase-referenced position (+0.01, -0.01) mas on GR035, (+0.03, +0.44) mas on EM081c",
        apply: |c| c.media.troposphere = TroposphereModel::Vmf1,
    },
    // --- product layer (doppio-io, used by this crate)
    Defect {
        id: "dec-sign",
        title: "Declination sign lost for -1 deg < Dec < 0",
        location: "vintlib.py:12887-12889",
        affects: Delay,
        effect: "source misplaced by 2|Dec|, up to 2 deg",
        apply: |c| c.legacy.dec_sign = true,
    },
    Defect {
        id: "mode-frequency",
        title: "One observing frequency per VEX mode (first channel of the first $FREQ) for every station's ionosphere",
        location: "vispy.py:79-81",
        affects: Delay,
        effect: "GR035: 8332.00 MHz instead of the 8420.77 MHz carrier, ionospheric delay x1.0214",
        apply: |c| c.legacy.mode_frequency = true,
    },
    Defect {
        id: "ramp-first-match",
        title: "First uplink-table row covering the epoch wins silently",
        location: "vintlib.py:12319-12362",
        affects: Doppler,
        effect: "ramp.mex lines 75-76: 64794 s ambiguous between New Norcia and Cebreros; 43780 Hz at a row boundary",
        apply: |c| c.legacy.ramp_first_match = true,
    },
    Defect {
        id: "del-negate-phase",
        title: "bindel.dump writes the .del phase column negated",
        location: "classes.py:2488-2495 (also bin/sfxcdel.py:107-114)",
        affects: Delay,
        effect: "error = 2 x phase column (only non-zero with Doppler/ionosphere phase corrections)",
        apply: |c| c.legacy.del_negate_phase = true,
    },
];

/// Other spellings that are read, with the id each one names. The ids themselves stay as they
/// are: they are in the recorded configuration, and so in its hash.
const ALSO: [(&str, &str); 1] = [("planet-center-barycenter", "planet-centre-barycentre")];

/// Look a defect up by id, or by another spelling of it.
pub fn defect(id: &str) -> Result<&'static Defect> {
    let id = ALSO.iter().find(|(other, _)| *other == id).map_or(id, |(_, id)| id);
    DEFECTS.iter().find(|d| d.id == id).ok_or_else(|| {
        let known: Vec<&str> = DEFECTS.iter().map(|d| d.id).collect();
        Error::Missing(format!("legacy defect {id:?} (known: {})", known.join(", ")))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn registry_is_consistent() {
        let mut ids: Vec<&str> = DEFECTS.iter().map(|d| d.id).collect();
        ids.sort_unstable();
        ids.dedup();
        assert_eq!(ids.len(), DEFECTS.len(), "duplicate ids");
        // every defect changes the configuration, and only away from the default
        for d in &DEFECTS {
            let mut c = Config::default();
            (d.apply)(&mut c);
            assert_ne!(c, Config::default(), "{} does nothing", d.id);
            assert!(d.location.contains(':') && !d.title.is_empty() && !d.effect.is_empty(), "{}", d.id);
        }
        let legacy = Config::legacy();
        assert_eq!(legacy.legacy.enable.len(), DEFECTS.len());
        assert_eq!(legacy.validate().ok(), Some(()));
        // the exclusive choices end on what pypride shipped with
        assert_eq!((legacy.eop.series, legacy.ephemeris.planets.as_str()), (EopSource::LegacyC14, "de405"));
        // every legacy_* switch of the option structs is reachable through the registry
        let (m, e, s, i, k) = (
            legacy.model.model_options(),
            legacy.eop.earth_options(),
            legacy.stations.displacement_options(true),
            legacy.media.iono_options(),
            legacy.ephemeris.kernel_options(),
        );
        assert!(m.legacy_double_shapiro && m.legacy_shapiro_rate_bracket && m.legacy_point_mass_earth_clock);
        assert!(m.legacy_no_simultaneity && m.legacy_earth_shapiro && m.legacy_receiver_velocity);
        assert_eq!(e, doppio_earth::EarthOptions::legacy());
        assert!(s.legacy_pole_tide && s.legacy_otl_en_swap && s.legacy_frozen_tide_rate);
        assert!(i.legacy_pierce_point && i.legacy_no_map_rotation && i.legacy_group_sign_for_phase);
        assert!(k.legacy_single_f64_jd && k.legacy_planet_center_is_barycenter);
        // the staircase ephemeris needs a light-time tolerance it can reach
        assert_eq!(
            (legacy.model_options().light_time_tol, Config::default().model_options().light_time_tol),
            (1e-8, 1e-13)
        );
        assert!(defect("nope").is_err());
        // the American spelling names the same defect, and a configuration records the id
        assert_eq!(defect("planet-center-barycenter").unwrap().id, "planet-centre-barycentre");
        let id = Config::from_toml("[legacy]\nenable = [\"planet-centre-barycentre\"]").unwrap();
        assert_eq!(id, Config::from_toml("[legacy]\nenable = [\"planet-center-barycenter\"]").unwrap());
        assert_eq!(
            (id.legacy.enable.as_slice(), id.sha256()),
            (&["planet-centre-barycentre".to_string()][..], {
                let mut c = Config::default();
                c.enable_legacy("planet-centre-barycentre").unwrap();
                c.sha256()
            })
        );
    }
}
