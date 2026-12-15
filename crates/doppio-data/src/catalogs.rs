//! Static catalogues and grids: ICRF3, ITRF2020 (VLBI), the ocean-pole-tide coefficient grid, the
//! Radio Fundamental Catalogue, the station catalogue of the EVN Observation Planner and the
//! locations catalogue of SCHED.
//! URLs answered on 2026-11-21 (see `tests/live.rs`). Who provides each file, the paper to cite and
//! the terms of the source: `REFERENCES.md` at the root of the repository.

use crate::resource::{Kind, Resource};

/// ICRF3 catalogue by band (Charlot et al. 2020; positions at epoch 2015.0).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Icrf3Band {
    /// S/X, 4536 sources: the one to use at 8.4 GHz.
    Sx,
    K,
    XKa,
}

/// An ICRF3 catalogue file from the IERS ICRS Centre at Paris Observatory (Charlot et al. 2020,
/// A&A 644, A159). The S/X catalogue is compiled into `doppio-station`; nothing fetches this copy.
pub fn icrf3(band: Icrf3Band) -> Resource {
    let name = match band {
        Icrf3Band::Sx => "icrf3sx.txt",
        Icrf3Band::K => "icrf3k.txt",
        Icrf3Band::XKa => "icrf3xka.txt",
    };
    Resource::new(format!("https://hpiers.obspm.fr/icrs-pc/icrf/{name}"), format!("catalogs/{name}"), Kind::Text)
}

/// Which ITRF2020 solution: the 2022 release (reference epoch 2015.0) or an annual update
/// (u2024: reference epoch 2020.0, 227 VLBI points).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ItrfRelease {
    Itrf2020,
    U2023,
    U2024,
}

/// The VLBI files of an ITRF2020 release.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ItrfFile {
    /// Positions (m) and velocities (m/yr) per DOMES/CDP/solution number.
    Ssc,
    /// Post-seismic deformation models (amplitudes in mm, relaxation times in yr).
    Psd,
    /// `SOLUTION/DISCONTINUITY` block: validity interval of each solution number.
    Discontinuities,
}

/// ITRF2020 VLBI catalogue files (IGN and IERS; Altamimi et al. 2023, J. Geod. 97, 47) from the
/// IERS data centre. The u2024 files are compiled into `doppio-station`; nothing fetches these.
// ponytail: the primary site itrf.ign.fr answered every URL with a maintenance page on
// 2026-11-21 and is not listed; add it as a mirror once its paths can be verified.
pub fn itrf2020(release: ItrfRelease, file: ItrfFile) -> Resource {
    let tag = match release {
        ItrfRelease::Itrf2020 => "ITRF2020",
        ItrfRelease::U2023 => "ITRF2020-u2023",
        ItrfRelease::U2024 => "ITRF2020-u2024",
    };
    let name = match file {
        ItrfFile::Ssc => format!("{tag}_VLBI.SSC.txt"),
        ItrfFile::Psd => format!("{tag}-psd-vlbi.dat"),
        ItrfFile::Discontinuities => format!("{tag}-soln-vlbi.snx"),
    };
    Resource::new(
        format!(
            "https://datacenter.iers.org/products/reference-systems/terrestrial/itrf/{}/{name}",
            tag.to_lowercase()
        ),
        format!("catalogs/{name}"),
        Kind::Text,
    )
}

/// Ocean-pole-tide loading coefficients (Desai 2002; IERS Conventions 2010 section 7.1.5), from
/// the IERS Conventions Centre: 0.5 degree grid, `lon lat u_r^R u_r^I u_n^R u_n^I u_e^R u_e^I`
/// after 14 header lines, 6.3 MB gzipped, 24 MB inflated.
pub fn ocean_pole_tide_grid() -> Resource {
    Resource::new(
        "https://iers-conventions.obspm.fr/content/chapter7/additional_info/opoleloadcoefcmcor.txt.gz",
        "catalogs/opoleloadcoefcmcor.txt.gz",
        Kind::Gzip,
    )
    .inflated()
}

/// The release of the Radio Fundamental Catalogue that [`rfc`] names.
// ponytail: pinned, the server has no "latest" alias (rfc_2026c was the newest release with a
// catalogue on 2026-11-22); bump the constant when a new one comes out.
pub const RFC_RELEASE: &str = "rfc_2026c";

/// The Radio Fundamental Catalogue (L. Petrov; Petrov and Kovalev 2025, ApJS 276, 38, the
/// reference its header asks for): positions and S/C/X/U/K flux densities of 23866 compact sources,
/// 5.3 MB, read by `doppio_station::rfc::parse_calibrators`. Ships inside doppio
/// ([`crate::bundled`]): the store unpacks it and downloads nothing. How to cite a release:
/// `REFERENCES.md`.
pub fn rfc() -> Resource {
    let rel = format!("sol/rfc/{RFC_RELEASE}/{RFC_RELEASE}_cat.txt");
    Resource::new(format!("https://astrogeo.org/{rel}"), format!("catalogs/{RFC_RELEASE}_cat.txt"), Kind::Text)
        .mirror(format!("https://astrogeo.sciencecloud.nasa.gov/{rel}"))
}

/// The station catalogue of the EVN Observation Planner (`vlbiplanobs`, B. Marcote, JIVE): dish
/// diameters, networks, mounts, axis limits, slew rates and SEFDs per band of about a hundred
/// VLBI antennas, 42 kB, read by `doppio_station::planning::parse`. The planner
/// (<https://github.com/bmarcote/vlbi_calculator>) is GPL-3.0: the file is fetched, never bundled.
/// Refreshed monthly.
// ponytail: the tip of the main branch, not a tagged release; pin a tag if a format change bites.
pub fn planner_stations() -> Resource {
    Resource::new(
        "https://raw.githubusercontent.com/bmarcote/vlbi_calculator/main/src/vlbiplanobs/data/stations_catalog.inp",
        "catalogs/planobs_stations_catalog.inp",
        Kind::Text,
    )
    .max_age_days(30.0)
}

/// The locations catalogue of NRAO SCHED (`catalogs/locations.dat`): positions, rates, reference
/// epochs, validity intervals and axis offsets of some 250 VLBI antennas and array pads in keyin
/// format, 78 kB, read by `doppio_station::sched::parse_locations`. From the SCHED that is
/// maintained today, JIVE's fork with pySCHED (<https://github.com/jive-vlbi/sched>; the
/// catalogue of NRAO's last release is on its branch `nrao-master`). That repository is GPL-3.0:
/// the file is fetched, never bundled. Refreshed monthly.
// ponytail: the tip of the default branch, as for the planner catalogue. pySCHED itself clones its
// catalogues from a branch per data format (`data_files_v1.27` on 2026-12-15, with the same
// bytes); name that branch here if the two drift apart.
pub fn sched_locations() -> Resource {
    Resource::new(
        "https://raw.githubusercontent.com/jive-vlbi/sched/python/catalogs/locations.dat",
        "catalogs/sched_locations.dat",
        Kind::Text,
    )
    .max_age_days(30.0)
}
