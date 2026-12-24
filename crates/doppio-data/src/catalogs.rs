//! Static catalogs and grids: ICRF3, ITRF2020 (VLBI), the ocean-pole-tide coefficient grid, the
//! Radio Fundamental Catalogue, the station catalog of the EVN Observation Planner and the
//! locations catalog of SCHED.
//! See `tests/live.rs` for URL checks and `REFERENCES.md` at the root of the repository for
//! providers, citations and terms.

use crate::resource::{Kind, Resource};

/// ICRF3 catalog by band (Charlot et al. 2020; positions at epoch 2015.0).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Icrf3Band {
    /// S/X, 4536 sources: the one to use at 8.4 GHz.
    Sx,
    K,
    XKa,
}

/// An ICRF3 catalog file from the IERS ICRS Centre at Paris Observatory (Charlot et al. 2020,
/// A&A 644, A159). The S/X catalog is compiled into `doppio-station`; nothing fetches this copy.
pub fn icrf3(band: Icrf3Band) -> Resource {
    let name = match band {
        Icrf3Band::Sx => "icrf3sx.txt",
        Icrf3Band::K => "icrf3k.txt",
        Icrf3Band::XKa => "icrf3xka.txt",
    };
    Resource::new(format!("https://hpiers.obspm.fr/icrs-pc/icrf/{name}"), format!("catalogs/{name}"), Kind::Text)
}

/// Which ITRF2020 solution: the 2022 release (reference epoch 2015.0) or an annual update
/// (u2024: reference epoch 2020.0).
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

/// ITRF2020 VLBI catalog files from IGN (Altamimi et al. 2023, J. Geod. 97, 47), with IERS
/// mirrors where the files match. `doppio-station` embeds the u2024 positions and PSD models.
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
    let path = format!("{}/{name}", tag.to_ascii_lowercase());
    let source = Resource::new(format!("https://itrf.ign.fr/pub/{path}"), format!("catalogs/{name}"), Kind::Text);
    // On 2026-12-24 only the original SSC differed at IERS (site name for 31912S001).
    // A Resource mirror must serve identical bytes.
    if (release, file) == (ItrfRelease::Itrf2020, ItrfFile::Ssc) {
        return source;
    }
    source.mirror(format!("https://datacenter.iers.org/products/reference-systems/terrestrial/itrf/{path}"))
}

/// Ocean-pole-tide loading coefficients (Desai 2002; IERS Conventions 2010 section 7.1.5), from
/// the IERS Conventions Center: 0.5 degree grid, `lon lat u_r^R u_r^I u_n^R u_n^I u_e^R u_e^I`
/// after 14 header lines, 6.3 MB gzipped, 24 MB inflated.
pub fn ocean_pole_tide_grid() -> Resource {
    Resource::new(
        concat!(
            "https://raw.githubusercontent.com/pyTMD/pyTMD/7718a3cb35973f3a07cdd66afe688ecf5bec8913/",
            "pyTMD/data/opoleloadcoefcmcor.txt.gz"
        ),
        "catalogs/opoleloadcoefcmcor.txt.gz",
        Kind::Gzip,
    )
    .mirror(concat!(
        "https://web.archive.org/web/20260209162001id_/",
        "https://iers-conventions.obspm.fr/content/chapter7/additional_info/opoleloadcoefcmcor.txt.gz"
    ))
    .inflated()
}

/// The release of the Radio Fundamental Catalogue that [`rfc`] names.
// ponytail: pinned, the server has no "latest" alias (rfc_2026c was the newest release with a
// catalog on 2026-11-22); bump the constant when a new one comes out.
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

/// The station catalog of the EVN Observation Planner (`vlbiplanobs`, B. Marcote, JIVE): dish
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

/// The locations catalog of NRAO SCHED (`catalogs/locations.dat`): positions, rates, reference
/// epochs, validity intervals and axis offsets of some 250 VLBI antennas and array pads in keyin
/// format, 78 kB, read by `doppio_station::sched::parse_locations`. From the SCHED that is
/// maintained today, JIVE's fork with pySCHED (<https://github.com/jive-vlbi/sched>; the
/// catalog of NRAO's last release is on its branch `nrao-master`). That repository is GPL-3.0:
/// the file is fetched, never bundled. Refreshed monthly.
// ponytail: the tip of the default branch, as for the planner catalog. pySCHED itself clones its
// catalogs from a branch per data format (`data_files_v1.27` on 2026-12-15, with the same
// bytes); name that branch here if the two drift apart.
pub fn sched_locations() -> Resource {
    Resource::new(
        "https://raw.githubusercontent.com/jive-vlbi/sched/python/catalogs/locations.dat",
        "catalogs/sched_locations.dat",
        Kind::Text,
    )
    .max_age_days(30.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn itrf_sources_preserve_filenames_and_only_use_matching_mirrors() {
        for (release, tag) in [
            (ItrfRelease::Itrf2020, "ITRF2020"),
            (ItrfRelease::U2023, "ITRF2020-u2023"),
            (ItrfRelease::U2024, "ITRF2020-u2024"),
        ] {
            for (file, suffix) in [
                (ItrfFile::Ssc, "_VLBI.SSC.txt"),
                (ItrfFile::Psd, "-psd-vlbi.dat"),
                (ItrfFile::Discontinuities, "-soln-vlbi.snx"),
            ] {
                let catalog = itrf2020(release, file);
                let name = format!("{tag}{suffix}");
                let path = format!("{}/{name}", tag.to_lowercase());
                assert_eq!(catalog.path, format!("catalogs/{name}"));
                assert_eq!(catalog.kind, Kind::Text);
                assert_eq!(catalog.urls[0], format!("https://itrf.ign.fr/pub/{path}"));
                if name == "ITRF2020_VLBI.SSC.txt" {
                    assert_eq!(catalog.urls.len(), 1);
                } else {
                    let iers = "https://datacenter.iers.org/products/reference-systems/terrestrial/itrf";
                    assert_eq!(&catalog.urls[1..], [format!("{iers}/{path}")]);
                }
            }
        }
    }
}
