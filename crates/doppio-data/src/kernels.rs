//! NAIF generic kernels: planetary ephemerides, the Mars satellite ephemeris, the DSN stations,
//! text kernels.
//! All cached under `kernels/`. URLs answered on 2026-11-21 (see `tests/live.rs`).
//!
//! The kernels are distributed by NAIF at JPL, which encourages users of SPICE resources to
//! reference Acton 1996 (Planet. Space Sci. 44, 65) and Acton et al. 2018 (Planet. Space Sci. 150,
//! 9); the ephemerides themselves are the work of JPL Solar System Dynamics (DE440 and DE441:
//! Park et al. 2021, AJ 161, 105). See `REFERENCES.md` at the root of the repository.

use doppio_core::{Error, Result};

use crate::resource::{Kind, Resource};

const NAIF: &str = "https://naif.jpl.nasa.gov/pub/naif/generic_kernels";
const SSD: &str = "https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp";

/// Names accepted by [`de`].
pub const DE_NAMES: [&str; 9] = ["de440s", "de440", "de440t", "de442s", "de442", "de432s", "de430", "de421", "de405"];

/// A JPL planetary ephemeris as an SPK file (TDB, ICRF axes, km and km/s inside).
///
/// * `de440s` (32.7 MB, 1849-2150): the default. `de440` (120 MB, 1549-2650): same, longer.
/// * `de440t` (153 MB): de440 plus TT-TDB at the geocentre (body 1000000001 wrt 1000000000).
/// * `de442s`, `de442`: the 2024 update of DE440.
/// * `de432s` (10.9 MB, 1950-2050) for reproducing observations reduced with that kernel.
/// * `de430` (120 MB), `de421` (16.8 MB), `de405` (10.9 MB, 1950-2050, pre-N0052 `NAIF/DAF`
///   header): legacy, to reproduce old results. DE405 is what ESOC orbits of MEX/VEX are
///   consistent with and what pypride used by default until 2016. Never mix barycentric vectors
///   of different DE versions: the DE440 barycentre is ~100 km away from the older ones.
pub fn de(name: &str) -> Result<Resource> {
    let file = format!("{name}.bsp");
    let planets = format!("{NAIF}/spk/planets");
    let url = match name {
        "de440s" | "de440" | "de442s" | "de442" | "de432s" | "de430" => format!("{planets}/{file}"),
        "de421" | "de405" => format!("{planets}/a_old_versions/{file}"),
        "de440t" => format!("{SSD}/{file}"),
        _ => return Err(Error::Missing(format!("planetary ephemeris {name:?} (known: {DE_NAMES:?})"))),
    };
    // ponytail: integrity rests on TLS, the size and the DAF magic; NAIF publishes md5 sums in
    // aa_checksums.txt next to the files, to be compared if a corrupted kernel is ever seen.
    let resource = Resource::new(url, format!("kernels/{file}"), Kind::Daf);
    // SSD carries copies of the same size of these three only (it has no de442s.bsp or
    // de430.bsp, its de421 differs, and its de405.bsp is the 65 MB long-span version)
    Ok(match name {
        "de440s" | "de440" | "de442" => resource.mirror(format!("{SSD}/{file}")),
        _ => resource,
    })
}

/// `earthstns_itrf93_260814.bsp` (27 kB): NAIF's generic kernel of the DSN antennas, made from
/// DSN 810-005 module 301 Rev. P (Table 2: ITRF93 at 2003.0, with the plate motion of each complex;
/// 0.03 m per coordinate when measured, "as much as 0.1 meter" since, DSS-33 "a few meters").
// ponytail: the file name is pinned, since NAIF names a new file at each revision of the module
// and keeps no alias of the latest one. When the next revision comes out this file moves to
// `stations/a_old_versions/`: put the new name here (or that path, to stay on Rev. P).
pub fn earth_stations() -> Resource {
    let file = "earthstns_itrf93_260814.bsp";
    Resource::new(format!("{NAIF}/spk/stations/{file}"), format!("kernels/{file}"), Kind::Daf)
}

/// Leap-seconds kernel `naif0012.tls` (last entry 2017-01-01). A new leap second would come
/// as a new file (`naif0013.tls`), so this one never changes.
pub fn lsk() -> Resource {
    Resource::new(format!("{NAIF}/lsk/naif0012.tls"), "kernels/naif0012.tls", Kind::Text)
}

/// `gm_de440.tpc`: GM [km^3/s^2 in the file] of the planets, Sun, Moon and satellites (DE440).
/// `doppio-ephem` compiles in a copy of this kernel; nothing fetches this one.
pub fn gm_de440() -> Resource {
    Resource::new(format!("{NAIF}/pck/gm_de440.tpc"), "kernels/gm_de440.tpc", Kind::Text)
}

/// `pck00011.tpc`: IAU 2015 orientation and shape constants.
pub fn pck00011() -> Resource {
    Resource::new(format!("{NAIF}/pck/pck00011.tpc"), "kernels/pck00011.tpc", Kind::Text)
}

/// `mar099s.bsp` (67.6 MB, 1995-2050, fitted with DE440): Phobos 401, Deimos 402 and the Mars
/// centre 499 relative to the Mars system barycentre 4. Needed with DE430 and later, which have
/// no 499: the Mars centre moves by ~0.2 m and 34 um/s about the barycentre with Phobos' period.
pub fn mars_satellites() -> Resource {
    Resource::new(format!("{NAIF}/spk/satellites/mar099s.bsp"), "kernels/mar099s.bsp", Kind::Daf)
}
