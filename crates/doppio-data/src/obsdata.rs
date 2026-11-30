//! Observation archives used for validation: IVS vgosDB sessions (OPAR) and ESA MaRS level-2
//! radio-science tables (PDS Geosciences Node). Both are open; the ESA PSA and CDDIS copies
//! need a login. URLs answered on 2026-11-21 (see `tests/live.rs`). The IVS asks that work relying
//! on VLBI data cite Nothnagel et al. 2017 (J. Geod. 91, 711); PDS data are cited as their data set
//! says (`REFERENCES.md` at the root of the repository).

use doppio_core::{Error, Result};

use crate::esa::index_links;
use crate::resource::{Kind, Resource};
use crate::store::Store;

/// The vgosDB tarball of an IVS session, e.g. `20131229-i13363`, from the OPAR data centre
/// (Paris).
// ponytail: left as a `.tgz`; the store inflates single files only. Add a tar extractor (ustar,
// ~50 lines) here if doppio-validate wants the netCDF tree unpacked for it.
pub fn vgosdb(session: &str) -> Result<Resource> {
    let year = session.get(..4).filter(|y| y.bytes().all(|b| b.is_ascii_digit()));
    let year = year.ok_or_else(|| Error::parse("vgosDB session name", session))?;
    Ok(Resource::new(
        format!("https://ivsopar.obspm.fr/vlbi/ivsdata/vgosdb/{year}/{session}.tgz"),
        format!("vgosdb/{year}/{session}.tgz"),
        Kind::Gzip,
    ))
}

fn mars_volume_url(phase: &str, volume: &str) -> String {
    let dataset = if phase.is_empty() { "mex-m-mrs-1_2_3-v1".into() } else { format!("mex-m-mrs-1_2_3-{phase}-v1") };
    format!("https://pds-geosciences.wustl.edu/mex/{dataset}/{volume}")
}

/// One file of a Mars Express radio-science (MaRS) volume. `phase` is the mission phase of the
/// data set (`""` for the prime mission, `"ext1"` .. `"ext9"`), `volume` e.g. `mexmrs_3624`,
/// `file` the path below `data/level02/`, e.g.
/// `closed_loop/ifms/dp1/m32icl1l02_d1x_133630203_00.tab` (fixed-width text; UTC, Hz, km).
pub fn mars_l2_file(phase: &str, volume: &str, file: &str) -> Resource {
    Resource::new(
        format!("{}/data/level02/{file}", mars_volume_url(phase, volume)),
        format!("pds/{volume}/level02/{file}"),
        Kind::Text,
    )
}

/// Every level-2 file (`.tab` and `.lbl`) of a MaRS volume, found by walking the directory
/// listings below `data/level02/` (which are cached too). Sorted by path.
pub fn mars_l2(store: &Store, phase: &str, volume: &str) -> Result<Vec<Resource>> {
    let root = format!("{}/data/level02/", mars_volume_url(phase, volume));
    let (mut dirs, mut files, mut visited) = (vec![String::new()], Vec::new(), 0);
    while let Some(dir) = dirs.pop() {
        visited += 1;
        if visited > 500 {
            return Err(Error::Other(format!("{root}: more than 500 directories")));
        }
        let url = format!("{root}{dir}");
        let index = Resource::new(url.clone(), format!("pds/{volume}/level02/{dir}index.html"), Kind::Html);
        for link in index_links(&std::fs::read_to_string(store.fetch(&index)?)?, &url) {
            match link.strip_suffix('/') {
                Some(sub) => dirs.push(format!("{dir}{sub}/")),
                None => files.push(mars_l2_file(phase, volume, &format!("{dir}{link}"))),
            }
        }
    }
    files.sort_by(|a, b| a.path.cmp(&b.path));
    Ok(files)
}
