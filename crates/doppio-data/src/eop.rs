//! Time and Earth-orientation resources: leap seconds, IERS finals (rapid + prediction), C04.
//! All URLs answered on 2026-11-21 (see `tests/live.rs`).
//!
//! All of these are products of the IERS: Bulletin C and the C04 series come from Paris
//! Observatory (`hpiers.obspm.fr`), the finals files from the IERS data centre
//! (`datacenter.iers.org`) with the U.S. Naval Observatory as second source. `leap-seconds.list`
//! says that it is in the public domain; the other files state no terms and ask for no citation
//! (`REFERENCES.md` at the root of the repository).

use doppio_core::{Epoch, Result, Utc};

use crate::leapsec::{LeapSeconds, parse_leap_seconds};
use crate::resource::{Kind, Resource};
use crate::store::Store;

const HPIERS: &str = "https://hpiers.obspm.fr/iers";
const IERS_DC: &str = "https://datacenter.iers.org/data/latestVersion";
const USNO: &str = "https://maia.usno.navy.mil/ser7";

/// `leap-seconds.list` from the IERS (Paris Observatory), mirrored by IANA. Bulletin C comes out
/// twice a year, so a monthly refresh is plenty.
pub fn leap_seconds() -> Resource {
    Resource::new(format!("{HPIERS}/bul/bulc/ntp/leap-seconds.list"), "time/leap-seconds.list", Kind::Text)
        .mirror("https://data.iana.org/time-zones/data/leap-seconds.list")
        .max_age_days(30.0)
}

/// Make the IERS leap-second table the one used by every UTC conversion in the process:
/// fetch [`leap_seconds`], parse, check, install. `latest` is the latest UTC epoch that is
/// going to be converted (the end of the experiment, not the wall clock): the table must not
/// have expired by then.
pub fn update_leap_seconds(store: &Store, latest: Epoch<Utc>) -> Result<LeapSeconds> {
    load_leap_seconds(store, &leap_seconds(), latest)
}

/// [`update_leap_seconds`] from any source of a `leap-seconds.list`. A copy that is stale but
/// cannot be refreshed (server unreachable) is still used if it covers `latest`; one that does
/// not cover `latest` is refreshed regardless of its age; if that fails too, it is an error.
pub fn load_leap_seconds(store: &Store, resource: &Resource, latest: Epoch<Utc>) -> Result<LeapSeconds> {
    let parse = |path: std::path::PathBuf| parse_leap_seconds(&std::fs::read_to_string(path)?);
    let mut table = match store.fetch(resource) {
        Ok(path) => parse(path)?,
        Err(e) => parse(store.cached(resource).map_err(|_| e)?)?,
    };
    if table.ensure_covers(latest).is_err() && !store.offline {
        // a newer Bulletin C may have been issued since the cached copy was written
        table = parse(store.refresh(resource)?)?;
    }
    table.ensure_covers(latest)?;
    table.install()?;
    Ok(table)
}

/// IERS Bulletin A+B `finals2000A.all`: 1973 to now plus a year of prediction, IAU 2000A,
/// 3.8 MB, updated weekly. Units in the file: arcsec, s, ms (LOD), mas (dX, dY).
pub fn finals_all() -> Resource {
    Resource::new(format!("{IERS_DC}/finals.all.iau2000.txt"), "eop/finals2000A.all", Kind::Text)
        .mirror(format!("{USNO}/finals2000A.all"))
        .max_age_days(1.0)
}

/// `finals2000A.daily`: the last 90 days plus 90 days of prediction, 34 kB, updated daily.
pub fn finals_daily() -> Resource {
    Resource::new(format!("{IERS_DC}/finals.daily.iau2000.txt"), "eop/finals2000A.daily", Kind::Text)
        .mirror(format!("{USNO}/finals2000A.daily"))
        .max_age_days(0.25)
}

/// The IERS C04 combined series, each sampled at 0h UTC from 1962. The `Legacy*` series are
/// the earlier realisations: inputs for reproducing old results, not for new work. Their
/// differences from 20 C04 on the observing dates of the two PRIDE papers are measured from the
/// real files in `tests/legacy.rs`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum C04Series {
    /// 20 C04 (ITRF2020-consistent): the current series and the default. Daily updates, ends
    /// about 30 days before today. 21-column format (dX, dY in arcsec, LOD in s).
    C20,
    /// Legacy: 14 C04, the series shipped with pypride as `cats/eopc04.cat` (which
    /// `eop_update`, vintlib.py:11925-11946, overwrote from the IERS FTP server when stale).
    /// Frozen at 2026-01-05. Minus 20 C04: UT1-UTC -41, -50, **+140**, -10, -12 us on
    /// 2010-08-23, 2010-09-20, 2011-03-28, 2013-12-28 and 2013-12-29; polar motion within
    /// 0.1 mas. The 140 us (2.1 mas of Earth rotation, 6.5 cm at the equator) is an outlier of
    /// this series on the EM081c day that neither 05 nor 08 C04 has. Old 14-column format.
    LegacyC14,
    /// Legacy: 08 C04 (ITRF2008-consistent), maintained until 2020-03-13. Minus 20 C04 on
    /// 2013-12-28/29 (GR035): UT1-UTC +4, +3 us; polar motion (+0.02, -0.06), (+0.04, -0.06) mas.
    /// On 2011-03-28: UT1-UTC -22 us.
    LegacyC08,
    /// Legacy: 05 C04 (ITRF2005-consistent), maintained until 2012-01-03. Minus 20 C04 on
    /// 2010-08-23, 2010-09-20, 2011-03-28 (EM081a/b/c): UT1-UTC -44, -50, +6 us; polar motion
    /// within 0.12 mas. Which of 05 and 08 C04 the 2012 paper used is not recorded.
    LegacyC05,
}

/// The IERS C04 series from Paris Observatory. Note that the path pypride downloaded,
/// `iers/series/opa/eopc04_IAU2000`, still exists but now serves 20 C04 in the old format with
/// predictions appended (rows to 2027-05 with 0.999 error flags on 2026-11-21).
pub fn c04(series: C04Series) -> Resource {
    let old = |dir: &str, file: &str| {
        Resource::new(format!("{HPIERS}/eop/{dir}/eopc04_IAU2000.62-now"), format!("eop/{file}"), Kind::Text)
    };
    match series {
        // ponytail: single source. The IERS data centre copy (EOP_20_C04_one_file_1962-now.txt)
        // was last updated 2025-06-04, so it is not a mirror; add one if Paris gets flaky.
        C04Series::C20 => {
            Resource::new(format!("{HPIERS}/eop/eopc04/eopc04.1962-now"), "eop/eopc04.1962-now", Kind::Text)
                .max_age_days(1.0)
        }
        C04Series::LegacyC14 => old("eopc04_14", "eopc04_14_IAU2000.62-now")
            .mirror(format!("{IERS_DC}/EOP_14_C04_IAU2000A_one_file_1962-now.txt")),
        C04Series::LegacyC08 => old("eopc04_08", "eopc04_08_IAU2000.62-now"),
        C04Series::LegacyC05 => old("eopc04_05", "eopc04_05_IAU2000.62-now"),
    }
}
