//! ESA SPICE Service kernels by mission, cached under `esa/<MISSION-DIR>/` with the layout of
//! the server (so a cached meta-kernel is loadable by SPICE tools as it is), and the selection
//! of the orbit SPKs that cover a time span.
//!
//! The service asks for a citation of the form "ESA SPICE Service, Mars Express Operational SPICE
//! Kernel Dataset, <https://doi.org/10.5270/esa-trn5vp1>"; the DOI of each mission is in
//! `REFERENCES.md` at the root of the repository.

use std::path::{Path, PathBuf};

use doppio_core::time::mjd_from_ymd;
use doppio_core::{Body, Epoch, Error, Result, Tdb, Utc};

use crate::daf::spk_segments;
use crate::metakernel::parse_meta_kernel;
use crate::orbits::{Ledger, Outcome};
use crate::resource::{Kind, Resource};
use crate::store::{Store, now_unix};

const ESA: &str = "https://spiftp.esac.esa.int/data/SPICE";

/// A mission of the ESA SPICE Service.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mission {
    /// Short name used by doppio.
    pub name: &'static str,
    /// Directory on the server.
    pub dir: &'static str,
    /// The permanent alias of the newest operational meta-kernel in `kernels/mk/`.
    pub mk: &'static str,
    /// NAIF id of the spacecraft.
    pub body: Body,
    /// File-name prefixes of the reconstructed / operational orbit SPKs (planning and cruise
    /// products are left out on purpose).
    pub orbit_prefixes: &'static [&'static str],
    /// Take the orbit file names from the `spk/` directory listing instead of the meta-kernel.
    /// Needed for VEX, whose meta-kernel loads one 285 MB whole-mission file rather than the
    /// 5 MB monthly ones.
    pub orbit_from_index: bool,
}

pub const MISSIONS: [Mission; 6] = [
    Mission {
        name: "MEX",
        dir: "MARS-EXPRESS",
        mk: "MEX_OPS.TM",
        body: Body::MEX,
        orbit_prefixes: &["ORMM_T19_"],
        orbit_from_index: false,
    },
    Mission {
        name: "VEX",
        dir: "VENUS-EXPRESS",
        mk: "VEX_OPS.TM",
        body: Body::VEX,
        orbit_prefixes: &["ORVV_T19_"],
        orbit_from_index: true,
    },
    Mission {
        name: "JUICE",
        dir: "JUICE",
        mk: "juice_ops.tm",
        body: Body::JUICE,
        orbit_prefixes: &["juice_orbc_"],
        orbit_from_index: false,
    },
    Mission {
        name: "MPO",
        dir: "BEPICOLOMBO",
        mk: "bc_ops.tm",
        body: Body(-121),
        orbit_prefixes: &["bc_mpo_fcp_"],
        orbit_from_index: false,
    },
    Mission {
        name: "TGO",
        dir: "ExoMars2016",
        mk: "em16_ops.tm",
        body: Body(-143),
        orbit_prefixes: &["em16_tgo_fsp_"],
        orbit_from_index: false,
    },
    Mission {
        name: "ROSETTA",
        dir: "ROSETTA",
        mk: "ROS_OPS.TM",
        body: Body(-226),
        orbit_prefixes: &["RORB_"],
        orbit_from_index: false,
    },
];

/// Look a mission up by its short name or server directory, ignoring case.
pub fn mission(name: &str) -> Result<&'static Mission> {
    MISSIONS
        .iter()
        .find(|m| m.name.eq_ignore_ascii_case(name) || m.dir.eq_ignore_ascii_case(name))
        .ok_or_else(|| Error::Missing(format!("ESA mission {name:?}")))
}

/// The mission's operational meta-kernel (an alias re-pointed at each release; for the orbit it
/// is [`refresh_orbit`] that decides when it is fetched again, not its age).
pub fn meta_kernel(m: &Mission) -> Resource {
    let rel = format!("mk/{}", m.mk);
    Resource::new(format!("{ESA}/{}/kernels/{rel}", m.dir), format!("esa/{}/{rel}", m.dir), Kind::Text)
        .max_age_days(1.0)
}

/// The HTML listing of the mission's `spk/` directory (refreshed daily).
pub fn spk_index(m: &Mission) -> Resource {
    Resource::new(format!("{ESA}/{}/kernels/spk/", m.dir), format!("esa/{}/spk/index.html", m.dir), Kind::Html)
        .max_age_days(1.0)
}

/// One kernel of the mission by its path below `kernels/`, e.g. `spk/DE405.BSP`, as listed by
/// [`crate::MetaKernel::entries`].
pub fn kernel(m: &Mission, rel: &str) -> Result<Resource> {
    let ext = rel.rsplit('.').next().unwrap_or("").to_ascii_lowercase();
    let kind = match ext.as_str() {
        "bsp" | "bc" | "bpc" => Kind::Daf,
        "tls" | "tpc" | "tf" | "ti" | "tsc" | "tm" => Kind::Text,
        _ => return Err(Error::Other(format!("{rel}: kernel type .{ext} is not handled"))),
    };
    Ok(Resource::new(format!("{ESA}/{}/kernels/{rel}", m.dir), format!("esa/{}/{rel}", m.dir), kind))
}

// ---------------------------------------------------------------------------------------------
// coverage from file names

/// What a kernel file name says about its time coverage (UTC/TDB calendar days as MJD).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum NameCoverage {
    /// First and last day, e.g. `MEX_ROB_130101_131231_001.BSP`, `juice_orbc_000120_230414_310721_v01.bsp`.
    Span(i32, i32),
    /// Only a start day; `series` is the name up to the date. ESOC monthly orbit files:
    /// `ORMM_T19_131201000000_01033.BSP` runs from about 2013-12-01 until the next file of the
    /// series takes over.
    Start { series: String, day: i32 },
}

fn date_token(token: &str) -> Option<i32> {
    if !token.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let num = |s: &str| s.parse::<u32>().ok();
    let (year, rest) = match token.len() {
        6 => (num(&token[..2]).map(|yy| if yy < 50 { 2000 + yy } else { 1900 + yy })?, &token[2..]),
        8 => (num(&token[..4]).filter(|y| (1950..=2150).contains(y))?, &token[4..]),
        _ => return None,
    };
    let (month, day) = (num(&rest[..2])?, num(&rest[2..])?);
    ((1..=12).contains(&month) && (1..=31).contains(&day)).then(|| mjd_from_ymd(year as i32, month, day))
}

/// Time coverage encoded in a kernel file name, following the ESA SPICE Service conventions:
/// the last pair of adjacent `_`-separated date tokens (`YYMMDD` or `YYYYMMDD`) is a span; a
/// 12-digit `YYMMDDhhmmss` token is a start. `None` when the name carries no coverage (a lone
/// date is a creation date). A heuristic: the DAF summaries of the file are the truth.
pub fn name_coverage(name: &str) -> Option<NameCoverage> {
    let stem = name.rsplit_once('.').map_or(name, |(stem, _)| stem);
    let tokens: Vec<&str> = stem.split('_').collect();
    let span = tokens.windows(2).rev().find_map(|w| match (date_token(w[0]), date_token(w[1])) {
        (Some(a), Some(b)) if w[0].len() == w[1].len() && a <= b => Some(NameCoverage::Span(a, b)),
        _ => None,
    });
    span.or_else(|| {
        let token = tokens.iter().find(|t| t.len() == 12 && t.bytes().all(|b| b.is_ascii_digit()))?;
        let day = date_token(&token[..6])?;
        let series = stem[..stem.find(token)?].to_string();
        Some(NameCoverage::Start { series, day })
    })
}

/// The file names that may hold data for the UTC days `first..=last` (MJD), judged by name
/// alone, in input order. Names are padded by a day on each side (the real ESOC monthly files
/// start a few hours before the date in their name and end minutes before the next one), and a
/// name without coverage is kept. So this is a superset: confirm with [`spk_segments`].
pub fn select_by_name<'a>(names: &[&'a str], first: i32, last: i32) -> Vec<&'a str> {
    let coverage: Vec<Option<NameCoverage>> = names.iter().map(|n| name_coverage(n)).collect();
    let keep = |i: usize| match &coverage[i] {
        None => true,
        Some(NameCoverage::Span(a, b)) => a - 1 <= last && first <= b + 1,
        Some(NameCoverage::Start { series, day }) => {
            // the other files of the same series: (start day, position in the list)
            let others = coverage.iter().enumerate().filter_map(|(j, c)| match c {
                Some(NameCoverage::Start { series: s, day: d }) if s == series => Some((*d, j)),
                _ => None,
            });
            // of several versions with the same start, the last listed wins
            let superseded = others.clone().any(|(d, j)| d == *day && j > i);
            let next = others.filter(|&(d, _)| d > *day).map(|(d, _)| d).min().unwrap_or(i32::MAX - 1);
            !superseded && day - 1 <= last && first <= next + 1
        }
    };
    (0..names.len()).filter(|&i| keep(i)).map(|i| names[i]).collect()
}

/// Child entries of an HTML directory listing (Apache or IIS style) served at `url`: file names,
/// and sub-directories with a trailing `/`. Sort links, parent links and absolute links
/// elsewhere are skipped.
pub fn index_links(html: &str, url: &str) -> Vec<String> {
    let after_host = url.split_once("://").map_or(url, |(_, rest)| rest);
    let base = after_host.find('/').map_or("/", |i| &after_host[i..]);
    let lower = html.to_ascii_lowercase(); // same byte offsets as `html`
    let mut out = Vec::new();
    let mut at = 0;
    while let Some(i) = lower[at..].find("href=\"") {
        let start = at + i + 6;
        let Some(len) = html[start..].find('"') else { break };
        let href = &html[start..start + len];
        at = start + len;
        let child = match href.strip_prefix(base) {
            Some(rest) => rest,
            None if href.starts_with(['/', '?', '#']) || href.contains("://") => continue,
            None => href,
        };
        let name = child.strip_suffix('/').unwrap_or(child);
        if !name.is_empty() && !name.contains(['/', '?']) {
            out.push(child.to_string());
        }
    }
    out
}

/// The listing that names the mission's orbit kernels: its meta-kernel, or the `spk/` directory.
fn listing(m: &Mission) -> Resource {
    if m.orbit_from_index { spk_index(m) } else { meta_kernel(m) }
}

/// The names of the mission's orbit SPKs in the text of its [`listing`], in load order.
fn orbit_names(m: &Mission, text: &str) -> Result<Vec<String>> {
    let names: Vec<String> = if m.orbit_from_index {
        index_links(text, &spk_index(m).urls[0])
    } else {
        parse_meta_kernel(text)?.names_in("spk").map(str::to_string).collect()
    };
    Ok(names.into_iter().filter(|n| m.orbit_prefixes.iter().any(|p| n.starts_with(p))).collect())
}

/// What a listing says its revision is: the SPICE Kernel Dataset version of a meta-kernel
/// (`SKD_VERSION = 'v473_20261119_001'`), else the number of orbit kernels it names.
fn revision(m: &Mission, text: &str) -> String {
    let skd = text.lines().find_map(|l| l.split_once("SKD_VERSION")?.1.split('\'').nth(1));
    skd.map_or_else(|| format!("{} orbit kernels", orbit_names(m, text).map_or(0, |n| n.len())), str::to_string)
}

/// The spacecraft orbit SPKs of `m` needed for the UTC span `[t0, t1]`: candidates by name
/// (from the meta-kernel or the directory listing), downloaded, then confirmed by their DAF
/// summaries. Returned in load order (a later file takes precedence). Fails if the orbit does
/// not cover both ends of the span. The planetary and satellite ephemerides that the mission's
/// meta-kernel also lists are deliberately not returned: one planetary ephemeris per run is the
/// pipeline's decision.
///
/// The listing is the one in the store. Online it is asked for again as the policy of the store
/// says ([`crate::orbits`]: once a day by default) through [`refresh_orbit`], and whenever the
/// one in the store does not deliver the span.
pub fn orbit_spks(store: &Store, m: &Mission, t0: Epoch<Utc>, t1: Epoch<Utc>) -> Result<Vec<PathBuf>> {
    let stored = || -> Result<Vec<PathBuf>> {
        let text = std::fs::read_to_string(store.cached(&listing(m))?)?;
        spks(store, m, &|name| kernel(m, &format!("spk/{name}")), &orbit_names(m, &text)?, (t0, t1))
    };
    if store.offline {
        return stored();
    }
    let due = Ledger::load(store, &format!("esa/{}", m.dir)).due(store.orbit_refresh, now_unix());
    if !due && let Ok(paths) = stored() {
        return Ok(paths);
    }
    match refresh_orbit(store, m, Some((t0, t1))) {
        Ok(_) => stored(),
        Err(e) => stored().map_err(|_| e),
    }
}

/// The orbit SPKs among `names` that hold `[t0, t1]`, fetched and confirmed.
fn spks(
    store: &Store,
    m: &Mission,
    spk: &dyn Fn(&str) -> Result<Resource>,
    names: &[String],
    (t0, t1): (Epoch<Utc>, Epoch<Utc>),
) -> Result<Vec<PathBuf>> {
    let orbit: Vec<&str> = names.iter().map(String::as_str).collect();
    // TDB-TT (< 2 ms) is ignored: irrelevant for deciding which file to load
    let tdb = |utc: Epoch<Utc>| Epoch::<Tdb>::new(utc.to_tt().day(), utc.to_tt().sec());
    let (tdb0, tdb1) = (tdb(t0), tdb(t1));
    let (mut paths, mut covered) = (Vec::new(), [false; 2]);
    // ponytail: a candidate is downloaded whole to read its summaries; the servers honour HTTP
    // Range, so the summary records alone could be fetched if whole-mission files ever hurt.
    for name in select_by_name(&orbit, t0.day(), t1.day()) {
        let path = store.fetch(&spk(name)?)?;
        let segments = spk_segments(&path)?;
        let mine = || segments.iter().filter(|s| s.target == m.body);
        if mine().any(|s| s.intersects(tdb0, tdb1)) {
            covered[0] |= mine().any(|s| s.covers(tdb0, tdb0));
            covered[1] |= mine().any(|s| s.covers(tdb1, tdb1));
            paths.push(path);
        }
    }
    // ponytail: only the two ends are checked; a gap inside the span surfaces when the
    // ephemeris is evaluated there.
    if covered != [true; 2] {
        return Err(Error::out_of_range(
            format!("{} orbit", m.name),
            format!("no SPK of the ESA SPICE Service covers {t0} .. {t1}"),
        ));
    }
    Ok(paths)
}

/// Do two kernel names stand for the same stretch of orbit: the same series and start day
/// (ESOC monthly files, which differ in their version), or overlapping spans?
fn same_slot(a: &str, b: &str) -> bool {
    match (name_coverage(a), name_coverage(b)) {
        (Some(NameCoverage::Span(a0, a1)), Some(NameCoverage::Span(b0, b1))) => a0 <= b1 && b0 <= a1,
        (Some(a @ NameCoverage::Start { .. }), Some(b)) => a == b,
        _ => false,
    }
}

/// Ask the ESA SPICE Service for the mission's listing again and move the store on to the orbit
/// kernels it names. Kernels are versioned by name, so a revised orbit is a new file: the new
/// listing is downloaded beside the old one and takes its place only when every orbit kernel of
/// the store that it no longer names has its successor in the store, and (with `span`) the orbit
/// it names covers that UTC span. Then the superseded kernels that doppio downloaded are deleted.
/// On any failure the old listing and its kernels stay, and the ledger says what failed.
// ponytail: a kernel replaced under the same name is not seen (the service versions its file
// names); `doppio data verify` and a re-fetch by hand are the door for that.
pub fn refresh_orbit(store: &Store, m: &Mission, span: Option<(Epoch<Utc>, Epoch<Utc>)>) -> Result<Outcome> {
    refresh_listing(store, m, &listing(m), &|name| kernel(m, &format!("spk/{name}")), span)
}

/// [`refresh_orbit`] with the two things it asks the service for spelled out: the listing, and
/// the orbit kernel of a file name.
pub fn refresh_listing(
    store: &Store,
    m: &Mission,
    list: &Resource,
    spk: &dyn Fn(&str) -> Result<Resource>,
    span: Option<(Epoch<Utc>, Epoch<Utc>)>,
) -> Result<Outcome> {
    let dir = format!("esa/{}", m.dir);
    let folder = format!("{dir}/spk/");
    let held = || -> Vec<String> {
        let files = store.list().unwrap_or_default();
        let mine = files.iter().filter_map(|c| c.entry.path.strip_prefix(&folder));
        mine.filter(|f| m.orbit_prefixes.iter().any(|p| f.starts_with(p))).map(str::to_string).collect()
    };
    let (before, mut ledger) = (held(), Ledger::load(store, &dir));
    let check = |tmp: &Path| -> Result<()> {
        let names = orbit_names(m, &std::fs::read_to_string(tmp)?)?;
        if let Some(span) = span {
            spks(store, m, spk, &names, span)?;
        }
        let gone = before.iter().filter(|f| !names.contains(f));
        for next in names.iter().filter(|n| !before.contains(n) && gone.clone().any(|old| same_slot(old, n))) {
            store.fetch(&spk(next)?)?;
        }
        Ok(())
    };
    ledger.checked_unix = now_unix();
    let done = store.refresh_checked(list, &check).and_then(|path| {
        let text = std::fs::read_to_string(path)?;
        let names = orbit_names(m, &text)?;
        let superseded: Vec<String> = before.iter().filter(|f| !names.contains(f)).cloned().collect();
        let doomed: Vec<Resource> = superseded.iter().filter_map(|f| spk(f).ok()).collect();
        store.prune(&doomed)?;
        let fetched = held().into_iter().filter(|f| !before.contains(f));
        Ok(Outcome {
            checked: true,
            revision: revision(m, &text),
            refetched: fetched.map(|f| (format!("{folder}{f}"), String::new())).collect(),
            dropped: superseded.into_iter().map(|f| format!("{folder}{f}")).collect(),
            error: None,
        })
    });
    match &done {
        Ok(out) => (ledger.revision, ledger.error) = (out.revision.clone(), None),
        Err(e) => ledger.error = Some(e.to_string()),
    }
    ledger.save(store, &dir)?;
    done
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coverage_from_names() {
        let day = |y, m, d| mjd_from_ymd(y, m, d);
        let span = |name: &str| match name_coverage(name) {
            Some(NameCoverage::Span(a, b)) => (a, b),
            other => panic!("{name}: {other:?}"),
        };
        assert_eq!(span("MEX_ROB_130101_131231_001.BSP"), (day(2013, 1, 1), day(2013, 12, 31)));
        assert_eq!(span("MAR097_030101_300101_V0001.BSP"), (day(2003, 1, 1), day(2030, 1, 1)));
        assert_eq!(span("ORMF_T19_260611_330101_01965.BSP"), (day(2026, 6, 11), day(2033, 1, 1)));
        // a counter that happens to look like a date (000120) must not win over the real pair
        assert_eq!(span("juice_orbc_000120_230414_310721_v01.bsp"), (day(2023, 4, 14), day(2031, 7, 21)));
        assert_eq!(span("bc_mpo_fcp_00243_20181020_20270411_v01.bsp"), (day(2018, 10, 20), day(2027, 4, 11)));
        assert_eq!(span("em16_tgo_fsp_048_01_20180227_20181231_v01.bsp"), (day(2018, 2, 27), day(2018, 12, 31)));
        assert_eq!(span("jup365_19900101_20500101.bsp"), (day(1990, 1, 1), day(2050, 1, 1)));
        assert_eq!(
            name_coverage("ORMM_T19_131201000000_01033.BSP"),
            Some(NameCoverage::Start { series: "ORMM_T19_".into(), day: day(2013, 12, 1) })
        );
        for none in ["DE405.BSP", "EARTHSTNS_ITRF93_050714.BSP", "ORHM_______________00038.BSP", "estrack_v07.bsp"] {
            assert_eq!(name_coverage(none), None, "{none}");
        }
    }

    #[test]
    fn listing_links() {
        let apache = r#"<a href="?C=N;O=D">Name</a> <a href="/data/SPICE/JUICE/kernels/">Parent Directory</a>
            <a href="aareadme.txt">aareadme.txt</a> <a href="former_versions/">former_versions/</a>
            <a href="juice_ops.tm">juice_ops.tm</a> <a href="https://www.cosmos.esa.int/">ESA</a>"#;
        assert_eq!(
            index_links(apache, "https://spiftp.esac.esa.int/data/SPICE/JUICE/kernels/mk/"),
            ["aareadme.txt", "former_versions/", "juice_ops.tm"]
        );
        let iis = r#"<A HREF="/mex/v/data/level02/">[To Parent Directory]</A><br>
            &lt;dir&gt; <A HREF="/mex/v/data/level02/closed_loop/ifms/">ifms</A>
            34400 <A HREF="/mex/v/data/level02/closed_loop/m32.lbl">m32.lbl</A>"#;
        assert_eq!(
            index_links(iis, "https://pds-geosciences.wustl.edu/mex/v/data/level02/closed_loop/"),
            ["ifms/", "m32.lbl"]
        );
    }
}
