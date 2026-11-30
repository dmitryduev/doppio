//! JPL Horizons (`ssd.jpl.nasa.gov/api/horizons.api`): the list of spacecraft it has an ephemeris
//! for, geocentric state-vector tables on demand, cached by object, span and step, and the data
//! sheet of an object, which says when its trajectory was last revised ([`parse_object_page`]).
//! URLs answered on 2026-11-22 (the data sheets on 2026-11-24).
//!
//! Horizons is a service of JPL Solar System Dynamics. The reference its manual gives: "Giorgini, JD
//! and JPL Solar System Dynamics Group, NASA/JPL Horizons On-Line Ephemeris System,
//! <https://ssd.jpl.nasa.gov/horizons/>, data retrieved YYYY-MON-DD." (see also `REFERENCES.md`).

use std::path::PathBuf;

use doppio_core::time::{mjd_from_ymd, ymd_from_mjd};
use doppio_core::{Epoch, Error, Result, Tdb, Utc};

use sha2::{Digest, Sha256};

use crate::resource::{Kind, Resource};
use crate::store::Store;

const API: &str = "https://ssd.jpl.nasa.gov/api/horizons.api?format=text";
/// Horizons refuses tables longer than this many rows.
const MAX_ROWS: i64 = 90_000;

/// The Horizons major-body list (`COMMAND='MB'`, 67 kB): planets, satellites and, with negative
/// ids, every spacecraft Horizons has a trajectory for. Refreshed monthly.
pub fn major_bodies() -> Resource {
    Resource::new(format!("{API}&COMMAND=%27MB%27"), "horizons/major_bodies.txt", Kind::Text).max_age_days(30.0)
}

/// One row of the Horizons major-body list.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HorizonsBody {
    /// Horizons / NAIF id (negative for spacecraft).
    pub id: i32,
    /// Name without the trailing `(spacecraft)`.
    pub name: String,
    /// COSPAR international designator (`2023-053A`), empty if the list has none.
    pub designation: String,
    /// Other names, blank-separated as listed (`MEX`, `VCO Akatsuki`).
    pub aliases: String,
}

/// The spacecraft of a major-body list: the rows with a negative id, minus the fictitious
/// impactors of planetary-defence exercises (`(simulation)`). Columns are located from the dashed
/// ruler under the table header; names longer than the 35-character column come truncated.
pub fn parse_spacecraft(text: &str) -> Result<Vec<HorizonsBody>> {
    let bad = |d: &str| Error::parse("Horizons major-body list", d);
    let mut lines = text.lines();
    let ruler = lines.find(|l| l.trim_start().starts_with("-------")).ok_or_else(|| bad("no table ruler"))?;
    // byte offsets where the dash runs start: id, name, designation, aliases
    let starts: Vec<usize> = ruler.match_indices('-').map(|(i, _)| i).filter(|&i| !ruler[..i].ends_with('-')).collect();
    let [_, name, desig, alias] = starts[..] else { return Err(bad("table ruler does not have four columns")) };
    let mut out = Vec::new();
    for line in lines {
        let col = |a: usize, b: usize| line.get(a..b.min(line.len())).unwrap_or("").trim();
        let Ok(id) = col(0, name).parse::<i32>() else { continue };
        let full = col(name, desig);
        if id >= 0 || full.ends_with("(simulation)") {
            continue;
        }
        // "JUICE (spacecraft)", "Mars Reconnaissance Orbiter (spacec": drop the generic tag
        let tag = full.rfind('(').filter(|&i| "(spacecraft)".starts_with(&full[i..].to_ascii_lowercase()));
        let designation = col(desig, alias).to_string();
        let name = tag.map_or(full, |i| full[..i].trim_end());
        out.push(HorizonsBody {
            id,
            name: if name.is_empty() { designation.clone() } else { name.to_string() },
            designation,
            aliases: col(alias, line.len()).to_string(),
        });
    }
    if out.is_empty() {
        return Err(bad("no spacecraft rows"));
    }
    Ok(out)
}

/// `(MJD, minute of day)` of a TDB epoch, rounded down or up to a whole minute.
fn minute(t: Epoch<Tdb>, up: bool) -> (i32, u32) {
    let m = t.sec() / 60.0;
    let m = if up { m.ceil() } else { m.floor() } as u32;
    (t.day() + (m / 1440) as i32, m % 1440)
}

fn epoch((day, min): (i32, u32)) -> Epoch<Tdb> {
    Epoch::new(day, f64::from(min) * 60.0)
}

/// A geocentric state-vector table of object `id` from `start` (rounded down to a whole minute)
/// to `stop` (rounded up) every `step_min` minutes: ICRF, TDB, geometric, km and km/s, CSV, i.e.
/// what `doppio_ephem::TabulatedOrbit::from_horizons` reads. One cache file per (id, span, step).
///
/// Whole-minute steps on purpose: the reader takes the epochs from the calendar column, which is
/// exact only for round seconds, and a table on a regular grid keeps the velocity of the Hermite
/// interpolant (the derivative of the position polynomial) free of node jitter. The centre is the
/// geocentre: the table then carries Horizons' own Earth-to-spacecraft vector, so what a ground
/// station sees does not depend on which planetary ephemeris the run loads (the price is 16
/// digits on a geocentric distance: 0.1 mm at 5 au).
pub fn vectors(id: i32, start: Epoch<Tdb>, stop: Epoch<Tdb>, step_min: u32) -> Resource {
    let (a, b) = (minute(start, false), minute(stop, true));
    let stamp = |(day, min): (i32, u32), date_sep: &str, sep: &str, time_sep: &str| {
        let (y, m, d) = ymd_from_mjd(day);
        format!("{y:04}{date_sep}{m:02}{date_sep}{d:02}{sep}{:02}{time_sep}{:02}", min / 60, min % 60)
    };
    let url = format!(
        "{API}&COMMAND=%27{id}%27&OBJ_DATA=%27NO%27&MAKE_EPHEM=%27YES%27&EPHEM_TYPE=%27VECTORS%27\
         &CENTER=%27500%40399%27&REF_PLANE=%27FRAME%27&VEC_TABLE=%272%27&VEC_CORR=%27NONE%27&CSV_FORMAT=%27YES%27\
         &TIME_TYPE=%27TDB%27&OUT_UNITS=%27KM-S%27&START_TIME=%27{}%27&STOP_TIME=%27{}%27&STEP_SIZE=%27{step_min}m%27",
        stamp(a, "-", "%20", ":"),
        stamp(b, "-", "%20", ":"),
    );
    let path = format!(
        "horizons/sc{}/vec_{}_{}_{step_min}m.txt",
        id.unsigned_abs(),
        stamp(a, "", "T", ""),
        stamp(b, "", "T", "")
    );
    Resource::new(url, path, Kind::Text)
}

const MONTHS: [&str; 12] = ["JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC"];

/// The data sheet of object `id` and no ephemeris (2 to 6 kB): what [`parse_object_page`] reads.
/// Never stale by age: [`crate::orbits`] decides when it is asked for again.
pub fn object_page(id: i32) -> Resource {
    let url = format!("{API}&COMMAND=%27{id}%27&OBJ_DATA=%27YES%27&MAKE_EPHEM=%27NO%27");
    Resource::new(url, format!("horizons/sc{}/object.txt", id.unsigned_abs()), Kind::Text)
}

/// What the data sheet of a spacecraft says about the trajectory behind it.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ObjectPage {
    /// The fingerprint of the trajectory: the `Revised:` date of the sheet (ISO; `undated` when
    /// it has none) and the first eight hex digits of the SHA-256 of the sheet, `2026-11-03/1f0c9a2b`.
    /// The sheet names the trajectory files and their spans and says up to when they are fitted to
    /// tracking data, so a new navigation solution changes it; so does any other edit of the sheet.
    pub revision: String,
    /// MJD of the day the sheet was revised, if it says.
    pub revised: Option<i32>,
    /// MJD of the first day that is a prediction, where the sheet says up to when the trajectory
    /// is fitted to data (`tracking data through 2026-Oct-21 ... thereafter is a prediction`).
    pub predicted_from: Option<i32>,
}

/// `2026-Oct-21`, `Nov 03, 2026` or `October 22` (then of `year`) at the start of `s` -> MJD.
fn sheet_date(s: &str, year: Option<i32>) -> Option<i32> {
    let month = |w: &str| {
        MONTHS.iter().position(|m| w.get(..3).is_some_and(|w| w.eq_ignore_ascii_case(m))).map(|i| i as u32 + 1)
    };
    let digits = |w: &str| w.trim_matches(|c: char| !c.is_ascii_digit()).parse::<u32>().ok();
    let mut words = s.split_whitespace();
    let first = words.next()?;
    let mut iso = first.splitn(3, '-');
    if let (Some(y), Some(m), Some(d)) = (iso.next(), iso.next(), iso.next()) {
        return Some(mjd_from_ymd(y.parse().ok()?, month(m)?, digits(d)?));
    }
    let (m, d) = (month(first).filter(|_| first.chars().all(|c| c.is_ascii_alphabetic()))?, words.next()?);
    let stated = words.next().filter(|_| d.ends_with(',')).and_then(digits).filter(|y| (1957..2200).contains(y));
    let d = digits(d).filter(|d| (1..=31).contains(d))?;
    Some(mjd_from_ymd(stated.map(|y| y as i32).or(year)?, m, d))
}

/// Read the data sheet of a Horizons object ([`object_page`]). An answer that is not a data sheet
/// (`No such record`, a list of matches, a server message) is an error with its first line.
///
/// The sheets are prose written by hand, each in its own words. Two things are read from them:
/// the `Revised:` date of the first line, and the day up to which the trajectory is fitted to
/// tracking data: the first date after the word `through` or `after` that is followed within two
/// lines by `predict`. A sheet that does not put it that way has no such day (`predicted_from`
/// is `None`), and every table of the object is then taken to reach into predicted time.
// ponytail: two phrasings are read, not the table of trajectory files (each sheet lays it out
// its own way). Upgrade path: a per-spacecraft rule where a sheet matters and says it otherwise.
pub fn parse_object_page(text: &str) -> Result<ObjectPage> {
    let Some(start) = text.find("*******") else {
        let said = text.lines().map(str::trim).find(|l| !l.is_empty() && !l.starts_with("API ")).unwrap_or("no answer");
        return Err(Error::parse("Horizons data sheet", said));
    };
    let sheet = &text[start..];
    let digest: String = Sha256::digest(sheet.as_bytes()).iter().take(4).map(|b| format!("{b:02x}")).collect();
    let revised = sheet.find("Revised:").and_then(|i| sheet_date(&sheet[i + 8..], None));
    let year = revised.map(|mjd| ymd_from_mjd(mjd).0);
    let lower = sheet.to_ascii_lowercase(); // same byte offsets as `sheet`
    let fitted = |word: &str| {
        lower.match_indices(word).find_map(|(i, _)| {
            let rest = &sheet[i + word.len()..];
            let day = sheet_date(rest, year)?;
            // a date without a year is of the year of the revision, or of the one before
            let day = if revised.is_some_and(|r| day > r) { sheet_date(rest, year.map(|y| y - 1))? } else { day };
            lower[i..].chars().take(200).collect::<String>().contains("predict").then_some(day + 1)
        })
    };
    let iso = revised.map_or("undated".to_string(), |mjd| {
        let (y, m, d) = ymd_from_mjd(mjd);
        format!("{y:04}-{m:02}-{d:02}")
    });
    Ok(ObjectPage {
        revision: format!("{iso}/{digest}"),
        revised,
        predicted_from: fitted("through").or_else(|| fitted("after")),
    })
}

/// `20261122T0000` (as in the names of cached tables) -> epoch.
pub fn stamp_epoch(s: &str) -> Option<Epoch<Tdb>> {
    let n = |a: usize, b: usize| s.get(a..b)?.parse::<u32>().ok();
    let (y, mo, d, h, mi) = (n(0, 4)?, n(4, 6)?, n(6, 8)?, n(9, 11)?, n(11, 13)?);
    let valid = s.len() == 13 && (1..=12).contains(&mo) && (1..=31).contains(&d) && h < 24 && mi < 60;
    valid.then(|| Epoch::from_ymd_hms(y as i32, mo, d, h, mi, 0.0))
}

/// First epoch, last epoch and step [min] of a cached table by its file name
/// (`vec_<start>_<stop>_<step>m.txt`, as [`vectors`] names it).
pub fn table_span(name: &str) -> Option<(Epoch<Tdb>, Epoch<Tdb>, u32)> {
    let mut parts = name.strip_prefix("vec_")?.strip_suffix("m.txt")?.split('_');
    let (a, b, step) = (stamp_epoch(parts.next()?)?, stamp_epoch(parts.next()?)?, parts.next()?.parse().ok()?);
    (step > 0 && a < b && parts.next().is_none()).then_some((a, b, step))
}

/// Is `text` the table [`vectors`] asks for over `start ..= stop` every `step_min` minutes: the
/// markers are there, every row has an epoch and six numbers, and the rows run from `start` to
/// `stop` on the grid (an error message served instead is the error).
pub fn check_table(text: &str, start: Epoch<Tdb>, stop: Epoch<Tdb>, step_min: u32) -> Result<()> {
    let bad = |d: String| Error::parse("Horizons vector table", d);
    let (Some(soe), Some(eoe)) = (text.find("$$SOE"), text.find("$$EOE")) else {
        return Err(parse_edge(text).map_or_else(|e| e, |edge| bad(format!("no table: the trajectory ends at {edge}"))));
    };
    let jd = |t: Epoch<Tdb>| f64::from(t.day()) + 2_400_000.5 + t.sec() / 86_400.0;
    let (mut first, mut last, mut rows) = (f64::NAN, f64::NAN, 0_usize);
    for line in text[soe + 5..eoe.max(soe + 5)].lines().filter(|l| !l.trim().is_empty()) {
        let f: Vec<&str> = line.split(',').map(str::trim).collect();
        let numbers =
            f.len() >= 8 && [0, 2, 3, 4, 5, 6, 7].iter().all(|&i| f[i].parse::<f64>().is_ok_and(f64::is_finite));
        if !numbers {
            return Err(bad(format!("bad row '{}'", line.trim())));
        }
        last = f[0].parse().unwrap_or(f64::NAN);
        if rows == 0 {
            first = last;
        }
        rows += 1;
    }
    let want = ((stop - start) / 60.0 / f64::from(step_min)).floor() as usize + 1;
    // half a second of slack on a Julian date
    if rows != want || (first - jd(start)).abs() > 6e-6 || (last - jd(stop)).abs() > f64::from(step_min) / 1440.0 {
        return Err(bad(format!("{rows} rows from JD {first} to {last}, not the {want} from {start} to {stop}")));
    }
    Ok(())
}

/// A one-day request far outside any spacecraft trajectory: Horizons answers with the first
/// (`end = false`) or last epoch it has. Refreshed daily (predictions get extended).
fn coverage_probe(id: i32, end: bool) -> Resource {
    let (year, edge) = if end { (2500, "end") } else { (1900, "start") };
    let day = Epoch::<Tdb>::new(mjd_from_ymd(year, 1, 1), 0.0);
    let mut r = vectors(id, day, day + 86_400.0, 1440).max_age_days(1.0);
    r.path = format!("horizons/sc{}/coverage_{edge}.txt", id.unsigned_abs());
    r
}

/// `2023-APR-14 12:43:26.8426` (as in Horizons messages) -> epoch.
fn message_epoch(s: &str) -> Option<Epoch<Tdb>> {
    let mut words = s.split_whitespace();
    let (date, time) = (words.next()?, words.next()?);
    let mut d = date.split('-');
    let (y, mon, day) = (d.next()?.parse().ok()?, d.next()?.to_ascii_uppercase(), d.next()?.parse().ok()?);
    let month = MONTHS.iter().position(|m| *m == mon)? as u32 + 1;
    let mut t = time.split(':');
    let (h, m, sec) = (t.next()?.parse().ok()?, t.next()?.parse().ok()?, t.next()?.parse().ok()?);
    Some(Epoch::from_ymd_hms(y, month, day, h, m, sec))
}

/// What a Horizons answer without a table says: the edge of the trajectory (`No ephemeris for
/// target "X" prior to|after A.D. <date> TDB`), else the message itself as an error.
pub fn parse_edge(text: &str) -> Result<Epoch<Tdb>> {
    let message = text.lines().map(str::trim).find(|l| !l.is_empty() && !l.starts_with("API ")).unwrap_or("no answer");
    let date = message.strip_prefix("No ephemeris for target").and_then(|m| m.split_once("A.D.")).map(|x| x.1);
    date.and_then(message_epoch).ok_or_else(|| Error::Missing(format!("Horizons: {message}")))
}

/// The TDB span over which Horizons has a trajectory of object `id` (first and last epoch; gaps
/// in between are not reported). Two tiny requests, cached for a day; an id Horizons does not
/// know is `Error::Missing` with its message.
pub fn coverage(store: &Store, id: i32) -> Result<(Epoch<Tdb>, Epoch<Tdb>)> {
    let edge = |end: bool| -> Result<Epoch<Tdb>> {
        let r = coverage_probe(id, end);
        let text = std::fs::read_to_string(store.fetch(&r).or_else(|e| store.cached(&r).map_err(|_| e))?)?;
        if text.contains("$$SOE") {
            // a trajectory that reaches the probe date itself (none does today)
            return Ok(Epoch::new(mjd_from_ymd(if end { 2500 } else { 1900 }, 1, 1), 0.0));
        }
        // an answer that is neither (unknown object, a busy server) is not kept for a day
        parse_edge(&text).inspect_err(|_| drop(store.prune(std::slice::from_ref(&r))))
    };
    Ok((edge(false)?, edge(true)?))
}

/// The Horizons table for a pipeline run over the UTC span `[t0, t1]`: fetched (or found in the
/// cache) and checked to hold states. The request is padded to whole days, two before and one
/// after the span (light time to the most distant spacecraft, and the lead the pipeline loads for
/// up-legs), then cut to what Horizons covers. A span outside the trajectory is
/// `Error::OutOfRange` naming the span Horizons does cover.
///
/// `step_min`: 1 for anything in orbit about a planet or moon; 10 is plenty in cruise (and keeps
/// the 16-digit rounding of the positions, divided by the step, out of the velocity).
pub fn orbit_table(store: &Store, id: i32, t0: Epoch<Utc>, t1: Epoch<Utc>, step_min: u32) -> Result<PathBuf> {
    let what = format!("Horizons ephemeris of {id}");
    if step_min == 0 || t1 < t0 {
        return Err(Error::Other(format!("{what}: needs a step of at least a minute and t0 <= t1")));
    }
    let (mut start, mut stop) = (Epoch::<Tdb>::new(t0.day() - 2, 0.0), Epoch::<Tdb>::new(t1.day() + 2, 0.0));
    // offline with the very same request in the cache: nothing to ask
    let nominal = vectors(id, start, stop, step_min);
    let r = match (store.cached(&nominal), coverage(store, id)) {
        (Ok(_), _) => nominal,
        (Err(_), Ok((first, last))) => {
            // the span itself in TDB (TT is within 2 ms of it)
            let tdb = |t: Epoch<Utc>| Epoch::<Tdb>::new(t.to_tt().day(), t.to_tt().sec());
            if tdb(t0) < first || tdb(t1) > last {
                return Err(Error::out_of_range(
                    what,
                    format!("{t0} .. {t1} was asked for; Horizons covers {first} .. {last}"),
                ));
            }
            if start < first {
                start = epoch(minute(first, true));
            }
            if stop > last {
                stop = epoch(minute(last, false));
            }
            vectors(id, start, stop, step_min)
        }
        (Err(_), Err(e)) if store.offline => {
            return Err(Error::Missing(format!("{what}: {} is not in the data store ({e})", nominal.path)));
        }
        (Err(_), Err(e)) => return Err(e),
    };
    let rows = ((stop - start) / 60.0) as i64 / i64::from(step_min);
    if rows > MAX_ROWS {
        return Err(Error::out_of_range(what, format!("{rows} rows: Horizons serves {MAX_ROWS}, use a larger step")));
    }
    let path = store.fetch(&r)?;
    let text = std::fs::read_to_string(&path)?;
    if !text.contains("$$SOE") {
        // an error message was served as the table: do not keep it as one
        store.prune(std::slice::from_ref(&r))?;
        return Err(parse_edge(&text).map_or_else(|e| e, |edge| Error::out_of_range(what, format!("ends at {edge}"))));
    }
    Ok(path)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spacecraft_index() {
        let sc = parse_spacecraft(include_str!("../tests/data/horizons_major_bodies_excerpt.txt")).unwrap();
        let get = |id: i32| sc.iter().find(|b| b.id == id).unwrap();
        assert_eq!(sc.len(), 10, "{sc:?}"); // planets and the simulation dropped
        assert_eq!(
            *get(-41),
            HorizonsBody {
                id: -41,
                name: "Mars Express".into(),
                designation: "2003-022A".into(),
                aliases: "MEX".into()
            }
        );
        // truncated names lose the tag as well; a tag that is not the generic one stays
        assert_eq!(get(-74).name, "Mars Reconnaissance Orbiter");
        assert_eq!((get(-152).name.as_str(), get(-152).aliases.as_str()), ("Chandrayaan-2 (ORBITER)", "CH2 CH-2"));
        assert_eq!(get(-158).name, "Chandrayaan-3 (LANDER spacecraft)");
        assert_eq!(get(-121).name, "MPO-BepiColombo");
        assert_eq!((get(-156).name.as_str(), get(-9901491).designation.as_str()), ("Aditya-L1", "2020-049A"));
        assert_eq!(get(-136134).name, "2009-071C"); // nameless row
        assert!(parse_spacecraft("no table here").is_err());
    }

    #[test]
    fn requests_and_edges() {
        let t = |d: u32, sod: f64| Epoch::<Tdb>::from_ymd(2026, 11, d, sod);
        let r = vectors(-28, t(22, 59.0), t(23, 86_341.0), 1);
        assert_eq!(r.path, "horizons/sc28/vec_20261122T0000_20261124T0000_1m.txt");
        assert!(r.urls[0].contains("COMMAND=%27-28%27") && r.urls[0].contains("CENTER=%27500%40399%27"));
        assert!(
            r.urls[0]
                .ends_with("START_TIME=%272026-11-22%2000:00%27&STOP_TIME=%272026-11-24%2000:00%27&STEP_SIZE=%271m%27")
        );
        assert!(r.validate().is_ok() && r.max_age.is_none());
        assert_eq!(coverage_probe(-28, true).path, "horizons/sc28/coverage_end.txt");
        // the two answers Horizons gave for JUICE on 2026-11-22, and an unknown id
        let head = "API VERSION: 1.2\nAPI SOURCE: NASA/JPL Horizons API\n\n\n";
        let edge = |m: &str| parse_edge(&format!("{head}{m}\n"));
        assert_eq!(
            edge("No ephemeris for target \"JUICE (spacecraft)\" prior to A.D. 2023-APR-14 12:43:26.8426 TDB").unwrap(),
            Epoch::from_ymd_hms(2023, 4, 14, 12, 43, 26.8426)
        );
        assert_eq!(
            edge("No ephemeris for target \"JUICE (spacecraft)\" after A.D. 2031-JUL-21 06:28:55.1611 TDB").unwrap(),
            Epoch::from_ymd_hms(2031, 7, 21, 6, 28, 55.1611)
        );
        let e = edge("No such record, positive values only").unwrap_err();
        assert!(matches!(&e, Error::Missing(m) if m.contains("No such record")), "{e}");
    }

    /// The data sheet of JUICE as served on 2026-11-24, and the ways other sheets put where the
    /// prediction begins (Mars Express, MPO, MRO, Voyager 1, the same day).
    #[test]
    fn data_sheets() {
        let juice = include_str!("../tests/data/horizons_object_juice.txt");
        let sheet = parse_object_page(juice).unwrap();
        assert_eq!(sheet.revised, Some(mjd_from_ymd(2026, 11, 3)));
        assert!(sheet.revision.starts_with("2026-11-03/") && sheet.revision.len() == 19, "{}", sheet.revision);
        // "tracking data through\n  October 22, prediction after that": of the year of the revision
        assert_eq!(sheet.predicted_from, Some(mjd_from_ymd(2026, 10, 23)));
        assert_eq!(object_page(-28).path, "horizons/sc28/object.txt");
        assert!(object_page(-28).urls[0].ends_with("COMMAND=%27-28%27&OBJ_DATA=%27YES%27&MAKE_EPHEM=%27NO%27"));
        // any edit of the sheet is another revision; the API banner above it is not part of it
        let edited = parse_object_page(&juice.replace("juice_orbc_000117", "juice_orbc_000120")).unwrap();
        assert!(edited.revision != sheet.revision && edited.revised == sheet.revised);
        assert_eq!(parse_object_page(&juice.replace("API VERSION: 1.2", "API VERSION: 1.3")).unwrap(), sheet);

        let with =
            |words: &str| parse_object_page(&format!("*******\n Revised: Nov 20, 2026   X  -1\n{words}\n")).unwrap();
        let from = |words: &str| with(words).predicted_from.map(ymd_from_mjd);
        let mex = "Reconstructed trajectory based on tracking data through 2026-Oct-21.\n  The trajectory thereafter is a prediction.";
        assert_eq!(from(mex), Some((2026, 10, 22)));
        assert_eq!(
            from("Trajectory for MPO from ESA. Data fit through 2026-Nov-17, prediction \n  thereafter."),
            Some((2026, 11, 18))
        );
        assert_eq!(from("Trajectory after 2026-Nov-18 is a planning PREDICTION."), Some((2026, 11, 19)));
        // a date without a year that would lie after the revision is of the year before
        assert_eq!(from("Data through \n December 27, prediction thereafter."), Some((2025, 12, 28)));
        // nothing about a fit, or words that only look like it: no such day
        assert_eq!(from("Refit of tracking data spanning 1981-1992. A new solution and prediction."), None);
        assert_eq!(from("made available through Horizons by request; a predicted descent after March 2027"), None);
        assert_eq!(with("no words").revision.split('/').next(), Some("2026-11-20"));
        assert!(parse_object_page("*******\n no date here\n").unwrap().revision.starts_with("undated/"));
        // not a data sheet
        let e = parse_object_page(
            "API VERSION: 1.2\nAPI SOURCE: NASA/JPL Horizons API\n\nNo such record, positive values only\n",
        );
        assert!(e.unwrap_err().to_string().contains("No such record"));
        assert!(parse_object_page("<html><body>503</body></html>").is_err());
    }

    /// A table as served (JUICE, a day every hour; the footer is cut), and what must not pass for one.
    #[test]
    fn tables_that_are_tables() {
        let name = "vec_20261124T0000_20261125T0000_60m.txt";
        let text = include_str!("../tests/data/horizons_vec_20261124T0000_20261125T0000_60m.txt");
        let (a, b, step) = table_span(name).unwrap();
        assert_eq!((a, b, step), (Epoch::from_ymd(2026, 11, 24, 0.0), Epoch::from_ymd(2026, 11, 25, 0.0), 60));
        assert_eq!(vectors(-28, a, b, step).path, format!("horizons/sc28/{name}"));
        assert!(table_span("vec_20261124T0000_20261125T0000_0m.txt").is_none() && table_span("object.txt").is_none());
        check_table(text, a, b, step).unwrap();
        // the same rows are not the table of another span or step
        assert!(check_table(text, a, b + 86_400.0, step).is_err() && check_table(text, a, b, 30).is_err());
        assert!(check_table(text, a - 3600.0, b - 3600.0, step).is_err());
        // cut short, a row that is not numbers, and the answers Horizons gives instead of a table
        let cut: String = text.lines().filter(|l| !l.contains("2026-Nov-24 23:00")).map(|l| format!("{l}\n")).collect();
        assert!(check_table(&cut, a, b, step).unwrap_err().to_string().contains("24 rows"));
        assert!(
            check_table(&text.replacen("-5.8", "n.a.", 1), a, b, step).unwrap_err().to_string().contains("bad row")
        );
        let ended = "API VERSION: 1.2\n\nNo ephemeris for target \"JUICE (spacecraft)\" after A.D. 2031-JUL-21 06:28:55.1611 TDB\n";
        assert!(check_table(ended, a, b, step).unwrap_err().to_string().contains("ends at"));
        assert!(check_table("<html>busy</html>", a, b, step).is_err());
    }
}
