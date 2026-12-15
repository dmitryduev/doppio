//! Reader for the locations catalogue of NRAO SCHED (`catalogs/locations.dat`): positions, rates
//! and axis offsets of the antennas that astronomy schedules, among them single dishes, array pads
//! and new antennas that are in neither ITRF2020 nor the RFC. Written from the SCHED User Manual
//! ("Keyin Free-format Input"; the parameters of the station and locations catalogues) and from
//! the header of the catalogue. SCHED is GPL and the file is not part of doppio:
//! `doppio_data::catalogs::sched_locations` fetches it into the data store.
//!
//! The format is keyin: `KEYWORD = value` groups separated by blanks or line ends, keywords in any
//! case, a string with blanks in quotes, `!` starts a comment, `/` ends an entry. An entry has
//! `DBNAME`, optional `DBCODE`, `X`, `Y`, `Z` [m], `DXDT`, `DYDT`, `DZDT` [m/yr], `EPOCH` (MJD of the position),
//! `BEGIN` and `END` (MJD; the entry holds for `BEGIN <= t < END`, by default 0 to 100000: episodic
//! motion), `AXISTYPE`, `AXISOFF` [m] and `FRAME` (where the position comes from). `VERSION` is
//! the date on which the catalogue was assembled.
//!
// ponytail: the part of keyin that the catalogue uses. The `=` is required, a value is one number
// or one string on one line: no arrays, no expressions in parentheses, no dd:mm:ss. Read them when
// the catalogue starts to use them.

use doppio_core::{Epoch, Error, Result, Tt, Vec3};

use crate::station::{Mount, Solution, Station, YEAR};

/// How the provenance of a station of this catalogue starts.
pub const PROVENANCE: &str = "SCHED locations";
/// `END` of an entry that has no end, and what SCHED takes when `END` is not given (MJD).
const NO_END: f64 = 1e5;

fn bad(detail: String) -> Error {
    Error::parse("SCHED locations catalogue", detail)
}

/// The entries of a keyin text: the `(KEYWORD, value)` pairs up to each `/`, keywords in upper case.
fn entries(text: &str) -> Result<Vec<Vec<(String, String)>>> {
    let (mut out, mut entry) = (Vec::new(), Vec::new());
    for (n, line) in text.lines().enumerate() {
        let mut rest = line.trim_start();
        while !rest.is_empty() && !rest.starts_with('!') {
            if let Some(after) = rest.strip_prefix('/') {
                out.push(std::mem::take(&mut entry));
                rest = after.trim_start();
                continue;
            }
            let wrong = || bad(format!("line {}: expected KEYWORD = value in {line:?}", n + 1));
            let (key, value) = rest.split_once('=').ok_or_else(wrong)?;
            let (key, value) = (key.trim(), value.trim_start());
            if key.is_empty() || key.contains(char::is_whitespace) {
                return Err(wrong());
            }
            let (value, after) = match value.chars().next() {
                Some(quote @ ('\'' | '"')) => value[1..].split_once(quote).ok_or_else(wrong)?,
                _ => value.split_at(value.find(|c: char| c.is_whitespace() || "/!".contains(c)).unwrap_or(value.len())),
            };
            entry.push((key.to_ascii_uppercase(), value.to_string()));
            rest = after.trim_start();
        }
    }
    if !entry.is_empty() {
        return Err(bad("unfinished entry at end of file (expected `/`)".into()));
    }
    Ok(out)
}

/// The stations of the catalogue, one per `DBNAME`: a solution per entry, valid from `BEGIN`
/// until `END` (so that [`Station::solution`] takes the entry that holds at the epoch, not the
/// newest one); mount and axis offset where `AXISTYPE` names a mount; a provenance that starts
/// with [`PROVENANCE`] and gives the `VERSION` of the file and the `FRAME` of the entry.
pub fn parse_locations(text: &str) -> Result<Vec<Station>> {
    let entries = entries(text)?;
    let version = entries.iter().flatten().find(|(key, _)| key == "VERSION").map_or("undated", |(_, v)| v.trim());
    let mut out: Vec<Station> = Vec::new();
    for (i, entry) in entries.iter().enumerate() {
        // a keyword given twice: the last one counts
        let text = |key: &str| entry.iter().rev().find(|(k, _)| k == key).map(|(_, v)| v.as_str());
        let name = text("DBNAME")
            .map(str::trim)
            .filter(|n| !n.is_empty())
            .ok_or_else(|| bad(format!("entry {} has no DBNAME", i + 1)))?;
        let number = |key: &str, default: Option<f64>| match (text(key), default) {
            (Some(value), _) => value
                .parse::<f64>()
                .ok()
                .filter(|n| n.is_finite())
                .ok_or_else(|| bad(format!("{name}: {key} = {value}"))),
            (None, Some(default)) => Ok(default),
            (None, None) => Err(bad(format!("{name} has no {key}"))),
        };
        let pos = Vec3::new(number("X", None)?, number("Y", None)?, number("Z", None)?);
        let rate = Vec3::new(number("DXDT", Some(0.0))?, number("DYDT", Some(0.0))?, number("DZDT", Some(0.0))?);
        // EPOCH = 0 is "not given": harmless without rates, and the J2000 here is then never used
        let epoch = match number("EPOCH", Some(0.0))? {
            0.0 if rate.norm() > 0.0 => return Err(bad(format!("{name} has rates and no EPOCH"))),
            0.0 => 51544.5,
            mjd => mjd,
        };
        let (begin, end) = (number("BEGIN", Some(0.0))?, number("END", Some(NO_END))?);
        if begin >= end {
            return Err(bad(format!("{name}: BEGIN {begin} must precede END {end}")));
        }
        let mjd = Epoch::<Tt>::from_mjd;
        let solution = Solution {
            pos,
            vel: rate * (1.0 / YEAR),
            epoch: mjd(epoch),
            valid_from: Some(mjd(begin)),
            valid_until: Some(mjd(end)),
        };
        if let Some(station) = out.iter_mut().find(|s| s.name.eq_ignore_ascii_case(name)) {
            station.solutions.push(solution);
            station.solutions.sort_by(|a, b| a.valid_from.partial_cmp(&b.valid_from).unwrap());
            continue;
        }
        let frame = text("FRAME").unwrap_or("no FRAME").trim();
        let mut station = Station::new(name, solution, format!("{PROVENANCE} {version} ({frame})"));
        // DBCODE is not an IVS code. The caller can register it where it is unambiguous.
        if let Some(code) = text("DBCODE").map(str::trim).filter(|c| !c.is_empty()) {
            station.aliases.push(code.to_string());
        }
        station.mount = match text("AXISTYPE").unwrap_or("").to_ascii_uppercase().as_str() {
            "ALTZ" | "ALTAZ" => Some(Mount::AzEl),
            "EQUA" | "EQUAT" => Some(Mount::Equatorial),
            "XYNS" => Some(Mount::XyNorth),
            "XYEW" => Some(Mount::XyEast),
            _ => None,
        };
        station.axis_offset = station.mount.map(|_| number("AXISOFF", Some(0.0))).transpose()?;
        out.push(station);
    }
    if out.is_empty() {
        return Err(bad("no entries (an entry ends with `/`)".into()));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Made-up entries in the layout of the catalogue (the catalogue itself is GPL and stays out
    /// of the repository): the first has three episodes, as MK-VLBA has in the real file.
    const SAMPLE: &str = "\
!  a comment / with an endmark and a KEY=value in it
 VERSION = \"2026May07-13:48:02\"
!
 VERSION = \"2020Jan12         \"
        DBNAME=SHAKY     BEGIN=     0.00  END= 54023.00  AXISOFF=  2.1000
    X= -5464075.0000  Y= -2495248.0000  Z=  2148297.0000
    DXDT= -0.01400  DYDT=  0.06300  DZDT=  0.03200  EPOCH=58849
    FRAME='made up: before the first quake'
/
        DBNAME=SHAKY     BEGIN= 54023.00  END= 58241.00  AXISOFF=  2.1000
    X= -5464075.1000  Y= -2495248.0000  Z=  2148297.0000
    DXDT= -0.01400  DYDT=  0.06300  DZDT=  0.03200  EPOCH=58849
    FRAME='made up: between the quakes' /
\tdbname = Shaky  begin=58241.00  END=100000.00
    X= -5464075.3000  Y= -2495248.0000  Z=  2148297.0000  EPOCH=58849 ! no rates: zero
/
        DBCODE=DS  DBNAME=DISH25    AXISTYPE=ALTAZ  AXISOFF= 1.9010
    X=  3839348.0000  Y=   430403.0000  Z=  5057990.0000
    DXDT=  0.00000  DYDT=  0.00000  DZDT=  0.00000  EPOCH=    0
    FRAME='from a survey, 7aug2018'
/
    DBNAME=POLAR  AXISTYPE='equa'  X=1 Y=2 Z=3  /  DBNAME=TRACKER AXISTYPE=SPAC X=1 Y=2 Z=3 /
";

    #[test]
    fn entries_valid_at_the_epoch() {
        let stations = parse_locations(SAMPLE).unwrap();
        assert_eq!(
            stations.iter().map(|s| s.name.as_str()).collect::<Vec<_>>(),
            ["SHAKY", "DISH25", "POLAR", "TRACKER"]
        );
        let shaky = &stations[0];
        assert_eq!(shaky.provenance, "SCHED locations 2026May07-13:48:02 (made up: before the first quake)");
        assert_eq!((shaky.solutions.len(), shaky.mount, shaky.axis_offset), (3, None, None));
        // BEGIN <= t < END: the entry of the day, although all three have the same EPOCH
        let x = |mjd: f64| shaky.solution(Epoch::from_mjd(mjd)).unwrap().pos.x;
        assert!(shaky.solution(Epoch::from_mjd(100000.0)).is_err());
        assert_eq!(
            [x(54022.9), x(54023.0), x(58240.9), x(58241.0)].map(|x| (x + 5464075.0) * 10.0).map(f64::round),
            [0.0, -1.0, -1.0, -3.0]
        );
        // m/yr from the MJD of EPOCH: three Julian years before it, in the second episode
        let later = shaky.itrs_position(Epoch::from_mjd(58849.0 - 3.0 * 365.25)).unwrap();
        assert!((later.y + 2495248.0 + 3.0 * 0.063).abs() < 1e-9 && (later.x + 5464075.1 - 3.0 * 0.014).abs() < 1e-9);
        let dish = &stations[1];
        assert_eq!(dish.aliases, ["DS"]);
        assert_eq!((dish.mount, dish.axis_offset), (Some(Mount::AzEl), Some(1.901)));
        assert_eq!(dish.itrs_position(Epoch::from_mjd(60000.0)).unwrap().z, 5057990.0);
        assert_eq!((stations[2].mount, stations[3].mount), (Some(Mount::Equatorial), None));

        for (wrong, word) in [
            ("DBNAME=A X=1 Y=2 /", "no Z"),
            ("X=1 Y=2 Z=3 /", "no DBNAME"),
            ("DBNAME=A X=1 Y=2 Z=3 DXDT=0.01 /", "no EPOCH"),
            ("DBNAME=A X=1 Y=2 Z=east /", "Z = east"),
            ("DBNAME=A X 1 Y=2 Z=3 /", "line 1"),
            ("DBNAME=A X=1 Y=2 Z=3 FRAME='open /", "line 1"),
            ("DBNAME=A X=1 Y=2 Z=3", "unfinished entry"),
            ("DBNAME=A X=1 Y=2 Z=3 / DBNAME=B X=1", "unfinished entry"),
            ("DBNAME=A X=1 Y=2 Z=NaN /", "Z = NaN"),
            ("DBNAME=A X=1 Y=2 Z=3 BEGIN=5 END=4 /", "must precede END"),
        ] {
            let message = parse_locations(wrong).unwrap_err().to_string();
            assert!(message.contains(word), "{wrong}: {message}");
        }
    }
}
