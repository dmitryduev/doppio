//! Reader for the legacy pypride station catalogues `glo.sit` / `glo.vel` (L. Petrov's
//! SIT-MODFILE / VEL-MODFILE format of 2001.09.26, ITRF2000-era values plus hand-added rows).
//! For reproducing pypride results and as a last-resort source for antennas that are in neither
//! ITRF2020 nor the RFC; not a geodetic-quality catalogue. Where the files come from:
//! `REFERENCES.md` at the root of the repository.

use std::collections::HashMap;

use doppio_core::{Epoch, Error, Result, Tt, Vec3};

use crate::station::{Solution, Station, YEAR, epoch_from_year};

/// Provenance tags (last column of `glo.sit`) of rows whose coordinates are at the ITRF2000
/// reference epoch 1997.0 although the file header says 2000.0. Established by fitting the epoch
/// of each row against ITRF2020: 39 `itrf2000.sit` rows fit 1997.0 with a 7 mm median residual
/// (56 mm at 2000.0), 83 `2005d_3.sta` rows likewise.
const TAGS_1997: [&str; 7] = ["itrf2000.sit", "2005d_3.sta", "2006a", "2006b", "2007b", "2008d", "Default"];

fn name_of(line: &str) -> Option<String> {
    Some(line.get(4..12)?.trim().replace(' ', "_")).filter(|n| !n.is_empty())
}

fn triple(line: &str, what: &str) -> Result<Vec3> {
    let v: Vec<f64> = line.get(15..61).unwrap_or("").split_whitespace().filter_map(|t| t.parse().ok()).collect();
    match v[..] {
        [x, y, z] => Ok(Vec3::new(x, y, z)),
        _ => Err(Error::parse(what, line)),
    }
}

/// Parse `glo.sit` (positions [m]) and `glo.vel` (velocities [mm/yr]). Names are taken from
/// columns 5-12 with an inner blank replaced by `_` (`NRAO85 3` -> `NRAO85_3`).
///
/// Default (`legacy_site_epoch_2000 = false`): every row gets its own reference epoch - 1997.0
/// for the ITRF2000/Petrov-solution rows (see the tag list in this module), the header `EPOCH`
/// otherwise - and a row with an episodic-motion date (`YY MM DD`) and the tag of the name's first
/// row (the same source) is valid from that date on. Any other duplicate of a name is ignored:
/// the first row wins, as in pypride.
///
/// `legacy_site_epoch_2000 = true` reproduces pypride (cats/glo.sit:3, vintlib.py:12898-12908,
/// 12978-12984): only the first row of a name is used and its coordinates are taken to be at
/// 2000.0, which misplaces every ITRF2000-era station by 3 years of plate motion (4-8 cm in
/// Europe, up to 20 cm in Australia/Hawaii) - quantified in the test `legacy_site_epoch`.
///
/// Stations without a velocity row are dropped (one in the pypride file; pypride raised an
/// exception when such a station was requested, and so does a lookup in the resulting catalogue).
pub fn parse_stations(sit: &str, vel: &str, legacy_site_epoch_2000: bool) -> Result<Vec<Station>> {
    let header_epoch: Epoch<Tt> = sit
        .lines()
        .find_map(|l| l.strip_prefix("$$").and_then(|l| l.split_once("EPOCH")).map(|x| x.1.trim().replace('.', "-")))
        .and_then(|d| Epoch::parse(&d).ok())
        .ok_or_else(|| Error::parse("glo.sit", "no EPOCH header line"))?;

    let mut vels = HashMap::new();
    for line in vel.lines().filter(|l| !l.starts_with('$') && l.len() > 15) {
        if let Some(name) = name_of(line) {
            vels.entry(name).or_insert(triple(line, "glo.vel")? * (1e-3 / YEAR));
        }
    }
    let mut out: Vec<Station> = Vec::new();
    for line in sit.lines().filter(|l| !l.starts_with('$') && l.len() > 15) {
        let Some(name) = name_of(line) else { continue };
        let pos = triple(line, "glo.sit")?;
        let mut rest = line.get(61..).unwrap_or("").split_whitespace();
        let mut ymd = || rest.next().and_then(|t| t.parse::<u32>().ok());
        let episode = match (ymd(), ymd(), ymd()) {
            (Some(yy), Some(mm), Some(dd)) if (1..=12).contains(&mm) && dd > 0 => {
                Some(Epoch::from_ymd(if yy >= 50 { 1900 + yy as i32 } else { 2000 + yy as i32 }, mm, dd, 0.0))
            }
            _ => None,
        };
        let tag = rest.collect::<Vec<_>>().join(" ");
        let Some(&vel) = vels.get(&name) else { continue };
        let epoch = if !legacy_site_epoch_2000 && TAGS_1997.contains(&tag.as_str()) {
            epoch_from_year(1997.0)
        } else {
            header_epoch
        };
        let solution =
            Solution { pos, vel, epoch, valid_from: episode.filter(|_| !legacy_site_epoch_2000), valid_until: None };
        match out.iter_mut().find(|s| s.name == name) {
            None => out.push(Station::new(name, solution, format!("pypride glo.sit ({tag})"))),
            Some(st)
                if !legacy_site_epoch_2000
                    && st.provenance == format!("pypride glo.sit ({tag})")
                    && episode.is_some_and(|e| st.solutions.iter().all(|s| s.valid_from != Some(e))) =>
            {
                st.solutions.push(solution);
                st.solutions.sort_by(|a, b| a.valid_from.partial_cmp(&b.valid_from).unwrap());
            }
            Some(_) => {} // duplicate row: first one wins
        }
    }
    if out.is_empty() {
        return Err(Error::parse("glo.sit", "no station rows"));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    const SIT: &str = "\
$$  SIT-MODFILE Format 2001.09.26
$$  EPOCH 2000.01.01
    DSS65       4849336.690     -360488.790     4114748.836   00 00 00 itrf2000.sit
    DSS65       4849336.694     -360488.791     4114748.832   97 04 15 itrf2000.sit
    NRAO85 3     882325.560    -4925137.999     3943397.685   90 12 01 itrf2000.sit
    TIANMA65   -2826708.224     4679237.251     3274667.699   00 00 00 cn1305
    PUSHCHIN    2916948.844     2248648.286     5190099.828   00 00 00 hand-added 2012-06-15
    PUSHCHIN    2916948.856     2248648.159     5190099.831   00 00 00 dali
    PUSHCHIN    2916948.812     2248648.203     5190099.861   97 01 01 dali
";
    const VEL: &str = "\
000101
$$  VEL-MODFILE Format 2001.09.26
    DSS65              -8.20           19.50           13.10    itrf2000.vel
    NRAO85 3          -14.60           -1.20            1.50    itrf2000.vel
    TIANMA65          -30.87          -11.50          -11.00    cn1305
    PUSHCHIN          -14.50           14.50            9.90    dali
";

    #[test]
    fn rows_and_epochs() {
        let st = parse_stations(SIT, VEL, false).unwrap();
        let names: Vec<&str> = st.iter().map(|s| s.name.as_str()).collect();
        assert_eq!(names, ["DSS65", "NRAO85_3", "TIANMA65", "PUSHCHIN"]);
        // ITRF2000 rows are at 1997.0, hand-added rows at the header epoch
        assert_eq!(st[0].solutions[0].epoch.ymd(), (1997, 1, 1));
        assert_eq!(st[2].solutions[0].epoch.ymd(), (2000, 1, 1));
        // episodic row becomes a second solution valid from its date
        assert_eq!(st[0].solutions.len(), 2);
        assert_eq!(st[0].solutions[1].valid_from.unwrap().ymd(), (1997, 4, 15));
        assert_eq!(st[0].solution(epoch_from_year(2013.0)).unwrap().pos.z, 4_114_748.832);
        assert_eq!(st[0].solution(epoch_from_year(1995.0)).unwrap().pos.z, 4_114_748.836);
        assert!((st[0].solutions[0].vel.y * YEAR - 0.0195).abs() < 1e-15);
        assert_eq!(st[3].solutions.len(), 1); // duplicates ignored: undated, or dated from another source
        assert_eq!(st[3].provenance, "pypride glo.sit (hand-added 2012-06-15)");

        let legacy = parse_stations(SIT, VEL, true).unwrap();
        assert!(legacy.iter().all(|s| s.solutions.len() == 1 && s.solutions[0].epoch.ymd() == (2000, 1, 1)));
        assert!(legacy[1].solutions[0].valid_from.is_none());
        assert!(parse_stations(SIT, "", false).is_err()); // no station has a velocity
        assert_eq!(parse_stations(SIT, &VEL.replace("PUSHCHIN", "OTHER   "), false).unwrap().len(), 3);
    }
}
