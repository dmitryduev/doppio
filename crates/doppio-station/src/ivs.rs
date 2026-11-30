//! Readers for IVS station-property files: `ns-codes.txt` (names and codes; IVS Coordinating
//! Center), `antenna-info.txt` (mount, axis offset, thermal-deformation parameters; A. Nothnagel
//! 2009, J. Geod. 83, 787) and the `gravity_deform_model` file (gravitational deformation delay
//! versus elevation; compiled by J. Gipson from the published models of the antennas). The copies
//! embedded in this crate, their versions and terms: `REFERENCES.md` at the root of the repository.

use doppio_core::constants::DEG;
use doppio_core::{Epoch, Error, Result};

use crate::antenna::GravityDeformation;
use crate::station::{Focus, Mount, Station, Thermal};

/// One line of `ns-codes.txt`.
#[derive(Clone, Debug, PartialEq)]
pub struct NsCode {
    /// Two-letter code (case matters in IVS usage; lookups in the catalogue are case-insensitive).
    pub code: String,
    /// Eight-character IVS station name.
    pub name: String,
    pub domes: Option<String>,
    pub cdp: Option<String>,
}

/// Parse `ns-codes.txt`: `code name DOMES CDP description`, `*` comments. Entries without a name
/// (`--------`) are skipped.
pub fn parse_ns_codes(text: &str) -> Vec<NsCode> {
    let known = |s: &str| (!s.starts_with('-')).then(|| s.to_string());
    text.lines()
        .filter(|l| !l.starts_with('*'))
        .filter_map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            (f.len() >= 4 && !f[1].starts_with('-')).then(|| NsCode {
                code: f[0].to_string(),
                name: f[1].to_string(),
                domes: known(f[2]),
                cdp: known(f[3]),
            })
        })
        .collect()
}

/// Give catalogue stations their IVS identity: a station is matched to `ns-codes` rows by CDP id,
/// else by DOMES number, else by its current name. The first matching row provides the canonical
/// name and code; names of further rows (same antenna under another name) become aliases.
pub fn name_stations(stations: &mut [Station], codes: &[NsCode]) {
    for st in stations {
        let by = |f: &dyn Fn(&NsCode) -> bool| -> Vec<&NsCode> { codes.iter().filter(|c| f(c)).collect() };
        let mut rows = by(&|c| c.cdp.is_some() && c.cdp == st.cdp);
        if rows.is_empty() {
            rows = by(&|c| c.domes.is_some() && c.domes == st.domes);
        }
        if rows.is_empty() {
            rows = by(&|c| c.name.eq_ignore_ascii_case(&st.name));
        }
        let Some(first) = rows.first() else { continue };
        st.name = first.name.clone();
        st.code = Some(first.code.clone());
        st.domes = st.domes.take().or_else(|| first.domes.clone());
        st.cdp = st.cdp.take().or_else(|| first.cdp.clone());
        for row in &rows[1..] {
            for alias in [&row.name, &row.code] {
                if *alias != st.name && !st.aliases.contains(alias) {
                    st.aliases.push(alias.clone());
                }
            }
        }
    }
}

/// One `ANTENNA_INFO` record.
#[derive(Clone, Debug, PartialEq)]
pub struct AntennaInfo {
    pub name: String,
    pub mount: Mount,
    /// Axis offset [m].
    pub axis_offset: f64,
    /// `None` when the record carries no antenna dimensions (all heights zero = not surveyed).
    pub thermal: Option<Thermal>,
    /// Dish diameter [m]; `None` when the record has none (zero).
    pub diameter: Option<f64>,
}

/// Parse the IVS `antenna-info.txt` (format version 2008.04.22). Temperatures are converted to
/// kelvin. Lines that do not start with `ANTENNA_INFO` are ignored.
pub fn parse_antenna_info(text: &str) -> Result<Vec<AntennaInfo>> {
    let mut out = Vec::new();
    for line in text.lines().filter(|l| l.starts_with("ANTENNA_INFO")) {
        let bad = || Error::parse("antenna-info", line);
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.len() < 18 {
            return Err(bad());
        }
        // the 16 numbers are the tail of the record; the flags before them may be incomplete
        let (head, tail) = f.split_at(f.len() - 16);
        let v: Vec<f64> = tail.iter().map(|t| t.parse().map_err(|_| bad())).collect::<Result<_>>()?;
        let flag = |prefix: &str| head.iter().find_map(|t| t.strip_prefix(prefix));
        let mount = match flag("MO_").ok_or_else(bad)? {
            "AZEL" => Mount::AzEl,
            "EQUA" => Mount::Equatorial,
            "XYNO" => Mount::XyNorth,
            "XYEA" => Mount::XyEast,
            "RICH" => Mount::Richmond,
            _ => return Err(bad()),
        };
        // v: T0, sinT, cosT, p0, diameter, hf, df, gamma_f, hp, gamma_p, AO, gamma_AO, hv, gamma_v, hs, gamma_s
        let focus = match flag("FO_") {
            Some("PRIM") => Some(Focus::Primary),
            Some("SECN") => Some(Focus::Secondary),
            _ => None,
        };
        let surveyed = [v[5], v[8], v[12], v[14]].iter().any(|&h| h != 0.0);
        let thermal = focus.filter(|_| surveyed).map(|focus| Thermal {
            focus,
            radome: flag("RA_") == Some("YES"),
            t_ref: v[0] + 273.15,
            foundation_height: v[5],
            foundation_expansion: v[7],
            pillar_height: v[8],
            pillar_expansion: v[9],
            axis_offset_expansion: v[11],
            vertex_height: v[12],
            vertex_expansion: v[13],
            subreflector_height: v[14],
            subreflector_expansion: v[15],
        });
        let diameter = Some(v[4]).filter(|&d| d > 0.0);
        out.push(AntennaInfo { name: f[1].to_string(), mount, axis_offset: v[10], thermal, diameter });
    }
    Ok(out)
}

/// Parse an IVS gravitational-deformation file: blocks `NAME NUM_PTS SCALE`, an optional
/// `EPOCH yyyymmdd yyyymmdd` line, then `elevation_deg value` rows (`value * SCALE` = ps; with
/// SCALE = 3.336 the values are mm of path). `#` comments. Returns (station name, model).
pub fn parse_gravity_deformation(text: &str) -> Result<Vec<(String, GravityDeformation)>> {
    let mut out: Vec<(String, GravityDeformation)> = Vec::new();
    let mut scale = 0.0;
    let mut expect = 0;
    let date = |s: &str| -> Option<Epoch<doppio_core::Tt>> {
        Some(Epoch::from_ymd(s.get(..4)?.parse().ok()?, s.get(4..6)?.parse().ok()?, s.get(6..8)?.parse().ok()?, 0.0))
    };
    for line in text.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()) {
        let bad = || Error::parse("gravitational deformation", line);
        let f: Vec<&str> = line.split_whitespace().collect();
        let block = out.last_mut();
        match (f[0].parse::<f64>(), block) {
            (Ok(el), Some((_, g))) => {
                let value: f64 = f.get(1).and_then(|t| t.parse().ok()).ok_or_else(bad)?;
                g.el.push(el * DEG);
                g.delay.push(value * scale * 1e-12);
            }
            (Err(_), Some((_, g))) if f[0] == "EPOCH" => {
                g.valid = Some((
                    f.get(1).and_then(|s| date(s)).ok_or_else(bad)?,
                    f.get(2).and_then(|s| date(s)).ok_or_else(bad)?,
                ));
            }
            (Err(_), last) if f.len() >= 2 && f[1].parse::<usize>().is_ok() => {
                if last.is_some_and(|(_, g)| g.el.len() != expect) {
                    return Err(Error::parse(
                        "gravitational deformation",
                        format!("wrong number of points before '{line}'"),
                    ));
                }
                expect = f[1].parse().map_err(|_| bad())?;
                // SCALE converts the values to ps (3.336 = mm of path); absent = already ps
                scale = f.get(2).map_or(Ok(1.0), |t| t.parse()).map_err(|_| bad())?;
                out.push((f[0].to_string(), GravityDeformation { el: Vec::new(), delay: Vec::new(), valid: None }));
            }
            _ if line.starts_with("Version") => {}
            _ => return Err(bad()),
        }
    }
    if out.last().is_some_and(|(_, g)| g.el.len() != expect) {
        return Err(Error::parse("gravitational deformation", "truncated last block"));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ns_codes_and_naming() {
        let codes = parse_ns_codes(
            "* comment\n On ONSALA60 10402S002 7213 Onsala, Sweden\n Nt NOTO     12717S001 7547 Noto\n \
             Nx NOTOX    12717S001 7547 Noto X\n Gz -------- --------- ---- Tracking antenna\n Tr TORUN    --------- ---- Torun\n",
        );
        assert_eq!(codes.len(), 4);
        assert_eq!(codes[3], NsCode { code: "Tr".into(), name: "TORUN".into(), domes: None, cdp: None });
        let sol = crate::station::Solution {
            pos: doppio_core::Vec3::new(1.0, 2.0, 3.0),
            vel: doppio_core::Vec3::ZERO,
            epoch: Epoch::new(51544, 0.0),
            valid_from: None,
            valid_until: None,
        };
        let mut st = vec![Station::new("NOTO_7547", sol, "x"), Station::new("torun", sol, "y")];
        st[0].cdp = Some("7547".into());
        name_stations(&mut st, &codes);
        assert_eq!((st[0].name.as_str(), st[0].code.as_deref()), ("NOTO", Some("Nt")));
        assert_eq!(st[0].aliases, ["NOTOX", "Nx"]);
        assert_eq!(st[0].domes.as_deref(), Some("12717S001"));
        assert_eq!((st[1].name.as_str(), st[1].code.as_deref()), ("TORUN", Some("Tr")));
    }

    #[test]
    fn antenna_info_record() {
        let text = "# comment\n\
ANTENNA_INFO  HARTRAO   FO_SECN MO_EQUA RA_NO   ME_COMP  16.1  0    0    863.7   26.0  0.0000  0      1.00E-5  12.7000 1.20E-5   6.6945 1.20E-5   2.3000 1.20E-5   9.4000 1.20E-5\n\
ANTENNA_INFO  VLA-N8    FO_SECN MO_AZEL RA_NO   ME_INCM  11.2  0    0    789.9   25.0  0.0000  0      1.00E-5   0.0000 1.20E-5   0.0000 1.20E-5   0.0000 1.20E-5   0.0000 1.20E-5\n";
        let a = parse_antenna_info(text).unwrap();
        assert_eq!(a.len(), 2);
        assert_eq!((a[0].name.as_str(), a[0].mount, a[0].axis_offset), ("HARTRAO", Mount::Equatorial, 6.6945));
        let th = a[0].thermal.unwrap();
        assert_eq!(
            (th.focus, th.radome, th.pillar_height, th.subreflector_height),
            (Focus::Secondary, false, 12.7, 9.4)
        );
        assert!((th.t_ref - 289.25).abs() < 1e-12 && th.foundation_expansion == 1.0e-5 && th.vertex_height == 2.3);
        assert!(a[1].thermal.is_none() && a[1].mount == Mount::AzEl);
        assert!(
            parse_antenna_info("ANTENNA_INFO  X FO_SECN MO_WHAT RA_NO ME_COMP 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16")
                .is_err()
        );
    }

    #[test]
    fn gravity_blocks() {
        let text =
            "# c\nAAA 3 3.336\n 0 -10.0\n 45\t-5.0\t+1.0\n 90 0\nBBB 2 3.336\nEPOCH 20111111 22000101\n 5 1\n 90 2\n";
        let g = parse_gravity_deformation(text).unwrap();
        assert_eq!(g.len(), 2);
        assert_eq!(g[0].1.el.len(), 3);
        assert!((g[0].1.delay[0] + 33.36e-12).abs() < 1e-24 && (g[0].1.el[1] - 45.0 * DEG).abs() < 1e-15);
        assert_eq!(g[1].1.valid.unwrap().0.ymd(), (2011, 11, 11));
        assert!(parse_gravity_deformation("AAA 3 3.336\n 0 1\n").is_err());
    }
}
