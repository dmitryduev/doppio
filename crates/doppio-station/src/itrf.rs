//! Readers for ITRF station files: the SSC text listing (`ITRF2020_VLBI.SSC.txt` style: one
//! position line and one velocity line per DOMES/SOLN, with validity intervals) and the
//! post-seismic deformation table (`ITRF2020-psd-vlbi.dat` style). ITRF2020 is the work of IGN and
//! the IERS (Altamimi et al. 2023, J. Geod. 97, 47); the embedded files are listed in
//! `REFERENCES.md` at the root of the repository.

use doppio_core::{Epoch, Error, Result, Tt, Vec3};

use crate::station::{Psd, PsdTerm, Solution, Station, YEAR, epoch_from_year};

/// SINEX epoch `YY:DDD:SSSSS`; `00:000:00000` (open-ended) gives `None`.
fn sinex_epoch(s: &str) -> Result<Option<Epoch<Tt>>> {
    let bad = || Error::parse("SINEX epoch", s);
    let f: Vec<u32> = s.split(':').map(|x| x.parse().map_err(|_| bad())).collect::<Result<_>>()?;
    let [yy, doy, sec] = f[..] else { return Err(bad()) };
    if (yy, doy, sec) == (0, 0, 0) {
        return Ok(None);
    }
    let year = if yy >= 50 { 1900 + yy } else { 2000 + yy };
    Ok(Some(Epoch::from_yday(year as i32, doy, sec as f64)))
}

fn numbers<const N: usize>(tokens: &[&str], what: &str, line: &str) -> Result<[f64; N]> {
    let mut out = [0.0; N];
    for (o, t) in out.iter_mut().zip(tokens) {
        *o = t.parse().map_err(|_| Error::parse(what, line))?;
    }
    if tokens.len() < N { Err(Error::parse(what, line)) } else { Ok(out) }
}

/// A DOMES number: 5 digits, a letter, 3 digits.
fn is_domes(s: &str) -> bool {
    let b = s.as_bytes();
    b.len() == 9
        && b[..5].iter().all(u8::is_ascii_digit)
        && b[5].is_ascii_uppercase()
        && b[6..].iter().all(u8::is_ascii_digit)
}

/// Parse an ITRF SSC listing. Returns one [`Station`] per (DOMES, id) with all its solutions in
/// file order; `name` is provisionally `<SITE NAME>_<id>` (upper case) - see
/// [`crate::ivs::name_stations`] for the IVS names. Positions [m] at the epoch of the title line,
/// velocities converted from m/yr to m/s.
pub fn parse_ssc(text: &str) -> Result<Vec<Station>> {
    let title = text
        .lines()
        .find(|l| l.contains("EPOCH"))
        .ok_or_else(|| Error::parse("ITRF SSC", "no title line with EPOCH"))?;
    let mut words = title.split_whitespace();
    let frame = words.next().unwrap_or("ITRF").to_string();
    let year: f64 = words
        .skip_while(|w| *w != "EPOCH")
        .nth(1)
        .and_then(|w| w.parse().ok())
        .ok_or_else(|| Error::parse("ITRF SSC", title))?;
    let epoch = epoch_from_year(year);

    let mut out: Vec<Station> = Vec::new();
    let mut lines = text.lines();
    while let Some(line) = lines.next() {
        let (Some(domes), Some(site), Some(rest)) = (line.get(..9), line.get(10..26), line.get(26..)) else { continue };
        let f: Vec<&str> = rest.split_whitespace().collect();
        if !is_domes(domes) || f.len() < 8 {
            continue;
        }
        let id = f[1];
        let [x, y, z] = numbers(&f[2..], "ITRF SSC position", line)?;
        let vline = lines
            .next()
            .filter(|l| l.starts_with(domes))
            .ok_or_else(|| Error::parse("ITRF SSC", format!("no velocity line after '{line}'")))?;
        let v: Vec<&str> = vline[9..].split_whitespace().collect();
        let [vx, vy, vz] = numbers(&v, "ITRF SSC velocity", vline)?;
        let (soln, valid_from, valid_until) = match f.len() {
            8 => ("1", None, None),
            11 => (f[8], sinex_epoch(f[9])?, sinex_epoch(f[10])?),
            _ => return Err(Error::parse("ITRF SSC", line)),
        };
        let solution =
            Solution { pos: Vec3::new(x, y, z), vel: Vec3::new(vx, vy, vz) / YEAR, epoch, valid_from, valid_until };
        match out.last_mut() {
            Some(st) if st.domes.as_deref() == Some(domes) && st.cdp.as_deref() == Some(id) => {
                st.solutions.push(solution);
                st.provenance = format!("{frame} ({domes}, {} solutions)", st.solutions.len());
            }
            _ => {
                let name = format!("{}_{id}", site.trim().to_ascii_uppercase().replace(' ', "_"));
                let mut st = Station::new(name, solution, format!("{frame} ({domes}, solution {soln})"));
                st.domes = Some(domes.to_string());
                st.cdp = Some(id.to_string());
                out.push(st);
            }
        }
    }
    if out.is_empty() {
        return Err(Error::parse("ITRF SSC", "no station records"));
    }
    Ok(out)
}

/// Parse an ITRF post-seismic deformation table: per earthquake a line
/// `id pt DOMES YY:DDD:SSSSS E model [a1 t1 [a2 t2]]` followed by the `N` and `U` lines.
/// Models: 0 none, 1 log, 2 exp, 3 log+exp, 4 exp+exp, 5 log+log; amplitudes [mm] -> [m],
/// relaxation times [yr] -> [s]. Returns (station id, model) pairs.
pub fn parse_psd(text: &str) -> Result<Vec<(String, Psd)>> {
    let mut out: Vec<(String, Psd)> = Vec::new();
    for line in text.lines().filter(|l| !l.trim().is_empty()) {
        let bad = || Error::parse("ITRF PSD", line);
        let mut f: Vec<&str> = line.split_whitespace().collect();
        if !matches!(f[0], "E" | "N" | "U") {
            if f.len() < 6 {
                return Err(bad());
            }
            let quake = sinex_epoch(f[3])?.ok_or_else(bad)?;
            out.push((f[0].to_string(), Psd { quake, enu: Default::default() }));
            f.drain(..4);
        }
        let comp = "ENU".find(f[0]).ok_or_else(bad)?;
        let kinds: &[bool] = match f.get(1).copied() {
            Some("0") => &[],
            Some("1") => &[true],
            Some("2") => &[false],
            Some("3") => &[true, false],
            Some("4") => &[false, false],
            Some("5") => &[true, true],
            _ => return Err(bad()),
        };
        let psd = &mut out.last_mut().ok_or_else(bad)?.1;
        for (k, &log) in kinds.iter().enumerate() {
            let [amp, tau] = numbers(f.get(2 + 2 * k..).unwrap_or(&[]), "ITRF PSD", line)?;
            let (amp, tau) = (amp * 1e-3, tau * YEAR);
            psd.enu[comp].push(if log { PsdTerm::Log { amp, tau } } else { PsdTerm::Exp { amp, tau } });
        }
    }
    Ok(out)
}

/// Attach post-seismic deformation models (from [`parse_psd`]) to the stations with the same id.
pub fn attach_psd(stations: &mut [Station], psd: Vec<(String, Psd)>) {
    for (id, model) in psd {
        for st in stations.iter_mut().filter(|s| s.cdp.as_deref() == Some(id.as_str())) {
            st.psd.push(model.clone());
            if !st.provenance.contains("PSD") {
                st.provenance.push_str(" + PSD");
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SSC: &str = "\
                      ITRF2020-u2024 STATION POSITIONS AT EPOCH 2020.0 AND VELOCITIES
DOMES NB. SITE NAME        TECH. ID.        X/Vx       Y/Vy         Z/Vz         Sigmas            SOLN  DATA_START   DATA_END
10402S002 Onsala          VLBI  7213  3370605.6983   711917.8218  5349830.9711 0.0008 0.0007 0.0009
10402S002                                  -.01426       0.01453       0.01084 .00003 .00003 .00004
14209S001 EFFELSBERG      VLBI  7203  4033947.2149   486990.9093  4900431.1366 0.0101 0.0041 0.0114  1 00:000:00000 96:275:00000
14209S001                                  -.01446       0.01696       0.01040 .00011 .00008 .00014
14209S001 EFFELSBERG      VLBI  7203  4033947.2264   486990.9153  4900431.1479 0.0055 0.0023 0.0065  2 96:275:00000 00:000:00000
14209S001                                  -.01446       0.01696       0.01040 .00011 .00008 .00014
";

    #[test]
    fn ssc_records() {
        let st = parse_ssc(SSC).unwrap();
        assert_eq!(st.len(), 2);
        assert_eq!((st[0].name.as_str(), st[0].cdp.as_deref()), ("ONSALA_7213", Some("7213")));
        assert_eq!(st[0].solutions[0].pos.z, 5_349_830.971_1);
        assert!((st[0].solutions[0].vel.x * YEAR + 0.01426).abs() < 1e-15);
        assert_eq!(st[0].solutions[0].epoch.day(), 58_849);
        assert_eq!(st[1].solutions.len(), 2);
        let brk = st[1].solutions[1].valid_from.unwrap();
        assert_eq!(brk.ymd(), (1996, 10, 1));
        assert_eq!(st[1].solutions[0].valid_until, Some(brk));
        assert!(parse_ssc("nothing").is_err());
    }

    #[test]
    fn psd_records() {
        let text = "\
 1857  A 21701S004 11:070:20783 E 5   33.85  0.2460   55.30  0.0051     VLBI
                                N 5 -126.34  5.9591  -28.25  0.0052
                                U 1   22.26  0.0197
 7246  A 21729S001 04:249:53839 E 0                                     VLBI
                                N 2  -10.56  0.4541
                                U 0
";
        let p = parse_psd(text).unwrap();
        assert_eq!(p.len(), 2);
        assert_eq!(p[0].0, "1857");
        assert_eq!(p[0].1.quake.ymd(), (2011, 3, 11));
        let close = |term: &PsdTerm, log: bool, a: f64, t: f64| match *term {
            PsdTerm::Log { amp, tau } => log && (amp - a).abs() < 1e-15 && (tau / YEAR - t).abs() < 1e-12,
            PsdTerm::Exp { amp, tau } => !log && (amp - a).abs() < 1e-15 && (tau / YEAR - t).abs() < 1e-12,
        };
        let e = &p[0].1.enu;
        assert_eq!((e[0].len(), e[1].len(), e[2].len()), (2, 2, 1));
        assert!(close(&e[0][0], true, 0.03385, 0.2460) && close(&e[0][1], true, 0.0553, 0.0051));
        assert!(close(&e[1][1], true, -0.02825, 0.0052) && close(&e[2][0], true, 0.02226, 0.0197));
        assert!(p[1].1.enu[0].is_empty() && p[1].1.enu[2].is_empty());
        assert!(close(&p[1].1.enu[1][0], false, -0.01056, 0.4541));
    }
}
