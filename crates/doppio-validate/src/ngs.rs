//! NGS card files (the pre-vgosDB IVS exchange format): 80-column ASCII cards.
//!
//! Layout from the "NGS Format for VLBI Data Transfer" specification of 1983-10-20 and from what
//! `dbngs` actually writes (two header lines; cards 01-06, 08, 09 per observation; card 09 is a
//! copy of card 02 carrying the re-weighted "modified" errors). Parsed: cards 01, 02, 05, 06, 08,
//! 09. Cards 03 (correlation, fringe phase), 04 (system temperatures) and 07 are skipped.
//!
//! Units in the file: delay ns, rate ps/s, cable ns, temperature deg C, pressure mbar, humidity %.
//! Everything is converted to SI here.

use doppio_core::constants::DEG;
use doppio_core::{Error, Result, Vec3};

use crate::obs::{AxisType, Observations, utc_epoch};

/// A site card.
#[derive(Clone, Debug, PartialEq)]
pub struct NgsSite {
    pub name: String,
    /// Crust-fixed Cartesian position [m].
    pub xyz: Vec3,
    pub axis_type: AxisType,
    /// Antenna axis offset [m].
    pub axis_offset: f64,
}

/// A radio source card (J2000).
#[derive(Clone, Debug, PartialEq)]
pub struct NgsSource {
    pub name: String,
    /// Right ascension, declination [rad].
    pub ra: f64,
    pub dec: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct NgsFile {
    /// Header line(s), joined with a newline.
    pub header: String,
    pub sites: Vec<NgsSite>,
    pub sources: Vec<NgsSource>,
    /// Reference frequency [Hz] (the frequency the total fringe phase refers to).
    pub ref_freq: f64,
    /// Observable types of the auxiliary card: `GR` (group) or `PH` (phase).
    pub delay_type: String,
    pub rate_type: String,
    /// Observations; `obs.stations` / `obs.sources` are in card order. `obs.ambiguity` is the
    /// spacing of the auxiliary card (NaN when blank, as dbngs leaves it).
    pub obs: Observations,
    /// Re-weighted delay [s] and rate [s/s] errors of card 09 (NaN when the card is absent).
    pub delay_sigma_mod: Vec<f64>,
    pub rate_sigma_mod: Vec<f64>,
}

fn bad(line_no: usize, detail: impl std::fmt::Display) -> Error {
    Error::parse("NGS card file", format!("line {line_no}: {detail}"))
}

/// Columns `a..b` (0-based, end exclusive) of a card, blank-padded.
fn field(line: &str, a: usize, b: usize) -> &str {
    line.get(a..b.min(line.len())).unwrap_or("").trim()
}

/// A Fortran-formatted real (`.51880`, `0.`, `.8212990000000D+04`); `None` when blank, NaN when
/// the writer overflowed the field (`**********`: the value is not in the file).
fn real(line: &str, a: usize, b: usize, line_no: usize) -> Result<Option<f64>> {
    let t = field(line, a, b);
    if t.is_empty() {
        return Ok(None);
    }
    if t.bytes().all(|c| c == b'*') {
        return Ok(Some(f64::NAN));
    }
    t.replace(['D', 'd'], "E")
        .parse()
        .map(Some)
        .map_err(|_| bad(line_no, format!("bad number {t:?} in columns {}-{b}", a + 1)))
}

fn need(line: &str, a: usize, b: usize, line_no: usize) -> Result<f64> {
    real(line, a, b, line_no)?.ok_or_else(|| bad(line_no, format!("blank columns {}-{b}", a + 1)))
}

fn int(line: &str, a: usize, b: usize, line_no: usize) -> Result<i64> {
    let t = field(line, a, b);
    t.parse().map_err(|_| bad(line_no, format!("bad integer {t:?} in columns {}-{b}", a + 1)))
}

/// Meteorological values use -999 (or any large negative number) for "missing".
fn met(v: Option<f64>) -> f64 {
    v.filter(|&x| x > -99.0).unwrap_or(f64::NAN)
}

impl NgsFile {
    pub fn parse(text: &str) -> Result<NgsFile> {
        let mut lines = text.lines().enumerate().map(|(i, l)| (i + 1, l.trim_end_matches('\r')));
        let mut next = move || lines.next();

        // header line(s), then site cards up to $END: a site card has three reals in columns 11-55
        let (_, first) = next().ok_or_else(|| bad(0, "empty file"))?;
        let mut header = first.trim_end().to_string();
        let mut sites = Vec::new();
        loop {
            let (n, l) = next().ok_or_else(|| bad(0, "no $END after the site cards"))?;
            if l.starts_with("$END") {
                break;
            }
            let xyz = (real(l, 10, 25, n), real(l, 25, 40, n), real(l, 40, 55, n));
            match xyz {
                (Ok(Some(x)), Ok(Some(y)), Ok(Some(z))) => sites.push(NgsSite {
                    name: field(l, 0, 8).to_string(),
                    xyz: Vec3::new(x, y, z),
                    axis_type: AxisType::from_ngs(field(l, 56, 60))?,
                    axis_offset: need(l, 60, 70, n)?,
                }),
                _ if sites.is_empty() => {
                    header.push('\n');
                    header.push_str(l.trim_end());
                }
                _ => return Err(bad(n, "malformed site card")),
            }
        }
        let mut sources = Vec::new();
        loop {
            let (n, l) = next().ok_or_else(|| bad(0, "no $END after the source cards"))?;
            if l.starts_with("$END") {
                break;
            }
            let ra_h = int(l, 10, 12, n)? as f64 + int(l, 13, 15, n)? as f64 / 60.0 + need(l, 16, 28, n)? / 3600.0;
            let dec_deg = int(l, 30, 32, n)? as f64 + int(l, 33, 35, n)? as f64 / 60.0 + need(l, 36, 48, n)? / 3600.0;
            let sign = if l.as_bytes().get(29) == Some(&b'-') { -1.0 } else { 1.0 };
            sources.push(NgsSource {
                name: field(l, 0, 8).to_string(),
                ra: ra_h * 15.0 * DEG,
                dec: sign * dec_deg * DEG,
            });
        }
        let (n, aux) = next().ok_or_else(|| bad(0, "no auxiliary card"))?;
        let ref_freq = need(aux, 0, 20, n)? * 1e6;
        let ambiguity = real(aux, 20, 30, n)?.map_or(f64::NAN, |ns| ns / 1e9);
        let (delay_type, rate_type) = (field(aux, 31, 33).to_string(), field(aux, 34, 36).to_string());
        match next() {
            Some((_, l)) if l.starts_with("$END") => {}
            _ => return Err(bad(n + 1, "no $END after the auxiliary card")),
        }

        let mut obs = Observations {
            stations: sites.iter().map(|s| s.name.clone()).collect(),
            sources: sources.iter().map(|s| s.name.clone()).collect(),
            ..Default::default()
        };
        let (mut delay_sigma_mod, mut rate_sigma_mod) = (Vec::new(), Vec::new());
        let mut seq = String::new();
        let mut seen = [false; 10];
        let lookup = |list: &[String], name: &str, n: usize| {
            list.iter().position(|s| s == name).ok_or_else(|| bad(n, format!("{name:?} has no site/source card")))
        };
        while let Some((n, l)) = next() {
            if l.trim().is_empty() {
                continue;
            }
            let card = int(l, 78, 80, n)?;
            if card == 1 {
                // a new observation: push defaults ("not in the file"), then fill from its cards
                if !seq.is_empty() && !seen[2] {
                    return Err(bad(n, format!("observation {seq} has no card 02")));
                }
                seq = field(l, 70, 78).to_string();
                seen = [false; 10];
                obs.sta1.push(lookup(&obs.stations, field(l, 0, 8), n)?);
                obs.sta2.push(lookup(&obs.stations, field(l, 10, 18), n)?);
                obs.src.push(lookup(&obs.sources, field(l, 20, 28), n)?);
                obs.epoch.push(utc_epoch(
                    int(l, 29, 33, n)?,
                    int(l, 34, 36, n)?,
                    int(l, 37, 39, n)?,
                    int(l, 40, 42, n)?,
                    int(l, 43, 45, n)?,
                    need(l, 46, 60, n)?,
                )?);
                for v in [&mut obs.delay, &mut obs.delay_sigma, &mut obs.rate, &mut obs.rate_sigma] {
                    v.push(f64::NAN);
                }
                for v in [
                    &mut obs.iono_delay,
                    &mut obs.iono_delay_sigma,
                    &mut obs.iono_rate,
                    &mut obs.iono_rate_sigma,
                    &mut delay_sigma_mod,
                    &mut rate_sigma_mod,
                ] {
                    v.push(f64::NAN);
                }
                for v in
                    obs.cable.iter_mut().chain(&mut obs.temperature).chain(&mut obs.pressure).chain(&mut obs.humidity)
                {
                    v.push(f64::NAN);
                }
                obs.ambiguity.push(ambiguity);
                obs.delay_flag.push(0);
                obs.iono_flag.push(-1);
                continue;
            }
            if seq.is_empty() || field(l, 70, 78) != seq {
                return Err(bad(n, format!("card {card:02} does not belong to observation {seq:?}")));
            }
            if !(2..=9).contains(&card) || std::mem::replace(&mut seen[card as usize], true) {
                return Err(bad(n, format!("unexpected or repeated card {card:02}")));
            }
            let i = obs.epoch.len() - 1;
            match card {
                2 => {
                    obs.delay[i] = need(l, 0, 20, n)? / 1e9;
                    obs.delay_sigma[i] = need(l, 20, 30, n)? / 1e9;
                    obs.rate[i] = need(l, 30, 50, n)? / 1e12;
                    obs.rate_sigma[i] = need(l, 50, 60, n)? / 1e12;
                    obs.delay_flag[i] = if field(l, 60, 62).is_empty() { 0 } else { int(l, 60, 62, n)? as i16 };
                }
                5 => {
                    obs.cable[0][i] = real(l, 0, 10, n)?.map_or(f64::NAN, |ns| ns / 1e9);
                    obs.cable[1][i] = real(l, 10, 20, n)?.map_or(f64::NAN, |ns| ns / 1e9);
                }
                6 => {
                    for k in 0..2 {
                        obs.temperature[k][i] = met(real(l, 10 * k, 10 * k + 10, n)?) + 273.15;
                        obs.pressure[k][i] = met(real(l, 20 + 10 * k, 30 + 10 * k, n)?) * 100.0;
                        // humidity code (col 62 / 64): 0 = relative humidity in percent
                        // ponytail: dew point (1) and wet bulb (2) codes are left as missing (NaN);
                        // convert them here if a file ever uses them.
                        let code = field(l, 61 + 2 * k, 62 + 2 * k);
                        let rh = if code.is_empty() || code == "0" {
                            met(real(l, 40 + 10 * k, 50 + 10 * k, n)?)
                        } else {
                            f64::NAN
                        };
                        obs.humidity[k][i] = rh / 100.0;
                    }
                }
                8 => {
                    obs.iono_delay[i] = need(l, 0, 20, n)? / 1e9;
                    obs.iono_delay_sigma[i] = need(l, 20, 30, n)? / 1e9;
                    obs.iono_rate[i] = need(l, 30, 50, n)? / 1e12;
                    obs.iono_rate_sigma[i] = need(l, 50, 60, n)? / 1e12;
                    obs.iono_flag[i] = if field(l, 61, 63).is_empty() { 0 } else { int(l, 61, 63, n)? as i16 };
                }
                9 => {
                    // dbngs: a copy of card 02 with the re-weighted errors (the spec says "comment")
                    delay_sigma_mod[i] = real(l, 20, 30, n).ok().flatten().map_or(f64::NAN, |ns| ns / 1e9);
                    rate_sigma_mod[i] = real(l, 50, 60, n).ok().flatten().map_or(f64::NAN, |ps| ps / 1e12);
                }
                _ => {} // 03, 04, 07: not needed
            }
        }
        if !seq.is_empty() && !seen[2] {
            return Err(bad(0, format!("observation {seq} has no card 02")));
        }
        Ok(NgsFile { header, sites, sources, ref_freq, delay_type, rate_type, obs, delay_sigma_mod, rate_sigma_mod })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn head() -> String {
        let site = |name: &str, x: f64, y: f64, z: f64, axis: &str, off: f64| {
            format!("{name:<8}  {x:>15.5}{y:>15.5}{z:>15.5} {axis:<4}{off:>10.5}\n")
        };
        let mut t = "DATA IN NGS FORMAT FROM DATABASE TEST\nsecond header line\n".to_string();
        t += &site("A", 1000.0, 2000.0, -3000.0, "AZEL", 1.5);
        t += &site("B", -1000.0, 2000.0, 3000.0, "EQUA", 0.0);
        t += "$END\n";
        t += &format!(
            "{:<8}  {:>2} {:>2} {:>12.6} {}{:>2} {:>2} {:>12.6}\n",
            "SRC1", 10, 58, 43.309763, '-', 80, 3, 54.1597
        );
        t + "$END\n  .8212990000000D+04    50.000 GR PH\n$END\n"
    }

    fn card(body: &str, seq: u32, no: u32) -> String {
        format!("{body:<70}{seq:>8}{no:02}\n")
    }

    #[test]
    fn cards() {
        let mut t = head();
        t += &card("A         B         SRC1     2013 12 29 06 00  14.9999870371", 1, 1);
        t += &card("   10429890.50211793    .00717  -206014.2607117245    .03112 8      I", 1, 2);
        t += &card("    .00242   -.00669", 1, 5);
        t += &card("    13.600  -999.000   886.900   943.100   100.000    98.500 0 1", 1, 6);
        t += &card("         .9532791800    .00675         .0172011860    .01825 -1", 1, 8);
        t += &card("   10429890.50211793    .04986  -206014.2607117245    .79774 0      I", 1, 9);
        t += &card("B         A         SRC1       79  1  2 23 59   1.5", 2, 1);
        t += &card("        -1.                1.           2.                3.", 2, 2);
        t += &card("        -.0636219146    .00000         .0000000000**********  0", 2, 8);
        let f = NgsFile::parse(&t).unwrap();
        assert_eq!(f.header, "DATA IN NGS FORMAT FROM DATABASE TEST\nsecond header line");
        assert_eq!(
            f.sites[0],
            NgsSite {
                name: "A".into(),
                xyz: Vec3::new(1000.0, 2000.0, -3000.0),
                axis_type: AxisType::AzEl,
                axis_offset: 1.5
            }
        );
        assert_eq!(f.sites[1].axis_type, AxisType::Equatorial);
        // 10h 58m 43.309763s, -80d 03' 54.1597": a few ulp of the angle (1e-15 rad = 0.2 nas)
        let (ra, dec) =
            ((10.0 + 58.0 / 60.0 + 43.309763 / 3600.0) * 15.0 * DEG, -(80.0 + 3.0 / 60.0 + 54.1597 / 3600.0) * DEG);
        assert!((f.sources[0].ra - ra).abs() < 2e-15 && (f.sources[0].dec - dec).abs() < 2e-15);
        assert_eq!((f.ref_freq, f.delay_type.as_str(), f.rate_type.as_str()), (8212.99 * 1e6, "GR", "PH"));
        let o = &f.obs;
        assert_eq!(o.len(), 2);
        assert_eq!((o.station(0, 0), o.station(0, 1), o.source(0)), ("A", "B", "SRC1"));
        assert_eq!(format!("{:.6}", o.epoch[0]), "2013-12-29T06:00:14.999987 UTC");
        assert_eq!(format!("{:.1}", o.epoch[1]), "1979-01-02T23:59:01.5 UTC");
        assert_eq!((o.delay[0], o.delay_sigma[0], o.delay_flag[0]), (10429890.50211793 / 1e9, 0.00717 / 1e9, 8));
        assert_eq!((o.rate[0], o.rate_sigma[0]), (-206014.2607117245 / 1e12, 0.03112 / 1e12));
        assert_eq!((o.cable[0][0], o.cable[1][0]), (0.00242 / 1e9, -0.00669 / 1e9));
        assert_eq!(
            (o.temperature[0][0], o.pressure[0][0], o.pressure[1][0], o.humidity[0][0]),
            (13.6 + 273.15, 886.9 * 100.0, 943.1 * 100.0, 1.0)
        );
        assert!(o.temperature[1][0].is_nan(), "-999 = missing");
        assert!(o.humidity[1][0].is_nan(), "humidity code 1 (dew point) is not converted");
        assert_eq!((o.iono_delay[0], o.iono_rate_sigma[0], o.iono_flag[0]), (0.95327918 / 1e9, 0.01825 / 1e12, -1));
        assert_eq!((f.delay_sigma_mod[0], f.rate_sigma_mod[0]), (0.04986 / 1e9, 0.79774 / 1e12));
        assert_eq!(o.ambiguity, [50.0 / 1e9; 2]);
        // second observation carries only cards 01/02/08: everything else is NaN
        // (and a card 08 whose rate error overflowed its Fortran field)
        assert_eq!((o.delay[1], o.rate[1], o.delay_flag[1], o.iono_flag[1]), (-1e-9, 2e-12, 0, 0));
        assert_eq!((o.iono_delay[1], o.iono_rate[1]), (-0.0636219146 / 1e9, 0.0));
        assert!(
            o.iono_rate_sigma[1].is_nan()
                && o.cable[0][1].is_nan()
                && o.pressure[1][1].is_nan()
                && f.delay_sigma_mod[1].is_nan()
        );
    }

    #[test]
    fn malformed_files_fail_loudly() {
        let obs1 = card("A         B         SRC1     2013 12 29 06 00  14.9999870371", 1, 1);
        let c2 = card("   10429890.50211793    .00717  -206014.2607117245    .03112 0", 1, 2);
        for (what, text) in [
            ("no card 02", head() + &obs1),
            ("unknown station", head() + &obs1.replace("A  ", "Z  ") + &c2),
            ("card of another observation", head() + &obs1 + &card(" 1. 1. 1. 1.", 2, 2)),
            ("repeated card", head() + &obs1 + &c2 + &c2),
            ("blank delay", head() + &obs1 + &card("", 1, 2)),
            ("bad number", head() + &obs1 + &c2.replace(".00717", ".0x717")),
            ("no aux $END", head().replace("GR PH\n$END\n", "GR PH\n")),
            ("bad axis type", head().replace("AZEL", "AZXX")),
        ] {
            assert!(NgsFile::parse(&text).is_err(), "{what}");
        }
    }
}
