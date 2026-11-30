//! Sexagesimal angles (sign-safe for `-00:xx:xx`) and the token helpers shared by the text parsers.

use doppio_core::constants::DEG;
use doppio_core::time::{Scale, mjd_from_ymd, ymd_from_mjd};
use doppio_core::{Epoch, Error, Result, Utc};

/// Radians per hour of right ascension.
const HOUR: f64 = 15.0 * DEG;

/// Parse a sexagesimal value of one to three fields (leading, minutes, seconds) separated by blanks or
/// any of `: h d m s ' "`, e.g. `-00:30:15.2`, `12h32m00.016s`, `-02d24'04.79"`, `+08 16 45.05`.
/// Returns the value in units of the leading field (hours or degrees).
///
/// The sign is that of the leading `+`/`-` *character* and applies to the whole value, so
/// `-00 30 00` is -0.5. Minutes and seconds must lie in [0, 60).
pub fn parse_sexagesimal(s: &str) -> Result<f64> {
    sexagesimal(s, false)
}

/// LEGACY defect B11 (pypride `vintlib.py:12887-12889`): the sign is taken from the numeric value of
/// the leading field, and `float('-00') < 0` is false, so every catalogue declination in (-1, 0) deg
/// comes out positive. The error is `2 |Dec|`, i.e. up to 2 degrees (no fringes at all).
pub fn parse_sexagesimal_legacy_sign(s: &str) -> Result<f64> {
    sexagesimal(s, true)
}

fn sexagesimal(s: &str, legacy_sign: bool) -> Result<f64> {
    let err = || Error::parse("sexagesimal angle", format!("{s:?}"));
    let t = s.trim();
    let (negative, body) = match t.as_bytes().first() {
        Some(b'-') => (true, &t[1..]),
        Some(b'+') => (false, &t[1..]),
        _ => (false, t),
    };
    let is_sep = |c: char| c.is_whitespace() || matches!(c, ':' | 'h' | 'd' | 'm' | 's' | '\'' | '"');
    let mut parts = [0.0f64; 3];
    let mut n = 0;
    for tok in body.split(is_sep).filter(|x| !x.is_empty()) {
        // digits and a decimal point only: no inner signs, exponents, "inf" or "nan"
        if n == 3 || !tok.bytes().all(|b| b.is_ascii_digit() || b == b'.') {
            return Err(err());
        }
        parts[n] = tok.parse().map_err(|_| err())?;
        n += 1;
    }
    if n == 0 || parts[1] >= 60.0 || parts[2] >= 60.0 {
        return Err(err());
    }
    let magnitude = parts[0] + parts[1] / 60.0 + parts[2] / 3600.0;
    let negative = if legacy_sign { negative && parts[0] != 0.0 } else { negative };
    Ok(if negative { -magnitude } else { magnitude })
}

/// Right ascension `HH MM SS.s` (any separators of [`parse_sexagesimal`]) -> radians.
pub fn parse_ra(s: &str) -> Result<f64> {
    Ok(parse_sexagesimal(s)? * HOUR)
}

/// Declination `+-DD MM SS.s` (any separators of [`parse_sexagesimal`]) -> radians.
pub fn parse_dec(s: &str) -> Result<f64> {
    Ok(parse_sexagesimal(s)? * DEG)
}

/// Format `value` (in units of the leading field) as `[-]LL<a>MM<b>SS.sss<c>` with `decimals`
/// fractional digits of seconds and the three separators `seps = [a, b, c]`; the leading field is
/// zero-padded to two digits. Rounding carries into minutes and the leading field (never `60.000`),
/// and the sign is kept for values in (-1, 0). `plus` forces an explicit `+`.
pub fn format_sexagesimal(value: f64, decimals: usize, seps: [&str; 3], plus: bool) -> String {
    // integer arithmetic in units of 10^-decimals seconds; ponytail: decimals > 9 would overflow
    // the f64 -> u64 mantissa for large angles, nobody prints sub-nanoarcsecond strings
    let scale = 10u64.pow(decimals.min(9) as u32);
    let total = (value.abs() * 3600.0 * scale as f64).round() as u64;
    let (frac, whole) = (total % scale, total / scale);
    let (sec, min, lead) = (whole % 60, (whole / 60) % 60, whole / 3600);
    let sign = if value < 0.0 && total > 0 {
        "-"
    } else if plus {
        "+"
    } else {
        ""
    };
    let mut out = format!("{sign}{lead:02}{}{min:02}{}{sec:02}", seps[0], seps[1]);
    if decimals > 0 {
        out.push_str(&format!(".{frac:0w$}", w = decimals.min(9)));
    }
    out.push_str(seps[2]);
    out
}

/// Right ascension [rad] in VEX notation, e.g. `12h32m00.0160120s` for `decimals = 7`.
pub fn format_ra_vex(ra: f64, decimals: usize) -> String {
    format_sexagesimal(ra.rem_euclid(std::f64::consts::TAU) / HOUR, decimals, ["h", "m", "s"], false)
}

/// Declination [rad] in VEX notation, e.g. `-02d24'04.794880"` for `decimals = 6`.
pub fn format_dec_vex(dec: f64, decimals: usize) -> String {
    format_sexagesimal(dec / DEG, decimals, ["d", "'", "\""], false)
}

// ---------------------------------------------------------------------------------------------
// crate-internal token helpers

/// `text.parse::<f64>()` with a useful error; rejects non-finite values.
pub(crate) fn float(tok: &str, what: &str) -> Result<f64> {
    match tok.trim().parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(v),
        _ => Err(Error::parse(what, format!("bad number {tok:?}"))),
    }
}

fn int_in(tok: &str, lo: i32, hi: i32) -> Option<i32> {
    // plain digits only (no sign, no blanks), bounded: absurd values must not reach Epoch arithmetic
    let ok = !tok.is_empty() && tok.len() <= 4 && tok.bytes().all(|b| b.is_ascii_digit());
    tok.parse::<i32>().ok().filter(|v| ok && (lo..=hi).contains(v))
}

fn seconds_in(tok: &str) -> Option<f64> {
    let ok = !tok.is_empty() && tok.bytes().all(|b| b.is_ascii_digit() || b == b'.');
    // < 61: a UTC leap second may be labelled 60.x
    tok.parse::<f64>().ok().filter(|v| ok && (0.0..61.0).contains(v))
}

/// Strict `YYYY-MM-DD` date plus `HH:MM:SS[.fff]` time of day -> epoch on the scale the file declares.
pub(crate) fn epoch_ymd_hms<S: Scale>(date: &str, time: &str, what: &str) -> Result<Epoch<S>> {
    let parse = || {
        let mut d = date.split('-');
        let (y, mo, dd) = (int_in(d.next()?, 1900, 2200)?, int_in(d.next()?, 1, 12)?, int_in(d.next()?, 1, 31)?);
        let mut t = time.split(':');
        let (h, mi, s) = (int_in(t.next()?, 0, 23)?, int_in(t.next()?, 0, 59)?, seconds_in(t.next()?)?);
        // 31 February does not exist: an error, not 3 March
        let real = ymd_from_mjd(mjd_from_ymd(y, mo as u32, dd as u32)) == (y, mo as u32, dd as u32);
        (real && d.next().is_none() && t.next().is_none())
            .then(|| Epoch::from_ymd_hms(y, mo as u32, dd as u32, h as u32, mi as u32, s))
    };
    parse().ok_or_else(|| Error::parse(what, format!("bad epoch {date:?} {time:?}")))
}

/// Strict ISO epoch `YYYY-MM-DDTHH:MM:SS[.fff]` (also with a blank instead of `T`).
pub(crate) fn epoch_iso<S: Scale>(s: &str, what: &str) -> Result<Epoch<S>> {
    match s.trim().split_once(['T', ' ']) {
        Some((date, time)) => epoch_ymd_hms(date, time.trim(), what),
        None => Err(Error::parse(what, format!("bad epoch {s:?}"))),
    }
}

/// VEX epoch `2013y362d17h40m00s` -> UTC. Trailing fields may be omitted (`2013y362d`, `...17h40m`),
/// as the VEX definition allows.
pub fn parse_vex_epoch(s: &str) -> Result<Epoch<Utc>> {
    let parse = || {
        let (y, rest) = s.trim().split_once('y')?;
        let (doy, rest) = rest.split_once('d')?;
        let (year, doy) = (int_in(y, 1900, 2200)?, int_in(doy, 1, 366)?);
        if ymd_from_mjd(mjd_from_ymd(year, 1, 1) + doy - 1).0 != year {
            return None; // day 366 of a common year
        }
        let mut sod = 0.0;
        if !rest.is_empty() {
            let (h, rest) = rest.split_once('h')?;
            sod += int_in(h, 0, 23)? as f64 * 3600.0;
            if !rest.is_empty() {
                let (m, rest) = rest.split_once('m')?;
                sod += int_in(m, 0, 59)? as f64 * 60.0;
                if !rest.is_empty() {
                    sod += seconds_in(rest.strip_suffix('s')?)?;
                }
            }
        }
        Some(Epoch::from_yday(year, doy as u32, sod))
    };
    parse().ok_or_else(|| Error::parse("VEX epoch", format!("{s:?}")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sign_of_minus_zero_degrees() {
        // the case legacy pypride gets wrong (B11): Dec = -00 30 00
        assert_eq!(parse_sexagesimal("-00 30 00").unwrap(), -0.5);
        assert_eq!(parse_sexagesimal("-00:00:01.5").unwrap(), -1.5 / 3600.0);
        assert_eq!(parse_sexagesimal_legacy_sign("-00 30 00").unwrap(), 0.5);
        // away from the (-1, 0) band the legacy rule is right
        assert_eq!(parse_sexagesimal_legacy_sign("-01 30 00").unwrap(), -1.5);
        assert_eq!(parse_sexagesimal("+08 16 45.05").unwrap(), 8.0 + 16.0 / 60.0 + 45.05 / 3600.0);
        assert_eq!(parse_sexagesimal("12h32m00.0160120s").unwrap(), 12.0 + 32.0 / 60.0 + 0.016012 / 3600.0);
        assert_eq!(parse_sexagesimal("-02d24'04.794880\"").unwrap(), -(2.0 + 24.0 / 60.0 + 4.79488 / 3600.0));
        assert_eq!(parse_sexagesimal("41.5").unwrap(), 41.5);
    }

    #[test]
    fn malformed() {
        for bad in ["", "-", "1 2 3 4", "1:60:00", "1:00:60", "1:-2:3", "abc", "1e3", "nan", "inf", "--1", "1::x"] {
            assert!(parse_sexagesimal(bad).is_err(), "{bad:?} should be rejected");
        }
    }

    #[test]
    fn format_carries_and_keeps_sign() {
        assert_eq!(format_sexagesimal(-0.5, 2, [":", ":", ""], false), "-00:30:00.00");
        assert_eq!(format_sexagesimal(0.5, 2, [":", ":", ""], true), "+00:30:00.00");
        // 59.9996 s rounds up through minutes into the leading field
        assert_eq!(format_sexagesimal(12.0 - 0.0004 / 3600.0, 3, ["h", "m", "s"], false), "12h00m00.000s");
        assert_eq!(format_sexagesimal(-1e-9, 3, ["d", "'", "\""], false), "00d00'00.000\"");
        assert_eq!(format_sexagesimal(5.25, 0, [" ", " ", ""], false), "05 15 00");
        // VEX strings of the GR035 phase-reference calibrator J1232-0224
        let (ra, dec) = (parse_ra("12h32m00.0160120s").unwrap(), parse_dec("-02d24'04.794880\"").unwrap());
        assert_eq!(format_ra_vex(ra, 7), "12h32m00.0160120s");
        assert_eq!(format_dec_vex(dec, 6), "-02d24'04.794880\"");
    }

    #[test]
    fn epochs() {
        let e = parse_vex_epoch("2013y363d07h09m00s").unwrap();
        assert_eq!((e.day(), e.sec()), (56655, 25740.0));
        assert_eq!(parse_vex_epoch("2013y363d").unwrap().sec(), 0.0);
        assert_eq!(parse_vex_epoch("2013y363d07h09m").unwrap(), e);
        assert_eq!(parse_vex_epoch("2012y366d").unwrap().ymd(), (2012, 12, 31)); // a leap year
        let i: Epoch<Utc> = epoch_iso("2013-12-29T07:09:00.500", "t").unwrap();
        assert_eq!((i.day(), i.sec()), (56655, 25740.5));
        for bad in [
            "2013y",
            "2013y367d",
            "2013y366d", // 2013 has 365 days
            "2013y363d24h00m00s",
            "2013y363d07h60m",
            "99999999999y1d",
            "2013y363d07h09m00",
            "y1d",
            "",
        ] {
            assert!(parse_vex_epoch(bad).is_err(), "{bad:?}");
        }
        for bad in [
            "0000-00-00T00:00:00.000",
            "2013-02-31T00:00:00.000", // no such day
            "2013-12-29",
            "2013-12-29T25:00:00",
            "2013-12-29T07:09:1e9",
            "2013-12-29T07:09:00:00",
        ] {
            assert!(epoch_iso::<Utc>(bad, "t").is_err(), "{bad:?}");
        }
    }
}
