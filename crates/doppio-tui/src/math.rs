//! Small vector, interpolation, calendar and number-formatting helpers shared by the demo scene and the views.

pub type V3 = [f64; 3];

/// Speed of light in vacuum [m/s].
pub const C: f64 = 299_792_458.0;
/// Astronomical unit [m].
pub const AU: f64 = 1.495_978_707e11;
/// Milliarcseconds per radian.
pub const MAS: f64 = 180.0 / std::f64::consts::PI * 3.6e6;

pub fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
pub fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
pub fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
pub fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
pub fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
pub fn unit(a: V3) -> V3 {
    let n = norm(a);
    if n > 0.0 { scale(a, 1.0 / n) } else { a }
}
/// Unit vector of a (longitude, latitude) pair [rad].
pub fn lonlat(lon: f64, lat: f64) -> V3 {
    [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()]
}

/// Linear interpolation of a sampled series at fractional index `x` (clamped to the ends).
pub fn sample(s: &[f64], x: f64) -> f64 {
    if s.is_empty() {
        return f64::NAN;
    }
    let x = x.clamp(0.0, (s.len() - 1) as f64);
    let i = (x.floor() as usize).min(s.len().saturating_sub(2));
    let f = x - i as f64;
    if s.len() == 1 { s[0] } else { s[i] * (1.0 - f) + s[i + 1] * f }
}

/// Linear interpolation of a sampled vector series at fractional index `x`.
pub fn sample3(s: &[V3], x: f64) -> V3 {
    if s.is_empty() {
        return [f64::NAN; 3];
    }
    let x = x.clamp(0.0, (s.len() - 1) as f64);
    let i = (x.floor() as usize).min(s.len().saturating_sub(2));
    let f = x - i as f64;
    if s.len() == 1 { s[0] } else { add(scale(s[i], 1.0 - f), scale(s[i + 1], f)) }
}

/// Interpolates an angle series [rad] along the shortest arc.
pub fn sample_angle(s: &[f64], x: f64) -> f64 {
    if s.is_empty() {
        return f64::NAN;
    }
    let x = x.clamp(0.0, (s.len() - 1) as f64);
    let i = (x.floor() as usize).min(s.len().saturating_sub(2));
    if s.len() == 1 {
        return s[0];
    }
    let d = (s[i + 1] - s[i] + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU) - std::f64::consts::PI;
    s[i] + d * (x - i as f64)
}

/// Finite (min, max) of a slice; `None` when there is no finite value.
pub fn min_max(it: impl IntoIterator<Item = f64>) -> Option<(f64, f64)> {
    let mut r: Option<(f64, f64)> = None;
    for v in it.into_iter().filter(|v| v.is_finite()) {
        r = Some(r.map_or((v, v), |(lo, hi)| (lo.min(v), hi.max(v))));
    }
    r
}

/// Civil date from days since 1970-01-01 (Howard Hinnant's algorithm).
fn civil(days: i64) -> (i64, u32, u32) {
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = (doy - (153 * mp + 2) / 5 + 1) as u32;
    let m = if mp < 10 { mp + 3 } else { mp - 9 } as u32;
    (yoe + era * 400 + i64::from(m <= 2), m, d)
}

/// `2013-12-29 07:09:00` for a UTC unix time [s].
pub fn utc_string(unix: f64) -> String {
    let s = unix.round() as i64;
    let (y, m, d) = civil(s.div_euclid(86_400));
    let r = s.rem_euclid(86_400);
    format!("{y:04}-{m:02}-{d:02} {:02}:{:02}:{:02}", r / 3600, r / 60 % 60, r % 60)
}

/// `07:09` (UTC hours and minutes) for a UTC unix time [s].
pub fn hhmm(unix: f64) -> String {
    let r = (unix.round() as i64).rem_euclid(86_400);
    format!("{:02}:{:02}", r / 3600, r / 60 % 60)
}

/// Engineering notation with an SI prefix: `eng(3.2e-10, "s")` is `320.0 ps`. Three or four significant digits.
pub fn eng(v: f64, unit: &str) -> String {
    if !v.is_finite() {
        return format!("-- {unit}");
    }
    if v == 0.0 {
        return format!("0 {unit}");
    }
    const P: [(f64, &str); 9] = [
        (1e9, "G"),
        (1e6, "M"),
        (1e3, "k"),
        (1.0, ""),
        (1e-3, "m"),
        (1e-6, "µ"),
        (1e-9, "n"),
        (1e-12, "p"),
        (1e-15, "f"),
    ];
    let a = v.abs();
    let (s, p) = P.iter().find(|(s, _)| a >= *s * 0.9995).copied().unwrap_or((1e-15, "f"));
    let x = v / s;
    let digits = if x.abs() >= 100.0 {
        1
    } else if x.abs() >= 10.0 {
        2
    } else {
        3
    };
    format!("{x:.digits$} {p}{unit}")
}

/// A small signed number with its unit, three to four significant digits: `+394.3 ps`, `-0.240 mHz`.
fn small(v: f64, unit: &str) -> String {
    if !v.is_finite() {
        return format!("-- {unit}");
    }
    let digits = match v.abs() {
        0.0 => return format!("0 {unit}"),
        a if a >= 100.0 => 1,
        a if a >= 10.0 => 2,
        a if a >= 0.001 => 3,
        _ => return format!("{v:+.1e} {unit}"),
    };
    format!("{v:+.digits$} {unit}")
}

/// A delay difference [s] in picoseconds.
pub fn ps(seconds: f64) -> String {
    small(seconds * 1e12, "ps")
}

/// A frequency difference [Hz] in millihertz.
pub fn mhz(hertz: f64) -> String {
    small(hertz * 1e3, "mHz")
}

/// Degrees, signed, one decimal: `-12.3°`.
pub fn deg(rad: f64) -> String {
    format!("{:.1}°", rad.to_degrees())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn calendar_and_formatting() {
        assert_eq!(utc_string(1_388_252_400.0), "2013-12-28 17:40:00");
        assert_eq!(utc_string(951_782_400.0), "2000-02-29 00:00:00");
        assert_eq!(eng(3.2e-10, "s"), "320.0 ps");
        assert_eq!(eng(-0.0214, "s"), "-21.40 ms");
        assert_eq!(eng(0.0, "Hz"), "0 Hz");
        assert_eq!(ps(3.943e-10), "+394.3 ps");
        assert_eq!(mhz(-2.4e-4), "-0.240 mHz");
        assert_eq!((ps(0.0), ps(f64::NAN), ps(5e-18)), ("0 ps".into(), "-- ps".into(), "+5.0e-6 ps".into()));
        assert_eq!(sample(&[0.0, 10.0], 0.25), 2.5);
        assert_eq!(sample(&[1.0, 2.0], 9.0), 2.0);
        assert!(
            (sample_angle(&[3.0, -3.0], 0.5).rem_euclid(std::f64::consts::TAU) - std::f64::consts::PI).abs() < 1e-9
        );
    }
}
