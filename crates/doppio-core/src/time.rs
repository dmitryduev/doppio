//! Typed two-part epochs.
//!
//! An [`Epoch<S>`] is an integer MJD day plus f64 seconds of that day (resolution ~1.5e-11 s,
//! versus 6e-8 s for a single f64 of seconds past J2000 — which is 500 Hz of X-band Doppler when
//! differenced). The time scale is part of the type, so UTC can never be passed where TDB is expected.
//! Delays and light times are plain `f64` seconds and must be formed from light-time *differences*,
//! never by subtracting absolute epochs that were first collapsed to a single f64.

use std::cell::Cell;
use std::marker::PhantomData;
use std::ops::{Add, Sub};
use std::sync::RwLock;
use std::sync::atomic::{AtomicU64, Ordering};

use crate::constants::{DAY, JULIAN_CENTURY, TT_MINUS_TAI};
use crate::{Error, Result};

pub trait Scale: Copy + std::fmt::Debug + PartialEq + PartialOrd + Send + Sync + 'static {
    const NAME: &'static str;
    /// True for UTC only: seconds 86400..86401 are a valid label on a leap-second day.
    const LEAP: bool = false;
}
/// Scales on which adding SI seconds is meaningful without a leap-second table.
pub trait Uniform: Scale {}

macro_rules! scales {
    ($($t:ident $name:literal),*) => {$(
        #[derive(Clone, Copy, Debug, PartialEq, PartialOrd)]
        pub struct $t;
    )*};
}
scales!(Utc "UTC", Tai "TAI", Tt "TT", Tdb "TDB", Ut1 "UT1");
impl Scale for Utc {
    const NAME: &'static str = "UTC";
    const LEAP: bool = true;
}
macro_rules! uniform_names {
    ($($t:ident $name:literal),*) => {$(impl Scale for $t { const NAME: &'static str = $name; })*};
}
uniform_names!(Tai "TAI", Tt "TT", Tdb "TDB", Ut1 "UT1");
impl Uniform for Tai {}
impl Uniform for Tt {}
impl Uniform for Tdb {}
impl Uniform for Ut1 {}

#[derive(Clone, Copy, Debug, PartialEq, PartialOrd)]
pub struct Epoch<S: Scale> {
    day: i32,
    sec: f64,
    _scale: PhantomData<S>,
}

impl<S: Scale> Epoch<S> {
    /// MJD day number plus seconds since 0h of that day (any real value; normalised to [0, 86400)).
    /// UTC only: on a day that ends with a leap second, seconds in [86400, 86401) are kept as the
    /// label 23:59:60.x. Day numbers saturate at the i32 range (offsets beyond 5.9e6 years).
    pub fn new(day: i32, sec: f64) -> Self {
        if S::LEAP && (DAY..DAY + 1.0).contains(&sec) && tai_minus_utc(day.saturating_add(1)) > tai_minus_utc(day) {
            return Epoch { day, sec, _scale: PhantomData };
        }
        let shift = (sec / DAY).floor();
        Epoch { day: day.saturating_add(shift as i32), sec: sec - shift * DAY, _scale: PhantomData }
    }
    /// From a single-f64 MJD (lossy: ~0.6 us). Fine for catalogue epochs, not for observations.
    pub fn from_mjd(mjd: f64) -> Self {
        let day = mjd.floor();
        Self::new(day as i32, (mjd - day) * DAY)
    }
    /// Gregorian calendar date plus seconds of day.
    pub fn from_ymd(year: i32, month: u32, day: u32, sod: f64) -> Self {
        Self::new(mjd_from_ymd(year, month, day), sod)
    }
    pub fn from_ymd_hms(year: i32, month: u32, day: u32, h: u32, m: u32, s: f64) -> Self {
        Self::from_ymd(year, month, day, h as f64 * 3600.0 + m as f64 * 60.0 + s)
    }
    /// Year, day of year (1-based) and seconds of day.
    pub fn from_yday(year: i32, doy: u32, sod: f64) -> Self {
        Self::new(mjd_from_ymd(year, 1, 1) + doy as i32 - 1, sod)
    }
    /// Parse `2013-12-29T07:09:00.5`, `2013-12-29 07:09:00`, `2013-12-29` or VEX `2013y363d07h09m00s`
    /// (trailing VEX fields optional). Fields are range-checked; `23:59:60.x` is accepted for UTC on
    /// leap-second days only.
    pub fn parse(s: &str) -> Result<Self> {
        parse_epoch(s.trim()).ok_or_else(|| Error::parse("epoch", s))
    }

    pub fn day(self) -> i32 {
        self.day
    }
    /// Seconds since 0h of [`Self::day`].
    pub fn sec(self) -> f64 {
        self.sec
    }
    /// Single-f64 MJD (lossy: ~0.6 us).
    pub fn mjd(self) -> f64 {
        self.day as f64 + self.sec / DAY
    }
    /// Two-part Julian date `(2400000.5 + day, fraction)` as expected by SOFA/ERFA-style routines.
    pub fn jd2(self) -> (f64, f64) {
        (2_400_000.5 + self.day as f64, self.sec / DAY)
    }
    /// Julian centuries since J2000.0 on this scale.
    pub fn centuries(self) -> f64 {
        ((self.day as f64 - 51_544.0) + (self.sec / DAY - 0.5)) / JULIAN_CENTURY
    }
    /// Seconds past J2000.0 as (exact whole part, seconds of day): evaluate differences as
    /// `(whole - t0) + frac` to keep the full two-part resolution.
    pub fn j2000_split(self) -> (f64, f64) {
        ((self.day as f64 - 51_544.0) * DAY - 43_200.0, self.sec)
    }
    /// Seconds past J2000.0 collapsed to one f64 (lossy: ~6e-8 s). Never difference these.
    pub fn j2000_seconds(self) -> f64 {
        let (whole, frac) = self.j2000_split();
        whole + frac
    }
    /// Gregorian (year, month, day).
    pub fn ymd(self) -> (i32, u32, u32) {
        ymd_from_mjd(self.day)
    }
    pub fn day_of_year(self) -> u32 {
        (self.day - mjd_from_ymd(self.ymd().0, 1, 1) + 1) as u32
    }
    /// (hours, minutes, seconds) of day; seconds may reach 60.x during a UTC leap second.
    pub fn hms(self) -> (u32, u32, f64) {
        let s = self.sec.min(DAY - 1e-9);
        let h = (s / 3600.0).floor();
        let m = ((s - h * 3600.0) / 60.0).floor();
        (h as u32, m as u32, self.sec - h * 3600.0 - m * 60.0)
    }
}

impl<S: Scale> std::fmt::Display for Epoch<S> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let (y, mo, d) = self.ymd();
        let (h, mi, s) = self.hms();
        let p = f.precision().unwrap_or(3);
        // truncate (not round) so that 59.9996 never prints as 60.000
        let scale = 10f64.powi(p as i32);
        let s = (s * scale).floor() / scale;
        write!(f, "{y:04}-{mo:02}-{d:02}T{h:02}:{mi:02}:{s:0w$.p$} {}", S::NAME, w = p + 3)
    }
}

impl<S: Uniform> Add<f64> for Epoch<S> {
    type Output = Epoch<S>;
    fn add(self, dt: f64) -> Epoch<S> {
        Epoch::new(self.day, self.sec + dt)
    }
}
impl<S: Uniform> Sub<f64> for Epoch<S> {
    type Output = Epoch<S>;
    fn sub(self, dt: f64) -> Epoch<S> {
        Epoch::new(self.day, self.sec - dt)
    }
}
impl<S: Uniform> Sub for Epoch<S> {
    type Output = f64;
    /// Elapsed seconds `self - other`.
    fn sub(self, other: Epoch<S>) -> f64 {
        (self.day - other.day) as f64 * DAY + (self.sec - other.sec)
    }
}

impl Epoch<Utc> {
    pub fn to_tai(self) -> Epoch<Tai> {
        Epoch::new(self.day, self.sec + tai_minus_utc(self.day))
    }
    pub fn to_tt(self) -> Epoch<Tt> {
        self.to_tai().to_tt()
    }
    pub fn to_ut1(self, ut1_minus_utc: f64) -> Epoch<Ut1> {
        Epoch::new(self.day, self.sec + ut1_minus_utc)
    }
    /// SI seconds elapsed since `other` (leap seconds included).
    pub fn since(self, other: Epoch<Utc>) -> f64 {
        self.to_tai() - other.to_tai()
    }
    /// Shift by SI seconds (through TAI, so leap seconds are handled).
    pub fn shift(self, dt: f64) -> Epoch<Utc> {
        (self.to_tai() + dt).to_utc()
    }
}

impl Epoch<Tai> {
    pub fn to_tt(self) -> Epoch<Tt> {
        Epoch::new(self.day, self.sec + TT_MINUS_TAI)
    }
    pub fn to_utc(self) -> Epoch<Utc> {
        let dat = tai_minus_utc(self.day);
        let u = Epoch::<Utc>::new(self.day, self.sec - dat);
        let dat2 = tai_minus_utc(u.day);
        if dat2 == dat {
            return u;
        }
        // within `dat` seconds after a leap-second boundary: redo with the earlier offset
        let u = Epoch::<Utc>::new(self.day, self.sec - dat2);
        if tai_minus_utc(u.day) == dat2 {
            u
        } else {
            // inside the inserted second: label it 23:59:60.x of the previous day
            Epoch { day: u.day - 1, sec: DAY + u.sec, _scale: PhantomData }
        }
    }
}

impl Epoch<Tt> {
    pub fn to_tai(self) -> Epoch<Tai> {
        Epoch::new(self.day, self.sec - TT_MINUS_TAI)
    }
    pub fn to_utc(self) -> Epoch<Utc> {
        self.to_tai().to_utc()
    }
    /// TT -> TDB given TDB-TT [s] at this event (geocentric periodic terms plus, for a station,
    /// the topocentric term `v_E . r / c^2`).
    pub fn to_tdb(self, tdb_minus_tt: f64) -> Epoch<Tdb> {
        Epoch::new(self.day, self.sec + tdb_minus_tt)
    }
}

impl Epoch<Tdb> {
    pub fn to_tt(self, tdb_minus_tt: f64) -> Epoch<Tt> {
        Epoch::new(self.day, self.sec - tdb_minus_tt)
    }
}

// ---------------------------------------------------------------------------------------------
// leap seconds

/// (first UTC MJD day of validity, TAI-UTC [s]) since 1972; complete through at least 2026.
const LEAP_DEFAULT: [(i32, f64); 28] = [
    (41317, 10.0),
    (41499, 11.0),
    (41683, 12.0),
    (42048, 13.0),
    (42413, 14.0),
    (42778, 15.0),
    (43144, 16.0),
    (43509, 17.0),
    (43874, 18.0),
    (44239, 19.0),
    (44786, 20.0),
    (45151, 21.0),
    (45516, 22.0),
    (46247, 23.0),
    (47161, 24.0),
    (47892, 25.0),
    (48257, 26.0),
    (48804, 27.0),
    (49169, 28.0),
    (49534, 29.0),
    (50083, 30.0),
    (50630, 31.0),
    (51179, 32.0),
    (53736, 33.0),
    (54832, 34.0),
    (56109, 35.0),
    (57204, 36.0),
    (57754, 37.0),
];

/// The installed table (`None` = the built-in one) and a generation counter bumped by every
/// [`set_leap_seconds`]. Readers keep a per-thread snapshot and only look at the counter, so the
/// hot path takes no lock: `tai_minus_utc` runs in every UTC conversion, and a shared `RwLock`
/// read there cost more than half of a 16-thread delay run to cache-line contention.
static LEAP: RwLock<Option<&'static [(i32, f64)]>> = RwLock::new(None);
static LEAP_GENERATION: AtomicU64 = AtomicU64::new(0);
thread_local! {
    static LEAP_SNAPSHOT: Cell<(u64, &'static [(i32, f64)])> = const { Cell::new((0, &LEAP_DEFAULT)) };
}

fn leap_table() -> &'static [(i32, f64)] {
    let generation = LEAP_GENERATION.load(Ordering::Acquire);
    let (seen, table) = LEAP_SNAPSHOT.get();
    if seen == generation {
        return table;
    }
    let table = LEAP.read().unwrap().unwrap_or(&LEAP_DEFAULT);
    LEAP_SNAPSHOT.set((generation, table));
    table
}

/// TAI-UTC [s] on the given UTC MJD day. Before 1972 the 1972 value (10 s) is returned:
/// the pre-1972 rubber-second UTC is not supported.
pub fn tai_minus_utc(mjd_day: i32) -> f64 {
    let t = leap_table();
    let i = t.partition_point(|&(d, _)| d <= mjd_day);
    t[i.saturating_sub(1)].1
}

/// The active leap-second table: (first UTC MJD day of validity, TAI-UTC), ascending. Dates after the
/// last entry get its value, so data far beyond it should be refused by the caller (see `doppio-data`).
pub fn leap_seconds() -> Vec<(i32, f64)> {
    leap_table().to_vec()
}

/// Replace the built-in leap-second table, e.g. from a freshly downloaded IERS `leap-seconds.list`.
/// Entries are (first UTC MJD day of validity, TAI-UTC), ascending. Call this BEFORE parsing any
/// UTC-tagged file (EOP series convert UT1-UTC to UT1-TAI at parse time).
pub fn set_leap_seconds(table: Vec<(i32, f64)>) -> Result<()> {
    if table.is_empty() || !table.is_sorted_by(|a, b| a.0 < b.0) {
        return Err(Error::parse("leap-second table", "empty or not ascending"));
    }
    // ponytail: the replaced table is leaked (a few hundred bytes; installed a handful of times
    // per process), which is what lets readers hold a plain `&'static` without a lock
    let mut installed = LEAP.write().unwrap();
    *installed = Some(Box::leak(table.into_boxed_slice()));
    LEAP_GENERATION.fetch_add(1, Ordering::Release);
    Ok(())
}

// ---------------------------------------------------------------------------------------------
// calendar

/// MJD day number of a Gregorian calendar date (Fliegel & Van Flandern 1968).
pub fn mjd_from_ymd(year: i32, month: u32, day: u32) -> i32 {
    let (y, m, d) = (year as i64, month as i64, day as i64);
    let a = (14 - m) / 12;
    let yy = y + 4800 - a;
    let mm = m + 12 * a - 3;
    let jdn = d + (153 * mm + 2) / 5 + 365 * yy + yy / 4 - yy / 100 + yy / 400 - 32045;
    (jdn - 2_400_001) as i32
}

/// Gregorian (year, month, day) of an MJD day number (Richards 2013).
pub fn ymd_from_mjd(mjd: i32) -> (i32, u32, u32) {
    let j = mjd as i64 + 2_400_001;
    let f = j + 1401 + (((4 * j + 274_277) / 146_097) * 3) / 4 - 38;
    let e = 4 * f + 3;
    let g = (e % 1461) / 4;
    let h = 5 * g + 2;
    let d = (h % 153) / 5 + 1;
    let m = (h / 153 + 2) % 12 + 1;
    let y = e / 1461 - 4716 + (12 + 2 - m) / 12;
    (y as i32, m as u32, d as u32)
}

fn parse_epoch<S: Scale>(s: &str) -> Option<Epoch<S>> {
    let num = |x: &str, max: f64| x.parse::<f64>().ok().filter(|v| (0.0..max).contains(v));
    let int = |x: &str| x.parse::<u32>().ok().map(f64::from);
    let (day, h, m, sec) = if let Some((y, rest)) = s.split_once('y') {
        // VEX: 2013y363d07h09m00s; trailing fields optional
        let (doy, rest) = rest.split_once('d')?;
        let doy = doy.parse::<u32>().ok().filter(|d| (1..=366).contains(d))?;
        let mut hms = [0.0; 3];
        let mut rest = rest;
        for (k, unit) in ['h', 'm', 's'].into_iter().enumerate() {
            if rest.is_empty() {
                break;
            }
            let (v, tail) = rest.split_once(unit)?;
            hms[k] = if k < 2 { int(v)? } else { num(v, 61.0)? };
            rest = tail;
        }
        let year = y.parse::<i32>().ok().filter(|y| (1..=9999).contains(y))?;
        let day = mjd_from_ymd(year, 1, 1) + doy as i32 - 1;
        // day 366 of a common year does not exist: an error, not 1 January of the next year
        ((rest.is_empty() && ymd_from_mjd(day).0 == year).then_some(day)?, hms[0], hms[1], hms[2])
    } else {
        let s = s.strip_suffix('Z').unwrap_or(s);
        let (date, time) = s.split_once(['T', ' ']).map_or((s, ""), |(d, t)| (d, t.trim()));
        let mut hms = [0.0; 3];
        if !time.is_empty() {
            let mut it = time.split(':');
            hms[0] = int(it.next()?)?;
            hms[1] = int(it.next()?)?;
            hms[2] = it.next().map_or(Some(0.0), |x| num(x, 61.0))?;
            it.next().is_none().then_some(())?;
        }
        let mut it = date.split('-');
        let y = it.next()?.parse::<i32>().ok().filter(|y| (1..=9999).contains(y))?;
        let mo = it.next()?.parse::<u32>().ok().filter(|m| (1..=12).contains(m))?;
        let d = it.next()?.parse::<u32>().ok().filter(|d| (1..=31).contains(d))?;
        let day = mjd_from_ymd(y, mo, d);
        // 31 February does not exist: an error, not 3 March
        ((it.next().is_none() && ymd_from_mjd(day) == (y, mo, d)).then_some(day)?, hms[0], hms[1], hms[2])
    };
    if h >= 24.0 || m >= 60.0 {
        return None;
    }
    let e = Epoch::<S>::new(day, h * 3600.0 + m * 60.0 + sec);
    // a seconds field of 60.x is legal only as a kept leap-second label
    (sec < 60.0 || e.sec >= DAY).then_some(e)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn calendar_round_trip() {
        assert_eq!(mjd_from_ymd(2000, 1, 1), 51544);
        assert_eq!(mjd_from_ymd(2013, 12, 29), 56655);
        assert_eq!(mjd_from_ymd(1858, 11, 17), 0);
        for mjd in (-1000..80000).step_by(37) {
            let (y, m, d) = ymd_from_mjd(mjd);
            assert_eq!(mjd_from_ymd(y, m, d), mjd);
        }
        let e = Epoch::<Utc>::parse("2013y363d07h09m00s").unwrap();
        assert_eq!(e, Epoch::parse("2013-12-29T07:09:00").unwrap());
        assert_eq!(e.day_of_year(), 363);
        assert_eq!(format!("{e}"), "2013-12-29T07:09:00.000 UTC");
        assert!(Epoch::<Utc>::parse("2013-13-29").is_err());
        // truncated VEX epochs are legal; absurd or non-finite fields are not
        assert_eq!(Epoch::<Utc>::parse("2013y363d07h09m").unwrap(), e);
        assert_eq!(Epoch::<Utc>::parse("2013y363d").unwrap(), Epoch::from_ymd(2013, 12, 29, 0.0));
        for bad in [
            "2013y2147483647d",
            "2013y363d1e20h00m00s",
            "2013-12-29T07:09:NaN",
            "2013-12-29T25:00:00",
            "2013y363d07h09m00sx",
            "2013-02-31T00:00:00", // dates that do not exist are not rolled forward
            "2013-11-31",
            "2013y366d",
        ] {
            assert!(Epoch::<Utc>::parse(bad).is_err(), "{bad}");
        }
        assert_eq!(Epoch::<Utc>::parse("2012y366d").unwrap(), Epoch::parse("2012-12-31").unwrap());
        assert_eq!(Epoch::<Utc>::parse("2012-02-29").unwrap().day_of_year(), 60);
    }

    #[test]
    fn two_part_resolution() {
        let t = Epoch::<Tdb>::from_ymd(2013, 12, 29, 25_740.0);
        let dt = 1.234_567_890_123e-3;
        assert!(((t + dt) - t - dt).abs() < 2e-11);
        // a single f64 of seconds past J2000 cannot do that
        assert!(((t + dt).j2000_seconds() - t.j2000_seconds() - dt).abs() > 1e-9);
        let (w, f) = (t + dt).j2000_split();
        let (w0, f0) = t.j2000_split();
        assert!(((w - w0) + (f - f0) - dt).abs() < 2e-11);
    }

    #[test]
    fn leap_seconds() {
        assert_eq!(tai_minus_utc(57753), 36.0);
        assert_eq!(tai_minus_utc(57754), 37.0);
        assert_eq!(tai_minus_utc(61000), 37.0);
        // 2016-12-31T23:59:59.5 UTC + 1 s lands inside the leap second, + 2 s on the next day
        let before = Epoch::<Utc>::from_ymd(2016, 12, 31, 86_399.5);
        let leap = before.shift(1.0);
        assert_eq!((leap.day(), leap.sec()), (57753, 86_400.5));
        assert_eq!(format!("{leap:.1}"), "2016-12-31T23:59:60.5 UTC");
        let after = before.shift(2.0);
        assert_eq!((after.day(), after.sec()), (57754, 0.5));
        assert_eq!(after.since(before), 2.0);
        assert_eq!(leap.to_tai().to_utc(), leap);
        // the label can be constructed and parsed directly, on leap-second days only
        assert_eq!(Epoch::<Utc>::from_ymd_hms(2016, 12, 31, 23, 59, 60.5), leap);
        assert_eq!(Epoch::<Utc>::parse("2016-12-31T23:59:60.5").unwrap(), leap);
        assert!(Epoch::<Utc>::parse("2016-12-30T23:59:60.5").is_err());
        assert_eq!(Epoch::<Tai>::new(57753, 86_400.5).day(), 57754);
        assert_eq!(super::leap_seconds().last(), Some(&(57754, 37.0)));
        // TT - UTC = 32.184 + 37 in 2020
        let u = Epoch::<Utc>::from_ymd(2020, 6, 1, 1000.0);
        assert!((u.to_tt().sec() - 1069.184).abs() < 1e-9);
        assert_eq!(u.to_tt().to_utc(), u);
    }
}
