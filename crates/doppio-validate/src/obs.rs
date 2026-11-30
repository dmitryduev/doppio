//! The observation table shared by the vgosDB and NGS readers, and small shared value types.

use doppio_core::{Epoch, Error, Result, Utc};

/// Geodetic VLBI group-delay observations, struct-of-arrays (one entry per observation).
///
/// Conventions (NGS card spec notes 5-8, identical in vgosDB):
/// * `delay = t2 - t1` [s]: arrival at station 2 minus arrival at station 1, each read on its own
///   station clock; ambiguities resolved; **no** calibration applied (cable, media, ...).
/// * `epoch` is the UTC tag of the arrival of the wavefront at station 1.
/// * `iono_*` is the dual-band ionosphere calibration of the X-band observable, defined as
///   "add to the theoretical" (ionosphere-free observable = `delay - iono_delay`).
/// * Quantities that a file does not carry are NaN (flags: -1), never zero.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Observations {
    /// Station names referenced by `sta1`/`sta2`.
    pub stations: Vec<String>,
    /// Source names referenced by `src`.
    pub sources: Vec<String>,
    /// UTC epoch of arrival at station 1.
    pub epoch: Vec<Epoch<Utc>>,
    /// Index of station 1 (reference) / station 2 (remote) in `stations`.
    pub sta1: Vec<usize>,
    pub sta2: Vec<usize>,
    /// Index of the source in `sources`.
    pub src: Vec<usize>,
    /// Observed group delay [s] and its formal error [s].
    pub delay: Vec<f64>,
    pub delay_sigma: Vec<f64>,
    /// Observed delay rate [s/s] and its formal error.
    pub rate: Vec<f64>,
    pub rate_sigma: Vec<f64>,
    /// Group-delay ambiguity spacing [s].
    pub ambiguity: Vec<f64>,
    /// Delay unweight flag of the analyst (0 = use; NGS card 2 cols 61-62, vgosDB `DelayFlag`).
    pub delay_flag: Vec<i16>,
    /// Ionosphere group-delay calibration [s], its formal error, and the same for the rate [s/s].
    pub iono_delay: Vec<f64>,
    pub iono_delay_sigma: Vec<f64>,
    pub iono_rate: Vec<f64>,
    pub iono_rate_sigma: Vec<f64>,
    /// Ionosphere flag (0 = OK, -1 = missing, -2 = bad).
    pub iono_flag: Vec<i16>,
    /// Cable calibration [s] at station 1 / 2 (positive = electrically longer cable). The
    /// calibrated observable is `delay + (cable[1] - cable[0])`: on the 24-hour session R1618 this
    /// sign brings the post-fit WRMS from 50.3 ps to 43.1 ps, the other one to 68.1 ps
    /// (`examples/calc_end_to_end.rs`, `docs/verification/calc_end_to_end.md`).
    pub cable: [Vec<f64>; 2],
    /// Surface meteorology at station 1 / 2: temperature [K], pressure [Pa] (not reduced to sea
    /// level), relative humidity [0..1].
    pub temperature: [Vec<f64>; 2],
    pub pressure: [Vec<f64>; 2],
    pub humidity: [Vec<f64>; 2],
}

impl Observations {
    pub fn len(&self) -> usize {
        self.epoch.len()
    }
    pub fn is_empty(&self) -> bool {
        self.epoch.is_empty()
    }
    /// Name of station 1 (`which = 0`) or station 2 (`which = 1`) of observation `i`.
    pub fn station(&self, i: usize, which: usize) -> &str {
        &self.stations[if which == 0 { self.sta1[i] } else { self.sta2[i] }]
    }
    pub fn source(&self, i: usize) -> &str {
        &self.sources[self.src[i]]
    }
}

/// A quantity and its time derivative, struct-of-arrays: `value` [unit], `rate` [unit/s].
#[derive(Clone, Debug, Default, PartialEq)]
pub struct WithRate {
    pub value: Vec<f64>,
    pub rate: Vec<f64>,
}

/// Antenna mount, as coded by Calc (`AXISTYPS` 1..5) and by NGS site cards.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AxisType {
    /// Calc 1, NGS `EQUA`: equatorial (fixed axis parallel to the Earth's rotation axis).
    Equatorial,
    /// Calc 2, NGS `X-YN`: X-Y mount, fixed axis north-south.
    XYNorth,
    /// Calc 3, NGS `AZEL`: azimuth-elevation.
    AzEl,
    /// Calc 4, NGS `RICH`: the Richmond, FL equatorial mount with a tilted fixed axis.
    Richmond,
    /// Calc 5, NGS `X-YE`: X-Y mount, fixed axis east-west.
    XYEast,
}

impl AxisType {
    // Codes 2/5 <-> X-YN/X-YE follow the Calc axis-offset module documentation; no session with an
    // X-Y mount was available to check the pairing against data.
    pub fn from_calc(code: i64) -> Result<AxisType> {
        Ok(match code {
            1 => AxisType::Equatorial,
            2 => AxisType::XYNorth,
            3 => AxisType::AzEl,
            4 => AxisType::Richmond,
            5 => AxisType::XYEast,
            _ => return Err(Error::parse("antenna axis type", format!("unknown Calc code {code}"))),
        })
    }
    pub fn from_ngs(code: &str) -> Result<AxisType> {
        Ok(match code.trim() {
            "EQUA" => AxisType::Equatorial,
            "X-YN" => AxisType::XYNorth,
            "AZEL" => AxisType::AzEl,
            "RICH" => AxisType::Richmond,
            "X-YE" => AxisType::XYEast,
            _ => return Err(Error::parse("antenna axis type", format!("unknown NGS code {code:?}"))),
        })
    }
}

/// UTC epoch from calendar fields as written by vgosDB (`YMDHM` + `Second`) and NGS card 1.
/// Two-digit years are taken as 1970-2069.
// ponytail: a tag inside a leap second (23:59:60.x) is normalised by Epoch::new into the next day,
// i.e. one second late; doppio-core has no public constructor for that label yet.
pub(crate) fn utc_epoch(year: i64, month: i64, day: i64, hour: i64, minute: i64, second: f64) -> Result<Epoch<Utc>> {
    let year = match year {
        0..=69 => year + 2000,
        70..=99 => year + 1900,
        y => y,
    };
    let ok = (1970..=2200).contains(&year)
        && (1..=12).contains(&month)
        && (1..=31).contains(&day)
        && (0..=24).contains(&hour)
        && (0..=60).contains(&minute)
        && (0.0..61.0).contains(&second);
    if !ok {
        return Err(Error::parse("UTC tag", format!("{year}-{month}-{day} {hour}:{minute}:{second}")));
    }
    Ok(Epoch::from_ymd_hms(year as i32, month as u32, day as u32, hour as u32, minute as u32, second))
}
