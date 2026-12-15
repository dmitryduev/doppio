//! Typed view of a VEX file: what the delay/Doppler pipeline needs, in SI units.
//!
//! Units are converted here (MHz -> Hz, usec -> s, m/yr -> m/s, asec -> rad, sexagesimal -> rad);
//! a quantity with a missing or unknown unit is an error, never a guess. The one exception is the
//! `$CLOCK` rate, see [`ClockRateUnit`].
//!
// ponytail: only what the delay/Doppler pipeline reads is typed ($EXPER, $SCHED, $STATION + $SITE,
// $ANTENNA, $CLOCK, $SOURCE, $MODE -> $FREQ, $EOP). $IF/$BBC (LO, polarisation), $DAS, $TRACKS,
// source proper motion etc. stay in the generic tree; type them when a consumer needs them.

use doppio_core::constants::{ARCSEC, DAY, DEG};
use doppio_core::{Epoch, Error, Result, Utc, Vec3};

use crate::text::{float, parse_dec, parse_ra, parse_vex_epoch};
use crate::vex::{Def, Statement, Vex};

const JULIAN_YEAR: f64 = 365.25 * DAY;

type Units = &'static [(&'static str, f64)];
const LENGTH: Units = &[("m", 1.0), ("km", 1e3), ("cm", 1e-2), ("mm", 1e-3)];
const TIME: Units = &[
    ("sec", 1.0),
    ("msec", 1e-3),
    ("usec", 1e-6),
    ("nsec", 1e-9),
    ("psec", 1e-12),
    ("min", 60.0),
    ("hr", 3600.0),
    ("day", DAY),
];
const FREQUENCY: Units = &[("Hz", 1.0), ("mHz", 1e-3), ("kHz", 1e3), ("MHz", 1e6), ("GHz", 1e9)];
const ANGLE: Units = &[("rad", 1.0), ("deg", DEG), ("amin", DEG / 60.0), ("asec", ARCSEC), ("mdeg", DEG * 1e-3)];
const VELOCITY: Units = &[("m/yr", 1.0 / JULIAN_YEAR), ("cm/yr", 1e-2 / JULIAN_YEAR), ("mm/yr", 1e-3 / JULIAN_YEAR)];
const SAMPLE_RATE: Units = &[("s/sec", 1.0), ("ks/sec", 1e3), ("Ms/sec", 1e6)];
const CLOCK_RATE: Units = &[("sec/sec", 1.0), ("usec/sec", 1e-6), ("nsec/sec", 1e-9), ("psec/sec", 1e-12)];

/// How to read a `$CLOCK` rate that carries no unit (the usual case in VEX 1.5 files).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ClockRateUnit {
    /// Microseconds per second: the practice of JIVE's log2vex/`.vix` files, of the SFXC correlator
    /// (`manager_node.cc` multiplies a unit-less rate by 1e-6) and of legacy pypride
    /// (`vispy.py:367-369`). Default, because every `.vix` with a `$CLOCK` block comes from that chain.
    #[default]
    UsecPerSec,
    /// Seconds per second, as the VEX definition reads. A JIVE file read this way is wrong by 1e6.
    SecPerSec,
}

/// One `clock_early` entry: `station clock - UTC = offset + rate * (t - epoch)` for `t >= valid_from`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ClockEntry {
    /// Start of validity (UTC); `None` = from the beginning of the experiment.
    pub valid_from: Option<Epoch<Utc>>,
    /// Clock-early offset [s] at `epoch`: positive when the station clock is ahead of UTC.
    pub offset: f64,
    /// Clock rate [s/s].
    pub rate: f64,
    /// Reference epoch of `offset` (UTC); `None` only when no rate is given.
    pub epoch: Option<Epoch<Utc>>,
}

impl ClockEntry {
    /// Station clock minus UTC [s] at UTC `t` (extrapolated linearly from `epoch`).
    pub fn at(&self, t: Epoch<Utc>) -> f64 {
        self.offset + self.epoch.map_or(0.0, |epoch| self.rate * t.since(epoch))
    }
}

/// Antenna mount, from `$ANTENNA axis_type`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum AxisType {
    /// `az : el`
    AzEl,
    /// `ha : dec` (equatorial)
    HaDec,
    /// `x : yns` (fixed axis north-south)
    XYNorthSouth,
    /// `x : yew` (fixed axis east-west)
    XYEastWest,
    /// Anything else, verbatim (`"a:b"`).
    Other(String),
}

/// A station of the experiment: `$STATION` def joined with its `$SITE`, `$ANTENNA` and `$CLOCK` defs.
#[derive(Clone, Debug, PartialEq)]
pub struct Station {
    /// Two-letter code = name of the `$STATION` def (`"Ht"`).
    pub code: String,
    /// `site_name` (`"HART15M"`).
    pub site_name: String,
    /// `site_ID`.
    pub site_id: String,
    /// Terrestrial position [m] exactly as written in `$SITE` (frame and epoch are whatever the
    /// scheduler used: do not treat it as a geodetic a priori without checking).
    pub position: Vec3,
    /// `site_velocity` [m/s] (converted from m/yr with the Julian year), if present.
    pub velocity: Option<Vec3>,
    /// `site_position_epoch` (UTC label; SCHED writes a bare MJD), if present.
    pub position_epoch: Option<Epoch<Utc>>,
    pub axis_type: AxisType,
    /// `axis_offset` [m], sign as in the file.
    pub axis_offset: f64,
    /// `clock_early` entries in file order (empty without a `$CLOCK` def for the station).
    pub clocks: Vec<ClockEntry>,
}

/// A `$SOURCE` def.
#[derive(Clone, Debug, PartialEq)]
pub struct Source {
    /// Name of the def (what `$SCHED` refers to).
    pub name: String,
    /// Right ascension [rad] in `frame`.
    pub ra: f64,
    /// Declination [rad] in `frame`.
    pub dec: f64,
    /// `ref_coord_frame`, normally `"J2000"`.
    pub frame: String,
    /// `source_type` if given: the experiment source type (`"target"`, `"calibrator"`, `"dummy"`),
    /// which the VEX 1.5 parameter tables put in field 2 after the generic type (`star`) and JIVE's
    /// schedules write alone; without one of the three, the first field.
    pub source_type: Option<String>,
}

impl Source {
    /// Whether the schedule calls the source a target (`source_type = target`): in a spacecraft
    /// schedule, the pointings at the spacecraft.
    pub fn is_target(&self) -> bool {
        self.source_type.as_deref() == Some("target")
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Sideband {
    Upper,
    Lower,
}

/// One `chan_def` of a `$FREQ` def.
#[derive(Clone, Debug, PartialEq)]
pub struct Channel {
    /// Channel link without the `&` (`"CH01"`).
    pub id: String,
    /// RF sky frequency [Hz] of the band edge (the frequency at 0 Hz baseband).
    pub sky_freq: f64,
    /// Net sideband: the channel covers `sky_freq .. sky_freq + bandwidth` (upper) or
    /// `sky_freq - bandwidth .. sky_freq` (lower).
    pub sideband: Sideband,
    /// Bandwidth [Hz].
    pub bandwidth: f64,
    /// BBC link without the `&`.
    pub bbc: String,
}

/// A `ref $FREQ` of a mode: the frequency setup of a set of stations.
#[derive(Clone, Debug, PartialEq)]
pub struct FreqSetup {
    /// Name of the `$FREQ` def.
    pub name: String,
    /// Station codes the setup applies to; empty = every station.
    pub stations: Vec<String>,
    /// Sample rate [samples/s].
    pub sample_rate: f64,
    pub channels: Vec<Channel>,
}

/// A `$MODE` def with its frequency setups in file order.
#[derive(Clone, Debug, PartialEq)]
pub struct Mode {
    pub name: String,
    pub setups: Vec<FreqSetup>,
}

/// A station line of a scan.
#[derive(Clone, Debug, PartialEq)]
pub struct ScanStation {
    /// Two-letter station code.
    pub code: String,
    /// Offset [s] from the scan start at which the station's data are good.
    pub data_good: f64,
    /// Offset [s] from the scan start at which the station stops recording.
    pub data_stop: f64,
}

impl Station {
    /// The clock entry in force at UTC `t`: the last one whose validity has started.
    pub fn clock(&self, t: Epoch<Utc>) -> Option<&ClockEntry> {
        self.clocks.iter().rev().find(|c| c.valid_from.is_none_or(|from| from <= t))
    }
}

/// A `$SCHED` scan.
#[derive(Clone, Debug, PartialEq)]
pub struct Scan {
    pub name: String,
    /// Nominal start (UTC).
    pub start: Epoch<Utc>,
    pub mode: String,
    /// Source(s) of the scan (several `source =` lines = several phase centres).
    pub sources: Vec<String>,
    pub stations: Vec<ScanStation>,
}

/// An `$EOP` def. Angles in radians, times in seconds; point `i` refers to `ref_epoch + i * interval`.
#[derive(Clone, Debug, PartialEq)]
pub struct VexEop {
    pub name: String,
    /// TAI - UTC [s].
    pub tai_utc: f64,
    pub ref_epoch: Epoch<Utc>,
    /// Spacing of the points [s].
    pub interval: f64,
    /// UT1 - UTC [s].
    pub ut1_utc: Vec<f64>,
    /// Polar motion x, y [rad].
    pub x_wobble: Vec<f64>,
    pub y_wobble: Vec<f64>,
    /// `delta_psi`, `delta_eps` [rad] as written (JIVE: nutation offsets; pypride's `eop2vex` wrote the
    /// CIP offsets dX, dY into these fields). Empty if absent.
    pub delta_psi: Vec<f64>,
    pub delta_eps: Vec<f64>,
}

/// Everything the pipeline reads from a VEX file.
#[derive(Clone, Debug, PartialEq)]
pub struct Experiment {
    /// `exper_name`.
    pub name: String,
    pub description: Option<String>,
    pub nominal_start: Option<Epoch<Utc>>,
    pub nominal_stop: Option<Epoch<Utc>>,
    /// Scans in file order.
    pub scans: Vec<Scan>,
    pub stations: Vec<Station>,
    pub sources: Vec<Source>,
    pub modes: Vec<Mode>,
    /// `$EOP` defs in file order (empty if the block is absent).
    pub eop: Vec<VexEop>,
}

impl Experiment {
    /// Parse VEX text with the default (JIVE) reading of unit-less clock rates.
    pub fn parse(text: &str) -> Result<Experiment> {
        Experiment::from_vex(&Vex::parse(text)?, ClockRateUnit::default())
    }

    /// Build the typed view from a parsed tree.
    pub fn from_vex(vex: &Vex, clock_rate_unit: ClockRateUnit) -> Result<Experiment> {
        let global = vex.block("GLOBAL").map_or(&[][..], |b| &b.statements[..]);
        let exper = match vex.resolve(global, "EXPER", None)?.first() {
            Some(def) => def,
            None => vex
                .block("EXPER")
                .and_then(|b| b.defs.first())
                .ok_or_else(|| Error::Missing("VEX $EXPER def".into()))?,
        };
        let text = |key: &str| exper.first(key).and_then(|s| s.fields.first()).cloned();
        let epoch = |key: &str| exper.first(key).map(|s| parse_vex_epoch(field(s, 0)?)).transpose();
        let defs = |block: &str| vex.block(block).map_or(&[][..], |b| &b.defs[..]);
        Ok(Experiment {
            name: text("exper_name").unwrap_or_else(|| exper.name.clone()),
            description: text("exper_description"),
            nominal_start: epoch("exper_nominal_start")?,
            nominal_stop: epoch("exper_nominal_stop")?,
            scans: defs("SCHED").iter().filter(|d| d.is_scan).map(scan).collect::<Result<_>>()?,
            stations: defs("STATION").iter().map(|d| station(vex, d, clock_rate_unit)).collect::<Result<_>>()?,
            sources: defs("SOURCE").iter().map(source).collect::<Result<_>>()?,
            modes: defs("MODE").iter().map(|d| mode(vex, d)).collect::<Result<_>>()?,
            eop: defs("EOP").iter().map(eop).collect::<Result<_>>()?,
        })
    }

    /// The station with the given two-letter code.
    pub fn station(&self, code: &str) -> Result<&Station> {
        self.stations.iter().find(|s| s.code == code).ok_or_else(|| Error::Missing(format!("VEX station {code:?}")))
    }

    /// The source with the given `$SOURCE` def name.
    pub fn source(&self, name: &str) -> Result<&Source> {
        self.sources.iter().find(|s| s.name == name).ok_or_else(|| Error::Missing(format!("VEX source {name:?}")))
    }

    /// Frequency setup of `station` in `mode`: the first `ref $FREQ` of the mode that lists the
    /// station (or lists nobody, i.e. applies to all).
    pub fn setup(&self, mode: &str, station: &str) -> Result<&FreqSetup> {
        let m =
            self.modes.iter().find(|m| m.name == mode).ok_or_else(|| Error::Missing(format!("VEX mode {mode:?}")))?;
        m.setups
            .iter()
            .find(|s| s.stations.is_empty() || s.stations.iter().any(|c| c == station))
            .ok_or_else(|| Error::Missing(format!("$FREQ setup of station {station:?} in mode {mode:?}")))
    }

    /// LEGACY defect B30 (pypride `vispy.py:79-81`): one observing frequency [Hz] per mode, taken from
    /// the first `chan_def` of the first `ref $FREQ` of the mode and used for every station and for
    /// the spacecraft carrier alike. Ionospheric delays scale as 1/f^2, so for GR035 (first channel
    /// 8332 MHz, MEX carrier near 8420.8 MHz in the 8412 MHz channel) the legacy ionospheric delay is
    /// 2.1 % too large; for a mixed S/X schedule the factor would be (8.4/2.3)^2 = 13.
    /// Use [`Experiment::setup`] for the per-station truth.
    pub fn legacy_mode_frequency(&self, mode: &str) -> Result<f64> {
        let m =
            self.modes.iter().find(|m| m.name == mode).ok_or_else(|| Error::Missing(format!("VEX mode {mode:?}")))?;
        let first = m.setups.first().and_then(|s| s.channels.first());
        first.map(|c| c.sky_freq).ok_or_else(|| Error::Missing(format!("chan_def in mode {mode:?}")))
    }
}

// ---------------------------------------------------------------------------------------------
// field helpers

fn field(s: &Statement, i: usize) -> Result<&str> {
    let missing = || Error::parse("VEX", format!("line {}: {} has no field {}", s.line, s.key, i + 1));
    s.fields.get(i).map(String::as_str).ok_or_else(missing)
}

fn required<'a>(def: &'a Def, key: &str) -> Result<&'a Statement> {
    def.first(key).ok_or_else(|| Error::Missing(format!("VEX {key} in def {:?} (line {})", def.name, def.line)))
}

/// `"<number> <unit>"` -> SI, with the unit looked up in `units`.
fn si(text: &str, units: Units, what: &str) -> Result<f64> {
    let mut it = text.split_whitespace();
    let (number, unit) = (it.next().unwrap_or(""), it.next().unwrap_or(""));
    match units.iter().find(|(name, _)| *name == unit) {
        Some((_, factor)) if it.next().is_none() => Ok(float(number, what)? * factor),
        _ => Err(Error::parse(
            what,
            format!("expected '<number> <unit>', unit one of {:?}, got {text:?}", unit_names(units)),
        )),
    }
}

fn unit_names(units: Units) -> Vec<&'static str> {
    units.iter().map(|(name, _)| *name).collect()
}

fn vec3(s: &Statement, units: Units, what: &str) -> Result<Vec3> {
    Ok(Vec3::new(si(field(s, 0)?, units, what)?, si(field(s, 1)?, units, what)?, si(field(s, 2)?, units, what)?))
}

fn link(text: &str) -> String {
    text.trim_start_matches('&').to_string()
}

// ---------------------------------------------------------------------------------------------
// block readers

fn scan(def: &Def) -> Result<Scan> {
    let stations = def.all("station").map(|s| {
        Ok(ScanStation {
            code: field(s, 0)?.to_string(),
            data_good: si(field(s, 1)?, TIME, "VEX scan data_good")?,
            data_stop: si(field(s, 2)?, TIME, "VEX scan data_stop")?,
        })
    });
    Ok(Scan {
        name: def.name.clone(),
        start: parse_vex_epoch(field(required(def, "start")?, 0)?)?,
        mode: field(required(def, "mode")?, 0)?.to_string(),
        sources: def.all("source").map(|s| field(s, 0).map(str::to_string)).collect::<Result<_>>()?,
        stations: stations.collect::<Result<_>>()?,
    })
}

fn source(def: &Def) -> Result<Source> {
    let kinds = def.first("source_type").map_or(&[][..], |s| &s.fields[..]);
    let experiment_type = kinds.iter().find(|kind| matches!(kind.as_str(), "target" | "calibrator" | "dummy"));
    Ok(Source {
        name: def.name.clone(),
        ra: parse_ra(field(required(def, "ra")?, 0)?)?,
        dec: parse_dec(field(required(def, "dec")?, 0)?)?,
        frame: field(required(def, "ref_coord_frame")?, 0)?.to_string(),
        source_type: experiment_type.or(kinds.first()).cloned(),
    })
}

fn station(vex: &Vex, def: &Def, clock_rate_unit: ClockRateUnit) -> Result<Station> {
    let linked = |block: &str| -> Result<&Def> {
        let found = vex.resolve(&def.statements, block, None)?;
        found.first().copied().ok_or_else(|| Error::Missing(format!("VEX ref ${block} of station {:?}", def.name)))
    };
    let (site, antenna) = (linked("SITE")?, linked("ANTENNA")?);
    // the station's clock def: by link, else by name (log2vex names them after the upper-cased code)
    let by_name = || vex.block("CLOCK")?.defs.iter().find(|d| d.name.eq_ignore_ascii_case(&def.name));
    let clock = vex.resolve(&def.statements, "CLOCK", None)?.first().copied().or_else(by_name);

    let axis = required(antenna, "axis_type")?;
    let axis_type = match (field(axis, 0)?, field(axis, 1)?) {
        ("az", "el") => AxisType::AzEl,
        ("ha", "dec") => AxisType::HaDec,
        ("x", "yns") => AxisType::XYNorthSouth,
        ("x", "yew") => AxisType::XYEastWest,
        (a, b) => AxisType::Other(format!("{a}:{b}")),
    };
    let position_epoch = |s: &Statement| -> Result<Epoch<Utc>> {
        let text = field(s, 0)?;
        match text.contains('y') {
            true => parse_vex_epoch(text),
            // SCHED writes a bare MJD
            false => match float(text, "VEX site_position_epoch")? {
                mjd if (0.0..200_000.0).contains(&mjd) => Ok(Epoch::from_mjd(mjd)),
                _ => Err(Error::parse("VEX site_position_epoch", text)),
            },
        }
    };
    Ok(Station {
        code: def.name.clone(),
        site_name: field(required(site, "site_name")?, 0)?.to_string(),
        site_id: field(required(site, "site_ID")?, 0)?.to_string(),
        position: vec3(required(site, "site_position")?, LENGTH, "VEX site_position")?,
        velocity: site.first("site_velocity").map(|s| vec3(s, VELOCITY, "VEX site_velocity")).transpose()?,
        position_epoch: site.first("site_position_epoch").map(position_epoch).transpose()?,
        axis_type,
        axis_offset: si(field(required(antenna, "axis_offset")?, 0)?, LENGTH, "VEX axis_offset")?,
        clocks: match clock {
            Some(c) => c.all("clock_early").map(|s| clock_entry(s, clock_rate_unit)).collect::<Result<_>>()?,
            None => Vec::new(),
        },
    })
}

fn clock_entry(s: &Statement, unit: ClockRateUnit) -> Result<ClockEntry> {
    let optional = |i: usize| s.fields.get(i).map(String::as_str).filter(|f| !f.is_empty());
    let rate = match optional(3) {
        None => None,
        Some(text) if text.split_whitespace().count() > 1 => Some(si(text, CLOCK_RATE, "VEX clock rate")?),
        Some(text) => Some(
            float(text, "VEX clock rate")?
                * match unit {
                    ClockRateUnit::UsecPerSec => 1e-6,
                    ClockRateUnit::SecPerSec => 1.0,
                },
        ),
    };
    let epoch = optional(2).map(parse_vex_epoch).transpose()?;
    if epoch.is_none() && rate.is_some_and(|r| r != 0.0) {
        return Err(Error::parse("VEX", format!("line {}: clock rate without a reference epoch", s.line)));
    }
    Ok(ClockEntry {
        valid_from: optional(0).map(parse_vex_epoch).transpose()?,
        offset: si(field(s, 1)?, TIME, "VEX clock offset")?,
        rate: rate.unwrap_or(0.0),
        epoch,
    })
}

fn mode(vex: &Vex, def: &Def) -> Result<Mode> {
    let setup = |s: &Statement| -> Result<FreqSetup> {
        let freq = vex.def("FREQ", field(s, 0)?)?;
        let channel = |c: &Statement| -> Result<Channel> {
            Ok(Channel {
                id: link(field(c, 4)?),
                sky_freq: si(field(c, 1)?, FREQUENCY, "VEX chan_def frequency")?,
                sideband: match field(c, 2)? {
                    "U" => Sideband::Upper,
                    "L" => Sideband::Lower,
                    other => return Err(Error::parse("VEX", format!("line {}: sideband {other:?}", c.line))),
                },
                bandwidth: si(field(c, 3)?, FREQUENCY, "VEX chan_def bandwidth")?,
                bbc: link(field(c, 5)?),
            })
        };
        Ok(FreqSetup {
            name: freq.name.clone(),
            stations: s.fields[1..].to_vec(),
            sample_rate: si(field(required(freq, "sample_rate")?, 0)?, SAMPLE_RATE, "VEX sample_rate")?,
            channels: freq.all("chan_def").map(channel).collect::<Result<_>>()?,
        })
    };
    Ok(Mode { name: def.name.clone(), setups: def.all("ref $FREQ").map(setup).collect::<Result<_>>()? })
}

fn eop(def: &Def) -> Result<VexEop> {
    let series = |key: &str, units: Units| -> Result<Vec<f64>> {
        match def.first(key) {
            Some(s) => s.fields.iter().map(|f| si(f, units, "VEX $EOP")).collect(),
            None => Ok(Vec::new()),
        }
    };
    let n = float(field(required(def, "num_eop_points")?, 0)?, "VEX num_eop_points")?;
    let out = VexEop {
        name: def.name.clone(),
        tai_utc: si(field(required(def, "TAI-UTC")?, 0)?, TIME, "VEX TAI-UTC")?,
        ref_epoch: parse_vex_epoch(field(required(def, "eop_ref_epoch")?, 0)?)?,
        interval: si(field(required(def, "eop_interval")?, 0)?, TIME, "VEX eop_interval")?,
        ut1_utc: series("ut1-utc", TIME)?,
        x_wobble: series("x_wobble", ANGLE)?,
        y_wobble: series("y_wobble", ANGLE)?,
        delta_psi: series("delta_psi", ANGLE)?,
        delta_eps: series("delta_eps", ANGLE)?,
    };
    let lengths = [&out.ut1_utc, &out.x_wobble, &out.y_wobble, &out.delta_psi, &out.delta_eps];
    let required_ok = out.ut1_utc.len() as f64 == n && out.x_wobble.len() as f64 == n && out.y_wobble.len() as f64 == n;
    if !required_ok || lengths.iter().any(|v| !v.is_empty() && v.len() as f64 != n) {
        return Err(Error::parse(
            "VEX $EOP",
            format!("def {:?}: series lengths disagree with num_eop_points = {n}", def.name),
        ));
    }
    Ok(out)
}
