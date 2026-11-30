//! VEX 1.5 writer: a typed [`Experiment`] as a schedule file that [`Experiment::parse`] reads back
//! to the same scans, sources, stations and modes.
//!
//! Blocks written: `$GLOBAL`, `$EXPER`, `$MODE`, `$STATION`, `$SITE`, `$ANTENNA`, `$DAS`,
//! `$SOURCE`, `$FREQ`, `$IF`, `$BBC`, `$SCHED`. Against a file of NRAO SCHED (`tests/data/GR035.vix`,
//! `em081c.vex`) these are absent: `$PROCEDURES`, `$TRACKS` / `$BITSTREAMS`, `$HEAD_POS`,
//! `$PASS_ORDER`, `$ROLL`, `$PHASE_CAL_DETECT` (recorder and field-system specifics of each
//! station) and `$CLOCK`, `$EOP`, `$TAPELOG_OBS` (added from the station logs after the
//! observation). `$CLOCK` and `$EOP` of the experiment are not written either.
//!
//! What the typed view does not hold comes from [`VexExtra`] or is a placeholder, marked as one
//! in the file: the single `$DAS` def (the disk-recorder def of GR035), the physical IF name and
//! BBC numbers. The frequency blocks are therefore a template, not a station set-up.
// ponytail: one $IF def (one LO, one polarisation) per $FREQ def and BBC numbers counted from 1;
// real stations differ in all three, add per-station defs when a field system is to read the file.

use std::fmt::Write;

use doppio_core::constants::{DAY, DEG};
use doppio_core::{Epoch, Utc};

use crate::experiment::{AxisType, Experiment, Sideband};
use crate::text::{format_dec_vex, format_ra_vex};

const JULIAN_YEAR: f64 = 365.25 * DAY;
const RULE: &str = "*------------------------------------------------------------------------------";

/// Antenna facts for `$ANTENNA` that the typed [`Experiment`] does not carry.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct VexAntenna {
    /// Two-letter station code.
    pub code: String,
    /// Slew rates [rad/s] of the first (azimuth, hour angle, X) and second axis.
    pub rates: Option<(f64, f64)>,
    /// Dish diameter [m].
    pub diameter: Option<f64>,
}

/// What a schedule file has beyond the typed view.
#[derive(Clone, Debug, PartialEq)]
pub struct VexExtra {
    /// Comment lines for the head of the file, without the leading `*`.
    pub header: Vec<String>,
    /// Slew rates and dish diameters, for the stations where they are known.
    pub antennas: Vec<VexAntenna>,
    /// First local oscillator [Hz] of the template `$IF` def.
    pub lo: f64,
    /// Polarisation of the template `$IF` def: `R` or `L`.
    pub polarisation: char,
}

impl Default for VexExtra {
    fn default() -> Self {
        VexExtra { header: Vec::new(), antennas: Vec::new(), lo: 0.0, polarisation: 'R' }
    }
}

/// `2013y362d17h40m00s`, to the nearest second (schedules start on whole seconds).
pub fn format_vex_epoch(t: Epoch<Utc>) -> String {
    let t = Epoch::<Utc>::new(t.day(), t.sec().round());
    let (h, m, s) = t.hms();
    format!("{}y{:03}d{h:02}h{m:02}m{:02}s", t.ymd().0, t.day_of_year(), s.round() as u32)
}

/// The experiment as VEX 1.5 text.
pub fn write_vex(exp: &Experiment, extra: &VexExtra) -> String {
    let mut out = String::from("VEX_rev = 1.5;\n");
    // `write!` to a String cannot fail
    macro_rules! w { ($($arg:tt)*) => { let _ = writeln!(out, $($arg)*); } }
    for line in &extra.header {
        w!("*    {line}");
    }
    w!("{RULE}\n$GLOBAL;\n     ref $EXPER = {};", exp.name);

    w!("{RULE}\n$EXPER;\n*\ndef {};\n     exper_name = {};", exp.name, exp.name);
    if let Some(text) = &exp.description {
        w!("     exper_description = \"{text}\";");
    }
    for (key, epoch) in [("start", exp.nominal_start), ("stop", exp.nominal_stop)] {
        if let Some(t) = epoch {
            w!("     exper_nominal_{key}={};", format_vex_epoch(t));
        }
    }
    w!("enddef;");

    // every station of a setup, for the links of $MODE (an empty list = all stations)
    let codes = |stations: &[String]| stations.iter().fold(String::new(), |s, c| s + ":" + c);
    w!("{RULE}\n$MODE;\n*");
    for mode in &exp.modes {
        w!("def {};", mode.name);
        for (block, suffix) in [("FREQ", ""), ("IF", "_IF"), ("BBC", "_BBC")] {
            for setup in &mode.setups {
                w!("     ref ${block} = {}{suffix}{};", setup.name, codes(&setup.stations));
            }
        }
        w!("enddef;\n*");
    }

    w!("{RULE}\n$STATION;\n*");
    for st in &exp.stations {
        w!("def {};\n     ref $SITE = {};\n     ref $ANTENNA = {};", st.code, st.site_name, st.site_name);
        w!("     ref $DAS = PLACEHOLDER;\nenddef;\n*");
    }

    w!("{RULE}\n$SITE;\n*");
    for st in &exp.stations {
        w!("def {};\n     site_type = fixed;\n     site_name = {};", st.site_name, st.site_name);
        w!("     site_ID = {};", st.site_id);
        let p = st.position;
        w!("     site_position = {:.4} m: {:.4} m: {:.4} m;", p.x, p.y, p.z);
        if let Some(v) = st.velocity {
            let v = v * JULIAN_YEAR;
            w!("     site_velocity = {:.6} m/yr: {:.6} m/yr: {:.6} m/yr;", v.x, v.y, v.z);
        }
        if let Some(t) = st.position_epoch {
            // a bare MJD, as SCHED writes it
            w!("     site_position_epoch = {};", t.mjd());
        }
        w!("enddef;\n*");
    }

    w!("{RULE}\n$ANTENNA;\n*");
    for st in &exp.stations {
        let axes = match &st.axis_type {
            AxisType::AzEl => ("az", "el"),
            AxisType::HaDec => ("ha", "dec"),
            AxisType::XYNorthSouth => ("x", "yns"),
            AxisType::XYEastWest => ("x", "yew"),
            AxisType::Other(text) => text.split_once(':').unwrap_or((text, "")),
        };
        w!("def {};\n     axis_type = {} : {};", st.site_name, axes.0, axes.1);
        let known = extra.antennas.iter().find(|a| a.code == st.code);
        if let Some((first, second)) = known.and_then(|a| a.rates) {
            // rate only: the settling time (third field) is not known
            w!("     antenna_motion = {} : {:.1} deg/min;", axes.0, first / DEG * 60.0);
            w!("     antenna_motion = {} : {:.1} deg/min;", axes.1, second / DEG * 60.0);
        }
        w!("     axis_offset = {:.5} m;", st.axis_offset);
        if let Some(d) = known.and_then(|a| a.diameter) {
            w!("     antenna_diam = {d:.1} m;");
        }
        w!("enddef;\n*");
    }

    w!("{RULE}\n$DAS;\n*    PLACEHOLDER: the recorder and rack of each station are not known here");
    w!("def PLACEHOLDER;\n     record_transport_type = Mark5B;\n     electronics_rack_type = none;");
    w!("     number_drives = 1;\n     tape_motion = adaptive : 0 min: 0 min: 10 sec;\nenddef;");

    w!("{RULE}\n$SOURCE;\n*");
    for s in &exp.sources {
        w!("def {};\n     source_name = {};", s.name, s.name);
        if let Some(kind) = &s.source_type {
            w!("     source_type = {kind};");
        }
        let (ra, dec) = (format_ra_vex(s.ra, 7), format_dec_vex(s.dec, 6));
        w!("     ra = {ra}; dec = {dec}; ref_coord_frame = {};\nenddef;\n*", s.frame);
    }

    // one def per name, although several modes may link to it
    let mut setups: Vec<_> = exp.modes.iter().flat_map(|m| &m.setups).collect();
    setups.sort_by(|a, b| a.name.cmp(&b.name));
    setups.dedup_by(|a, b| a.name == b.name);
    w!("{RULE}\n$FREQ;\n*");
    for setup in &setups {
        w!("def {};\n     sample_rate = {} Ms/sec;", setup.name, setup.sample_rate / 1e6);
        for c in &setup.channels {
            let side = if c.sideband == Sideband::Upper { 'U' } else { 'L' };
            let (f, bw) = (c.sky_freq / 1e6, c.bandwidth / 1e6);
            w!("     chan_def = : {f:.6} MHz : {side} : {bw:.6} MHz : &{} : &{} : &NoCal;", c.id, c.bbc);
        }
        w!("enddef;\n*");
    }
    w!("{RULE}\n$IF;\n*    TEMPLATE: one IF, the same LO at every station; IF_1 is not a physical IF name");
    for setup in &setups {
        w!("def {}_IF;", setup.name);
        w!("     if_def = &IF_1 : 1 : {} : {:.2} MHz : U;\nenddef;\n*", extra.polarisation, extra.lo / 1e6);
    }
    w!("{RULE}\n$BBC;\n*    TEMPLATE: BBC numbers counted from 1");
    for setup in &setups {
        w!("def {}_BBC;", setup.name);
        let mut bbcs: Vec<&str> = setup.channels.iter().map(|c| c.bbc.as_str()).collect();
        bbcs.dedup();
        for (i, bbc) in bbcs.iter().enumerate() {
            w!("     BBC_assign = &{bbc} : {} : &IF_1;", i + 1);
        }
        w!("enddef;\n*");
    }

    w!("{RULE}\n$SCHED;\n*");
    for scan in &exp.scans {
        w!("scan {};", scan.name);
        let sources = scan.sources.iter().fold(String::new(), |s, name| s + " source=" + name + ";");
        w!("     start={}; mode={};{sources}", format_vex_epoch(scan.start), scan.mode);
        for st in &scan.stations {
            // media position, pass, pointing sector: not scheduled here
            w!(
                "     station={}: {:4} sec: {:5} sec:     0.000 GB:   :       : 1;",
                st.code,
                st.data_good,
                st.data_stop
            );
        }
        w!("endscan;");
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A real SCHED file through the writer and back: scans, sources and modes are identical,
    /// the stations to the printed precision, and writing is idempotent.
    #[test]
    fn gr035_round_trip() {
        let mut a = Experiment::parse(include_str!("../tests/data/GR035.vix")).unwrap();
        a.eop.clear();
        a.stations.iter_mut().for_each(|s| s.clocks.clear());
        let extra = VexExtra {
            header: vec!["round trip".into()],
            antennas: vec![VexAntenna {
                code: "Hh".into(),
                rates: Some((0.5 * DEG, 0.25 * DEG)),
                diameter: Some(26.0),
            }],
            lo: 8080e6,
            polarisation: 'R',
        };
        let text = write_vex(&a, &extra);
        let b = Experiment::parse(&text).unwrap();
        assert_eq!((a.scans.len(), a.sources.len(), a.stations.len()), (579, 132, 29));
        assert_eq!((&a.name, &a.scans, &a.sources, &a.modes), (&b.name, &b.scans, &b.sources, &b.modes));
        assert_eq!(
            (a.nominal_start, a.nominal_stop, &a.description),
            (b.nominal_start, b.nominal_stop, &b.description)
        );
        for (x, y) in a.stations.iter().zip(&b.stations) {
            assert_eq!(
                (&x.code, &x.site_name, &x.axis_type, x.axis_offset),
                (&y.code, &y.site_name, &y.axis_type, y.axis_offset)
            );
            assert!((x.position - y.position).norm() < 1e-4 && x.position_epoch == y.position_epoch, "{}", x.code);
        }
        assert_eq!(write_vex(&b, &extra), text);
        // what the typed view does not hold is in the generic tree
        let vex = crate::Vex::parse(&text).unwrap();
        let hh = vex.def("ANTENNA", "HART").unwrap();
        assert_eq!(hh.first("antenna_diam").unwrap().fields, ["26.0 m"]);
        assert_eq!(hh.all("antenna_motion").next().unwrap().fields, ["ha", "30.0 deg/min"]);
        assert!(text.contains("if_def = &IF_1 : 1 : R : 8080.00 MHz : U;"));
        assert_eq!(format_vex_epoch(Epoch::from_ymd_hms(2013, 12, 28, 17, 40, 0.0)), "2013y362d17h40m00s");
    }
}
