//! Experiment-level products: delays, Doppler, pointings and uvw over the scans and stations of a
//! VEX experiment, as Arrow `RecordBatch`es computed in parallel; Parquet files that carry their
//! provenance; SFXC `.del` tables.
//!
//! Every table starts with the same key columns: `mjd` (Int32, UTC day) and `sec` (Float64,
//! seconds of that day), so no precision is lost; `scan`, `station` (VEX two-letter code) and
//! `source` (VEX source name). All other columns are Float64 in SI units; null = not modeled.
//! Rows are ordered by scan, source, station, time. What a table was computed for (product,
//! experiment, plan, reference station, link, count) is the schema metadata [`PRODUCT_KEY`]; it
//! travels with the table into Parquet and Arrow consumers.

use std::collections::BTreeMap;
use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use arrow_array::{Array, ArrayRef, BooleanArray, Float64Array, Int32Array, RecordBatch, StringArray};
use arrow_schema::{DataType, Field, Schema};
use doppio_core::constants::DEG;
use doppio_core::{Epoch, Error, Ramp, Result, Utc};
use doppio_io::experiment::{AxisType, Channel, Scan, Sideband, Station as VexStation};
use doppio_io::{DelFormat, DelScan, DelTable, Experiment, UplinkTable};
use doppio_model::{point_at, three_way};
use doppio_station::station::{Mount, Solution, Station};
use parquet::arrow::ArrowWriter;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use parquet::basic::{Compression, ZstdLevel};
use parquet::file::metadata::KeyValue;
use parquet::file::properties::WriterProperties;
use rayon::prelude::*;

use crate::config::Config;
use crate::context::{Context, Provenance};
use crate::observe::{Link, Observer, StationTerms, Target};

/// Which rows an experiment-level product has.
#[derive(Clone, Debug, PartialEq)]
pub struct Plan {
    /// Seconds between rows (SFXC delay tables: 1 s).
    pub step: f64,
    /// Seconds added before and after every scan (SFXC version-1 tables carry padding rows).
    pub padding: f64,
    /// VEX station codes to include; empty = every station of the experiment.
    pub stations: Vec<String>,
    /// Frequency [Hz] of the dispersive terms. `None`: per station, the center of its channels
    /// in the scan's VEX mode. Give the carrier frequency for a spacecraft.
    pub frequency: Option<f64>,
    /// Which VEX sources are near-field targets: (VEX source name, target name for
    /// [`Context::target`]). A trailing `*` in the source name matches any ending (`("M36*", "mex")`).
    /// A VEX source that is itself named like a spacecraft of the context needs no entry. Every
    /// other source is a far-field source at its VEX coordinates (J2000 only). A pattern that
    /// matches no source of the experiment is an error. The explicit selector `@target`
    /// matches all VEX experiment targets, which may also be celestial sources.
    pub near_field: Vec<(String, String)>,
}

impl Default for Plan {
    fn default() -> Self {
        Plan { step: 1.0, padding: 0.0, stations: Vec::new(), frequency: None, near_field: Vec::new() }
    }
}

/// The link of an experiment-level Doppler product.
#[derive(Clone, Debug)]
pub enum DopplerLink {
    /// One-way; `frequency` is the proper transmitted frequency [Hz].
    OneWay { frequency: f64 },
    /// Two-/three-way: per uplink station (catalog name) its transmitted frequency history.
    /// For every reception epoch the station whose ramp covers the transmission epoch is the
    /// transmitter; epochs without an uplink produce no row.
    Uplink { stations: Vec<(String, Ramp)>, turnaround: f64 },
}

impl DopplerLink {
    /// From a legacy uplink table (`ramp.<sc>`), one ramp per station in the table.
    pub fn from_table(table: &UplinkTable, turnaround: f64) -> Result<DopplerLink> {
        let stations =
            table.stations().into_iter().map(|s| Ok((s.to_string(), table.ramp(s)?))).collect::<Result<_>>()?;
        Ok(DopplerLink::Uplink { stations, turnaround })
    }
}

/// The UTC span of an experiment: first scan start to the last station stop. This is what a
/// [`Context`] for its products must be built for.
pub fn experiment_span(exp: &Experiment) -> Result<(Epoch<Utc>, Epoch<Utc>)> {
    let stop = |s: &Scan| s.start.shift(s.stations.iter().map(|x| x.data_stop).fold(0.0, f64::max));
    let first = exp.scans.first().ok_or_else(|| Error::Missing("scans in the VEX $SCHED block".into()))?;
    let (mut t0, mut t1) = (first.start, stop(first));
    for scan in &exp.scans {
        (t0, t1) = (if scan.start < t0 { scan.start } else { t0 }, if stop(scan) > t1 { stop(scan) } else { t1 });
    }
    Ok((t0, t1))
}

/// One (scan, source, station) of the experiment: the unit of parallel work.
struct Item<'a> {
    scan: &'a Scan,
    source: &'a str,
    vex: &'a VexStation,
    stop: f64,
    target: &'a Target,
    observer: &'a Observer,
}

// Clock validity is independent of scan boundaries. Reuse the observer for the scan
// but replace (or clear) its clock at each row, including any padded epochs.
fn set_clock(obs: &mut Observer, vex: &VexStation, utc: Epoch<Utc>) {
    obs.clock = vex.clock(utc).map(|c| (c.offset, c.rate, c.epoch.unwrap_or(utc)));
}

// A count may touch a boundary but cannot integrate a jump or two clock rates.
// Compare the entries actually in force, including the implicit zero clock before
// the first one. A new validity date alone need not change the model.
fn check_clock_interval(vex: &VexStation, start: Epoch<Utc>, end: Epoch<Utc>) -> Result<()> {
    for t in vex.clocks.iter().filter_map(|c| c.valid_from).filter(|&t| start < t && t < end) {
        let before = vex.clocks.iter().rev().find(|c| c.valid_from.is_none_or(|from| from < t));
        let value = |c: &doppio_io::experiment::ClockEntry| (c.at(t), c.rate);
        if before.map_or((0., 0.), value) != vex.clock(t).map_or((0., 0.), value) {
            return Err(Error::Other(format!(
                "{} Doppler count spans a VEX clock change at {t}, shorten the count or use instantaneous predictions",
                vex.code
            )));
        }
    }
    Ok(())
}

/// One output row: epoch, the item it belongs to, the Float64 columns and one small integer
/// that Doppler uses for the transmitting station (index + 1; 0 = none).
struct Row<const N: usize> {
    utc: Epoch<Utc>,
    item: usize,
    values: [Option<f64>; N],
    aux: usize,
}

/// An observer for a VEX station: the catalog entry of its `site_name` (or def name), else the
/// coordinates of the VEX file itself (recorded as such in the provenance). A catalog station
/// whose mount the antenna tables do not know takes mount and axis offset of the `$ANTENNA` def
/// (VEX 1.5 parameter tables: `axis_type`, `axis_offset`), and a note of the provenance says so.
pub fn observer_of(ctx: &Context, st: &doppio_io::experiment::Station) -> Result<Observer> {
    let mount = match st.axis_type {
        AxisType::AzEl => Some(Mount::AzEl),
        AxisType::HaDec => Some(Mount::Equatorial),
        AxisType::XYNorthSouth => Some(Mount::XyNorth),
        AxisType::XYEastWest => Some(Mount::XyEast),
        AxisType::Other(_) => None,
    };
    if let Ok(known) = ctx.stations().get(&st.site_name) {
        let mut known = known.clone();
        if let (None, Some(mount)) = (known.mount, mount) {
            (known.mount, known.axis_offset) = (Some(mount), Some(st.axis_offset));
            known.provenance.push_str("; antenna: VEX $ANTENNA");
            ctx.note(format!(
                "{}: mount {mount:?} and axis offset {} m are those of the VEX $ANTENNA block (the antenna tables do \
                 not know the station); no thermal deformation",
                known.name, st.axis_offset
            ));
        }
        return ctx.observer_for(known);
    }
    let solution = Solution {
        pos: st.position,
        vel: st.velocity.unwrap_or_default(),
        epoch: st.position_epoch.map_or(Epoch::from_ymd(2000, 1, 1, 0.0), |e: Epoch<Utc>| e.to_tt()),
        valid_from: None,
        valid_until: None,
    };
    let mut station = Station::new(&st.site_name, solution, "VEX $SITE coordinates (station not in the catalog)");
    (station.mount, station.axis_offset) = (mount, mount.map(|_| st.axis_offset));
    ctx.observer_for(station)
}

impl Plan {
    /// Match a near-field selector against a VEX source. `@target` is an explicit request to
    /// treat the experiment targets as one body. The VEX classification alone does not imply it.
    pub fn pattern_matches(exp: &Experiment, pattern: &str, name: &str) -> bool {
        if pattern.eq_ignore_ascii_case("@target") {
            return exp.source(name).is_ok_and(|s| s.is_target());
        }
        match pattern.strip_suffix('*') {
            Some(prefix) => name.get(..prefix.len()).is_some_and(|start| start.eq_ignore_ascii_case(prefix)),
            None => name.eq_ignore_ascii_case(pattern),
        }
    }
}

/// An explicit mapping takes precedence over a spacecraft named like the VEX source.
fn target_of(ctx: &Context, exp: &Experiment, plan: &Plan, name: &str) -> Result<Target> {
    if let Some((_, target)) = plan.near_field.iter().find(|(pattern, _)| Plan::pattern_matches(exp, pattern, name)) {
        return ctx.target(target);
    }
    if ctx.spacecraft().iter().any(|n| n.eq_ignore_ascii_case(name)) {
        return ctx.target(name);
    }
    let s = exp.source(name)?;
    // the model takes the coordinates as ICRS: B1950 ones read so are off by tens of arcminutes
    // ponytail: refused, not converted. Precess FK4 to ICRS here if such schedules turn up.
    if !s.frame.eq_ignore_ascii_case("J2000") {
        return Err(Error::parse(
            format!("VEX source {name}"),
            format!("its ref_coord_frame is {}, and only J2000 is read: give its J2000 coordinates", s.frame),
        ));
    }
    // LEGACY dec-sign: -00 dd ss read as positive
    let flip = ctx.config().legacy.dec_sign && s.dec < 0.0 && s.dec > -DEG;
    Ok(Target::source(name, s.ra, if flip { -s.dec } else { s.dec }))
}

/// Schema metadata key of every product table: what it was computed for, as text (product,
/// experiment name, the [`Plan`]; reference station, link and count where there is one). The
/// [`Provenance`] says with what; this says of what.
pub const PRODUCT_KEY: &str = "doppio.product";
/// Schema metadata keys beside [`PRODUCT_KEY`], for a program to read: station 1 of a delay or
/// uvw table ([`GEOCENTER_REFERENCE`], or the VEX code of the reference station), and the step and the padding
/// of the [`Plan`] in seconds. [`del_tables`] checks them against what an SFXC file claims.
pub const REFERENCE_KEY: &str = "doppio.reference";
/// The [`REFERENCE_KEY`] of a product against the geocenter, in the spelling of the files written
/// so far (a documented value, so it stays); `geocenter` is read as the same.
pub const GEOCENTER_REFERENCE: &str = "geocentre";
pub const STEP_KEY: &str = "doppio.step";
pub const PADDING_KEY: &str = "doppio.padding";
/// What a product table says of itself: copied into the Parquet file metadata and put back.
const TABLE_KEYS: [&str; 4] = [PRODUCT_KEY, REFERENCE_KEY, STEP_KEY, PADDING_KEY];

/// Run `per_item` over every (scan, source, station) of the plan in parallel and assemble the
/// table: key columns, `names` as Float64 columns, plus whatever `extra` adds. `product` starts
/// the [`PRODUCT_KEY`] metadata; `reference` is the [`REFERENCE_KEY`] of a product that has a
/// station 1.
#[allow(clippy::too_many_arguments)]
fn run<const N: usize>(
    ctx: &Context,
    exp: &Experiment,
    plan: &Plan,
    product: String,
    reference: Option<&str>,
    names: [&str; N],
    near_field_only: bool,
    per_item: impl Fn(&Item, usize) -> Result<Vec<Row<N>>> + Sync,
    extra: impl Fn(&[Item], &[Row<N>]) -> Vec<(Field, ArrayRef)>,
) -> Result<RecordBatch> {
    if plan.step.is_nan() || plan.step <= 0.0 || plan.padding.is_nan() || plan.padding < 0.0 {
        return Err(Error::out_of_range("plan", format!("step {} s, padding {} s", plan.step, plan.padding)));
    }
    let wanted = |code: &str| plan.stations.is_empty() || plan.stations.iter().any(|s| s == code);
    if let Some(unknown) = plan.stations.iter().find(|s| exp.station(s).is_err()) {
        return Err(Error::Missing(format!("station {unknown:?} in the VEX file")));
    }
    // a pattern that matches nothing (a typo) would leave the spacecraft on the plane-wave model
    // without a word. Against the sources of the file, not only of the scans: a selection of
    // calibrator scans with the mapping of the whole experiment is a good request. A scan may
    // name a spacecraft that has no $SOURCE def.
    let named = exp.sources.iter().map(|s| &s.name).chain(exp.scans.iter().flat_map(|s| &s.sources));
    let matched = |pattern: &str| named.clone().any(|name| Plan::pattern_matches(exp, pattern, name));
    if let Some((unmatched, _)) = plan.near_field.iter().find(|(pattern, _)| !matched(pattern)) {
        let sources: Vec<&str> = exp.sources.iter().map(|s| s.name.as_str()).collect();
        return Err(Error::Missing(format!(
            "a VEX source for the near-field pattern {unmatched:?}: the sources are {}",
            sources.join(", ")
        )));
    }
    // only stations that observe: the provenance lists what the rows were computed with
    let scheduled = |code: &str| exp.scans.iter().any(|scan| scan.stations.iter().any(|s| s.code == code));
    let mut observers = BTreeMap::new();
    for st in exp.stations.iter().filter(|s| wanted(&s.code) && scheduled(&s.code)) {
        observers.insert(st.code.as_str(), (st, observer_of(ctx, st)?));
    }
    let mut targets = BTreeMap::new();
    for name in exp.scans.iter().flat_map(|s| &s.sources) {
        if !targets.contains_key(name.as_str()) {
            targets.insert(name.as_str(), target_of(ctx, exp, plan, name)?);
        }
    }
    if plan.near_field.is_empty() || plan.near_field.iter().any(|(p, _)| p.eq_ignore_ascii_case("@target")) {
        let mut mapped = BTreeMap::<&str, Vec<&str>>::new();
        let mut far = Vec::new();
        for (&name, target) in &targets {
            if Plan::pattern_matches(exp, "@target", name) {
                if target.is_near_field() {
                    mapped.entry(target.name()).or_default().push(name);
                } else {
                    far.push(name);
                }
            }
        }
        for (body, names) in mapped {
            ctx.note(format!(
                "VEX sources of source_type target computed in the near field of {body}: {}",
                names.join(", ")
            ));
        }
        if !far.is_empty() {
            ctx.note(format!(
                "VEX sources of source_type target computed at their far-field coordinates: {}. Use near-field patterns for spacecraft, or @target=NAME if all targets are the same spacecraft",
                far.join(", ")
            ));
        }
    }
    let mut items = Vec::new();
    for scan in &exp.scans {
        for source in &scan.sources {
            let target = &targets[source.as_str()];
            if near_field_only && !target.is_near_field() {
                continue;
            }
            for s in scan.stations.iter().filter(|s| wanted(&s.code)) {
                let (vex, observer) = observers
                    .get(s.code.as_str())
                    .ok_or_else(|| Error::Missing(format!("VEX station {:?}", s.code)))?;
                items.push(Item { scan, source, vex, stop: s.data_stop, target, observer });
            }
        }
    }
    let rows: Vec<Row<N>> = items
        .par_iter()
        .enumerate()
        .map(|(i, item)| per_item(item, i))
        .collect::<Result<Vec<_>>>()?
        .into_iter()
        .flatten()
        .collect();

    let text = |f: fn(&Item) -> String| -> ArrayRef {
        Arc::new(StringArray::from_iter_values(rows.iter().map(|r| f(&items[r.item]))))
    };
    let mut columns: Vec<(Field, ArrayRef)> = vec![
        (
            Field::new("mjd", DataType::Int32, false),
            Arc::new(Int32Array::from_iter_values(rows.iter().map(|r| r.utc.day()))),
        ),
        (
            Field::new("sec", DataType::Float64, false),
            Arc::new(Float64Array::from_iter_values(rows.iter().map(|r| r.utc.sec()))),
        ),
        (Field::new("scan", DataType::Utf8, false), text(|i| i.scan.name.clone())),
        (Field::new("station", DataType::Utf8, false), text(|i| i.vex.code.clone())),
        (Field::new("source", DataType::Utf8, false), text(|i| i.source.to_string())),
    ];
    columns.extend(extra(&items, &rows));
    for (k, name) in names.into_iter().enumerate() {
        let column: Float64Array = rows.iter().map(|r| r.values[k]).collect();
        columns.push((Field::new(name, DataType::Float64, true), Arc::new(column)));
    }
    let (fields, arrays): (Vec<Field>, Vec<ArrayRef>) = columns.into_iter().unzip();
    let product = format!("{product}; experiment {}; {plan:?}", exp.name);
    let own = [(PRODUCT_KEY, product), (STEP_KEY, plan.step.to_string()), (PADDING_KEY, plan.padding.to_string())];
    let mut schema = Schema::new_with_metadata(fields, own);
    schema.metadata.extend(reference.map(|station| (REFERENCE_KEY, station)));
    RecordBatch::try_new(Arc::new(schema), arrays).map_err(|e| Error::Other(format!("arrow: {e}")))
}

/// The epochs of one item: from `padding` before the scan start to `padding` after the station
/// stops, every `step` seconds.
fn epochs(item: &Item, plan: &Plan) -> impl Iterator<Item = Epoch<Utc>> {
    let n = ((item.stop + 2.0 * plan.padding) / plan.step).floor() as usize;
    let (start, step, padding): (Epoch<Utc>, f64, f64) = (item.scan.start, plan.step, plan.padding);
    (0..=n).map(move |k| start.shift(k as f64 * step - padding))
}

/// The frequency of the dispersive terms for one item (see [`Plan::frequency`]).
fn frequency(ctx: &Context, exp: &Experiment, plan: &Plan, item: &Item) -> Result<Option<f64>> {
    if plan.frequency.is_some() || (ctx.ionex.is_none() && ctx.plasma.is_none()) {
        return Ok(plan.frequency);
    }
    if ctx.config().legacy.mode_frequency {
        return exp.legacy_mode_frequency(&item.scan.mode).map(Some);
    }
    let channels = &exp.setup(&item.scan.mode, &item.vex.code)?.channels;
    let center = |c: &Channel| match c.sideband {
        Sideband::Upper => c.sky_freq + 0.5 * c.bandwidth,
        Sideband::Lower => c.sky_freq - 0.5 * c.bandwidth,
    };
    if channels.is_empty() {
        return Err(Error::Missing(format!("channels of {} in mode {}", item.vex.code, item.scan.mode)));
    }
    Ok(Some(channels.iter().map(center).sum::<f64>() / channels.len() as f64))
}

/// Columns of [`delays`] after the key columns and `near_field`.
pub const DELAY_COLUMNS: [&str; 17] = [
    "delay",
    "geometric",
    "troposphere",
    "atmosphere_coupling",
    "ionosphere",
    "solar_plasma",
    "axis_offset",
    "thermal",
    "antenna_gravity",
    "clock",
    "az",
    "el",
    "u",
    "v",
    "w",
    "frequency",
    "phase_delay",
];

/// Delays of every station against the geocenter, in SFXC's convention: the row epoch is the
/// UTC arrival of the wavefront at the geocenter, `delay = t_station - t_geocenter` [s] is the
/// total group delay without the station clock. Columns: keys, `near_field` (Boolean),
/// [`DELAY_COLUMNS`] (`az`, `el` [rad]; `u`, `v`, `w` [m]; `frequency` [Hz] of the dispersive
/// terms; `phase_delay` = `delay` with the dispersive terms at the phase sign).
pub fn delays(ctx: &Context, exp: &Experiment, plan: &Plan) -> Result<RecordBatch> {
    delay_table(ctx, exp, plan, None)
}

/// [`delays`] with a station of the VEX file (its code) as station 1 instead of the geocenter:
/// the row epoch is the UTC arrival at that station, `delay = t_station - t_reference`, and the
/// per-station columns (`troposphere` ... `antenna_gravity`) are station minus reference (`az`,
/// `el` stay those of the row's station). The reference's own rows and the scans it does not take
/// part in are left out. Not an input for [`del_tables`]: SFXC tables are geocentric.
pub fn delays_against(ctx: &Context, exp: &Experiment, plan: &Plan, reference: &str) -> Result<RecordBatch> {
    delay_table(ctx, exp, plan, Some(reference))
}

/// Station 1 of [`delays`] / [`uvw`]: the geocenter, or a station of the VEX file.
struct First<'a> {
    geocenter: Observer,
    station: Option<(&'a VexStation, Observer)>,
}

impl<'a> First<'a> {
    fn new(ctx: &Context, exp: &'a Experiment, reference: Option<&str>) -> Result<Self> {
        let station = match reference {
            Some(code) => {
                let vex = exp.station(code)?;
                Some((vex, observer_of(ctx, vex)?))
            }
            None => None,
        };
        Ok(First { geocenter: ctx.geocenter(), station })
    }

    /// Station 1 for one item. `None`: the item has no rows (it is the reference station itself,
    /// or the reference does not take part in the scan).
    fn observer(&self, item: &Item) -> Option<Observer> {
        let Some((vex, observer)) = &self.station else { return Some(self.geocenter.clone()) };
        if item.vex.code == vex.code || !item.scan.stations.iter().any(|s| s.code == vex.code) {
            return None;
        }
        Some(observer.clone())
    }
}

fn delay_table(ctx: &Context, exp: &Experiment, plan: &Plan, reference: Option<&str>) -> Result<RecordBatch> {
    let first = First::new(ctx, exp, reference)?;
    run(
        ctx,
        exp,
        plan,
        format!("delays against {}", reference.unwrap_or("the geocenter")),
        Some(reference.unwrap_or(GEOCENTER_REFERENCE)),
        DELAY_COLUMNS,
        false,
        |item, i| {
            let Some(mut reference) = first.observer(item) else { return Ok(Vec::new()) };
            let mut station = item.observer.clone();
            let freq = frequency(ctx, exp, plan, item)?;
            epochs(item, plan)
                .map(|utc| {
                    if let Some((vex, _)) = &first.station {
                        set_clock(&mut reference, vex, utc);
                    }
                    set_clock(&mut station, item.vex, utc);
                    let d = ctx.delay(&reference, &station, item.target, utc, freq)?;
                    let s = &d.station2;
                    // station 2 minus station 1 (the geocenter has no terms); null only where
                    // neither station has the term
                    let term = |f: fn(&StationTerms) -> Option<f64>| match (f(&d.station1), f(s)) {
                        (None, None) => None,
                        (a, b) => Some(b.unwrap_or(0.0) - a.unwrap_or(0.0)),
                    };
                    let values = [
                        Some(d.total),
                        Some(d.geometric),
                        term(|s| s.troposphere.map(|t| t.total)),
                        Some(d.atmosphere_coupling),
                        term(|s| s.ionosphere),
                        term(|s| s.solar_plasma),
                        term(|s| s.axis_offset),
                        term(|s| s.thermal),
                        term(|s| s.antenna_gravity),
                        Some(d.clock),
                        Some(s.az),
                        Some(s.el),
                        Some(d.uvw.x),
                        Some(d.uvw.y),
                        Some(d.uvw.z),
                        freq,
                        Some(d.phase_delay()),
                    ];
                    Ok(Row { utc, item: i, values, aux: 0 })
                })
                .collect()
        },
        |items, rows| {
            let near: BooleanArray = rows.iter().map(|r| Some(items[r.item].target.is_near_field())).collect();
            vec![(Field::new("near_field", DataType::Boolean, false), Arc::new(near) as ArrayRef)]
        },
    )
}

/// (u, v, w) [m] of every station against the geocenter (see [`crate::Delay::uvw`]), without
/// media. Columns: keys, `u`, `v`, `w`.
pub fn uvw(ctx: &Context, exp: &Experiment, plan: &Plan) -> Result<RecordBatch> {
    uvw_table(ctx, exp, plan, None)
}

/// [`uvw`] of the baselines from a station of the VEX file (its code) instead of the geocenter;
/// rows as in [`delays_against`].
pub fn uvw_against(ctx: &Context, exp: &Experiment, plan: &Plan, reference: &str) -> Result<RecordBatch> {
    uvw_table(ctx, exp, plan, Some(reference))
}

fn uvw_table(ctx: &Context, exp: &Experiment, plan: &Plan, reference: Option<&str>) -> Result<RecordBatch> {
    let first = First::new(ctx, exp, reference)?;
    run(
        ctx,
        exp,
        plan,
        format!("uvw against {}", reference.unwrap_or("the geocenter")),
        Some(reference.unwrap_or(GEOCENTER_REFERENCE)),
        ["u", "v", "w"],
        false,
        |item, i| {
            let Some(first) = first.observer(item) else { return Ok(Vec::new()) };
            epochs(item, plan)
                .map(|utc| {
                    let b = ctx.uvw(&first, item.observer, item.target, utc)?;
                    Ok(Row { utc, item: i, values: [Some(b.x), Some(b.y), Some(b.z)], aux: 0 })
                })
                .collect()
        },
        |_, _| Vec::new(),
    )
}

/// Pointings of every station: the row epoch is UTC at the station. Columns: keys, `ra`, `dec`
/// (astrometric ICRS), `ra_apparent`, `dec_apparent`, `az`, `el` (vacuum), `refraction` (bending,
/// null unless `refraction` is set and the target is up), `light_time` [s] (bodies). Angles in rad.
pub fn pointings(ctx: &Context, exp: &Experiment, plan: &Plan, refraction: bool) -> Result<RecordBatch> {
    let names = ["ra", "dec", "ra_apparent", "dec_apparent", "az", "el", "refraction", "light_time"];
    run(
        ctx,
        exp,
        plan,
        format!("pointings, refraction {refraction}"),
        None,
        names,
        false,
        |item, i| {
            epochs(item, plan)
                .map(|utc| {
                    let p = ctx.pointing(item.observer, item.target, utc, refraction)?;
                    let values = [
                        Some(p.ra),
                        Some(p.dec),
                        Some(p.ra_apparent),
                        Some(p.dec_apparent),
                        Some(p.az),
                        Some(p.el),
                        p.refraction,
                        p.light_time,
                    ];
                    Ok(Row { utc, item: i, values, aux: 0 })
                })
                .collect()
        },
        |_, _| Vec::new(),
    )
}

/// Doppler predictions for the scans on near-field targets: the row epoch is the UTC reception
/// at the station (mid-count when `count` is given). Columns: keys, `tx_station` (Utf8, null for
/// one-way), `frequency`, `vacuum` [Hz], `ratio`, `troposphere_down`, `ionosphere_down`,
/// `solar_plasma_down`, `troposphere_up`, `ionosphere_up`, `solar_plasma_up` [Hz], `az`, `el`
/// [rad], `light_time_down`, `light_time_up` [s], `uplink_frequency`, `axis_offset_down`,
/// `axis_offset_up` [Hz]. Reception uses the VEX clock at the row epoch. A station transmitting
/// to itself also uses its clock at the solved transmission time. A clock jump or rate change
/// strictly inside either applicable interval invalidates the count.
pub fn doppler(
    ctx: &Context,
    exp: &Experiment,
    plan: &Plan,
    link: &DopplerLink,
    count: Option<f64>,
) -> Result<RecordBatch> {
    let names = [
        "frequency",
        "vacuum",
        "ratio",
        "troposphere_down",
        "ionosphere_down",
        "solar_plasma_down",
        "troposphere_up",
        "ionosphere_up",
        "solar_plasma_up",
        "az",
        "el",
        "light_time_down",
        "light_time_up",
        "uplink_frequency",
        "axis_offset_down",
        "axis_offset_up",
    ];
    let uplinks = uplink_observers(ctx, link)?;
    run(
        ctx,
        exp,
        plan,
        format!("Doppler, count {count:?}, {link:?}"),
        None,
        names,
        true,
        |item, i| {
            let Target::Body { worldline, .. } = item.target else { return Ok(Vec::new()) };
            // round-trip light time at the scan start, to find who was transmitting (it drifts by
            // < 0.1 s over a scan, far less than the granularity of an uplink schedule)
            let rx = ctx.terrestrial(item.observer);
            let down = point_at(worldline.as_ref(), &rx, item.scan.start.to_tt())?.leg.map_or(0.0, |l| l.total);
            let mut rows = Vec::new();
            let mut receiver = item.observer.clone();
            for utc in epochs(item, plan) {
                set_clock(&mut receiver, item.vex, utc);
                let Some((tx, mut d)) = predict(ctx, link, &uplinks, &receiver, item.target, down, utc, count)? else {
                    continue;
                };
                // Missing uplink coverage means there is no count to check.
                if let Some(dt) = count {
                    check_clock_interval(item.vex, utc.shift(-dt / 2.), utc.shift(dt / 2.))?;
                }
                if let (Some(sent), DopplerLink::Uplink { turnaround, .. }) = (d.utc_tx, link)
                    && uplinks[tx - 1].2.name == receiver.name
                {
                    // The same station may have changed rate while the signal was in flight.
                    // Light times are independent of the oscillator rate. Solve the transmit
                    // boundaries too, since a count is specified on the receiving clock.
                    if let Some(dt) = count
                        && item.vex.clocks.iter().any(|c| c.valid_from.is_some())
                    {
                        let emitted =
                            |offset| three_way(&rx, worldline.as_ref(), &rx, utc.to_tt() + offset).map(|s| s.utc_tx());
                        check_clock_interval(item.vex, emitted(-dt / 2.)?, emitted(dt / 2.)?)?;
                    }
                    let sent_rate = item.vex.clock(sent).map_or(0., |c| c.rate);
                    if sent_rate != receiver.clock.map_or(0., |c| c.1) {
                        let mut earlier = receiver.clone();
                        set_clock(&mut earlier, item.vex, sent);
                        let corrected =
                            Link::ThreeWay { tx: &earlier, uplink: uplinks[tx - 1].1, turnaround: *turnaround };
                        d = match ctx.doppler(&receiver, item.target, &corrected, utc, count) {
                            Ok(d) => d,
                            Err(Error::OutOfRange { what, .. }) if what == "ramp table" => continue,
                            Err(e) => return Err(e),
                        };
                    }
                }
                let up = d.uplink;
                let values = [
                    Some(d.frequency),
                    Some(d.vacuum),
                    Some(d.ratio),
                    d.downlink.troposphere,
                    d.downlink.ionosphere,
                    d.downlink.solar_plasma,
                    up.and_then(|u| u.troposphere),
                    up.and_then(|u| u.ionosphere),
                    up.and_then(|u| u.solar_plasma),
                    Some(d.downlink.az),
                    Some(d.downlink.el),
                    Some(d.downlink.light_time),
                    up.map(|u| u.light_time),
                    up.map(|u| u.carrier),
                    d.downlink.axis_offset,
                    up.and_then(|u| u.axis_offset),
                ];
                rows.push(Row { utc, item: i, values, aux: tx });
            }
            Ok(rows)
        },
        |_, rows| {
            let tx: StringArray = rows.iter().map(|r| r.aux.checked_sub(1).map(|k| uplinks[k].0)).collect();
            vec![(Field::new("tx_station", DataType::Utf8, true), Arc::new(tx) as ArrayRef)]
        },
    )
}

/// The uplink stations of a link as observers, once per product: (name, ramp, observer).
pub(crate) fn uplink_observers<'a>(ctx: &Context, link: &'a DopplerLink) -> Result<Vec<(&'a str, &'a Ramp, Observer)>> {
    match link {
        DopplerLink::OneWay { .. } => Ok(Vec::new()),
        DopplerLink::Uplink { stations, .. } => {
            stations.iter().map(|(n, r)| Ok((n.as_str(), r, ctx.observer(n)?))).collect()
        }
    }
}

/// The Doppler prediction of one reception at `rx` under an experiment-level link, with the
/// transmitting station (index into `uplinks` + 1; 0 = one-way). `down` is the down-leg light
/// time [s] near `utc`: the station whose ramp covers the transmission is the transmitter.
/// `None`: no uplink reaches the reception, or the count interval runs past its end.
#[allow(clippy::too_many_arguments)]
pub(crate) fn predict(
    ctx: &Context,
    link: &DopplerLink,
    uplinks: &[(&str, &Ramp, Observer)],
    rx: &Observer,
    target: &Target,
    down: f64,
    utc: Epoch<Utc>,
    count: Option<f64>,
) -> Result<Option<(usize, crate::Doppler)>> {
    let turnaround = match link {
        DopplerLink::OneWay { frequency } => {
            return Ok(Some((0, ctx.doppler(rx, target, &Link::OneWay { frequency: *frequency }, utc, count)?)));
        }
        DopplerLink::Uplink { turnaround, .. } => *turnaround,
    };
    let sent = utc.shift(-2.0 * down);
    let mut on = uplinks.iter().enumerate().filter(|(_, u)| u.1.freq(sent).is_ok());
    let Some((k, (name, ramp, tx))) = on.next() else { return Ok(None) };
    if let (Some((_, other)), false) = (on.next(), ctx.config().legacy.ramp_first_match) {
        return Err(Error::Other(format!(
            "uplink at {sent} is ambiguous between {name} and {} (legacy ramp-first-match picks the first)",
            other.0
        )));
    }
    // The station's own uplink starts as a two-way link. The table checks
    // for a frequency-standard change once the transmission time is known.
    // ponytail: a transmitter that is ANOTHER station of the VEX file runs without
    // its $CLOCK rate (y * f, sub-mHz; PRIDE uplinks come from ESTRACK and the DSN,
    // not from VEX stations). Look its clock entry up here if one ever does both.
    let link = if tx.name == rx.name {
        Link::TwoWay { uplink: ramp, turnaround }
    } else {
        Link::ThreeWay { tx, uplink: ramp, turnaround }
    };
    match ctx.doppler(rx, target, &link, utc, count) {
        Ok(d) => Ok(Some((k + 1, d))),
        // the count interval reaches past the end of the uplink
        Err(Error::OutOfRange { what, .. }) if what == "ramp table" => Ok(None),
        Err(e) => Err(e),
    }
}

// ---------------------------------------------------------------------------------------------
// Parquet

const KEY_PROVENANCE: &str = "doppio.provenance";

fn pq(e: impl std::fmt::Display) -> Error {
    Error::Other(format!("parquet: {e}"))
}

/// Write a table as Parquet (zstd) with the provenance in the file metadata: key
/// `doppio.provenance` holds the [`Provenance`] as JSON (crate version, configuration as TOML and
/// its SHA-256, every data file with its SHA-256, EOP row kinds, ephemeris, stations without
/// loading coefficients); `doppio.version` and `doppio.config.sha256` repeat two of its fields,
/// and `doppio.product`, `doppio.reference`, `doppio.step` and `doppio.padding` are the table's
/// own schema metadata ([`PRODUCT_KEY`] and the keys beside it).
pub fn write_parquet(path: impl AsRef<Path>, table: &RecordBatch, provenance: &Provenance) -> Result<()> {
    let json = serde_json::to_string(provenance).map_err(|e| Error::Other(format!("provenance: {e}")))?;
    write_parquet_metadata(
        path,
        table,
        vec![
            (KEY_PROVENANCE.to_string(), json),
            ("doppio.config.sha256".to_string(), provenance.config_sha256.clone()),
        ],
    )
}

/// Parquet (zstd) with these key-value pairs in the file metadata, plus `doppio.version` and the
/// table's own keys ([`TABLE_KEYS`]).
pub(crate) fn write_parquet_metadata(
    path: impl AsRef<Path>,
    table: &RecordBatch,
    pairs: Vec<(String, String)>,
) -> Result<()> {
    let mut metadata: Vec<KeyValue> = pairs.into_iter().map(|(k, v)| KeyValue::new(k, v)).collect();
    metadata.push(KeyValue::new("doppio.version".to_string(), env!("CARGO_PKG_VERSION").to_string()));
    for key in TABLE_KEYS {
        if let Some(value) = table.schema_ref().metadata().get(key) {
            metadata.push(KeyValue::new(key.to_string(), value.clone()));
        }
    }
    let props = WriterProperties::builder()
        .set_compression(Compression::ZSTD(ZstdLevel::default()))
        .set_key_value_metadata(Some(metadata))
        .build();
    let path = path.as_ref();
    if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(dir)?;
    }
    let mut writer = ArrowWriter::try_new(File::create(path)?, table.schema(), Some(props)).map_err(pq)?;
    writer.write(table).map_err(pq)?;
    writer.close().map_err(pq)?;
    Ok(())
}

/// Read a Parquet file written by [`write_parquet`]: the table (one batch) and its provenance.
pub fn read_parquet(path: impl AsRef<Path>) -> Result<(RecordBatch, Provenance)> {
    let path = path.as_ref();
    let builder = ParquetRecordBatchReaderBuilder::try_new(File::open(path)?).map_err(pq)?;
    let meta = builder.metadata().file_metadata();
    let value = |key: &str| {
        meta.key_value_metadata().and_then(|kv| kv.iter().find(|k| k.key == key)).and_then(|k| k.value.clone())
    };
    let json = value(KEY_PROVENANCE)
        .ok_or_else(|| Error::Missing(format!("{KEY_PROVENANCE} in the metadata of {}", path.display())))?;
    let provenance = serde_json::from_str(&json).map_err(|e| Error::parse(KEY_PROVENANCE, e.to_string()))?;
    let own: Vec<(&str, String)> = TABLE_KEYS.iter().filter_map(|&key| Some((key, value(key)?))).collect();
    let (rows, schema) = (meta.num_rows().max(1) as usize, builder.schema().clone());
    let mut batches = builder.with_batch_size(rows).build().map_err(pq)?;
    let mut table = match batches.next() {
        Some(batch) => batch.map_err(pq)?,
        None => RecordBatch::new_empty(schema),
    };
    if batches.next().is_some() {
        return Err(Error::Other(format!("{}: more than one record batch", path.display())));
    }
    // the reader hands out batches without schema metadata: put the table's own back
    table.schema_metadata_mut().extend(own);
    Ok((table, provenance))
}

// ---------------------------------------------------------------------------------------------
// SFXC delay tables

fn column<'a, T: Array + 'static>(table: &'a RecordBatch, name: &str) -> Result<&'a T> {
    table
        .column_by_name(name)
        .and_then(|c| c.as_any().downcast_ref::<T>())
        .ok_or_else(|| Error::Missing(format!("column {name:?} in the delay table")))
}

/// What the delay column of an SFXC table does with the dispersive terms (ionosphere, solar
/// plasma). A correlator applies ONE delay to the sample shift and to the fringe phase, and a
/// dispersive delay has opposite signs for the two (group and phase), so neither sign is right
/// for both; calibration after correlation (e.g. AIPS TECOR) assumes a correlator model without
/// them. Size of the group-sign choice on GR035 phase referencing: (-0.39, +0.05) mas with
/// 0.25 mas scatter (docs/verification/gr035_offsets.md).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Dispersive {
    /// Left out: geometry, troposphere and antenna terms only.
    #[default]
    Off,
    /// Group sign (the `delay` column): right for the sample shift. What pypride wrote by default.
    Group,
    /// Phase sign (the `phase_delay` column): right for the fringe phase.
    Phase,
}

impl Dispersive {
    /// The choice that goes with a configuration: `Off`, or pypride's `Group` under LEGACY
    /// `iono-group-sign-for-phase` (and so under [`Config::legacy`]).
    pub fn of(config: &Config) -> Dispersive {
        if config.media.legacy_group_sign_for_phase { Dispersive::Group } else { Dispersive::Off }
    }
}

/// SFXC delay tables, one per station, from a [`delays`] table: geocentric convention (time tag
/// = UTC arrival at the geocenter, `delay = t_station - t_geocenter`), one block per scan and
/// source with `u, v, w`, the delay with the dispersive terms as `dispersive` says, phase 0 and
/// amplitude 1. `u, v, w` are those of the table with the opposite sign: SFXC's own generator
/// writes the vector from the station to the geocenter for a far-field source. In the near
/// field this sign gives the angular derivatives of the path delay and `w = c * geometric`
/// (see [`crate::Delay::uvw`]). The station clock is not included (SFXC applies the VEX `$CLOCK` itself). With
/// `DelFormat::V1 { n_padding }` the table must have been computed with `Plan::padding =
/// n_padding` seconds at a 1 s step. The table's schema metadata ([`REFERENCE_KEY`], [`STEP_KEY`],
/// [`PADDING_KEY`]) must say so: a table that is not what the file would claim is an error, and
/// so is a row inside a leap second.
pub fn del_tables(delays: &RecordBatch, format: DelFormat, dispersive: Dispersive) -> Result<Vec<DelTable>> {
    let bad = |detail: String| Error::parse("SFXC delay table", detail);
    let own = |key: &str| delays.schema_ref().metadata().get(key).map_or("(absent)", String::as_str);
    if ![GEOCENTER_REFERENCE, "geocenter"].contains(&own(REFERENCE_KEY)) {
        return Err(bad(format!(
            "it holds delays against the geocenter, and this table has {REFERENCE_KEY} = {} in its schema metadata. \
             Compute it with `delays` (Python: `delay_table` without `reference`)",
            own(REFERENCE_KEY)
        )));
    }
    if let DelFormat::V1 { n_padding } = format
        && (own(STEP_KEY).parse() != Ok(1.0) || own(PADDING_KEY).parse() != Ok(f64::from(n_padding)))
    {
        return Err(bad(format!(
            "version 1 with {n_padding} s of padding needs delays at a 1 s step with {n_padding} s of padding, and \
             this table has {STEP_KEY} = {}, {PADDING_KEY} = {} in its schema metadata. Compute it with that plan, \
             or write version 0",
            own(STEP_KEY),
            own(PADDING_KEY)
        )));
    }
    let (mjd, sec) = (column::<Int32Array>(delays, "mjd")?, column::<Float64Array>(delays, "sec")?);
    let text = |name| column::<StringArray>(delays, name);
    let (scan, station, source) = (text("scan")?, text("station")?, text("source")?);
    let value = |name| column::<Float64Array>(delays, name);
    let (u, v, w, delay) = (value("u")?, value("v")?, value("w")?, value("delay")?);
    let (ionosphere, plasma, phase) = (value("ionosphere")?, value("solar_plasma")?, value("phase_delay")?);
    // null = not modeled: nothing to take out
    let or0 = |column: &Float64Array, i: usize| if column.is_null(i) { 0.0 } else { column.value(i) };
    // per station: its table and the row that went in last
    let mut tables: Vec<(DelTable, usize)> = Vec::new();
    for i in 0..delays.num_rows() {
        let at = match tables.iter().position(|(t, _)| t.station == station.value(i)) {
            Some(at) => at,
            None => {
                let table = DelTable { format, station: station.value(i).to_string(), source_pad: b' ', scans: vec![] };
                tables.push((table, i));
                tables.len() - 1
            }
        };
        let (table, last) = &mut tables[at];
        // a station's rows of one (scan, source) are consecutive among its rows
        if table.scans.is_empty() || scan.value(i) != scan.value(*last) || source.value(i) != source.value(*last) {
            let name = if format == DelFormat::Legacy { "" } else { scan.value(i) };
            table.scans.push(DelScan {
                scan: name.to_string(),
                source: source.value(i).to_string(),
                mjd: mjd.value(i),
                ..Default::default()
            });
        }
        *last = i;
        // ponytail: a scan across a leap second is refused, not written: its 23:59:60 would get the
        // tag 86400, which is also 0 h of the next day (two rows, one tag). Write leap-aware tags
        // once it is known what SFXC expects there; the last leap second was in 2016.
        if sec.value(i) >= 86_400.0 {
            return Err(bad(format!(
                "scan {} of station {} has a row inside a leap second (MJD {}, {} s), which a time tag of the table \
                 cannot label. Leave the scan out (`doppio sfxc --scan` names the scans to keep)",
                scan.value(i),
                station.value(i),
                mjd.value(i),
                sec.value(i)
            )));
        }
        let block = table.scans.last_mut().unwrap();
        // seconds since 0h of the block's first day keep growing past midnight
        block.time.push((mjd.value(i) - block.mjd) as f64 * 86_400.0 + sec.value(i));
        // the table has the baseline geocenter -> station; the file takes station -> geocenter
        block.u.push(-u.value(i));
        block.v.push(-v.value(i));
        block.w.push(-w.value(i));
        block.delay.push(match dispersive {
            Dispersive::Off => delay.value(i) - (or0(ionosphere, i) + or0(plasma, i)),
            Dispersive::Group => delay.value(i),
            Dispersive::Phase => phase.value(i),
        });
        block.phase.push(0.0);
        block.amplitude.push(1.0);
    }
    Ok(tables.into_iter().map(|(t, _)| t).collect())
}

/// The Doppler phase of the spacecraft scans, into the phase column of SFXC tables: for every
/// block of `tables` (those of [`del_tables`] for `exp` and `plan`) on a near-field target,
///
/// `phase(t) = 2 pi * integral from the scan start to t of (reference - f(t')) dt'` [rad],
///
/// `f` being the frequency of `link` as received at the geocenter on the time tags of the table
/// (the phase center of the correlator: the exact light-time derivative, no propagation media),
/// `reference` [Hz] the frequency at which the carrier is to stand. SFXC adds the column to the
/// fringe-stopping phase `2 pi f delay` of the station, for both sidebands (`delay_correction.cc`,
/// since its revision of 2014-04-14), which adds it to the sky phase of the station's signal as
/// the geocenter would have received it: with this column a carrier that drifts with the Doppler
/// shift stays at `reference` for the length of a scan. It is the Doppler phase correction of
/// Duev et al. 2012 (A&A 541, A43) and 2016 (A&A 593, A34), with the sign pypride's `bindel.dump`
/// and the Python 3 pyPRIDE write. Every station of a scan gets the same numbers.
///
/// The integral is the sum over the steps of the table of the cycles received in each (count
/// means: a ramp of the uplink inside a step is integrated exactly), so it is on the grid of the
/// table and is zero at the scan start, also where padding rows come before it. If the uplink
/// fails to cover the longest recording including its padding, every station gets phase 0. Each
/// such scan and source is returned once as `scan (source)`. A spacecraft after the first
/// phase center is rejected because SFXC reads only the first center's phase.
/// Only version 1 records padding. Other formats require a plan without padding.
pub fn del_doppler_phase(
    ctx: &Context,
    exp: &Experiment,
    plan: &Plan,
    link: &DopplerLink,
    reference: f64,
    tables: &mut [DelTable],
) -> Result<Vec<String>> {
    if !reference.is_finite() || reference <= 0.0 {
        return Err(Error::out_of_range("Doppler phase reference [Hz]", reference.to_string()));
    }
    let uplinks = uplink_observers(ctx, link)?;
    let geocenter = ctx.geocenter();
    // version 1 has `n_padding` rows at 1 s before the scan start
    let start_row =
        |table: &DelTable| if let DelFormat::V1 { n_padding } = table.format { n_padding as usize } else { 0 };
    // Stations can stop at different times. Integrate the longest recording once so an
    // uplink gap gives *every* station zero phase on that scan and source.
    struct Job {
        scan: String,
        source: String,
        mjd: i32,
        time: Vec<f64>,
        start: usize,
        target: Target,
    }
    let mut jobs: Vec<Job> = Vec::new();
    let job_of = |jobs: &[Job], block: &DelScan| {
        jobs.iter().position(|j| {
            j.scan == block.scan
                && j.source == block.source
                && j.mjd == block.mjd
                && j.time.first() == block.time.first()
        })
    };
    for table in tables.iter() {
        if !matches!(table.format, DelFormat::V1 { .. }) && plan.padding != 0.0 {
            return Err(Error::parse(
                "SFXC Doppler phase",
                "version 0 and legacy tables require a plan without padding",
            ));
        }
        let start = start_row(table);
        for block in &table.scans {
            block.validate_rows()?;
            let bad = |why: &str| {
                Error::parse("SFXC Doppler phase", format!("scan {:?}/{:?}: {why}", block.scan, block.source))
            };
            if start >= block.len() {
                return Err(bad("missing scan start"));
            }
            if let Some(k) = job_of(&jobs, block) {
                let job = &mut jobs[k];
                let n = job.time.len().min(block.len());
                if start != job.start || job.time[..n] != block.time[..n] {
                    return Err(bad("station time grids disagree"));
                }
                if block.len() > job.time.len() {
                    job.time.clone_from(&block.time);
                }
            } else {
                let target = target_of(ctx, exp, plan, &block.source)?;
                // SFXC reads phase center zero for fringe rotation. Legacy tables
                // have no scan names, so identify the scan by its unpadded start.
                if target.is_near_field()
                    && exp.scans.iter().any(|s| {
                        let same_scan = if block.scan.is_empty() {
                            s.start.since(block.epoch(start)).abs() < 1e-6
                        } else {
                            s.name == block.scan
                        };
                        same_scan && s.sources.iter().skip(1).any(|name| name == &block.source)
                    })
                {
                    return Err(bad(
                        "SFXC uses the first phase center for Doppler correction. Put the spacecraft first and use only one spacecraft per scan",
                    ));
                }
                jobs.push(Job {
                    scan: block.scan.clone(),
                    source: block.source.clone(),
                    mjd: block.mjd,
                    time: block.time.clone(),
                    start,
                    target,
                });
            }
        }
    }
    let phase_of = |job: &Job| {
        let target = &job.target;
        let Target::Body { worldline, .. } = target else { return Ok(None) };
        let time = &job.time;
        let first = time[0];
        let epoch = |seconds: f64| Epoch::<Utc>::new(job.mjd, seconds);
        // who transmits: from the round-trip light time at the first row, as for the Doppler table
        let at = point_at(worldline.as_ref(), &ctx.terrestrial(&geocenter), epoch(first).to_tt())?;
        let down = at.leg.map_or(0.0, |l| l.total);
        let (mut turns, mut phase) = (0.0, vec![0.0]);
        for row in time.windows(2) {
            let dt = row[1] - row[0];
            let middle = epoch(row[0]).shift(0.5 * dt);
            let Some((_, d)) = predict(ctx, link, &uplinks, &geocenter, target, down, middle, Some(dt))? else {
                return Ok(None);
            };
            turns += (reference - d.vacuum) * dt;
            phase.push(std::f64::consts::TAU * turns);
        }
        let at_start = phase[job.start];
        Ok(Some(phase.into_iter().map(|p| p - at_start).collect::<Vec<f64>>()))
    };
    let phases: Vec<Option<Vec<f64>>> = jobs.par_iter().map(phase_of).collect::<Result<_>>()?;
    let mut without = Vec::new();
    for table in tables.iter_mut() {
        for block in &mut table.scans {
            let job = job_of(&jobs, block).expect("one job per scan and source");
            match &phases[job] {
                Some(phase) => {
                    let n = block.len();
                    block.phase.copy_from_slice(&phase[..n]);
                }
                // a far-field source: nothing to do, nothing to say
                None if !jobs[job].target.is_near_field() => {}
                None => {
                    block.phase.fill(0.0);
                    let label = match block.scan.is_empty() {
                        true => format!("{} ({})", block.epoch(0), block.source),
                        false => format!("{} ({})", block.scan, block.source),
                    };
                    if !without.contains(&label) {
                        without.push(label);
                    }
                }
            }
        }
    }
    Ok(without)
}

/// The rows of an SFXC delay table as an Arrow table, whoever wrote the file: the key columns of
/// every product (`mjd`, `sec`: the UTC of the time tag; `scan`, empty in the legacy layout;
/// `station`; `source`), then `u`, `v`, `w` [m], `delay` [s], `phase` [rad] and `amplitude`.
/// [`PRODUCT_KEY`] names the station and the header flavor.
pub fn del_rows(table: &DelTable) -> Result<RecordBatch> {
    for block in &table.scans {
        block.validate_rows()?;
    }
    let rows = || table.scans.iter().flat_map(|scan| (0..scan.len()).map(move |i| (scan, i)));
    let text =
        |f: fn(&DelScan) -> &str| -> ArrayRef { Arc::new(StringArray::from_iter_values(rows().map(|r| f(r.0)))) };
    let mut columns: Vec<(Field, ArrayRef)> = vec![
        (
            Field::new("mjd", DataType::Int32, false),
            Arc::new(Int32Array::from_iter_values(rows().map(|(scan, i)| scan.epoch(i).day()))),
        ),
        (
            Field::new("sec", DataType::Float64, false),
            Arc::new(Float64Array::from_iter_values(rows().map(|(scan, i)| scan.epoch(i).sec()))),
        ),
        (Field::new("scan", DataType::Utf8, false), text(|scan| &scan.scan)),
        (
            Field::new("station", DataType::Utf8, false),
            Arc::new(StringArray::from_iter_values(rows().map(|_| table.station.as_str()))),
        ),
        (Field::new("source", DataType::Utf8, false), text(|scan| &scan.source)),
    ];
    let value = |name: &str, of: fn(&DelScan) -> &Vec<f64>| -> (Field, ArrayRef) {
        let column = Float64Array::from_iter_values(rows().map(|(scan, i)| of(scan)[i]));
        (Field::new(name, DataType::Float64, false), Arc::new(column))
    };
    columns.extend([
        value("u", |s| &s.u),
        value("v", |s| &s.v),
        value("w", |s| &s.w),
        value("delay", |s| &s.delay),
        value("phase", |s| &s.phase),
        value("amplitude", |s| &s.amplitude),
    ]);
    let (fields, arrays): (Vec<Field>, Vec<ArrayRef>) = columns.into_iter().unzip();
    let product = format!("SFXC delay table of {}, {:?}", table.station, table.format);
    RecordBatch::try_new(Arc::new(Schema::new_with_metadata(fields, [(PRODUCT_KEY, product)])), arrays)
        .map_err(|e| Error::Other(format!("arrow: {e}")))
}

/// `dir/name` for a file named after input text (the experiment name and the station codes of a
/// VEX file): `name` must be one plain path component, or the file would land outside `dir`.
pub fn file_in(dir: &Path, name: &str) -> Result<PathBuf> {
    if Path::new(name).file_name() != Some(name.as_ref()) {
        return Err(Error::parse(
            format!("file name {name:?}"),
            format!(
                "a path separator in the experiment name or the station code it is made of would put the file \
                 outside {}. Rename it (VEX: exper_name, the $STATION def)",
                dir.display()
            ),
        ));
    }
    Ok(dir.join(name))
}

/// Write `<experiment>_<St>.del` for every station of a [`delays`] table into `dir`; returns the
/// paths. `dispersive` as for [`del_tables`] ([`Dispersive::of`] gives the choice that goes with
/// a configuration); `legacy_negate_phase` is `[legacy] del_negate_phase` (defect
/// `del-negate-phase`).
pub fn write_del(
    dir: impl AsRef<Path>,
    experiment: &str,
    delays: &RecordBatch,
    format: DelFormat,
    dispersive: Dispersive,
    legacy_negate_phase: bool,
) -> Result<Vec<PathBuf>> {
    std::fs::create_dir_all(&dir)?;
    let mut paths = Vec::new();
    for table in del_tables(delays, format, dispersive)? {
        let path = file_in(dir.as_ref(), &format!("{experiment}_{}.del", table.station))?;
        std::fs::write(&path, table.to_bytes(legacy_negate_phase)?)?;
        paths.push(path);
    }
    Ok(paths)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A file named after VEX text stays in the directory it was meant for. Regression:
    /// `exper_name = ../review;` put the SFXC tables and their record beside the directory.
    #[test]
    fn file_names_from_input_stay_in_the_directory() {
        let dir = Path::new("out");
        assert_eq!(file_in(dir, "GR035_Hh.del").unwrap(), dir.join("GR035_Hh.del"));
        for name in ["../review_Hh.del", "/x_Hh.del", "a/b_Hh.del", "GR035_/.del", ".."] {
            assert!(file_in(dir, name).is_err(), "{name}");
        }
    }

    /// A file with several row groups (a table beyond a million rows has them) reads back as one batch.
    #[test]
    fn parquet_row_groups_read_as_one_batch() {
        let values: Float64Array = (0..10).map(|i| Some(i as f64)).collect();
        let schema = Arc::new(Schema::new(vec![Field::new("x", DataType::Float64, true)]));
        let table = RecordBatch::try_new(schema, vec![Arc::new(values) as ArrayRef]).unwrap();
        let provenance = Provenance { doppio_version: "test".into(), ..Default::default() };
        let json = serde_json::to_string(&provenance).unwrap();
        let props = WriterProperties::builder()
            .set_max_row_group_row_count(Some(3))
            .set_key_value_metadata(Some(vec![KeyValue::new(KEY_PROVENANCE.to_string(), json)]))
            .build();
        let path = std::env::temp_dir().join(format!("doppio-row-groups-{}.parquet", std::process::id()));
        let mut writer = ArrowWriter::try_new(File::create(&path).unwrap(), table.schema(), Some(props)).unwrap();
        writer.write(&table).unwrap();
        assert_eq!(writer.close().unwrap().row_groups().len(), 4);
        let read = read_parquet(&path);
        std::fs::remove_file(&path).unwrap();
        assert_eq!(read.unwrap(), (table, provenance));
        // a Parquet file from elsewhere has no provenance: an error that says so
        assert!(read_parquet(std::env::temp_dir().join("doppio-no-such-file.parquet")).is_err());
    }
}
