//! `doppio info`: look up a station, a source, a body, what a VEX file contains, or what an SFXC
//! delay table holds and how it differs from another one.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use clap::Subcommand;
use doppio::doppio_core::{Body, Epoch, Error, Utc};
use doppio::doppio_io::text::{format_dec_vex, format_ra_vex};
use doppio::doppio_io::{DelFormat, DelScan, DelTable};
use doppio::doppio_station::station::{Station, YEAR};
use doppio::doppio_station::{Source, SourceCatalog};
use doppio::{Context, Target};
use serde_json::json;

use crate::output::{self, stamp};
use crate::{Global, products, usage};

const DEG: f64 = 180.0 / std::f64::consts::PI;
const AU: f64 = 149_597_870_700.0;

#[derive(Subcommand)]
pub enum Info {
    /// A station as a run would use it (coordinates, mount, loading), or the whole catalogue
    #[command(after_help = "\
Examples:
  doppio info station                       the catalogue: name, code, position, mount
  doppio info station Hh                    by code, name or alias
  doppio info station ONSALA60 --epoch 2013-12-29 --json
  doppio info station WARK --config job.toml     with the aliases and overrides of a configuration")]
    Station {
        /// Name, alias or two-letter code [default: list every station]
        name: Option<String>,
        /// Epoch (UTC) of the coordinates [default: now]
        #[arg(long, value_name = "UTC", value_parser = epoch)]
        epoch: Option<Epoch<Utc>>,
    },
    /// A radio source of ICRF3 (S/X), or the whole catalogue
    #[command(after_help = "\
Examples:
  doppio info source 3C273B
  doppio info source J1229+0203 --json
  doppio info source | grep 1226")]
    Source {
        /// ICRF designation, IERS name or common name [default: list every source]
        name: Option<String>,
    },
    /// Where a solar-system body or a spacecraft is at an epoch
    #[command(after_help = "\
Examples:
  doppio info body mars --epoch 2013-12-29T02:00:00
  doppio info body mex --spacecraft mex --epoch 2013-12-29T07:09:00 --json
  doppio info body 599                      Jupiter, by NAIF id, now

Needs the planetary ephemeris, leap seconds and EOP in the data store (`doppio data fetch core`).")]
    Body {
        /// sun, moon, a planet, phobos, deimos, a NAIF id, or a configured spacecraft
        name: String,
        /// Epoch (UTC) [default: now]
        #[arg(long, value_name = "UTC", value_parser = epoch)]
        epoch: Option<Epoch<Utc>>,
    },
    /// What a VEX file contains: time span, stations, sources, modes, scans
    #[command(after_help = "\
Examples:
  doppio info experiment gr035.vix
  doppio info experiment gr035.vix --scans         every scan with its start, sources and stations
  doppio info experiment gr035.vix --json | jq '.stations[] | select(.in_catalogue | not)'")]
    Experiment {
        /// VEX file
        vex: PathBuf,
        /// List every scan
        #[arg(long)]
        scans: bool,
    },
    /// What an SFXC delay table (.del) holds, and how it differs from another or from doppio's own
    #[command(after_help = "\
Examples:
  doppio info del GR035_Hh.del                  header, scans, span, step, range of every column
  doppio info del GR035_Hh.del --scans          every scan block with its start and rows
  doppio info del theirs/GR035_Hh.del del/GR035_Hh.del     two tables, scan by scan
  doppio info del theirs/GR035_Hh.del --vex gr035.vix --spacecraft mex --near-field 'M36*'

With OTHER or --vex the rows of every scan and source are paired by time tag, and FILE minus
the other table is summarised: rms and largest difference of delay, u, v, w and phase, and the
number of time tags only one of the two has. --vex computes the other table as `doppio sfxc`
writes it, for the station, the scans, the header flavour and the step of FILE.")]
    Del {
        /// Delay table of one station
        file: PathBuf,
        /// A second delay table: FILE is compared with it
        #[arg(conflicts_with = "vex")]
        other: Option<PathBuf>,
        /// VEX file of the experiment: FILE is compared with the table doppio computes
        #[arg(long, value_name = "VEX")]
        vex: Option<PathBuf>,
        /// With --vex: the VEX sources that are a spacecraft, as for `doppio sfxc`
        #[arg(long, value_delimiter = ',', value_name = "PATTERN[=TARGET]", requires = "vex")]
        near_field: Vec<String>,
        /// With --vex: ionosphere and solar plasma in the computed delays, as for `doppio sfxc`
        #[arg(long, value_enum, value_name = "off|group|phase", requires = "vex")]
        ionosphere: Option<products::Ionosphere>,
        /// List every scan block
        #[arg(long)]
        scans: bool,
    },
}

fn epoch(text: &str) -> Result<Epoch<Utc>, String> {
    Epoch::parse(text).map_err(|e| format!("{e} (expected e.g. 2013-12-29T07:09:00)"))
}

fn now() -> Epoch<Utc> {
    Epoch::new(40_587, SystemTime::now().duration_since(UNIX_EPOCH).map_or(0.0, |d| d.as_secs() as f64))
}

/// "Not in the catalogue", with the names that contain the query or are contained in it.
// ponytail: substring match on canonical names only, no edit distance, no aliases.
fn unknown<'a>(what: &str, query: &str, names: impl Iterator<Item = &'a str>) -> anyhow::Error {
    let q = query.to_ascii_uppercase();
    let close: Vec<&str> =
        names.filter(|n| n.to_ascii_uppercase().contains(&q) || q.contains(&n.to_ascii_uppercase())).take(8).collect();
    let similar = if close.is_empty() { String::new() } else { format!("; similar names: {}", close.join(", ")) };
    Error::Missing(format!("{what} {query:?} in the catalogue{similar}")).into()
}

fn station_json(st: &Station, t: Epoch<Utc>) -> serde_json::Value {
    let state = st.itrs_state(t.to_tt());
    let geodetic = st.geodetic(t.to_tt()).ok();
    json!({
        "name": st.name, "code": st.code, "aliases": st.aliases, "domes": st.domes, "cdp": st.cdp,
        "coordinates": st.provenance, "epoch": stamp(t),
        "position_m": state.as_ref().ok().map(|s| [s.pos.x, s.pos.y, s.pos.z]),
        "velocity_m_per_s": state.as_ref().ok().map(|s| [s.vel.x, s.vel.y, s.vel.z]),
        "lon_rad": geodetic.map(|g| g.lon), "lat_rad": geodetic.map(|g| g.lat), "height_m": geodetic.map(|g| g.height),
        "solutions": st.solutions.len(), "post_seismic_models": st.psd.len(),
        "mount": st.mount.map(|m| format!("{m:?}")), "axis_offset_m": st.axis_offset,
        "thermal_deformation": st.thermal.is_some(), "gravitational_deformation": st.gravity.is_some(),
        "ocean_loading": st.ocean_loading.is_some(),
    })
}

fn station(global: &Global, name: Option<&str>, t: Epoch<Utc>) -> anyhow::Result<u8> {
    let catalogue = doppio::station_catalogue(&global.config()?)?;
    let mut out = output::stdout();
    let yes = |b: bool| if b { "yes" } else { "no" };
    let Some(name) = name else {
        if global.json {
            let all: Vec<_> = catalogue.stations().iter().map(|st| station_json(st, t)).collect();
            writeln!(out, "{}", serde_json::to_string_pretty(&all)?)?;
            return Ok(0);
        }
        let rows: Vec<Vec<String>> = catalogue
            .stations()
            .iter()
            .map(|st| {
                let g = st.geodetic(t.to_tt()).ok();
                let angle = |x: Option<f64>| x.map_or("-".into(), |x| format!("{:.5}", x * DEG));
                vec![
                    st.name.clone(),
                    st.code.clone().unwrap_or("-".into()),
                    angle(g.map(|g| g.lon)),
                    angle(g.map(|g| g.lat)),
                    g.map_or("-".into(), |g| format!("{:.1}", g.height)),
                    st.mount.map_or("-".into(), |m| format!("{m:?}")),
                    st.axis_offset.map_or("-".into(), |a| format!("{a:.4}")),
                    yes(st.ocean_loading.is_some()).into(),
                ]
            })
            .collect();
        let header = ["name", "code", "lon[deg]", "lat[deg]", "height[m]", "mount", "axis[m]", "ocean loading"];
        output::table(&mut out, &header, &rows)?;
        writeln!(out, "\n{} stations at {}; `-` = no coordinates valid then, or not known", rows.len(), stamp(t))?;
        return Ok(0);
    };
    let st = catalogue
        .get(name)
        .map_err(|_| unknown("station", name, catalogue.stations().iter().map(|s| s.name.as_str())))?;
    if global.json {
        writeln!(out, "{}", serde_json::to_string_pretty(&station_json(st, t))?)?;
        return Ok(0);
    }
    let ids = [("code", &st.code), ("DOMES", &st.domes), ("CDP", &st.cdp)];
    let ids: Vec<String> = ids.iter().filter_map(|(k, v)| Some(format!("{k} {}", v.as_ref()?))).collect();
    writeln!(out, "{}  {}", st.name, ids.join("  "))?;
    if !st.aliases.is_empty() {
        writeln!(out, "  aliases      {}", st.aliases.join(", "))?;
    }
    writeln!(out, "  coordinates  {}", st.provenance)?;
    match (st.itrs_state(t.to_tt()), st.geodetic(t.to_tt())) {
        (Ok(s), Ok(g)) => {
            let mm_yr = |v: f64| v * YEAR * 1e3;
            writeln!(out, "  epoch        {} UTC", stamp(t))?;
            writeln!(out, "  position     {:.4} {:.4} {:.4} m (ITRS)", s.pos.x, s.pos.y, s.pos.z)?;
            writeln!(out, "  velocity     {:.2} {:.2} {:.2} mm/yr", mm_yr(s.vel.x), mm_yr(s.vel.y), mm_yr(s.vel.z))?;
            let (lon, lat) = (g.lon * DEG, g.lat * DEG);
            writeln!(out, "  geodetic     lon {lon:.6} deg, lat {lat:.6} deg, height {:.2} m (GRS80)", g.height)?;
        }
        (Err(e), _) | (_, Err(e)) => writeln!(out, "  position     none at {}: {e}", stamp(t))?,
    }
    writeln!(out, "  solutions    position solutions {}, post-seismic models {}", st.solutions.len(), st.psd.len())?;
    match (st.mount, st.axis_offset) {
        (Some(m), Some(a)) => writeln!(out, "  mount        {m:?}, axis offset {a:.4} m")?,
        _ => writeln!(out, "  mount        not known: no axis-offset and no thermal term for this station")?,
    }
    writeln!(
        out,
        "  models       ocean loading {}, thermal deformation {}, gravitational deformation {}",
        yes(st.ocean_loading.is_some()),
        yes(st.thermal.is_some()),
        yes(st.gravity.is_some())
    )?;
    Ok(0)
}

fn source(global: &Global, name: Option<&str>) -> anyhow::Result<u8> {
    let catalogue = SourceCatalog::icrf3()?;
    let mut out = output::stdout();
    let value = |s: &Source| json!({ "name": s.name, "iers": s.iers, "ra_rad": s.ra, "dec_rad": s.dec, "defining": s.defining });
    let Some(name) = name else {
        if global.json {
            let all: Vec<_> = catalogue.sources().iter().map(value).collect();
            writeln!(out, "{}", serde_json::to_string(&all)?)?;
            return Ok(0);
        }
        let rows: Vec<Vec<String>> = catalogue
            .sources()
            .iter()
            .map(|s| {
                let defining = if s.defining { "defining" } else { "" };
                vec![s.name.clone(), s.iers.clone(), format_ra_vex(s.ra, 6), format_dec_vex(s.dec, 5), defining.into()]
            })
            .collect();
        output::table(&mut out, &["ICRF", "IERS", "ra", "dec", ""], &rows)?;
        writeln!(out, "\n{} sources of ICRF3 (S/X)", rows.len())?;
        return Ok(0);
    };
    let s = catalogue.get(name).map_err(|e| match e {
        Error::Missing(_) => {
            unknown("source", name, catalogue.sources().iter().flat_map(|s| [s.name.as_str(), s.iers.as_str()]))
        }
        ambiguous => ambiguous.into(),
    })?;
    if global.json {
        writeln!(out, "{}", serde_json::to_string_pretty(&value(s))?)?;
        return Ok(0);
    }
    writeln!(out, "{}  IERS {}  ICRF3 S/X{}", s.name, s.iers, if s.defining { ", defining source" } else { "" })?;
    writeln!(out, "  ra   {}   ({:.12} rad)", format_ra_vex(s.ra, 7), s.ra)?;
    writeln!(out, "  dec  {}   ({:.12} rad)", format_dec_vex(s.dec, 6), s.dec)?;
    Ok(0)
}

fn body(global: &Global, name: &str, t: Epoch<Utc>) -> anyhow::Result<u8> {
    // an ephemeris lookup needs no troposphere or ionosphere products
    let config = products::without_media(global.config()?, true);
    let ctx = Context::new(config, t, t)?;
    let Target::Body { name: resolved, worldline } = ctx.target(name)? else {
        return Err(usage(format!("{name} is a radio source, not a body: `doppio info source {name}`")));
    };
    let tdb = ctx.ephemeris().tdb(t.to_tt());
    let state = worldline.state(tdb)?;
    let earth = ctx.ephemeris().state(Body::EARTH, tdb)?;
    let distance = (state.pos - earth.pos).norm();
    let p = ctx.pointing(&ctx.geocentre(), &Target::body(&resolved, worldline), t, false)?;
    let ephemeris = ctx.provenance().ephemeris;
    let mut out = output::stdout();
    if global.json {
        let value = json!({
            "name": resolved, "epoch": stamp(t), "ephemeris": ephemeris,
            "bcrs_position_m": [state.pos.x, state.pos.y, state.pos.z],
            "bcrs_velocity_m_per_s": [state.vel.x, state.vel.y, state.vel.z],
            "ra_rad": p.ra, "dec_rad": p.dec, "distance_m": distance, "light_time_s": p.light_time,
        });
        writeln!(out, "{}", serde_json::to_string_pretty(&value)?)?;
        return Ok(0);
    }
    writeln!(out, "{resolved} at {} UTC, ephemeris {ephemeris}", stamp(t))?;
    if resolved.ends_with("barycenter") && !name.to_ascii_lowercase().contains("bary") && name.parse::<i32>().is_err() {
        writeln!(out, "  ({ephemeris} has no centre of {name}: this is its system barycentre)")?;
    }
    writeln!(out, "  BCRS position    {:.3} {:.3} {:.3} m", state.pos.x, state.pos.y, state.pos.z)?;
    writeln!(out, "  BCRS velocity    {:.6} {:.6} {:.6} m/s", state.vel.x, state.vel.y, state.vel.z)?;
    writeln!(
        out,
        "  from geocentre   ra {}, dec {} (astrometric, ICRS)",
        format_ra_vex(p.ra, 4),
        format_dec_vex(p.dec, 3)
    )?;
    writeln!(
        out,
        "  distance         {distance:.0} m = {:.9} au (geometric), light time {:.6} s",
        distance / AU,
        p.light_time.unwrap_or(f64::NAN)
    )?;
    Ok(0)
}

fn experiment(global: &Global, vex: &std::path::Path, list_scans: bool) -> anyhow::Result<u8> {
    let exp = products::read_vex(vex)?;
    let catalogue = doppio::station_catalogue(&global.config()?)?;
    let (t0, t1) = doppio::experiment_span(&exp)?;
    let scans_of_station = |code: &str| exp.scans.iter().filter(|s| s.stations.iter().any(|x| x.code == code)).count();
    let scans_of_source = |name: &str| exp.scans.iter().filter(|s| s.sources.iter().any(|x| x == name)).count();
    let duration = |s: &doppio::doppio_io::experiment::Scan| s.stations.iter().map(|x| x.data_stop).fold(0.0, f64::max);
    let mut out = output::stdout();
    if global.json {
        let stations: Vec<_> = exp
            .stations
            .iter()
            .map(|s| {
                let clock = s.clock(t0);
                json!({
                    "code": s.code, "site": s.site_name, "in_catalogue": catalogue.contains(&s.site_name),
                    "scans": scans_of_station(&s.code),
                    "clock_offset_s": clock.map(|c| c.offset), "clock_rate": clock.map(|c| c.rate),
                })
            })
            .collect();
        let sources: Vec<_> = exp
            .sources
            .iter()
            .map(|s| json!({ "name": s.name, "ra_rad": s.ra, "dec_rad": s.dec, "type": s.source_type, "scans": scans_of_source(&s.name) }))
            .collect();
        let modes: Vec<_> = exp
            .modes
            .iter()
            .map(|m| {
                let hz: Vec<f64> = m.setups.iter().flat_map(|f| &f.channels).map(|c| c.sky_freq).collect();
                json!({ "name": m.name, "channels": hz.len(), "sky_frequencies_hz": hz })
            })
            .collect();
        let scans: Vec<_> = exp
            .scans
            .iter()
            .map(|s| {
                let codes: Vec<&str> = s.stations.iter().map(|x| x.code.as_str()).collect();
                json!({ "name": s.name, "start": stamp(s.start), "seconds": duration(s), "mode": s.mode, "sources": s.sources, "stations": codes })
            })
            .collect();
        let value = json!({
            "name": exp.name, "description": exp.description, "start": stamp(t0), "stop": stamp(t1),
            "stations": stations, "sources": sources, "modes": modes, "scans": scans,
        });
        writeln!(out, "{}", serde_json::to_string_pretty(&value)?)?;
        return Ok(0);
    }
    writeln!(out, "{}  {}", exp.name, exp.description.as_deref().unwrap_or(""))?;
    writeln!(out, "  span   {} .. {} UTC ({:.2} h)", stamp(t0), stamp(t1), t1.since(t0) / 3600.0)?;
    let (first, last) = (&exp.scans[0].name, &exp.scans[exp.scans.len() - 1].name);
    writeln!(out, "  scans  {} ({first} .. {last})\n", exp.scans.len())?;
    let rows: Vec<Vec<String>> = exp
        .stations
        .iter()
        .map(|s| {
            let known = if catalogue.contains(&s.site_name) { "catalogue" } else { "VEX file (not in the catalogue)" };
            let clock = s.clock(t0).map_or("-".into(), |c| format!("{:.3}", c.offset * 1e6));
            vec![s.code.clone(), s.site_name.clone(), known.into(), scans_of_station(&s.code).to_string(), clock]
        })
        .collect();
    output::table(&mut out, &["station", "site", "coordinates from", "scans", "clock[us]"], &rows)?;
    let rows: Vec<Vec<String>> = exp
        .sources
        .iter()
        .map(|s| {
            let kind = s.source_type.clone().unwrap_or("-".into());
            vec![
                s.name.clone(),
                format_ra_vex(s.ra, 4),
                format_dec_vex(s.dec, 3),
                kind,
                scans_of_source(&s.name).to_string(),
            ]
        })
        .collect();
    writeln!(out)?;
    output::table(&mut out, &["source", "ra", "dec", "type", "scans"], &rows)?;
    let rows: Vec<Vec<String>> = exp
        .modes
        .iter()
        .map(|m| {
            let mhz = || m.setups.iter().flat_map(|f| &f.channels).map(|c| c.sky_freq / 1e6);
            let (low, high) = (mhz().fold(f64::INFINITY, f64::min), mhz().fold(f64::NEG_INFINITY, f64::max));
            vec![m.name.clone(), mhz().count().to_string(), format!("{low:.2}"), format!("{high:.2}")]
        })
        .collect();
    writeln!(out)?;
    output::table(&mut out, &["mode", "channels", "lowest[MHz]", "highest[MHz]"], &rows)?;
    if list_scans {
        let rows: Vec<Vec<String>> = exp
            .scans
            .iter()
            .map(|s| {
                let codes: Vec<&str> = s.stations.iter().map(|x| x.code.as_str()).collect();
                vec![
                    s.name.clone(),
                    stamp(s.start),
                    format!("{:.0}", duration(s)),
                    s.sources.join(","),
                    codes.join(","),
                ]
            })
            .collect();
        writeln!(out)?;
        output::table(&mut out, &["scan", "start", "seconds", "sources", "stations"], &rows)?;
    }
    Ok(0)
}

fn read_del(path: &Path) -> anyhow::Result<DelTable> {
    let bytes =
        std::fs::read(path).map_err(|e| usage(format!("cannot read the delay table {}: {e}", path.display())))?;
    DelTable::parse(&bytes).map_err(|e| anyhow::Error::new(e).context(format!("delay table {}", path.display())))
}

/// The steps [s] between consecutive time tags of a scan: smallest, median, largest; `None` when
/// no scan has two rows.
fn steps(table: &DelTable) -> Option<[f64; 3]> {
    let mut steps: Vec<f64> = table.scans.iter().flat_map(|s| s.time.windows(2).map(|w| w[1] - w[0])).collect();
    steps.sort_by(f64::total_cmp);
    Some([*steps.first()?, steps[steps.len() / 2], *steps.last()?])
}

/// A step to the microsecond: the tags of some writers carry rounding of that size.
fn microseconds(step: f64) -> f64 {
    (step * 1e6).round() / 1e6
}

/// One of the value columns of a scan block.
type Column = fn(&DelScan) -> &Vec<f64>;

/// What a delay table holds: header, scans and phase centres, span, step, range of every column.
fn del_summary(global: &Global, path: &Path, table: &DelTable, list_scans: bool) -> anyhow::Result<u8> {
    let (flavour, padding) = match table.format {
        DelFormat::Legacy => ("legacy", 0),
        DelFormat::V0 => ("v0", 0),
        DelFormat::V1 { n_padding } => ("v1", n_padding),
    };
    let distinct = |name: fn(&DelScan) -> &str| {
        let mut names: Vec<&str> = table.scans.iter().map(name).collect();
        names.sort_unstable();
        names.dedup();
        names
    };
    let (scans, sources) = (distinct(|s| &s.scan), distinct(|s| &s.source));
    let rows: usize = table.scans.iter().map(DelScan::len).sum();
    // the blocks are in time order in every file seen, but nothing in the layout says so
    let filled = || table.scans.iter().filter(|s| !s.is_empty());
    let first = filled().map(|s| s.epoch(0)).min_by(|a, b| a.partial_cmp(b).unwrap());
    let last = filled().map(|s| s.epoch(s.len() - 1)).max_by(|a, b| a.partial_cmp(b).unwrap());
    let columns: [(&str, Column); 6] = [
        ("u[m]", |s| &s.u),
        ("v[m]", |s| &s.v),
        ("w[m]", |s| &s.w),
        ("delay[s]", |s| &s.delay),
        ("phase[rad]", |s| &s.phase),
        ("amplitude", |s| &s.amplitude),
    ];
    let range = |of: Column| {
        let values = || table.scans.iter().flat_map(|s| of(s).iter().copied());
        values().min_by(f64::total_cmp).zip(values().max_by(f64::total_cmp))
    };
    let mut out = output::stdout();
    if global.json {
        let blocks: Vec<_> = table
            .scans
            .iter()
            .map(|s| {
                let start = (!s.is_empty()).then(|| stamp(s.epoch(0)));
                json!({ "scan": s.scan, "source": s.source, "start": start, "rows": s.len() })
            })
            .collect();
        let ranges: serde_json::Map<String, serde_json::Value> = columns
            .iter()
            .map(|(name, of)| (name.split('[').next().unwrap().to_string(), json!(range(*of).map(|(a, b)| [a, b]))))
            .collect();
        let value = json!({
            "file": path, "station": table.station, "format": flavour, "padding_s": padding,
            "scans": (table.format != DelFormat::Legacy).then_some(scans.len()), "sources": sources, "rows": rows,
            "start": first.map(stamp), "stop": last.map(stamp), "step_s": steps(table),
            "columns": ranges, "blocks": blocks,
        });
        writeln!(out, "{}", serde_json::to_string_pretty(&value)?)?;
        return Ok(0);
    }
    let layout = match table.format {
        DelFormat::Legacy => "pypride's layout (3-byte header, no scan names)".to_string(),
        DelFormat::V0 => "version 0 (scan names, no padding rows)".to_string(),
        DelFormat::V1 { n_padding } => {
            format!("version 1 (scan names, {n_padding} s of padding rows around every scan)")
        }
    };
    writeln!(out, "{}  station {}, {layout}", path.display(), table.station)?;
    let named = if table.format == DelFormat::Legacy { String::new() } else { format!("{} scans, ", scans.len()) };
    writeln!(out, "  blocks  {} ({named}{} sources), {rows} rows", table.scans.len(), sources.len())?;
    if let (Some(first), Some(last)) = (first, last) {
        let step = match steps(table).map(|s| s.map(microseconds)) {
            Some([a, median, b]) if a == b => format!(", a row every {median} s"),
            Some([a, median, b]) => format!(", a row every {median} s (median; {a} to {b} s)"),
            None => String::new(),
        };
        writeln!(out, "  span    {} .. {} UTC{step}", stamp(first), stamp(last))?;
    }
    let cells: Vec<Vec<String>> = columns
        .iter()
        .filter_map(|(name, of)| range(*of).map(|(a, b)| vec![format!("  {name}"), a.to_string(), b.to_string()]))
        .collect();
    writeln!(out)?;
    output::table(&mut out, &["  column", "smallest", "largest"], &cells)?;
    if list_scans {
        let cells: Vec<Vec<String>> = table
            .scans
            .iter()
            .map(|s| {
                let start = if s.is_empty() { "-".into() } else { stamp(s.epoch(0)) };
                let seconds = s.time.last().zip(s.time.first()).map_or("-".into(), |(b, a)| format!("{}", b - a));
                vec![s.scan.clone(), s.source.clone(), start, seconds, s.len().to_string()]
            })
            .collect();
        writeln!(out)?;
        output::table(&mut out, &["scan", "source", "start", "seconds", "rows"], &cells)?;
    }
    Ok(0)
}

/// One scan and source of two delay tables: the rows that share a time tag, and the rest.
struct Difference {
    scan: String,
    source: String,
    /// Time tags that both tables have.
    rows: usize,
    /// Time tags that only the first, only the second table has.
    only: [usize; 2],
    /// Of first minus second over the shared tags: delay [s], u, v, w [m], phase [rad].
    rms: [f64; 5],
    max: [f64; 5],
}

/// Two delay tables, block by block. A block of the second belongs to a block of the first when
/// their scan names agree where available, they have the same source and their spans overlap
/// (the pypride layout has no scan names and padding rows move the first tag).
/// Rows pair up when their time tags agree to 1 us.
/// Blocks that only one table has come out with no shared rows.
fn differences(first: &DelTable, second: &DelTable) -> anyhow::Result<Vec<Difference>> {
    // seconds from 0 h of one day for both tables: whole seconds stay exact
    let day = first.scans.iter().chain(&second.scans).map(|s| s.mjd).min().unwrap_or(0);
    let tags = |s: &DelScan| -> Vec<f64> {
        let offset = (f64::from(s.mjd) - f64::from(day)) * 86_400.0;
        s.time.iter().map(|t| offset + t).collect()
    };
    let five = |s: &DelScan, i: usize| [s.delay[i], s.u[i], s.v[i], s.w[i], s.phase[i]];
    const TOLERANCE: f64 = 1e-6;
    let ours: Vec<_> = first.scans.iter().map(tags).collect();
    let theirs: Vec<_> = second.scans.iter().map(tags).collect();
    let mut partners = vec![None; first.scans.len()];
    let mut taken = vec![false; second.scans.len()];
    // Adjacent scans on one source can share several padding rows. Reserve the matching
    // starts before a missing scan can take its neighbour, even with no scan names.
    let padding = |t: &DelTable| match t.format {
        DelFormat::V1 { n_padding } => f64::from(n_padding),
        _ => 0.0,
    };
    for exact_start in [true, false] {
        let mut reserved = taken.clone();
        for (i, a) in first.scans.iter().enumerate() {
            if partners[i].is_some() || a.is_empty() {
                continue;
            }
            let ta = &ours[i];
            let mut candidates = second.scans.iter().enumerate().filter(|(k, b)| {
                if taken[*k] || b.source != a.source || b.is_empty() {
                    return false;
                }
                if !a.scan.is_empty() && !b.scan.is_empty() && a.scan != b.scan {
                    return false;
                }
                let tb = &theirs[*k];
                let delta = ((ta[0] + padding(first)) - (tb[0] + padding(second))).abs();
                let overlap = ta[ta.len() - 1].min(tb[tb.len() - 1]) - ta[0].max(tb[0]);
                overlap >= -TOLERANCE && (!exact_start || delta <= TOLERANCE)
            });
            let Some((k, _)) = candidates.next() else { continue };
            // Check in both directions. Choosing by file order can silently mix two scans.
            if reserved[k] || candidates.next().is_some() {
                return Err(usage(format!(
                    "ambiguous delay blocks for {} at {}: compare tables with distinct scan names or matching starts",
                    a.source,
                    a.epoch(0)
                )));
            }
            reserved[k] = true;
            partners[i] = Some(k);
        }
        taken = reserved;
    }
    let mut out = Vec::new();
    for ((a, ta), partner) in first.scans.iter().zip(ours).zip(partners) {
        let mut d = Difference {
            scan: a.scan.clone(),
            source: a.source.clone(),
            rows: 0,
            only: [a.len(), 0],
            rms: [f64::NAN; 5],
            max: [f64::NAN; 5],
        };
        if let Some(k) = partner {
            let b = &second.scans[k];
            // (the legacy layout has no scan name: take the other table's)
            d.scan = if a.scan.is_empty() { b.scan.clone() } else { d.scan };
            let (tb, mut i, mut j) = (&theirs[k], 0, 0);
            let (mut squares, mut largest) = ([0.0f64; 5], [0.0f64; 5]);
            while i < ta.len() && j < tb.len() {
                if (ta[i] - tb[j]).abs() <= TOLERANCE {
                    let (x, y) = (five(a, i), five(b, j));
                    for c in 0..5 {
                        squares[c] += (x[c] - y[c]).powi(2);
                        largest[c] = largest[c].max((x[c] - y[c]).abs());
                    }
                    (d.rows, i, j) = (d.rows + 1, i + 1, j + 1);
                } else if ta[i] < tb[j] {
                    i += 1;
                } else {
                    j += 1;
                }
            }
            d.only = [ta.len() - d.rows, tb.len() - d.rows];
            if d.rows > 0 {
                (d.rms, d.max) = (squares.map(|s| (s / d.rows as f64).sqrt()), largest);
            }
        }
        out.push(d);
    }
    for (b, _) in second.scans.iter().zip(&taken).filter(|(_, taken)| !**taken) {
        out.push(Difference {
            scan: b.scan.clone(),
            source: b.source.clone(),
            rows: 0,
            only: [0, b.len()],
            rms: [f64::NAN; 5],
            max: [f64::NAN; 5],
        });
    }
    Ok(out)
}

/// The table doppio computes for the station of `table` on its grid, as `doppio sfxc` writes it:
/// the scans the table names (every scan of the station where the layout has no scan names), its
/// header flavour and its step.
fn computed(
    global: &Global,
    table: &DelTable,
    vex: &Path,
    near_field: &[String],
    ionosphere: Option<products::Ionosphere>,
) -> anyhow::Result<DelTable> {
    let mut exp = products::read_vex(vex)?;
    if table.format != DelFormat::Legacy {
        exp.scans.retain(|s| table.scans.iter().any(|block| block.scan == s.name));
    }
    if exp.scans.is_empty() {
        return Err(usage(format!(
            "none of the scans of the delay table is in {}: is it the schedule of this experiment?",
            vex.display()
        )));
    }
    let config = global.config()?;
    // version 1 is on a 1 s grid by definition; the others say their step themselves
    let step = if matches!(table.format, DelFormat::V1 { .. }) { None } else { steps(table) };
    let select = products::Select {
        stations: vec![table.station.clone()],
        scan: Vec::new(),
        step: step.map(|[_, median, _]| microseconds(median)).filter(|s| *s > 0.0),
        near_field: near_field.to_vec(),
        frequency: None,
    };
    let mut plan = select.plan(&mut exp, &config, 1.0)?;
    let (config, dispersive) = products::for_tables(config, &mut plan, table.format, ionosphere);
    let ctx = products::context(global, config, &exp, plan.padding)?;
    let delays = doppio::delays(&ctx, &exp, &plan)?;
    let mine = doppio::del_tables(&delays, table.format, dispersive)?.into_iter().next().ok_or_else(|| {
        usage(format!("station {} takes part in none of the scans of {}", table.station, vex.display()))
    })?;
    let near = output::bools(&delays, "near_field")?.iter().filter(|&&n| n).count();
    let summary =
        format!("{}: {} delays of {} ({near} near field) computed", exp.name, delays.num_rows(), mine.station);
    products::notes(global, &ctx, &summary);
    products::near_field_note(global, &ctx, &exp, &plan, near);
    Ok(mine)
}

/// How the delay table `first` (read from `file`) differs from `second`, block by block.
fn del_differences(
    global: &Global,
    file: &Path,
    first: &DelTable,
    name: &str,
    second: &DelTable,
) -> anyhow::Result<u8> {
    let all = differences(first, second)?;
    let mut out = output::stdout();
    let quantities = ["delay", "u", "v", "w", "phase"];
    if global.json {
        let scans: Vec<_> = all
            .iter()
            .map(|d| {
                // NaN (no shared row) is null in JSON
                let mut value = json!({
                    "scan": d.scan, "source": d.source, "rows": d.rows,
                    "tags_only_first": d.only[0], "tags_only_second": d.only[1],
                });
                for (c, name) in quantities.iter().enumerate() {
                    value[*name] = json!({ "rms": d.rms[c], "max": d.max[c] });
                }
                value
            })
            .collect();
        let value =
            json!({ "first": file, "second": name, "stations": [first.station, second.station], "scans": scans });
        writeln!(out, "{}", serde_json::to_string_pretty(&value)?)?;
    } else {
        // delays in picoseconds, the rest as the file has it
        let show = |x: f64, factor: f64, decimals: usize| match x.is_nan() {
            true => "-".to_string(),
            false => format!("{:.decimals$}", x * factor),
        };
        let cells: Vec<Vec<String>> = all
            .iter()
            .map(|d| {
                let mut row = vec![d.scan.clone(), d.source.clone(), d.rows.to_string()];
                for (c, (factor, decimals)) in
                    [(1e12, 3), (1.0, 3), (1.0, 3), (1.0, 3), (1.0, 6)].into_iter().enumerate()
                {
                    row.extend([show(d.rms[c], factor, decimals), show(d.max[c], factor, decimals)]);
                }
                row.extend(d.only.map(|n| n.to_string()));
                row
            })
            .collect();
        let header = [
            "scan",
            "source",
            "rows",
            "delay rms[ps]",
            "max[ps]",
            "u rms[m]",
            "max[m]",
            "v rms[m]",
            "max[m]",
            "w rms[m]",
            "max[m]",
            "phase rms[rad]",
            "max[rad]",
            "only first",
            "only second",
        ];
        output::table(&mut out, &header, &cells)?;
    }
    out.flush()?;
    if !global.quiet {
        let largest = |c: usize| all.iter().map(|d| d.max[c]).filter(|x| !x.is_nan()).fold(0.0, f64::max);
        eprint!(
            "{} minus {name}: {} rows of {} scan blocks share a time tag, {} tags only in the first, {} only in the second",
            file.display(),
            all.iter().map(|d| d.rows).sum::<usize>(),
            all.iter().filter(|d| d.rows > 0).count(),
            all.iter().map(|d| d.only[0]).sum::<usize>(),
            all.iter().map(|d| d.only[1]).sum::<usize>(),
        );
        if all.iter().any(|d| d.rows > 0) {
            eprintln!(
                "; largest differences: delay {:.3} ps, u {:.3} m, v {:.3} m, w {:.3} m, phase {:.6} rad",
                largest(0) * 1e12,
                largest(1),
                largest(2),
                largest(3),
                largest(4)
            );
        } else {
            eprintln!("; no shared time tags to compare");
        }
        if first.station != second.station {
            eprintln!("note: the tables are of different stations: {} and {}", first.station, second.station);
        }
    }
    Ok(0)
}

pub fn run(global: &Global, command: &Info) -> anyhow::Result<u8> {
    match command {
        Info::Station { name, epoch } => station(global, name.as_deref(), epoch.unwrap_or_else(now)),
        Info::Source { name } => source(global, name.as_deref()),
        Info::Body { name, epoch } => body(global, name, epoch.unwrap_or_else(now)),
        Info::Experiment { vex, scans } => experiment(global, vex, *scans),
        Info::Del { file, other, vex, near_field, ionosphere, scans } => {
            let first = read_del(file)?;
            match (other, vex) {
                (Some(other), _) => {
                    del_differences(global, file, &first, &other.display().to_string(), &read_del(other)?)
                }
                (None, Some(vex)) => {
                    let mine = computed(global, &first, vex, near_field, *ionosphere)?;
                    del_differences(global, file, &first, &format!("doppio's table for {}", vex.display()), &mine)
                }
                (None, None) => del_summary(global, file, &first, *scans),
            }
        }
    }
}
