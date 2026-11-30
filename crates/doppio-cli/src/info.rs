//! `doppio info`: look up a station, a source, a body, or what a VEX file contains.

use std::io::Write;
use std::path::PathBuf;
use std::time::{SystemTime, UNIX_EPOCH};

use clap::Subcommand;
use doppio::doppio_core::{Body, Epoch, Error, Utc};
use doppio::doppio_io::text::{format_dec_vex, format_ra_vex};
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

pub fn run(global: &Global, command: &Info) -> anyhow::Result<u8> {
    match command {
        Info::Station { name, epoch } => station(global, name.as_deref(), epoch.unwrap_or_else(now)),
        Info::Source { name } => source(global, name.as_deref()),
        Info::Body { name, epoch } => body(global, name, epoch.unwrap_or_else(now)),
        Info::Experiment { vex, scans } => experiment(global, vex, *scans),
    }
}
