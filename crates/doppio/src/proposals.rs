//! Proposals: how an agent (or a script) hands candidate observation plans to a person, and how
//! the person's decision comes back. Two JSON files, no service:
//!
//! - the **proposals file**, written by the agent: the question it was asked and a list of
//!   candidate requests, each with a title, a rationale and the numbers the agent claims for it;
//! - the **decision file** (`<proposals>.decision.json`), written when the scientist chooses:
//!   which proposal, the request as finally edited, the VEX file that was written.
//!
//! A request here speaks the vocabulary of `doppio plan` (degrees, hours, seconds, Jy), not the SI
//! fields of [`Request`]: it is what a person reads and what an agent types. An absent field is
//! the planner's default.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use doppio_core::constants::DEG;
use doppio_core::{Epoch, Error, Result, Utc};
use serde::{Deserialize, Serialize};

use crate::plan::Request;

/// Version of the two file formats.
pub const VERSION: u32 = 1;

/// A planner request in the units of the command line.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RequestSpec {
    /// Library name of the spacecraft: slug, name, Horizons alias or id.
    pub spacecraft: String,
    /// Stations by catalogue name, alias or two-letter code ...
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub stations: Vec<String>,
    /// ... and/or every antenna of a network (`EVN`, `VLBA`, `LBA`, ...) with a receiver in the band.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub network: Option<String>,
    /// Range to search, UTC, ISO 8601 (`2027-03-01T18:00:00`).
    pub from: String,
    pub to: String,
    /// `S`, `X` or `Ka`; default X.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub band: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_elevation_deg: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_sun_deg: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_separation_deg: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_flux_jy: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cycle_s: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_stations: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub duration_h: Option<f64>,
    /// Schedule this phase calibrator instead of the best-ranked one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub calibrator: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub slew_s: Option<f64>,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub doppler_only: bool,
}

impl RequestSpec {
    /// The planner request: stated fields converted to SI, the rest left at the defaults.
    pub fn to_request(&self) -> Result<Request> {
        let epoch = |s: &str| Epoch::<Utc>::parse(s);
        let mut r = Request::new(&self.spacecraft, epoch(&self.from)?, epoch(&self.to)?);
        r.stations = self.stations.clone();
        r.network = self.network.clone();
        if let Some(b) = &self.band {
            r.band = b.clone();
        }
        let set = |field: &mut f64, v: Option<f64>, unit: f64| {
            if let Some(v) = v {
                *field = v * unit;
            }
        };
        set(&mut r.min_elevation, self.min_elevation_deg, DEG);
        set(&mut r.min_sun_separation, self.min_sun_deg, DEG);
        set(&mut r.max_calibrator_separation, self.max_separation_deg, DEG);
        set(&mut r.min_unresolved_flux, self.min_flux_jy, 1.0);
        set(&mut r.slew_allowance, self.slew_s, 1.0);
        r.cycle = self.cycle_s.or(r.cycle);
        r.duration = self.duration_h.map(|h| h * 3600.0).or(r.duration);
        r.min_stations = self.min_stations.unwrap_or(r.min_stations);
        r.calibrator = self.calibrator.clone();
        r.doppler_only = self.doppler_only;
        Ok(r)
    }

    /// Every field stated, from a planner request (what a decision records).
    pub fn from_request(r: &Request) -> RequestSpec {
        let iso = |t: &Epoch<Utc>| format!("{t}").replace(" UTC", "");
        RequestSpec {
            spacecraft: r.spacecraft.clone(),
            stations: r.stations.clone(),
            network: r.network.clone(),
            from: iso(&r.from),
            to: iso(&r.to),
            band: Some(r.band.clone()),
            min_elevation_deg: Some(r.min_elevation / DEG),
            min_sun_deg: Some(r.min_sun_separation / DEG),
            max_separation_deg: Some(r.max_calibrator_separation / DEG),
            min_flux_jy: Some(r.min_unresolved_flux),
            cycle_s: r.cycle,
            min_stations: Some(r.min_stations),
            duration_h: r.duration.map(|s| s / 3600.0),
            calibrator: r.calibrator.clone(),
            slew_s: Some(r.slew_allowance),
            doppler_only: r.doppler_only,
        }
    }
}

/// One candidate plan.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Proposal {
    /// Short stable id (`a`, `b`, `evn-evening`): what the decision refers to.
    pub id: String,
    pub title: String,
    /// Why this one, in a few plain lines.
    pub rationale: String,
    pub request: RequestSpec,
    /// Numbers the proposer computed for this candidate (calibrator, separation, hours, SNR, ...),
    /// free-form. Whoever shows the proposal recomputes the plan and can put the two side by side.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub claims: BTreeMap<String, serde_json::Value>,
}

/// The proposals file.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Proposals {
    pub version: u32,
    /// Who proposes (the agent's or the script's name), free text.
    pub author: String,
    /// UTC, ISO 8601.
    pub created: String,
    /// What was asked, in one line.
    pub question: String,
    pub proposals: Vec<Proposal>,
}

/// The decision file.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Decision {
    pub version: u32,
    /// Id of the chosen proposal; `None`: the scientist planned something of their own.
    pub chosen: Option<String>,
    /// The request differs from the chosen proposal's.
    pub edited: bool,
    /// The request as decided, every field stated.
    pub request: RequestSpec,
    /// The VEX file written for it, if one was.
    pub vex: Option<String>,
    /// UTC, ISO 8601.
    pub decided: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub note: Option<String>,
}

fn read<T: for<'a> Deserialize<'a>>(path: &Path, version: impl Fn(&T) -> u32) -> Result<T> {
    let text = std::fs::read_to_string(path)?;
    let v: T = serde_json::from_str(&text).map_err(|e| Error::parse(path.display().to_string(), e.to_string()))?;
    if version(&v) != VERSION {
        return Err(Error::parse(
            path.display().to_string(),
            format!("version {} (this build reads {VERSION})", version(&v)),
        ));
    }
    Ok(v)
}

// A reader may be watching the file: write beside it, then rename.
fn write<T: Serialize>(path: &Path, v: &T) -> Result<()> {
    let text = serde_json::to_string_pretty(v).map_err(|e| Error::Other(e.to_string()))?;
    let tmp = path.with_extension("tmp");
    std::fs::write(&tmp, text + "\n")?;
    Ok(std::fs::rename(tmp, path)?)
}

impl Proposals {
    pub fn load(path: impl AsRef<Path>) -> Result<Proposals> {
        read(path.as_ref(), |p: &Proposals| p.version)
    }
    pub fn save(&self, path: impl AsRef<Path>) -> Result<()> {
        write(path.as_ref(), self)
    }
}

impl Decision {
    /// Where the decision for a proposals file goes: `plans.json` -> `plans.decision.json`.
    pub fn path_for(proposals: impl AsRef<Path>) -> PathBuf {
        proposals.as_ref().with_extension("decision.json")
    }
    pub fn load(path: impl AsRef<Path>) -> Result<Decision> {
        read(path.as_ref(), |d: &Decision| d.version)
    }
    pub fn save(&self, path: impl AsRef<Path>) -> Result<()> {
        write(path.as_ref(), self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_proposals_file_round_trips_and_converts() {
        let text = r#"{ "version": 1, "author": "an agent", "created": "2026-11-23T05:00:00", "question": "JUICE in March 2027",
          "proposals": [ { "id": "a", "title": "EVN evening", "rationale": "longest common window",
            "request": { "spacecraft": "juice", "network": "EVN", "from": "2027-03-01T00:00:00", "to": "2027-03-02T00:00:00",
                         "min_elevation_deg": 15, "duration_h": 6, "calibrator": "J1232-0224" },
            "claims": { "separation_deg": 1.2 } } ] }"#;
        let dir = std::env::temp_dir().join(format!("doppio-proposals-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("plans.json");
        std::fs::write(&path, text).unwrap();
        let p = Proposals::load(&path).unwrap();
        let r = p.proposals[0].request.to_request().unwrap();
        assert_eq!((r.spacecraft.as_str(), r.network.as_deref(), r.band.as_str()), ("juice", Some("EVN"), "X"));
        assert!((r.min_elevation / DEG - 15.0).abs() < 1e-12 && r.duration == Some(21600.0));
        assert!((r.min_sun_separation / DEG - 10.0).abs() < 1e-12, "an absent field is the default");
        // every field stated, and back to the same request
        let spec = RequestSpec::from_request(&r);
        assert_eq!(spec.to_request().unwrap(), r);
        // the decision goes beside the proposals and reads back
        let d = Decision {
            version: VERSION,
            chosen: Some("a".into()),
            edited: false,
            request: spec,
            vex: None,
            decided: "2026-11-23T06:00:00".into(),
            note: None,
        };
        let dpath = Decision::path_for(&path);
        assert_eq!(dpath.file_name().unwrap(), "plans.decision.json");
        d.save(&dpath).unwrap();
        assert_eq!(Decision::load(&dpath).unwrap(), d);
        // a typo in a key is an error, not a silently ignored field
        assert!(
            serde_json::from_str::<RequestSpec>(r#"{"spacecraft":"x","from":"a","to":"b","min_elev_deg":5}"#).is_err()
        );
        std::fs::remove_dir_all(dir).ok();
    }
}
