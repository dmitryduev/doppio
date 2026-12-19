//! Residual clock search on simultaneous, parallel-hand calibrator reports.
use anyhow::{Context, Result, ensure};
use doppio::{
    config::sha256_hex,
    doppio_core::{Epoch, Utc},
};
use doppio_fringe::clock::{Peak, Status, search};
use serde::Deserialize;
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::PathBuf,
};

#[derive(clap::Args)]
pub struct Clock {
    /// Station code held fixed, e.g. Cm. Every other station needs a direct baseline.
    #[arg(long)]
    reference: String,
    /// FX JSON reports on one integration grid, with equal widths and channel counts.
    #[arg(required = true, value_name = "REPORT.json")]
    reports: Vec<PathBuf>,
    /// Save JSON to a new file. Default is stdout.
    #[arg(short, long)]
    pub out: Option<PathBuf>,
}

#[derive(Deserialize, PartialEq)]
struct Observation {
    experiment: String,
    scan: String,
    source: String,
    vex_sha256: String,
    model: String,
    no_tropo: bool,
    #[serde(default)]
    sfxc_delay_correction: bool,
    far_field: bool,
    spacecraft: Option<String>,
    zero_clock: bool,
    control_shift: Value,
    channels: usize,
    bandwidth_hz: f64,
}

#[derive(Deserialize)]
struct Report {
    #[serde(flatten)]
    obs: Observation,
    station_codes: Vec<String>,
    station_clock_s: Vec<Option<f64>>,
    clock_rate: Vec<Option<f64>>,
    del_sha256: Vec<String>,
    polarizations: Vec<Option<String>>,
    edge_hz: f64,
    sideband: String,
    integrations: Vec<Integration>,
}
#[derive(Deserialize)]
struct Integration {
    start: String,
    seconds: f64,
    delays_s: Vec<f64>,
    delay_rates_s_s: Vec<f64>,
    baselines: Vec<Baseline>,
}
#[derive(Deserialize)]
struct Baseline {
    stations: [String; 2],
    valid_samples: u64,
    spectrum: Vec<[f32; 2]>,
}

#[derive(PartialEq)]
struct StationModel {
    clock: Option<f64>,
    rate: Option<f64>,
    del_sha256: Option<String>,
    delays: Vec<[f64; 2]>,
}
#[derive(PartialEq)]
struct Grid {
    start: String,
    seconds: f64,
    models: BTreeMap<String, StationModel>,
}

// Match observations, station models and integration times independently of
// the order of the FX inputs or the strength of their fringes.
fn grid(r: &Report) -> Result<Grid> {
    let n = r.station_codes.len();
    ensure!(
        n >= 2
            && r.station_clock_s.len() == n
            && r.clock_rate.len() == n
            && r.polarizations.len() == n
            && ((r.obs.model == "native" && r.del_sha256.is_empty())
                || (r.obs.model == "del" && r.del_sha256.len() == n)),
        "inconsistent station metadata"
    );
    let first = r.integrations.first().context("empty integration list")?;
    let start = Epoch::<Utc>::parse(&first.start)?;
    for (i, row) in r.integrations.iter().enumerate() {
        let dt = Epoch::<Utc>::parse(&row.start)?.since(start);
        ensure!(
            row.delays_s.len() == n
                && row.delay_rates_s_s.len() == n
                && row.seconds > 0.
                && row.seconds == first.seconds
                && (dt - i as f64 * row.seconds).abs() <= 1e-8,
            "invalid FX integration grid"
        );
    }
    let mut models = BTreeMap::new();
    for (i, code) in r.station_codes.iter().enumerate() {
        let entry = StationModel {
            clock: r.station_clock_s[i],
            rate: r.clock_rate[i],
            del_sha256: r.del_sha256.get(i).cloned(),
            delays: r.integrations.iter().map(|row| [row.delays_s[i], row.delay_rates_s_s[i]]).collect(),
        };
        ensure!(models.insert(code.clone(), entry).is_none(), "duplicate station {code}");
    }
    Ok(Grid { start: first.start.clone(), seconds: first.seconds, models })
}

fn diagnostic(p: &Peak, lag_s: f64) -> Value {
    let status = match p.status {
        Status::Candidate => "candidate",
        Status::Weak => "weak",
        Status::Ambiguous => "ambiguous",
        Status::Wrap => "wrap",
        Status::Disagreement => "disagreement",
    };
    json!({"status":status, "peak_lags":p.delay_lags, "peak_s":p.delay_lags*lag_s, "power":p.power,
           "threshold":p.threshold, "alternative_s":p.alternative_lags*lag_s, "alternative_power":p.alternative_power})
}

pub fn run(args: &Clock) -> Result<Value> {
    let reference = &args.reference;
    let mut expected = None;
    let mut bands: Vec<(String, f64)> = vec![];
    let mut inputs = vec![];
    let mut products = vec![];
    let mut by_station: BTreeMap<String, Vec<Vec<[f32; 2]>>> = BTreeMap::new();
    for path in &args.reports {
        let bytes = std::fs::read(path).with_context(|| path.display().to_string())?;
        let r: Report =
            serde_json::from_slice(&bytes).with_context(|| format!("reading FX report {}", path.display()))?;
        let digest = sha256_hex(&bytes);
        drop(bytes);
        let model = grid(&r)?;
        let obs = r.obs;
        ensure!(
            obs.bandwidth_hz > 0.
                && (obs.channels as f64 / obs.bandwidth_hz).is_finite()
                && (64..=131072).contains(&obs.channels),
            "need positive bandwidth and 64..131072 channels"
        );
        ensure!(r.station_codes.contains(reference), "missing reference station {reference}");
        let hand = r.polarizations[0].as_deref().context("missing FX hand, check VEX BBC and IF")?;
        ensure!(
            matches!(hand, "R" | "L" | "X" | "Y") && r.polarizations.iter().all(|p| p.as_deref() == Some(hand)),
            "need known parallel-hand polarizations"
        );
        let lower = match r.sideband.as_str() {
            "L" => true,
            "U" => false,
            _ => anyhow::bail!("expected FX sideband U or L"),
        };
        let low = if lower { r.edge_hz - obs.bandwidth_hz } else { r.edge_hz };
        ensure!(
            bands.iter().all(|(p, f)| p != hand || (low - f).abs() >= obs.bandwidth_hz),
            "duplicate or overlapping {hand}{hand} band"
        );
        bands.push((hand.to_owned(), low));
        for row in r.integrations {
            let mut seen = BTreeSet::new();
            for mut b in row.baselines {
                let [a, c] = &b.stations;
                if a != reference && c != reference {
                    continue;
                }
                let station = if a == reference { c } else { a };
                ensure!(
                    station != reference && r.station_codes.contains(station) && seen.insert(station.clone()),
                    "unknown or duplicate reference baseline {a}-{c}"
                );
                ensure!(b.valid_samples > 0 && b.spectrum.len() == obs.channels + 1, "invalid {a}-{c} spectrum");
                // Reverse and conjugate LSB to ascending sky frequency. A
                // reversed baseline needs one more conjugation.
                if lower {
                    b.spectrum.reverse();
                }
                if lower != (a != reference) {
                    for z in &mut b.spectrum {
                        z[1] = -z[1];
                    }
                }
                by_station.entry(station.clone()).or_default().push(b.spectrum);
            }
            ensure!(seen.len() + 1 == r.station_codes.len(), "missing reference baseline at {}", row.start);
            products.push(json!({"input":inputs.len(), "start":row.start}));
        }
        inputs.push(json!({"fx_sha256":digest,"hand":hand,"sideband":r.sideband,"edge_hz":r.edge_hz}));
        if let Some((other, m)) = &expected {
            ensure!(other == &obs && m == &model, "mismatched scan, delay model, clocks or FX grid");
        } else {
            expected = Some((obs, model));
        }
    }
    let (obs, _) = expected.context("no FX reports")?;
    let lag_s = 0.5 / obs.bandwidth_hz;
    let mut stations = vec![];
    for (station, rows) in by_station {
        let (joint, individual) =
            search(rows.iter().map(Vec::as_slice)).with_context(|| format!("{reference}-{station}"))?;
        let accepted = joint.status == Status::Candidate && obs.control_shift.is_null();
        let spectra = products
            .iter()
            .zip(individual)
            .map(|(product, p)| json!({"product":product, "search":diagnostic(&p,lag_s)}))
            .collect::<Vec<_>>();
        stations.push(json!({"station":station,"residual_s":accepted.then_some(joint.delay_lags*lag_s),
             "joint":diagnostic(&joint,lag_s), "spectra":spectra}));
    }
    Ok(json!({"experiment":obs.experiment,"scan":obs.scan,"source":obs.source,"reference":reference,
        "channels":obs.channels,"bandwidth_hz":obs.bandwidth_hz,"model":obs.model,"vex_sha256":obs.vex_sha256,
        "zero_clock":obs.zero_clock,"control_shift":obs.control_shift,"lag_s":lag_s,
        "ambiguity_period_s":obs.channels as f64 / obs.bandwidth_hz,"inputs":inputs,"stations":stations}))
}
