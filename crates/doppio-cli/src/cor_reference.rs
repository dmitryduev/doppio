//! Compare one FX report with an independent SFXC run on the same inputs.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufReader, Read, Write};
use std::path::PathBuf;

use anyhow::{Context, Result, ensure};
use doppio::config::sha256_hex;
use doppio::doppio_core::{Epoch, Utc};
use doppio::doppio_fringe::sfxc_lag::{continuum, peak};
use doppio::doppio_io::sfxc::{Header, Pol, Reader, Sideband, Visibility};
use serde_json::{Value, json};

#[derive(clap::Args)]
pub struct Reference {
    /// SFXC v1 .cor with named stations and sources.
    #[arg(value_name = "REFERENCE.cor")]
    reference: PathBuf,
    /// Doppio FX JSON with full N+1 complex spectra in baseband order.
    #[arg(value_name = "REPORT.json")]
    report: PathBuf,
    /// Exact source name from the .cor file.
    #[arg(long)]
    source: String,
    /// SFXC frequency index from the setup station (0 to 31).
    #[arg(long, value_parser = clap::value_parser!(u8).range(0..=31))]
    frequency: u8,
    /// Include the aligned complex SFXC and Doppio spectra, without gain or phase adjustment.
    #[arg(long)]
    per_channel: bool,
    /// Save JSON to a new file. Default is stdout.
    #[arg(short, long)]
    out: Option<PathBuf>,
}

pub fn run(args: &Reference) -> Result<()> {
    let bytes = std::fs::read(&args.report).with_context(|| args.report.display().to_string())?;
    let report = serde_json::from_slice(&bytes).context("reading FX report JSON")?;
    let digest = sha256_hex(&bytes);
    drop(bytes);
    let file = File::open(&args.reference).with_context(|| args.reference.display().to_string())?;
    let mut result = compare(BufReader::new(file), &report, &args.source, args.frequency, args.per_channel)?;
    result["fx_sha256"] = json!(digest);
    let output = serde_json::to_string_pretty(&result)?;
    if let Some(path) = &args.out {
        let mut file = File::create_new(path).with_context(|| format!("creating {}", path.display()))?;
        writeln!(file, "{output}")?;
    } else {
        let mut out = crate::output::stdout();
        writeln!(out, "{output}")?;
        out.flush()?;
    }
    Ok(())
}

struct Trial<'a> {
    start: &'a str,
    stations: [u8; 2],
    pol: [Pol; 2],
    baseline: &'a Value,
    result: Option<Value>,
}

// Match by time and station identities before inspecting the signal. A phase ramp,
// a different bandpass or a low-SNR product must not influence which record wins.
fn trials<'a>(h: &Header, report: &'a Value) -> Result<BTreeMap<u32, Vec<Trial<'a>>>> {
    let mut by_slice = BTreeMap::new();
    let hands: Vec<String> =
        serde_json::from_value(report["polarizations"].clone()).context("expected R or L per station")?;
    let codes: Vec<String> =
        serde_json::from_value(report["station_codes"].clone()).context("expected station_codes")?;
    ensure!(hands.len() == codes.len(), "one polarization per station is required");
    let mut polarizations = BTreeMap::new();
    for (code, hand) in codes.iter().zip(hands) {
        let pol = match hand.as_str() {
            "R" => Pol::R,
            "L" => Pol::L,
            _ => anyhow::bail!("expected FX hand R or L, got {hand}"),
        };
        ensure!(polarizations.insert(h.station(code)?, pol).is_none(), "duplicate FX station {code}");
    }
    let integrations = report["integrations"].as_array().context("expected FX integrations")?;
    ensure!(!integrations.is_empty(), "empty FX report");
    for integration in integrations {
        let start = integration["start"].as_str().context("missing FX integration start")?;
        let seconds = integration["seconds"].as_f64().context("missing FX integration length")?;
        ensure!((seconds - h.integration).abs() <= 1e-9, "different integration lengths at {start}");
        let epoch = Epoch::<Utc>::parse(start)?;
        let slice = (epoch.since(h.start) / h.integration).round();
        ensure!(
            (0.0..=f64::from(i32::MAX)).contains(&slice)
                && epoch.since(h.start.shift(slice * h.integration)).abs() <= 1e-9,
            "FX start {start} is off the SFXC integration grid"
        );
        let baselines = integration["baselines"].as_array().context("missing FX baselines")?;
        ensure!(!baselines.is_empty(), "no FX baselines at {start}");
        let mut rows: Vec<Trial<'a>> = Vec::new();
        for baseline in baselines {
            let [a, b]: [String; 2] =
                serde_json::from_value(baseline["stations"].clone()).context("expected two stations")?;
            let stations = [h.station(&a)?, h.station(&b)?];
            ensure!(!rows.iter().any(|t| t.stations == stations), "duplicate FX baseline {a}-{b} at {start}");
            ensure!(
                baseline["valid_samples"].as_u64().is_some_and(|v| v > 0),
                "missing or zero valid_samples for {a}-{b} at {start}"
            );
            let [a, b] =
                stations.map(|id| polarizations.get(&id).copied().context("missing station in FX station_codes"));
            rows.push(Trial { start, stations, pol: [a?, b?], baseline, result: None });
        }
        ensure!(by_slice.insert(slice as u32, rows).is_none(), "duplicate FX integration at {start}");
    }
    Ok(by_slice)
}

fn metrics(v: &Visibility, baseline: &Value) -> Result<Value> {
    let trial: Vec<[f32; 2]> = serde_json::from_value(baseline["spectrum"].clone())
        .context("expected spectrum of [real, imaginary] pairs in the FX report")?;
    let m = v.compare(&trial)?;
    let r = peak(&v.data)?;
    let t = peak(&trial)?;
    let fringe = |data: &[[f32; 2]]| {
        continuum(data).ok().map(|p| {
            json!({
                "delay_lags":p.delay_lags, "phase_rad": if v.sideband == Sideband::Lower {-p.phase} else {p.phase}
            })
        })
    };
    Ok(json!({
        "coherence": m.coherence, "phase_rad": m.phase, "amplitude_ratio": m.amplitude_ratio, "rms": m.rms,
        "sfxc": {"continuum":fringe(&v.data),"weight": v.weight, "lag": r.lag, "snr": r.snr, "amplitude": r.amplitude},
        "doppio": {"continuum":fringe(&trial),"valid_samples": baseline["valid_samples"], "lag": t.lag, "snr": t.snr, "amplitude": t.amplitude}
    }))
}

fn compare(input: impl Read, report: &Value, source: &str, frequency: u8, per_channel: bool) -> Result<Value> {
    let mut reader = Reader::new(input)?;
    let h = reader.header();
    ensure!(!h.sources.is_empty() && !h.stations.is_empty(), "need named SFXC station and source tables");
    let source_index =
        h.sources.iter().position(|s| s == source).with_context(|| format!("unknown SFXC source {source}"))?;
    let name = report["source"].as_str().context("missing FX source")?;
    ensure!(name == source, "FX report source {name} does not match {source}");
    let experiment = report["experiment"].as_str().context("missing FX experiment")?;
    ensure!(experiment.eq_ignore_ascii_case(&h.experiment), "different experiments {experiment} and {}", h.experiment);
    ensure!(
        report["channels"].as_u64() == Some(h.channels as u64),
        "different channel counts, SFXC has {}",
        h.channels
    );
    let sideband = match report["sideband"].as_str() {
        Some("U") => Sideband::Upper,
        Some("L") => Sideband::Lower,
        _ => anyhow::bail!("expected FX sideband U or L"),
    };
    let mut by_slice = trials(h, report)?;
    while let Some(block) = reader.next_block()? {
        let Some(rows) = by_slice.get_mut(&block.slice) else { continue };
        if !block.uvw.iter().any(|u| u.source == Some(source_index)) {
            continue;
        }
        ensure!(block.uvw.iter().all(|u| u.source == Some(source_index)), "ambiguous source at slice {}", block.slice);
        for row in rows {
            let Some(v) = block.ordered(row.stations, frequency, sideband, row.pol)? else { continue };
            let names = &row.baseline["stations"];
            ensure!(
                row.stations.iter().all(|id| block.uvw.iter().filter(|u| u.station == *id).count() == 1),
                "missing or ambiguous SFXC station coordinates for {names} at {}",
                row.start
            );
            ensure!(row.result.is_none(), "duplicate SFXC match for {names} at {}", row.start);
            let mut result =
                metrics(&v, row.baseline).with_context(|| format!("comparing {names} at {}", row.start))?;
            if per_channel {
                result["sfxc"]["spectrum"] = json!(v.data);
                result["doppio"]["spectrum"] = row.baseline["spectrum"].clone();
            }
            row.result = Some(result);
        }
    }
    let mut rows = Vec::new();
    for (slice, trials) in by_slice {
        for trial in trials {
            let names = &trial.baseline["stations"];
            let mut record = trial.result.with_context(|| {
                format!(
                    "missing SFXC match for {names} at {} ({source}, frequency {frequency}, {sideband:?}, {:?})",
                    trial.start, trial.pol
                )
            })?;
            record["slice"] = json!(slice);
            record["start"] = json!(trial.start);
            record["stations"] = names.clone();
            rows.push(record);
        }
    }
    Ok(json!({
        "experiment": experiment, "source": source, "frequency": frequency,
        "channels": report["channels"], "sideband": report["sideband"],
        "polarizations": report["polarizations"], "seconds": reader.header().integration,
        "station_codes": report["station_codes"],"model":report["model"],"scan":report["scan"],
        "control_shift":report["control_shift"],"far_field":report["far_field"],"spacecraft":report["spacecraft"],
        "zero_clock":report["zero_clock"], "edge_hz":report["edge_hz"],"bandwidth_hz":report["bandwidth_hz"],
        "comparisons": rows
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    // Synthetic SFXC file with a single source and Aa-Bb LR in LSB frequency 1.
    // Its integration starts are UTC 00:00:00, 00:00:02, etc. A different
    // frequency, a missing slice and a reversed report baseline are deliberate.
    fn reference(products: &[(i32, u8)]) -> Vec<u8> {
        let mut file = vec![0_u8; 92];
        file.extend(b"Aa\0Bb\0SRC\0");
        file[..4].copy_from_slice(&102_i32.to_le_bytes());
        file[4..8].copy_from_slice(b"TEST");
        file[36..38].copy_from_slice(&2024_i16.to_le_bytes());
        file[38..40].copy_from_slice(&1_i16.to_le_bytes());
        for (slot, x) in file[44..].chunks_exact_mut(4).zip([4_i32, 2_000_000, 1]) {
            slot.copy_from_slice(&x.to_le_bytes());
        }
        file[60] = 3;
        file[84..92].copy_from_slice(&[2, 0, 92, 0, 1, 0, 98, 0]);
        for &(slice, freq) in products {
            for x in [slice, 1, 2, 0] {
                file.extend(x.to_le_bytes());
            }
            file.extend([0; 32]);
            file.extend(1_i32.to_le_bytes());
            file.extend([0; 28]);
            file.extend(100_i32.to_le_bytes());
            file.extend([0, 1, (freq << 3) | 1, 0]);
            for x in [1_f32, 0., 1., -1., 0., -1., -1., -1., -1., 0.] {
                file.extend(x.to_le_bytes());
            }
        }
        file
    }

    fn report() -> Value {
        json!({
            "experiment":"test", "channels":4, "source":"SRC",
            "sideband":"L", "station_codes":["Bb","Aa"], "polarizations":["R","L"],
            "integrations":[{
                "start":"2024-01-01T00:00:04.000000000Z", "seconds":2,
                "baselines":[{"stations":["Bb","Aa"], "valid_samples":105,
                    "spectrum":[[1,0],[1,1],[0,1],[-1,1],[-1,0]]}]
            }]
        })
    }

    #[test]
    fn exact_match_and_calibration_changes_keep_the_same_slice() {
        let data = reference(&[(0, 1), (2, 0), (2, 1)]);
        let mut fx = report();
        let out = compare(&data[..], &fx, "SRC", 1, false).unwrap();
        let row = &out["comparisons"][0];
        assert_eq!(row["slice"], 2);
        assert_eq!(row["phase_rad"], 0.);
        assert_eq!(row["rms"], 0.);
        assert_eq!(row["coherence"], 1.);
        assert_eq!(row["sfxc"]["lag"], -1);
        assert_eq!(row["doppio"]["lag"], -1);
        assert_eq!(row["sfxc"]["weight"], 100);
        assert!(row["sfxc"].get("spectrum").is_none());
        assert_eq!(row["doppio"]["valid_samples"], 105);

        // A different bandpass and a two-sample clock ramp. The raw residuals
        // must survive the join, with no lag search to choose a different row.
        fx["integrations"][0]["baselines"][0]["spectrum"] = json!([[1, 0], [2, -2], [0, -1], [-3, -3], [-1, 0]]);
        let out = compare(&data[..], &fx, "SRC", 1, true).unwrap();
        let row = &out["comparisons"][0];
        assert_eq!(row["slice"], 2);
        assert_eq!(row["doppio"]["lag"], 1);
        // Reference is stored in the opposite baseline order.
        assert_eq!(row["sfxc"]["spectrum"][1], json!([1., 1.]));
        assert_eq!(row["doppio"]["spectrum"], fx["integrations"][0]["baselines"][0]["spectrum"]);
        assert!(row["coherence"].as_f64().unwrap() < 0.5);
        assert!(row["rms"].as_f64().unwrap() > 1.);
    }

    #[test]
    fn polarizations_follow_station_codes_in_any_order() {
        let data = reference(&[(2, 1)]);
        let mut fx = report();
        fx["station_codes"] = json!(["Aa", "Bb"]);
        fx["polarizations"] = json!(["L", "R"]);
        assert!(compare(&data[..], &fx, "SRC", 1, false).is_ok());
        fx["station_codes"] = json!(["Aa", "Aa"]);
        assert!(compare(&data[..], &fx, "SRC", 1, false).is_err());
    }

    #[test]
    fn missing_ambiguous_and_mismatched_products_fail() {
        let data = reference(&[(2, 1)]);
        assert!(compare(&data[..], &report(), "other", 1, false).is_err());
        assert!(compare(&data[..], &report(), "SRC", 0, false).is_err());
        assert!(compare(&reference(&[(2, 1), (2, 1)])[..], &report(), "SRC", 1, false).is_err());
        let mut missing = report();
        missing.as_object_mut().unwrap().remove("source");
        assert!(compare(&data[..], &missing, "SRC", 1, false).is_err());
        let mut missing_uvw = data.clone();
        // Replace the second station number with another copy of the first one.
        missing_uvw[102 + 16 + 32] = 0;
        assert!(compare(&missing_uvw[..], &report(), "SRC", 1, false).is_err());
        for (path, value) in [
            ("/channels", json!(5)),
            ("/experiment", json!("wrong")),
            ("/source", json!("other")),
            ("/sideband", json!("U")),
            ("/polarizations", json!(["L", "R"])),
            ("/integrations/0/start", json!("2024-01-01T00:00:04.000001Z")),
            ("/integrations/0/seconds", json!(1.9)),
            ("/integrations/0/baselines/0/valid_samples", json!(0)),
            ("/integrations/0/baselines/0/spectrum", Value::Null),
        ] {
            let mut fx = report();
            *fx.pointer_mut(path).unwrap() = value;
            assert!(compare(&data[..], &fx, "SRC", 1, false).is_err(), "{path}");
        }
    }
}
