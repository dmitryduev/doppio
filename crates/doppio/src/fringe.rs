//! Fringe fitting of correlated spectra (`doppio fringe`): spectra and a VEX schedule in, residual
//! group delays and phases per averaging interval out. The numerics are `doppio_fringe`'s; this
//! module reads the files, splits the spectra into the scans of the schedule, runs the scans in
//! parallel and writes the table.
//!
//! Spectra come as a directory of plain NumPy arrays: `time.npy` (UTC MJD, middle of each
//! integration), `weight.npy` and `data.npy` (complex, `time x channels`, or `time x channels x
//! polarisations`, of which the first is used). `tools/frifit_npy.py` writes them from the pickled
//! files frifit read.
//! A correlator's FITS-IDI file is read by [`crate::idi`], which fits its scans with
//! [`fringe_scans`].

use std::path::Path;
use std::sync::Arc;

use arrow_array::{ArrayRef, BooleanArray, Float64Array, Int32Array, RecordBatch, StringArray};
use arrow_schema::{DataType, Field, Schema};
use doppio_core::{Epoch, Error, Result, Utc};
use doppio_fringe::legacy::FringeOptions;
use doppio_fringe::{ScanFit, Spectra, connect, fit_scan, flag};
use doppio_io::{Experiment, Npy};
use rayon::prelude::*;
use serde::Serialize;

use crate::config::sha256_hex;
use crate::products::PRODUCT_KEY;

/// Read a spectra directory (see the module documentation).
pub fn read_spectra(dir: impl AsRef<Path>) -> Result<(Spectra, Vec<InputFile>)> {
    let dir = dir.as_ref();
    let mut files = Vec::new();
    let mut read = |name: &str| -> Result<Npy> {
        let path = dir.join(name);
        let bytes = std::fs::read(&path).map_err(|e| Error::Missing(format!("{}: {e}", path.display())))?;
        files.push(InputFile { path: path.display().to_string(), sha256: sha256_hex(&bytes) });
        Npy::parse(&bytes).map_err(|e| Error::parse(path.display().to_string(), e.to_string()))
    };
    let (time, weight, data) = (read("time.npy")?, read("weight.npy")?, read("data.npy")?);
    let nt = time.values.len();
    if !data.complex || data.shape.len() < 2 || data.shape[0] != nt || data.shape.contains(&0) {
        return Err(Error::parse("data.npy", format!("complex time x channels expected, got shape {:?}", data.shape)));
    }
    let nf = data.shape[1];
    let npol: usize = data.shape[2..].iter().product();
    let nw = weight.values.len() / nt.max(1);
    if weight.values.len() != nt * nw || nw == 0 {
        return Err(Error::parse("weight.npy", format!("{} values for {nt} spectra", weight.values.len())));
    }
    let mut out = Vec::with_capacity(nt * nf);
    for t in 0..nt {
        for k in 0..nf {
            let i = 2 * ((t * nf + k) * npol);
            out.push([data.values[i] as f32, data.values[i + 1] as f32]);
        }
    }
    let spec = Spectra {
        time_mjd: time.values,
        weight: (0..nt).map(|t| weight.values[t * nw] as f32).collect(),
        nf,
        data: out,
    };
    Ok((spec, files))
}

/// A file read, with its SHA-256.
#[derive(Clone, Debug, Serialize)]
pub struct InputFile {
    pub path: String,
    pub sha256: String,
}

/// A scan of the schedule in which both stations of a baseline record.
#[derive(Clone, Debug)]
pub struct ScanWindow {
    pub name: String,
    pub start: Epoch<Utc>,
    pub stop: Epoch<Utc>,
}

/// Scans with both stations, from the scan start for the shorter of their two recording times
/// (frifit's `schedVex`).
pub fn scan_windows(exp: &Experiment, st1: &str, st2: &str) -> Result<Vec<ScanWindow>> {
    exp.station(st1)?;
    exp.station(st2)?;
    Ok(exp
        .scans
        .iter()
        .filter_map(|s| {
            let a = s.stations.iter().find(|x| x.code == st1)?;
            let b = s.stations.iter().find(|x| x.code == st2)?;
            Some(ScanWindow { name: s.name.clone(), start: s.start, stop: s.start.shift(a.data_stop.min(b.data_stop)) })
        })
        .collect())
}

/// Spectra per scan (first scan whose window holds the time, bounds included), in scan-name order,
/// and how many spectra fell outside every scan (frifit failed on the whole file then).
pub fn split(spec: &Spectra, windows: &[ScanWindow]) -> (Vec<(String, Spectra)>, usize) {
    let mut groups: Vec<(String, Vec<usize>)> = Vec::new();
    let mut outside = 0;
    for (i, &t) in spec.time_mjd.iter().enumerate() {
        let e = Epoch::<Utc>::from_mjd(t);
        match windows.iter().find(|w| w.start.since(e) <= 0.0 && e.since(w.stop) <= 0.0) {
            Some(w) => match groups.iter_mut().find(|(n, _)| *n == w.name) {
                Some((_, v)) => v.push(i),
                None => groups.push((w.name.clone(), vec![i])),
            },
            None => outside += 1,
        }
    }
    groups.sort_by(|a, b| a.0.cmp(&b.0));
    (groups.into_iter().map(|(n, idx)| (n, spec.select(&idx))).collect(), outside)
}

/// Everything `doppio fringe` computes for one baseline and source.
#[derive(Clone, Debug, Default)]
pub struct BaselineFringes {
    pub st1: String,
    pub st2: String,
    pub source: String,
    /// Fitted scans, in order.
    pub scans: Vec<(String, ScanFit)>,
    /// Scans that could not be fitted, and why.
    pub skipped: Vec<(String, String)>,
    /// Spectra outside every scan of the baseline.
    pub outside: usize,
    /// Per point of the fitted scans (in order): detected and kept by flagging, and the phase
    /// connected across scans [rad] (NaN where flagged).
    pub keep: Vec<bool>,
    /// Points below the detection limit (they are among the flagged).
    pub undetected: usize,
    pub connected: Vec<f64>,
    /// The band of a file that holds several (FITS-IDI): the table then names baseline, source
    /// and band in every row.
    pub band: Option<usize>,
    /// Per point: the delay [s] by which the model of the visibilities was changed before the fit
    /// (`doppio::idi`), station 2 - station 1. Empty for visibilities as the correlator made them.
    pub model_shift: Vec<f64>,
}

/// Fit, flag and connect one baseline: the spectra in the scans of the schedule.
pub fn fringe_baseline(
    spec: &Spectra,
    exp: &Experiment,
    st1: &str,
    st2: &str,
    source: &str,
    opt: &FringeOptions,
) -> Result<BaselineFringes> {
    let windows = scan_windows(exp, st1, st2)?;
    let (scans, outside) = split(spec, &windows);
    fringe_scans(&scans, outside, st1, st2, source, opt)
}

/// Fit, flag and connect the scans of one baseline, in the order given; `outside` is the number
/// of spectra that belong to none of them.
pub fn fringe_scans(
    scans: &[(String, Spectra)],
    outside: usize,
    st1: &str,
    st2: &str,
    source: &str,
    opt: &FringeOptions,
) -> Result<BaselineFringes> {
    // the rate search looks at what this function will count as detected
    let fit = doppio_fringe::FitOptions { rate_limit: opt.min_detection, ..opt.fit.clone() };
    let fits: Vec<(String, Result<ScanFit>)> =
        scans.par_iter().map(|(name, s)| (name.clone(), fit_scan(s, &fit))).collect();
    let mut out =
        BaselineFringes { st1: st1.into(), st2: st2.into(), source: source.into(), outside, ..Default::default() };
    for (name, fit) in fits {
        match fit {
            Ok(f) => out.scans.push((name, f)),
            Err(e) => out.skipped.push((name, e.to_string())),
        }
    }
    let t: Vec<f64> = out.scans.iter().flat_map(|(_, f)| f.time_mjd.iter().copied()).collect();
    let d: Vec<f64> = out.scans.iter().flat_map(|(_, f)| f.delay.iter().copied()).collect();
    let p: Vec<f64> = out.scans.iter().flat_map(|(_, f)| f.phase.iter().copied()).collect();
    if t.is_empty() {
        let why = out.skipped.first().map_or(String::new(), |(scan, why)| format!(", the first {scan}: {why}"));
        return Err(Error::Missing(format!(
            "a scan of {st1}-{st2} that could be fitted: {outside} of {} spectra outside every scan, {} scans skipped{why}",
            outside + scans.iter().map(|(_, s)| s.time_mjd.len()).sum::<usize>(),
            out.skipped.len()
        )));
    }
    // a lag peak of noise has a delay anywhere in the window: it must not shape the curve the
    // flagging fits, nor carry a phase into the connection
    let s: Vec<f64> = out.scans.iter().flat_map(|(_, f)| f.detection.iter().copied()).collect();
    let seen: Vec<usize> = (0..t.len()).filter(|&i| s[i] >= opt.min_detection).collect();
    out.undetected = t.len() - seen.len();
    out.keep = vec![false; t.len()];
    if !seen.is_empty() {
        let ts: Vec<f64> = seen.iter().map(|&i| t[i]).collect();
        let ds: Vec<f64> = seen.iter().map(|&i| d[i]).collect();
        for (&i, k) in seen.iter().zip(flag::flag(&ts, &ds, opt.flagging)?) {
            out.keep[i] = k;
        }
    }
    let idx: Vec<usize> = (0..t.len()).filter(|&i| out.keep[i]).collect();
    out.connected = vec![f64::NAN; t.len()];
    if idx.len() >= 3 {
        let tk: Vec<f64> = idx.iter().map(|&i| t[i]).collect();
        let pk: Vec<f64> = idx.iter().map(|&i| p[i]).collect();
        for (&i, c) in idx.iter().zip(connect::connect(&tk, &pk, &opt.connect)?) {
            out.connected[i] = c;
        }
    }
    Ok(out)
}

impl BaselineFringes {
    /// One row per averaging interval: scan, UTC (`mjd`, `sec`), residual group delay [s], phase
    /// within the scan [rad], phase connected across scans [rad] (null where flagged), SNR,
    /// detection (peak above the lag background, in its robust standard deviations), fringe rate
    /// removed from the scan before averaging [Hz] (0: none; the phases are those left after it,
    /// about the mean epoch of the scan), interval [s], flagged (not detected, or an outlier).
    /// From a file of several bands, `baseline`, `source` and `band` come first; re-referenced
    /// visibilities add `model_shift` [s] at the end.
    pub fn table(&self) -> Result<RecordBatch> {
        let mut scan = Vec::new();
        let (mut mjd, mut sec) = (Vec::new(), Vec::new());
        let (mut delay, mut phase, mut snr, mut interval) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let (mut detection, mut rate) = (Vec::new(), Vec::new());
        for (name, f) in &self.scans {
            for i in 0..f.time_mjd.len() {
                let e = Epoch::<Utc>::from_mjd(f.time_mjd[i]);
                scan.push(name.as_str());
                mjd.push(e.day());
                sec.push(e.sec());
                delay.push(f.delay[i]);
                phase.push(f.phase[i]);
                snr.push(f.snr[i]);
                detection.push(f.detection[i]);
                rate.push(f.rate);
                interval.push(f.interval);
            }
        }
        let connected: Float64Array = self.connected.iter().map(|c| c.is_finite().then_some(*c)).collect();
        let flagged: BooleanArray = self.keep.iter().map(|k| Some(!k)).collect();
        let baseline = format!("{}-{}", self.st1, self.st2);
        let product = serde_json::json!({
            "product": "fringe", "baseline": baseline, "source": self.source, "band": self.band,
            "skipped_scans": self.skipped, "spectra_outside_scans": self.outside,
        });
        let mut fields = vec![
            Field::new("scan", DataType::Utf8, false),
            Field::new("mjd", DataType::Int32, false),
            Field::new("sec", DataType::Float64, false),
            Field::new("delay", DataType::Float64, false),
            Field::new("phase", DataType::Float64, false),
            Field::new("phase_connected", DataType::Float64, true),
            Field::new("snr", DataType::Float64, false),
            Field::new("detection", DataType::Float64, false),
            Field::new("rate", DataType::Float64, false),
            Field::new("interval", DataType::Float64, false),
            Field::new("flagged", DataType::Boolean, false),
        ];
        let mut columns: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from(scan)),
            Arc::new(Int32Array::from(mjd)),
            Arc::new(Float64Array::from(sec)),
            Arc::new(Float64Array::from(delay)),
            Arc::new(Float64Array::from(phase)),
            Arc::new(connected),
            Arc::new(Float64Array::from(snr)),
            Arc::new(Float64Array::from(detection)),
            Arc::new(Float64Array::from(rate)),
            Arc::new(Float64Array::from(interval)),
            Arc::new(flagged),
        ];
        if let Some(band) = self.band {
            let n = self.keep.len();
            let keys: [(&str, DataType, ArrayRef); 3] = [
                ("baseline", DataType::Utf8, Arc::new(StringArray::from(vec![baseline.as_str(); n]))),
                ("source", DataType::Utf8, Arc::new(StringArray::from(vec![self.source.as_str(); n]))),
                ("band", DataType::Int32, Arc::new(Int32Array::from(vec![band as i32; n]))),
            ];
            for (i, (name, kind, column)) in keys.into_iter().enumerate() {
                fields.insert(i, Field::new(name, kind, false));
                columns.insert(i, column);
            }
        }
        if !self.model_shift.is_empty() {
            fields.push(Field::new("model_shift", DataType::Float64, false));
            columns.push(Arc::new(Float64Array::from(self.model_shift.clone())));
        }
        let schema = Schema::new_with_metadata(fields, [(PRODUCT_KEY, product.to_string())]);
        RecordBatch::try_new(Arc::new(schema), columns).map_err(|e| Error::Other(format!("arrow: {e}")))
    }

    /// frifit's two text files (`<baseline>.<source>.sub<k>.delay.txt` / `.phase.txt`): the kept
    /// points, UTC to the millisecond, delay [ns] with 3 decimals, connected phase [rad] with 6.
    /// The header states the true interval (frifit wrote it multiplied by the averaging once more).
    pub fn frifit_text(&self, produced: &str) -> (String, String) {
        let baseline = format!("{}{}", self.st1, self.st2);
        let interval = self.scans.first().map_or(0.0, |(_, f)| f.interval);
        let head = |what: &str, col: &str| {
            format!(
                "# Fringe-fitted {what} for baseline {baseline}, source {}\n# Produced by doppio {} on {produced} UTC.\n\
                 # Integration time per point {interval:.1} s\n#\n# Column descriptions:\n#   1:   UTC time stamp.\n\
                 #   2:   {col}.\n#\n",
                self.source,
                env!("CARGO_PKG_VERSION"),
            )
        };
        let (mut d, mut p) = (head("residual group delays", "Group delay [ns]"), head("phases", "Phase [rad]"));
        let mut i = 0;
        for (_, f) in &self.scans {
            for k in 0..f.time_mjd.len() {
                if self.keep[i] {
                    let e = Epoch::<Utc>::from_mjd(f.time_mjd[k]);
                    let ms = (e.sec() * 1000.0).round() / 1000.0;
                    let stamp = Epoch::<Utc>::new(e.day(), 0.0).shift(ms);
                    let (y, mo, dd) = stamp.ymd();
                    let (h, mi, s) = stamp.hms();
                    let t = format!("{y:04}-{mo:02}-{dd:02}T{h:02}:{mi:02}:{s:09.6}");
                    d.push_str(&format!("{t}  {:10.3}\n", f.delay[k] * 1e9));
                    p.push_str(&format!("{t}  {:12.6}\n", self.connected[i]));
                }
                i += 1;
            }
        }
        (d, p)
    }
}

/// What a fringe table was made from and with, for the Parquet metadata.
#[derive(Clone, Debug, Serialize)]
pub struct FringeProvenance {
    pub doppio_version: String,
    /// frifit defects switched on.
    pub legacy: Vec<String>,
    pub options: String,
    pub inputs: Vec<InputFile>,
}

const KEY: &str = "doppio.fringe.provenance";

/// Write a fringe table as Parquet (zstd) with its provenance (`doppio.fringe.provenance`, JSON).
pub fn write_fringe_parquet(path: impl AsRef<Path>, table: &RecordBatch, provenance: &FringeProvenance) -> Result<()> {
    let json = serde_json::to_string(provenance).map_err(|e| Error::Other(format!("provenance: {e}")))?;
    crate::products::write_parquet_metadata(path, table, vec![(KEY.into(), json)])
}
