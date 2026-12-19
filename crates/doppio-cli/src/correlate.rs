//! Experimental, one-channel correlation. The JSON report retains complex spectra.
use crate::{Global, products};
use anyhow::{Context as _, Result, ensure};
use clap::{Args, Subcommand, ValueEnum};
use doppio::{
    Context, Target,
    config::sha256_hex,
    correlate::{Model, Run, Stream},
    doppio_core::{Epoch, Utc},
    doppio_io::{
        DelTable, Experiment, Vex,
        baseband::{Format, Reader},
        experiment::Sideband,
        recording,
    },
};
use doppio_fringe::{
    FitOptions, fit_scan,
    fx::{self, Input},
    sfxc_delay, sfxc_lag,
};
use serde_json::{Value, json};
use std::{fs::File, io::Write, path::PathBuf};

#[derive(Args)]
pub struct Correlate {
    #[command(subcommand)]
    command: Action,
}
#[derive(Subcommand)]
enum Action {
    /// Index a real two-bit VDIF or Mark 5B file and check continuity
    #[command(after_help = r"Examples:
  doppio correlate inspect ef.vdif --rate 64000000
  doppio correlate inspect scan.m5b --rate 32000000 --mark5b-channels 16 --reference-mjd 60453")]
    Inspect {
        file: PathBuf,
        /// Samples per second per real channel
        #[arg(long)]
        rate: u32,
        #[arg(long, requires = "reference_mjd")]
        mark5b_channels: Option<u16>,
        #[arg(long, requires = "mark5b_channels")]
        reference_mjd: Option<i32>,
    },
    /// Correlate one sub-band over one or more equal integrations
    #[command(after_help = r"Examples:
  doppio correlate fx n24l2.vix --scan No0004 --start 2024-05-23T12:41:47 \
    --input Cm=cm.vdif --input De=de.vdif --band inner --channel CH01 --zero-clock -o rr.json")]
    Fx(Fx),
    /// Dechirp a spacecraft carrier and measure residual line, phase and rate
    #[command(after_help = r"Examples:
  doppio correlate tone test.vix --scan N --start 2024-01-01T00:00:01 --input Aa=a.vdif \
    --input Bb=b.vdif --tone-hz 10008000 --del-dir delays -o line.json")]
    Tone(Tone),
    /// Search simultaneous calibrator FX reports for relative station clock delays
    #[command(after_help = r"Examples:
  doppio correlate clock --reference Cm rr-inner.json rr-outer.json ll-inner.json ll-outer.json")]
    Clock(crate::cor_clock::Clock),
    /// Compare FX visibilities with an independent SFXC .cor
    #[command(after_help = r"Examples:
  doppio correlate reference scan.cor rr.json --source J0442-0017 --frequency 0")]
    Reference(crate::cor_reference::Reference),
}

#[derive(Args)]
struct Observation {
    /// Schedule as correlated, with frequency, clock and recording definitions
    vex: PathBuf,
    #[arg(long)]
    scan: String,
    /// Phase centre, required for a multi-source scan
    #[arg(long)]
    source: Option<String>,
    /// Geocentric UTC integration start (ISO 8601)
    #[arg(long)]
    start: String,
    /// Duration of each integration in seconds
    #[arg(long, default_value_t = 2.)]
    seconds: f64,
    #[arg(long, default_value_t = 1)]
    integrations: usize,
    /// Repeat for each station, in the desired baseline order
    #[arg(long = "input", required = true, value_name = "STATION[:CHANNEL]=FILE")]
    inputs: Vec<String>,
    /// Default VEX channel ID, without the ampersand
    #[arg(long, default_value = "CH01")]
    channel: String,
    /// Map this VEX source to a configured body (load an ESA mission with --spacecraft NAME)
    #[arg(long)]
    near_field: Option<String>,
    /// Plane-wave control, keeping the spacecraft for Doppler prediction
    #[arg(long, conflicts_with = "del_dir")]
    far_field: bool,
    /// Plain station delays from EXPERIMENT_ST.del instead of the native model
    #[arg(long, conflicts_with = "no_tropo")]
    del_dir: Option<PathBuf>,
    /// Disable VEX clock offsets and rates
    #[arg(long)]
    zero_clock: bool,
    /// Disable troposphere in the native model
    #[arg(long)]
    no_tropo: bool,
    /// Negative control, read one station at the wrong time
    #[arg(long, value_name = "STATION=SECONDS")]
    shift: Option<String>,
    /// Create a new JSON file instead of writing to stdout
    #[arg(long, short)]
    out: Option<PathBuf>,
}
#[derive(ValueEnum, Clone, Copy, PartialEq)]
enum Band {
    Full,
    /// Half closest to the recorded LO
    Inner,
    /// Half farthest from the LO, expressed in the opposite sideband
    Outer,
}
#[derive(Args)]
pub struct Fx {
    /// Show Affogato on terminal stderr. Use -o to keep the JSON report off the display.
    #[arg(long)]
    live: bool,
    /// Write progress and the latest baseline of each integration to a new JSON Lines file.
    #[arg(long, value_name = "FILE")]
    events: Option<PathBuf>,
    #[command(flatten)]
    obs: Observation,
    /// Number of output spectral intervals, plus one endpoint
    #[arg(long, default_value_t = 1024)]
    channels: usize,
    #[arg(long, value_enum, default_value = "full")]
    band: Band,
    /// NVIDIA device index, requires a build with --features cuda
    #[arg(long)]
    cuda: Option<usize>,
    /// CPU reference with 256-sample correction before channelization.
    /// Requires contiguous recorded USB, FFT ≥ 512 and whole half-FFT hops.
    #[arg(long, conflicts_with = "cuda")]
    sfxc_delay_correction: bool,
}

fn stamp(t: Epoch<Utc>) -> String {
    // Epoch display truncates. Round timestamps to the nearest nanosecond.
    format!("{:.9}", t.shift(0.5e-9)).replace(" UTC", "Z")
}
struct Prepared {
    run: Run,
    exp: Experiment,
    source: String,
    native: Option<(Context, Target)>,
    vex_hash: String,
    delays: Vec<String>,
    channels: Vec<String>,
    count: usize,
    sign: i8,
}
fn prepare(global: &Global, o: &Observation) -> Result<Prepared> {
    // The report is written last. Refuse a taken name before correlating.
    if let Some(f) = &o.out {
        ensure!(!f.exists(), "{} already exists, name a new report file", f.display());
    }
    let start = Epoch::<Utc>::parse(&o.start)?;
    let duration = o.seconds * o.integrations as f64;
    ensure!(
        (2..=64).contains(&o.inputs.len())
            && (1..=100000).contains(&o.integrations)
            && duration > 0.
            && duration <= 86400.,
        "need 2 to 64 recordings and positive integrations covering at most one day"
    );
    let text = std::fs::read_to_string(&o.vex)?;
    let vex_hash = sha256_hex(text.as_bytes());
    let tree = Vex::parse(&text)?;
    let mut delays = vec![];
    let mut channels = vec![];
    let mut exp = Experiment::from_vex(&tree, Default::default())?;
    exp.scans.retain(|s| s.name == o.scan);
    ensure!(exp.scans.len() == 1, "expected one scan named {}", o.scan);
    let scan = &exp.scans[0];
    let source = match &o.source {
        Some(s) if scan.sources.contains(s) => s.clone(),
        None if scan.sources.len() == 1 => scan.sources[0].clone(),
        _ => anyhow::bail!("select one --source from {:?}", scan.sources),
    };
    let shift = o
        .shift
        .as_deref()
        .map(|s| -> Result<_> {
            let (code, delta) = s.split_once('=').context("use --shift STATION=SECONDS")?;
            let dt = delta.parse::<f64>()?;
            ensure!(dt.abs() <= 86400. && dt != 0., "invalid control shift");
            Ok((code, dt))
        })
        .transpose()?;
    let spacecraft = o.near_field.as_ref();
    ensure!(
        o.near_field.is_some() || global.spacecraft.is_empty(),
        "choose --near-field NAME for this source, or omit --spacecraft for a calibrator"
    );
    ensure!(!o.far_field || spacecraft.is_some(), "--far-field requires --near-field NAME");
    let native = if o.del_dir.is_none() || spacecraft.is_some() {
        let ctx = products::context(global, products::without_media(global.config()?, o.no_tropo), &exp, 3.)?;
        let target = if let Some(name) = spacecraft {
            let t = ctx.target(name)?;
            ensure!(t.is_near_field(), "expected a configured body or spacecraft");
            t
        } else {
            let s = exp.source(&source)?;
            ensure!(s.frame.eq_ignore_ascii_case("J2000"), "need J2000 coordinates for a far-field run");
            Target::source(&source, s.ra, s.dec)
        };
        Some((ctx, target))
    } else {
        None
    };
    let mut stations: Vec<Stream> = Vec::new();
    let mut files = std::collections::HashSet::new();
    for arg in &o.inputs {
        let (id, file) = arg.split_once('=').context("use --input STATION[:CHANNEL]=FILE")?;
        let (code, ch) = id.split_once(':').unwrap_or((id, &o.channel));
        let recording = File::open(file)?;
        // Two hard links to one recording would produce an autocorrelation.
        ensure!(
            !stations.iter().any(|s| s.code == code)
                && files.insert(same_file::Handle::from_file(recording.try_clone()?)?),
            "duplicate station or recording: {code}"
        );
        let part = scan
            .stations
            .iter()
            .find(|x| x.code == code)
            .with_context(|| format!("{code} absent from {}", scan.name))?;
        let dt = start.since(scan.start);
        ensure!(
            dt >= part.data_good - 1e-9 && dt + duration <= part.data_stop + 1e-9,
            "{code}: requested time outside scan's data interval"
        );
        let st = exp.station(code)?;
        channels.push(ch.to_owned());
        let layout = recording::resolve(&tree, &exp, &scan.mode, code, ch, start.day())?;
        ensure!(
            (layout.bandwidth * 2. - layout.rate as f64).abs() < 1e-5,
            "{code}: only real Nyquist sampling supported"
        );
        if let Some(s) = stations.first() {
            ensure!(
                s.layout.rate == layout.rate && s.layout.edge == layout.edge && s.layout.sideband == layout.sideband,
                "{code}: different frequency grid, select a matching channel per station"
            );
        }
        let reader = Reader::new(recording, layout.format, layout.rate)?;
        ensure!(
            reader.stats().first.channels == layout.channels && reader.stats().threads.contains(&layout.channel.thread),
            "{code}: VEX channel count or thread disagrees with recording"
        );
        let model = if let Some(dir) = &o.del_dir {
            let path = doppio::file_in(dir, &format!("{}_{code}.del", exp.name))?;
            let bytes = std::fs::read(&path).with_context(|| path.display().to_string())?;
            delays.push(sha256_hex(&bytes));
            let table = DelTable::parse(&bytes)?;
            Model::from_table(&table, code, &scan.name, &source, start, duration)?
        } else {
            let (ctx, target) = native.as_ref().context("missing delay model")?;
            if o.far_field {
                let s = exp.source(&source)?;
                ensure!(s.frame.eq_ignore_ascii_case("J2000"), "need J2000 coordinates for a far-field control");
                Model::compute(ctx, st, &Target::source(&source, s.ra, s.dec), start, duration)?
            } else {
                Model::compute(ctx, st, target, start, duration)?
            }
        };
        let clock = if o.zero_clock {
            None
        } else {
            ensure!(
                !st.clocks.iter().any(|c| c.valid_from.is_some_and(|t| t > start && t < start.shift(duration))),
                "{code}: split at clock boundary"
            );
            st.clock(start).cloned()
        };
        let control_shift = shift.filter(|x| x.0 == code).map_or(0, |(_, dt)| (dt * layout.rate as f64).round() as i64);
        stations.push(Stream { code: code.into(), reader, layout, model, clock, control_shift });
    }
    ensure!(shift.is_none() || stations.iter().any(|s| s.control_shift != 0), "no matching station or shift too small");
    let layout = &stations[0].layout;
    // UTC is represented by day and f64 seconds. A fractional-sample
    // start can round in opposite directions on two station reads.
    let tick = start.sec().fract() * layout.rate as f64;
    let tolerance = 2. * f64::EPSILON * start.sec().max(1.) * layout.rate as f64;
    ensure!(
        (tick - tick.round()).abs() <= tolerance,
        "start time falls between recorded samples at {} samples/s",
        layout.rate
    );
    let samples = o.seconds * layout.rate as f64;
    ensure!(samples >= 1. && (samples - samples.round()).abs() < 1e-5, "duration is not an integer sample count");
    let sign = if layout.sideband == Sideband::Upper { 1 } else { -1 };
    if let Some((ctx, _)) = &native {
        products::notes(
            global,
            ctx,
            if o.del_dir.is_some() { "native Doppler model" } else { "native station delays" },
        );
    }
    Ok(Prepared {
        vex_hash,
        delays,
        channels,
        run: Run { start, stations },
        exp,
        source,
        native,
        count: samples.round() as usize,
        sign,
    })
}
impl Prepared {
    fn header(&self, o: &Observation) -> Value {
        let s = &self.run.stations;
        let body = self.native.as_ref().and_then(|(_, t)| t.is_near_field().then(|| t.name()));
        let recordings = s
            .iter()
            .map(|st| {
                let h = st.reader.stats();
                let ch = st.layout.channel;
                json!({
                    "station":st.code, "thread":ch.thread, "sign_bit":ch.sign, "magnitude_bit":ch.magnitude,
                    "start":stamp(h.start), "end":stamp(h.end), "frames":h.frames,
                    "invalid":h.invalid, "missing":h.missing, "duplicates":h.duplicates,
                    "station_id":h.first.station, "frame_bytes":h.first.frame_bytes
                })
            })
            .collect::<Vec<_>>();
        json!({
            "experiment":self.exp.name, "source":self.source, "scan":o.scan, "spacecraft":body,
            "provenance":self.native.as_ref().map(|(ctx,_)|ctx.provenance()),
            "vex_sha256":self.vex_hash, "del_sha256":self.delays, "recordings":recordings,
            "version":env!("CARGO_PKG_VERSION"), "no_tropo":o.no_tropo,
            "channels_by_station":self.channels,
            "station_clock_s":s.iter().map(|st|st.clock.map(|c|c.at(self.run.start))).collect::<Vec<_>>(),
            "clock_rate":s.iter().map(|st|st.clock.map(|c|c.rate)).collect::<Vec<_>>(),
            "far_field":o.far_field, "model":if o.del_dir.is_none(){"native"}else{"del"},
            "zero_clock":o.zero_clock, "control_shift":o.shift,
            "station_codes":s.iter().map(|st|&st.code).collect::<Vec<_>>(),
            "polarizations":s.iter().map(|st|&st.layout.polarization).collect::<Vec<_>>(),
            "rate_hz":s[0].layout.rate, "integrations":[]
        })
    }
    fn row(&self, o: &Observation, index: usize) -> Result<Value> {
        let t = o.seconds * index as f64;
        let delays = (0..self.run.stations.len())
            .map(|a| self.run.delay(a, t + o.seconds / 2.))
            .collect::<doppio::doppio_core::Result<Vec<_>>>()?;
        Ok(json!({"start":stamp(self.run.start.shift(t)),"seconds":o.seconds,"delays_s":delays,"baselines":[]}))
    }
}
pub fn run_fx(global: &Global, a: &Fx) -> Result<u8> {
    let started = std::time::Instant::now();
    let o = &a.obs;
    let channels = a.channels;
    ensure!(
        (16..=131072).contains(&channels) && channels.is_power_of_two(),
        "channels must be a power of two in 16..131072"
    );
    let ns = o.inputs.len();
    ensure!((2..=64).contains(&ns), "need 2 to 64 recordings");
    let bins = (channels + 1) * (ns * (ns - 1) / 2);
    ensure!(o.integrations <= 2_000_000 / bins, "report too large, split the observation");
    let fft = channels * if a.band == Band::Full { 2 } else { 4 };
    let (mut p, mut backend): (Prepared, Box<dyn fx::Backend>) = if let Some(_device) = a.cuda {
        #[cfg(feature = "cuda")]
        {
            // Index recordings while the calling thread initialises CUDA and compiles the kernels.
            let (p, gpu) = std::thread::scope(|scope| -> Result<_> {
                let input = std::thread::Builder::new().spawn_scoped(scope, || prepare(global, o))?;
                let gpu = doppio_fringe::cuda::Cuda::new(fft, ns, _device);
                let p = input.join().map_err(|_| anyhow::anyhow!("recording preparation panicked"))??;
                Ok((p, gpu?))
            })?;
            (p, Box::new(gpu))
        }
        #[cfg(not(feature = "cuda"))]
        {
            anyhow::bail!("rebuild doppio-cli with --features cuda")
        }
    } else {
        let p = prepare(global, o)?;
        let cpu = fx::Cpu::new(fft, ns)?;
        (p, Box::new(cpu))
    };
    let layout = &p.run.stations[0].layout;
    let bw = layout.bandwidth;
    let reverse = a.band == Band::Outer;
    let lower = (p.sign < 0) ^ reverse;
    let width = bw * 2. * channels as f64 / fft as f64;
    let setup = fx::Setup {
        rate: layout.rate,
        edge: layout.edge,
        sign: p.sign,
        fft,
        first: if reverse { channels } else { 0 },
        channels,
        reverse,
    };
    let mut doc = p.header(o);
    doc["channels"] = json!(channels);
    doc["bandwidth_hz"] = json!(width);
    doc["sideband"] = json!(if lower { "L" } else { "U" });
    doc["edge_hz"] = json!(layout.edge + if reverse { bw * p.sign as f64 } else { 0. });
    doc["backend"] = json!(if a.cuda.is_some() { "cuda" } else { "cpu" });
    if a.sfxc_delay_correction {
        doc["sfxc_delay_correction"] = json!(true);
    }
    let mut live = crate::affogato::Live::new(a.live && !global.quiet, &doc, o.integrations, o.seconds, started);
    // serde_json formats a record in thousands of pieces. Write each line at once.
    let mut events = match &a.events {
        Some(f) => {
            let file = File::create_new(f).with_context(|| format!("cannot create {}", f.display()))?;
            Some(std::io::LineWriter::with_capacity(1 << 20, file))
        }
        None => None,
    };
    if let Some(f) = &mut events {
        let mut meta = json!({"type":"start","integrations":o.integrations,"seconds":o.seconds});
        for key in ["experiment", "source", "scan", "backend", "channels", "edge_hz", "bandwidth_hz", "sideband"] {
            meta[key] = doc[key].clone();
        }
        writeln!(f, "{meta}")?;
    }
    let mut last = started;
    let mut spectra: Vec<doppio_fringe::Spectra> = Vec::new();
    let half_span = (fft - 1) as f64 / (2. * setup.rate as f64);
    for i in 0..o.integrations {
        let mut row = p.row(o, i)?;
        let t = o.seconds * (i as f64 + 0.5);
        let mid = p.run.start.shift(t).mjd();
        let start = (i * p.count) as i64;
        let progress = |part: f64| {
            let fraction = (i as f64 + part) / o.integrations as f64;
            live.progress(fraction);
            if let Some(f) = &mut events
                && part < 1.
                && last.elapsed().as_millis() >= 250
            {
                last = std::time::Instant::now();
                writeln!(
                    f,
                    "{}",
                    json!({"type":"progress","fraction":fraction,"elapsed_s":started.elapsed().as_secs_f64()})
                )?;
            }
            Ok(())
        };
        let data = if a.sfxc_delay_correction {
            sfxc_delay::integrate_with_progress(&mut p.run, &mut *backend, setup, ns, start, p.count, progress)?
        } else {
            fx::integrate_with_progress(&mut p.run, &mut *backend, setup, ns, start, p.count, progress)?
        };
        // Match the FX fringe rotator's finite difference over one FFT at
        // mid-integration, including the station clock. Units are s/s.
        let mut rates = Vec::with_capacity(ns);
        for a in 0..ns {
            rates.push((p.run.delay(a, t + half_span)? - p.run.delay(a, t - half_span)?) / (2. * half_span));
        }
        row["delay_rates_s_s"] = json!(rates);
        for (k, v) in data.into_iter().enumerate() {
            let [l, r] = v.pair;
            let peak = sfxc_lag::peak(&v.spectrum)?;
            let spec = v.spectra(mid, lower);
            if i == 0 {
                spectra.push(spec)
            } else {
                spectra[k].time_mjd.extend(spec.time_mjd);
                spectra[k].weight.extend(spec.weight);
                spectra[k].data.extend(spec.data);
            }
            row["baselines"].as_array_mut().unwrap().push(
                json!({"stations":[p.run.stations[l].code,p.run.stations[r].code],
                "lag":peak.lag,"snr":peak.snr,"windows":v.windows,"total_windows":v.total_windows,
                "valid_samples":v.valid_samples,"spectrum":v.spectrum}),
            );
        }
        live.integration(&row);
        if let Some(f) = &mut events {
            let baseline = row["baselines"].as_array().unwrap().last().unwrap();
            writeln!(
                f,
                "{}",
                json!({"type":"integration","completed":i+1,"elapsed_s":started.elapsed().as_secs_f64(),"baseline":baseline})
            )?;
        }
        doc["integrations"].as_array_mut().unwrap().push(row);
    }
    if o.integrations >= 2 {
        let opt = FitOptions { bandwidth: width, n_av: 1, edge_channels: 25.min(channels / 8), ..Default::default() };
        for (k, s) in spectra.iter().enumerate() {
            match fit_scan(s, &opt) {
                Ok(fit) => {
                    for (j, (i, _)) in s.weight.iter().enumerate().filter(|(_, w)| **w >= opt.w_cut).enumerate() {
                        doc["integrations"][i]["baselines"][k]["fit"] =
                            json!({"delay_s":fit.delay[j],"phase_rad":fit.phase[j],"snr":fit.snr[j]});
                    }
                }
                Err(e) => doc["integrations"][0]["baselines"][k]["fit_error"] = json!(e.to_string()),
            }
        }
    }
    write_report(doc, o.out.as_ref())
}

pub fn run(global: &Global, args: &Correlate) -> Result<u8> {
    let (doc, out) = match &args.command {
        Action::Clock(c) => (crate::cor_clock::run(c)?, c.out.as_ref()),
        Action::Reference(r) => {
            crate::cor_reference::run(r)?;
            return Ok(0);
        }
        Action::Inspect { file, rate, mark5b_channels, reference_mjd } => {
            let fmt = match (*mark5b_channels, *reference_mjd) {
                (Some(channels), Some(reference_mjd)) => Format::Mark5b { channels, reference_mjd },
                _ => Format::Vdif,
            };
            let reader = Reader::new(File::open(file)?, fmt, *rate)?;
            let s = reader.stats();
            let h = s.first;
            (
                json!({"start":stamp(s.start),"end":stamp(s.end),"threads":s.threads,"frames":s.frames,"invalid":s.invalid,
                "duplicates":s.duplicates,"missing":s.missing,"frames_per_second":s.frames_per_second,"frame":h.frame,
                "station_id":h.station,"channels":h.channels,"bits":h.bits,"frame_bytes":h.frame_bytes}),
                None,
            )
        }
        Action::Tone(a) => (tone_report(global, a)?, a.obs.out.as_ref()),
        Action::Fx(a) => return run_fx(global, a),
    };
    write_report(doc, out)
}

fn write_report(doc: Value, out: Option<&PathBuf>) -> Result<u8> {
    let mut w: Box<dyn Write> = if let Some(f) = out {
        Box::new(std::io::BufWriter::new(
            File::create_new(f).with_context(|| format!("cannot create {}", f.display()))?,
        ))
    } else {
        Box::new(crate::output::stdout())
    };
    serde_json::to_writer(&mut w, &doc)?;
    writeln!(w)?;
    w.flush()?;
    Ok(0)
}

#[derive(Args)]
struct Tone {
    #[command(flatten)]
    obs: Observation,
    #[command(flatten)]
    link: products::LinkArgs,
    /// Known received sky frequency at run start, common to every station [Hz]
    #[arg(long,conflicts_with_all=["downlink","uplink"])]
    tone_hz: Option<f64>,
    /// Linear drift of --tone-hz [Hz/s]
    #[arg(long, requires = "tone_hz", allow_hyphen_values = true)]
    drift: Option<f64>,
}
fn tone_report(global: &Global, a: &Tone) -> Result<Value> {
    use doppio_fringe::tone;
    let o = &a.obs;
    let link = a.link.link()?;
    ensure!(
        a.tone_hz.is_some() || (o.near_field.is_some() && link.is_some()),
        "give --tone-hz, or --near-field NAME with --downlink or --uplink"
    );
    ensure!((1.0..=600.).contains(&o.seconds), "choose integrations of 1–600 seconds");
    let mut p = prepare(global, o)?;
    let mut doc = p.header(o);
    let ns = p.run.stations.len();
    ensure!(ns * ns * o.integrations <= 1_000_000, "report too large, split the observation");
    let layout = &p.run.stations[0].layout;
    let band = tone::Band { edge: layout.edge, rate: layout.rate, sign: p.sign };
    doc["sideband"] = json!(if p.sign > 0 { "U" } else { "L" });
    doc["edge_hz"] = json!(layout.edge);
    doc["bandwidth_hz"] = json!(layout.bandwidth);
    doc["link"] = match &link {
        None => Value::Null,
        Some(doppio::DopplerLink::OneWay { frequency }) => json!({"downlink_hz":frequency}),
        Some(doppio::DopplerLink::Uplink { stations, turnaround }) => {
            let transmitters=stations.iter().map(|(name,ramp)|{
                let rows=ramp.segments().iter().map(|r|json!([
                    r.start.day(),r.start.sec(),r.end.day(),r.end.sec(),r.f0,r.rate
                ])).collect::<Vec<_>>();
                json!({"station":name,"ramp_sha256":sha256_hex(&serde_json::to_vec(&rows).unwrap()),"segments":rows.len()})
            }).collect::<Vec<_>>();
            json!({"turnaround":turnaround,"transmitters":transmitters})
        }
    };
    doc["tone_hz"] = json!(a.tone_hz);
    doc["drift_hz_s"] = json!(a.drift);
    doc["decimated_hz"] = json!(tone::DECIMATED);
    doc["cross_rate_hz"] = json!(20);
    for i in 0..o.integrations {
        let mut row = p.row(o, i)?;
        let mut lines = Vec::new();
        let t = i as f64 * o.seconds;
        row["lines"] = json!([]);
        for j in 0..ns {
            let st = &p.run.stations[j];
            let delay = p.run.delay(j, t + o.seconds / 2.)?;
            let means = if let Some(f) = a.tone_hz {
                [0.25, 0.75].map(|part| f + a.drift.unwrap_or(0.) * (t + delay + part * o.seconds)).to_vec()
            } else {
                let (ctx, target) = p.native.as_ref().context("missing spacecraft")?;
                doppio::correlate::carrier(
                    ctx,
                    target,
                    p.exp.station(&st.code)?,
                    link.as_ref().context("missing link")?,
                    st.clock.as_ref(),
                    // The raw ADC shift includes clock early. The prediction takes UTC.
                    p.run.start.shift(t + st.model.at(t + o.seconds / 2.)?),
                    o.seconds,
                )?
            };
            let line = tone::extract(&mut p.run, j, band, (i * p.count) as i64, p.count, &means)?;
            let d = &line.peak;
            row["lines"].as_array_mut().unwrap().push(json!({"station":p.run.stations[j].code,"sky_hz":line.sky_hz,
                "residual_hz":d.hz,"snr":d.snr,"trials":d.trials,"corrected_snr":d.corrected_snr,"valid":d.valid}));
            lines.push(line);
        }
        for l in 0..ns {
            for r in l + 1..ns {
                let d = lines[l].cross(&lines[r])?;
                row["baselines"].as_array_mut().unwrap().push(json!({"stations":[p.run.stations[l].code,p.run.stations[r].code],
                    "phase_rad":d.phase,"rate_hz":d.hz,"snr":d.snr,"trials":d.trials,"corrected_snr":d.corrected_snr,"valid":d.valid}));
            }
        }
        doc["integrations"].as_array_mut().unwrap().push(row);
    }
    Ok(doc)
}
