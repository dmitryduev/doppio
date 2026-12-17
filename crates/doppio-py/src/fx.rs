//! Run the wheel's FX command so Python gets the same models, monitor and report.
use pyo3::{
    exceptions::{PyFileNotFoundError, PyValueError},
    prelude::*,
    types::PyMapping,
};
use std::{ffi::OsString, io::IsTerminal, path::PathBuf};

// An activated shell is optional (e.g. Jupyter). Find this distribution's
// script, including user installs, without running another doppio on PATH.
fn wheel_binary(py: Python) -> PyResult<PathBuf> {
    let files = py.import("importlib.metadata")?.call_method1("files", ("vlbi",))?;
    if !files.is_none() {
        for entry in files.try_iter()? {
            let entry = entry?;
            if entry.getattr("name")?.eq("doppio")? {
                return entry.call_method0("locate")?.extract();
            }
        }
    }
    Err(PyFileNotFoundError::new_err("install a vlbi wheel or pass binary= with the path to the doppio CLI"))
}

/// Correlate a VEX scan and return the FX report as a dict.
///
/// inputs maps STATION or STATION:CHANNEL to a recording, in baseline order.
/// start is geocentric ISO UTC. config is a TOML file path. live=None enables
/// the monitor on terminals. stderr is inherited, events selects a JSONL file.
/// Uses the vlbi wheel's executable unless binary is given. A CLI failure
/// raises subprocess.CalledProcessError.
#[pyfunction]
#[pyo3(signature = (vex, inputs, *, scan, start, seconds=2., integrations=1, channels=1024,
    channel="CH01", band="full", source=None, near_field=None, far_field=false,
    del_dir=None, zero_clock=false, no_tropo=false, shift=None, cuda=None,
    sfxc_delay_correction=false, config=None, data_dir=None, offline=false,
    spacecraft=None, live=None, events=None, binary=None))]
#[allow(clippy::too_many_arguments)]
pub fn fx<'py>(
    py: Python<'py>,
    vex: PathBuf,
    inputs: &Bound<'py, PyMapping>,
    scan: &str,
    start: &str,
    seconds: f64,
    integrations: usize,
    channels: usize,
    channel: &str,
    band: &str,
    source: Option<&str>,
    near_field: Option<&str>,
    far_field: bool,
    del_dir: Option<PathBuf>,
    zero_clock: bool,
    no_tropo: bool,
    shift: Option<&str>,
    cuda: Option<usize>,
    sfxc_delay_correction: bool,
    config: Option<PathBuf>,
    data_dir: Option<PathBuf>,
    offline: bool,
    spacecraft: Option<&str>,
    live: Option<bool>,
    events: Option<PathBuf>,
    binary: Option<PathBuf>,
) -> PyResult<Bound<'py, PyAny>> {
    let program = match binary {
        Some(path) => path,
        None => wheel_binary(py)?,
    };
    let mut argv: Vec<OsString> = vec![
        program.into(),
        "correlate".into(),
        "fx".into(),
        std::path::absolute(vex)?.into(),
        format!("--scan={scan}").into(),
        format!("--start={start}").into(),
        format!("--seconds={seconds}").into(),
        format!("--integrations={integrations}").into(),
        format!("--channels={channels}").into(),
        format!("--channel={channel}").into(),
        format!("--band={band}").into(),
    ];
    for item in inputs.items()?.iter() {
        let (key, path): (String, PathBuf) = item.extract()?;
        if key.contains('=') {
            return Err(PyValueError::new_err("expected STATION or STATION:CHANNEL as input key"));
        }
        let mut arg = OsString::from(format!("--input={key}="));
        arg.push(path);
        argv.push(arg);
    }
    for (name, value) in [("source", source), ("near-field", near_field), ("shift", shift), ("spacecraft", spacecraft)]
    {
        if let Some(value) = value {
            argv.push(format!("--{name}={value}").into());
        }
    }
    for (name, path) in [("del-dir", del_dir), ("config", config), ("data-dir", data_dir), ("events", events)] {
        if let Some(path) = path {
            let mut arg = OsString::from(format!("--{name}="));
            arg.push(path);
            argv.push(arg);
        }
    }
    if let Some(device) = cuda {
        argv.push(format!("--cuda={device}").into());
    }
    for (name, enabled) in [
        ("far-field", far_field),
        ("zero-clock", zero_clock),
        ("no-tropo", no_tropo),
        ("sfxc-delay-correction", sfxc_delay_correction),
        ("offline", offline),
        ("live", live.unwrap_or_else(|| std::io::stderr().is_terminal())),
    ] {
        if enabled {
            argv.push(format!("--{name}").into());
        }
    }
    // No shell. Capture stdout alone so progress and diagnostics reach the terminal immediately.
    let report = py.import("subprocess")?.call_method1("check_output", (argv,))?;
    py.import("json")?.call_method1("loads", (report,))
}
