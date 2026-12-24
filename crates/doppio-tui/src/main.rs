//! `crema`: command line, terminal setup, the background workers and the event loop. Everything else lives in
//! the library.

use std::io::{IsTerminal, Write, stderr, stdout};
use std::path::PathBuf;
use std::process::ExitCode;
use std::sync::mpsc::{self, Receiver, Sender};
use std::sync::{Arc, OnceLock};
use std::time::{Duration, Instant};

use anyhow::{Context, Result, bail};
use clap::Parser;
use clap::builder::FalseyValueParser;
use crossterm::event::{self, DisableMouseCapture, EnableMouseCapture, Event, KeyCode, KeyEvent, KeyModifiers};
use crossterm::execute;
use doppio::doppio_core::Error;
use doppio_tui::app::{App, Msg, SPEEDS, Screen, update};
use doppio_tui::explore::plan::{Inbox, PROPOSALS};
use doppio_tui::explore::worker::Worker;
use doppio_tui::explore::{self, Explore, Request, Tab};
use doppio_tui::real::{self, Options, Pipeline};
use doppio_tui::scene::{Measured, Scene};
use doppio_tui::settings::Settings;
use doppio_tui::{export, theme, ui};
use tachyonfx::Effect;

#[derive(clap::Args)]
#[command(next_help_heading = "Imaging")]
struct Imaging {
    /// Inspect a calibrated UVFITS or FITS-IDI field and fit a point to the original visibilities
    #[arg(long, value_name="FILE", conflicts_with_all=["vex","demo","proposals"])]
    image: Option<PathBuf>,
    /// Save data for the offline HTML viewer or read-only MCP App (up to 512 pixels per side)
    #[arg(long, requires = "image", value_name = "FILE", conflicts_with = "export_svg")]
    export_view: Option<PathBuf>,
    /// Source of a multi-source file
    #[arg(long, requires = "image")]
    source: Option<String>,
    /// Pixels per side [default: 256]
    #[arg(long, requires = "image")]
    npix: Option<usize>,
    /// Pixel size in milliarcseconds
    #[arg(long, requires = "image", value_name = "MAS")]
    cell: Option<f64>,
    /// Show a restored map, residual and model in addition to the original dirty image
    #[arg(long, requires = "image", value_parser = ["clean", "rml"])]
    deconvolve: Option<String>,
    /// Maximum number of updates
    #[arg(long, requires = "deconvolve")]
    iterations: Option<usize>,
    /// CLEAN stopping level in Jy/beam
    #[arg(long, requires = "deconvolve")]
    threshold: Option<f64>,
    /// RML sparsity penalty in Jy
    #[arg(long, requires = "deconvolve")]
    regularization: Option<f64>,
    /// RML smoothness penalty
    #[arg(long, requires = "deconvolve")]
    smoothness: Option<f64>,
    /// Phase self-calibrate the map (loses absolute registration)
    #[arg(long, requires = "deconvolve")]
    self_cal: bool,
    /// Transform processor [default: cpu]
    #[arg(long, requires = "image", value_parser = ["cpu", "cuda"])]
    backend: Option<String>,
}

/// crema: the terminal UI of doppio (VLBI delays, Doppler and pointings for PRIDE).
#[derive(Parser)]
#[command(
    name = "crema",
    version,
    after_help = "\
Examples:
  crema                                    explore: the spacecraft library and the stations, now
  crema --at 2027-03-01T12:00 --craft juice --station Ef
  crema --at 2027-03-01 --craft juice --screen plan --stations Ef,Hh,On,Mc,Ys   plan an observation
  crema --proposals plans.json             the candidate plans of an agent, and the decision back to it
  crema --settings                         the settings in force (~/.doppio/crema.toml, then the command line)
  crema juic27060.vex --craft juice --near-field 'JUIC*'    a planned observation, on the nine screens
  crema --image source.uvf --deconvolve clean --cell 0.1    inspect a map and a visibility-domain fit
  crema --demo                             the built-in synthetic scene (badged DEMO)
  crema gr035.vix --spacecraft mex --near-field 'M36*,MEXFLYBY' --uplink ramp.mex
  crema em081c.vex --spacecraft vex --near-field 'V0*,V1*' --offline
  crema gr035.vix --spacecraft mex --near-field 'M36*' --legacy double-shapiro --screen museum
  crema gr035.vix --spacecraft mex --near-field 'M36*' --export-svg globe.svg --screen globe --size 160x48

The experiment options are those of `doppio delay`. Data missing from the store is fetched unless
--offline is given; `doppio data fetch <VEX>` fetches ahead of time (`doppio data fetch plan`: what
explore mode reads besides orbits)."
)]
struct Cli {
    /// VEX file of the experiment; without one crema opens explore mode: the spacecraft library and
    /// the station catalog, with positions at the clock time
    vex: Option<PathBuf>,
    #[command(flatten)]
    imaging: Imaging,

    /// The built-in synthetic scene (badged DEMO) on the nine experiment screens
    #[arg(long, conflicts_with = "vex")]
    demo: bool,
    /// Explore mode: the clock time (UTC), e.g. 2013-12-29T07:00:00 [default: now]
    #[arg(long, value_name = "UTC", value_parser = explore::parse_clock, help_heading = "Explore")]
    at: Option<f64>,
    /// Explore mode: the spacecraft selected at start (slug, name, Horizons alias or NAIF id). With a VEX
    /// file: the spacecraft of a planned observation; its orbit comes from the library and the run stands on a
    /// planning context (IERS Earth orientation where it reaches, a stand-in beyond)
    #[arg(long, value_name = "NAME", help_heading = "Explore")]
    craft: Option<String>,
    /// Explore mode: the station selected at start (name, code or alias) [settings: station]
    #[arg(long, value_name = "NAME", help_heading = "Explore")]
    station: Option<String>,
    /// Explore mode: the network the Sites list and the array of the Plan tab start as [settings: network]
    #[arg(long, value_name = "NAME", help_heading = "Explore")]
    network: Option<String>,
    /// Explore mode: fetch missing or newer orbits and Earth orientation in the background
    /// [settings: auto_update, default true]
    #[arg(long, value_name = "BOOL", num_args = 0..=1, default_missing_value = "true", help_heading = "Explore")]
    auto_update: Option<bool>,
    /// An active mission beyond its orbit goes on as a two-body orbit from its last real state, badged
    /// EXTRAPOLATED [settings: extrapolate, default true]
    #[arg(long, value_name = "BOOL", num_args = 0..=1, default_missing_value = "true", help_heading = "Explore")]
    extrapolate: Option<bool>,
    /// Explore mode: open the Plan tab on a proposals file (`doppio::proposals`: candidate plans of an agent);
    /// writing the VEX file writes the decision beside it (`<FILE>.decision.json`)
    #[arg(long, value_name = "FILE", conflicts_with_all = ["vex", "demo"], help_heading = "Explore")]
    proposals: Option<PathBuf>,
    /// Print the settings in force (the file ~/.doppio/crema.toml or $CREMA_SETTINGS, overridden by the command
    /// line) and exit
    #[arg(long)]
    settings: bool,
    /// The settings in force, once [`Cli::settle`] has read them.
    #[arg(skip)]
    set: Settings,
    /// Near-field target from the ESA SPICE Service: mex, vex, juice, mpo, tgo, rosetta
    /// (other spacecraft: a [[spacecraft]] table in the configuration)
    #[arg(long, value_name = "MISSION", value_delimiter = ',', requires = "vex")]
    spacecraft: Vec<String>,
    /// VEX sources that are the spacecraft. A trailing `*` matches any ending; TARGET may be left
    /// out when there is one spacecraft
    #[arg(long, value_delimiter = ',', value_name = "PATTERN[=TARGET]", requires = "vex")]
    near_field: Vec<String>,
    /// Configuration file (TOML); without it the defaults apply (see `doppio config init`)
    #[arg(short, long, env = "DOPPIO_CONFIG", hide_env_values = true, value_name = "FILE")]
    config: Option<PathBuf>,
    /// pypride defects switched on at start, as in the museum: ids of `doppio museum`, or `all`.
    /// The screens then show legacy against modern
    #[arg(long, value_name = "ID", value_delimiter = ',')]
    legacy: Vec<String>,
    /// Uplink table for three-way Doppler, one line per ramp: start and stop (station UTC), f0 [Hz],
    /// rate [Hz/s], station
    #[arg(long, value_name = "FILE", requires = "vex")]
    uplink: Option<PathBuf>,
    /// Stations to include: VEX codes or site names [default: all]. Explore mode: the array of the Plan tab
    #[arg(short, long, value_delimiter = ',', value_name = "STATION")]
    stations: Vec<String>,
    /// Seconds between the samples of the scene
    #[arg(long, value_name = "SECONDS", default_value_t = 120.0)]
    step: f64,
    /// Data store directory [default: ~/.doppio]
    #[arg(long, env = "DOPPIO_DATA", hide_env_values = true, value_name = "DIR")]
    data_dir: Option<PathBuf>,
    /// Never touch the network: a file missing from the data store is an error
    #[arg(long, env = "DOPPIO_OFFLINE", hide_env_values = true, value_parser = FalseyValueParser::new())]
    offline: bool,

    /// Print one frame of a screen to stdout and exit
    /// [mission, orrery, globe, wavefront, observables, uv, museum, data, papers, boot; explore mode:
    /// spacecraft, sites, plan]
    #[arg(long, value_name = "SCREEN", help_heading = "Frames")]
    snapshot: Option<String>,
    /// Write one frame as an SVG file and exit (choose the screen with --screen)
    #[arg(long, value_name = "FILE", help_heading = "Frames")]
    export_svg: Option<PathBuf>,
    /// Screen to start on, or to export
    #[arg(long, value_name = "SCREEN", help_heading = "Frames")]
    screen: Option<String>,
    /// Frame size for --snapshot and --export-svg
    #[arg(long, value_name = "WxH", default_value = "120x40", value_parser = parse_size, help_heading = "Frames")]
    size: (u16, u16),
    /// Time of the frame as a fraction of the observing window (of the animation for `boot`)
    #[arg(long, value_name = "FRACTION", default_value_t = 0.5, help_heading = "Frames")]
    t: f64,
    /// Colored snapshot (24-bit ANSI escapes) instead of plain text
    #[arg(long, help_heading = "Frames")]
    ansi: bool,
    /// Zoom level of the frame (what `z` cycles through)
    #[arg(long, help_heading = "Frames")]
    zoom: Option<usize>,
    /// Overlay mode of the frame (what `t` cycles through; in explore mode the view, what `v` cycles through)
    #[arg(long, help_heading = "Frames")]
    mode: Option<usize>,
    /// Maximize the main view
    #[arg(long, help_heading = "Frames")]
    focus: bool,
    /// Show the key help overlay in the frame
    #[arg(long, help_heading = "Frames")]
    help_overlay: bool,
    /// Keys to press once the scene is there, one every 0.6 s (at once for a frame): characters or
    /// enter, tab, esc, space, backspace, up, down, left, right; e.g. `3,4,7,down,enter,9,q`
    #[arg(long, value_name = "KEYS", value_delimiter = ',', value_parser = parse_key, help_heading = "Frames")]
    keys: Vec<KeyCode>,
    /// Use the xterm-256 fallback palette even if the terminal advertises truecolor (also for --ansi and SVG frames)
    #[arg(long, help_heading = "Frames")]
    no_truecolor: bool,
}

fn parse_size(s: &str) -> Result<(u16, u16), String> {
    let (w, h) = s.split_once(['x', 'X']).ok_or("expected WxH, e.g. 120x40")?;
    match (w.parse::<u16>(), h.parse::<u16>()) {
        (Ok(w), Ok(h)) if (1..=1000).contains(&w) && (1..=500).contains(&h) => Ok((w, h)),
        _ => Err("expected WxH with 1..1000 columns and 1..500 rows".into()),
    }
}

fn parse_key(s: &str) -> Result<KeyCode, String> {
    let mut chars = s.chars();
    Ok(match (s.to_ascii_lowercase().as_str(), chars.next(), chars.next()) {
        ("enter", ..) => KeyCode::Enter,
        ("tab", ..) => KeyCode::Tab,
        ("esc", ..) => KeyCode::Esc,
        ("space", ..) => KeyCode::Char(' '),
        ("backspace", ..) => KeyCode::Backspace,
        ("up", ..) => KeyCode::Up,
        ("down", ..) => KeyCode::Down,
        ("left", ..) => KeyCode::Left,
        ("right", ..) => KeyCode::Right,
        (_, Some(c), None) => KeyCode::Char(c),
        _ => return Err("a character, or enter, tab, esc, space, backspace, up, down, left, right".into()),
    })
}

fn press(app: &mut App, code: KeyCode) {
    update(app, Event::Key(KeyEvent::new(code, KeyModifiers::NONE)));
}

impl Cli {
    /// Reads the settings file and lays the command line over it; returns where the file is and whether it is
    /// there.
    fn settle(&mut self) -> Result<(Option<PathBuf>, bool)> {
        let path = Settings::path();
        if let Some(path) = &path {
            self.set = Settings::load(path).map_err(anyhow::Error::msg)?;
        }
        let set = &mut self.set;
        (set.auto_update, set.extrapolate) =
            (self.auto_update.unwrap_or(set.auto_update), self.extrapolate.unwrap_or(set.extrapolate));
        self.station.iter().for_each(|name| set.station.clone_from(name));
        self.network.iter().for_each(|name| set.network.clone_from(name));
        // a tab named on the command line, or the Plan tab that the proposals are on
        let named = self.snapshot.as_ref().or(self.screen.as_ref()).filter(|name| Tab::from_slug(name).is_some());
        if let Some(tab) = named.cloned().or(self.proposals.as_ref().map(|_| "plan".to_string())) {
            set.tab = tab;
        }
        let found = path.as_ref().is_some_and(|p| p.exists());
        Ok((path, found))
    }
    /// The experiment to run on, if one was given.
    fn options(&self) -> Option<Options> {
        Some(Options {
            vex: self.vex.clone()?,
            spacecraft: self.spacecraft.clone(),
            near_field: self.near_field.clone(),
            config: self.config.clone(),
            uplink: self.uplink.clone(),
            stations: self.stations.clone(),
            step: self.step,
            data_dir: self.data_dir.clone(),
            offline: self.offline,
            craft: self.craft.clone(),
            orbit: None,
            extrapolate: self.set.extrapolate,
        })
    }
    /// The worker of explore mode: nothing is fetched offline or with `auto_update` switched off.
    fn worker(&self) -> Worker {
        Worker::new(self.data_dir.clone(), self.offline || !self.set.auto_update, self.set.extrapolate)
            .orbit_refresh(self.set.refresh())
    }
    /// What loads the planned experiment the Plan tab handed over: its file, target and orbit, the rest from here.
    fn planned(&self, opts: Options) -> Options {
        let (config, step, extrapolate) = (self.config.clone(), self.step, self.set.extrapolate);
        Options { config, step, extrapolate, data_dir: self.data_dir.clone(), offline: self.offline, ..opts }
    }
    /// The screen named on the command line.
    fn screen(&self) -> Option<&str> {
        self.snapshot.as_deref().or(self.screen.as_deref())
    }
    /// Explore mode: no experiment, no `--demo`, and no experiment screen asked for by name.
    fn explores(&self) -> bool {
        self.vex.is_none() && !self.demo && self.screen().is_none_or(|name| Screen::from_slug(name).is_none())
    }
    /// The state of explore mode at the clock time and with the selections asked for.
    fn explore(&self) -> Result<Explore> {
        let mut e = Explore::new(self.at.unwrap_or_else(explore::now));
        let name = &self.set.station;
        if !e.select_site(name) {
            bail!("station {name} (--station, or `station` of the settings): not a station of the built-in catalog");
        }
        e.pin_network = Some(self.set.network.clone()).filter(|name| !name.is_empty());
        if let Some(path) = &self.proposals {
            let inbox = Inbox::open(path);
            if let (None, Some(why)) = (&inbox.file, &inbox.error) {
                bail!("--proposals: {why}");
            }
            e.plan.inbox = Some(inbox);
        }
        if let Some(name) = &self.craft {
            e.select_craft(name); // one of the Horizons index is found once the index is there
        }
        for name in &self.stations {
            let i = e.site_named(name).with_context(|| format!("--stations {name}: not a station of the catalog"))?;
            e.plan.picked.push(i);
        }
        e.plan.picked.sort_unstable();
        e.plan.picked.dedup();
        Ok(e)
    }
    /// Screen, zoom, mode and overlays of the first frame, for a terminal `width` cells wide.
    fn arrange(&self, app: &mut App, width: u16) -> Result<()> {
        if !(0.0..=1.0).contains(&self.t) {
            bail!("--t must be a fraction between 0 and 1");
        }
        (app.focus, app.help) = (self.focus, self.help_overlay);
        if let Some(e) = &mut app.explore {
            let name = self.screen().filter(|name| *name != "boot").unwrap_or(&self.set.tab);
            e.tab = Tab::from_slug(name).with_context(|| format!("unknown tab `{name}` (spacecraft, sites, plan)"))?;
            // the card is a view of its own where there is no room for it beside the pictures
            e.view = [usize::from(width >= 110); explore::TABS];
            if e.plan.inbox.is_some() {
                e.view[Tab::Plan.index()] = PROPOSALS;
            }
            let t = e.tab.index();
            e.view[t] = self.mode.unwrap_or(e.view[t]).min(e.views() - 1);
            let v = e.view[t];
            e.zoom[t][v] = self.zoom.unwrap_or(e.zoom[t][v]).min(e.tab.zooms(v) - 1);
            // (a step of the solar-system view named on the command line is not the fit)
            e.fit = self.zoom.is_none();
            return Ok(());
        }
        if let Some(name) = self.snapshot.as_deref().or(self.screen.as_deref()).filter(|name| *name != "boot") {
            app.screen = Screen::from_slug(name).with_context(|| format!("unknown screen `{name}`"))?;
        }
        let s = app.screen.index();
        app.zoom[s] = self.zoom.unwrap_or(app.zoom[s]).min(app.screen.zooms() - 1);
        app.mode[s] = self.mode.unwrap_or(app.mode[s]).min(app.screen.modes() - 1);
        Ok(())
    }
}

/// What one defect does to the experiment, or why that cannot be measured.
fn measure(pipeline: &Pipeline, id: &str, stride: usize) -> Measured {
    match pipeline.change(&[id.to_string()], stride) {
        Ok(change) => Measured::Done(change),
        Err(e) => Measured::Unavailable(e.to_string()),
    }
}

/// What a frame is waiting for, said where a person watches.
fn note(line: &str) {
    if stderr().is_terminal() {
        eprintln!("{line}");
    }
}

/// What the screen of a frame needs measured or recomputed by the pipeline, here and now.
fn measured(app: &mut App, pipeline: &Pipeline) {
    // only the museum shows the defects one by one
    if app.screen == Screen::Museum && app.boot.is_none() {
        note(&format!("measuring {} defects on every {}th sample", app.scene.defects.len(), app.scene.coarse));
        for k in 0..app.scene.defects.len() {
            let measured = measure(pipeline, &app.scene.defects[k].id.clone(), app.scene.coarse);
            app.apply(Msg::Defect(k, measured));
        }
    }
    if let Some((generation, ids)) = app.request.take() {
        note(&format!("recomputing with {}", ids.join(" + ")));
        app.apply(Msg::Legacy(generation, pipeline.change(&ids, 1).map_err(|e| e.to_string())));
    }
}

/// One frame to stdout or to an SVG file: everything is computed here and now.
fn frame(cli: &Cli) -> Result<()> {
    if cli.explores() {
        return explore_frame(cli);
    }
    let name = cli.screen().unwrap_or("mission");
    let mut app = App::loading();
    app.preset = real::legacy_ids(&cli.legacy)?;
    cli.arrange(&mut app, cli.size.0)?;
    let pipeline = match cli.options() {
        Some(opts) => {
            let lines = std::sync::Mutex::new(vec![]);
            let (pipeline, scene) = Pipeline::load(&opts, &|line| {
                note(&line);
                lines.lock().unwrap().push(line);
            })?;
            lines.into_inner().unwrap().into_iter().for_each(|line| app.apply(Msg::Progress(line)));
            app.apply(Msg::Loaded(Box::new(scene), true));
            Some(pipeline)
        }
        None => {
            app.apply(Msg::Loaded(Box::new(Scene::demo()), false));
            None
        }
    };
    app.boot = None; // a frame has no animation to skip: every key counts
    cli.keys.iter().for_each(|&code| press(&mut app, code));
    app.still(name, cli.t).map_err(anyhow::Error::msg)?;
    if let Some(pipeline) = &pipeline {
        measured(&mut app, pipeline);
    }
    emit(cli, &app)
}

/// One frame of explore mode: the worker is run here and now, to the end of what the frame needs.
fn explore_frame(cli: &Cli) -> Result<()> {
    let mut app = App::explore(cli.explore()?);
    let mut worker = cli.worker();
    app.apply(Msg::Explore(worker.library()));
    if let Some(name) = app.explore.as_ref().and_then(|e| e.wanted.as_ref()) {
        bail!("--craft {name}: not a spacecraft of the library");
    }
    cli.arrange(&mut app, cli.size.0)?;
    app.still(cli.screen().unwrap_or(&cli.set.tab), cli.t).map_err(anyhow::Error::msg)?;
    let mut pipeline = None;
    for &code in &cli.keys {
        // the keys act on what the worker has delivered (the plan, the positions the fit and the center go by)
        if app.explore.is_some() {
            worker.settle(&mut app);
        }
        press(&mut app, code);
        // the way out of explore mode: the planned experiment is loaded here and now, and the keys that are left
        // steer its screens
        if let Some(opts) = app.depart() {
            let (loaded, scene) = Pipeline::load(&cli.planned(opts), &|line| note(&line))?;
            app.apply(Msg::Loaded(Box::new(scene), true));
            (app.boot, app.anim, app.t) = (None, 2.0, cli.t * app.scene.time.span());
            pipeline = Some(loaded);
        }
    }
    worker.settle(&mut app);
    if let Some(pipeline) = &pipeline {
        app.refresh();
        measured(&mut app, pipeline);
    }
    emit(cli, &app)
}

/// Writes the frame of `app` where the command line wants it.
fn emit(cli: &Cli, app: &App) -> Result<()> {
    emit_buffer(cli, export::frame(app, cli.size.0, cli.size.1))
}

fn emit_buffer(cli: &Cli, mut buf: ratatui::buffer::Buffer) -> Result<()> {
    if cli.no_truecolor {
        theme::downgrade(&mut buf);
    }
    if let Some(path) = &cli.export_svg {
        let svg = export::svg(&buf);
        if cli.imaging.image.is_some() {
            doppio_tui::image::create_snapshot(path).and_then(|mut f| f.write_all(svg.as_bytes()))
        } else {
            std::fs::write(path, svg)
        }
        .with_context(|| format!("cannot write {}", path.display()))?;
    }
    if cli.snapshot.is_some() {
        let frame = if cli.ansi { export::ansi(&buf) } else { export::text(&buf) };
        // A reader that stops early (`crema --snapshot globe | head`) is not an error.
        if let Err(e) = stdout().write_all(frame.as_bytes())
            && e.kind() != std::io::ErrorKind::BrokenPipe
        {
            return Err(e.into());
        }
    }
    Ok(())
}

/// Builds the scene and then measures the museum, off the interface thread; everything goes back as messages.
fn load(opts: Option<Options>, pipeline: Arc<OnceLock<Pipeline>>, tx: Sender<Msg>) {
    let Some(opts) = opts else {
        let _ =
            tx.send(Msg::Progress("synthetic scene: Keplerian orbits, uniform Earth rotation, simple media".into()));
        let _ = tx.send(Msg::Loaded(Box::new(Scene::demo()), false));
        return;
    };
    let progress = |line: String| {
        let _ = tx.send(Msg::Progress(line));
    };
    match Pipeline::load(&opts, &progress) {
        Ok((loaded, scene)) => {
            let (stride, ids) = (scene.coarse, scene.defects.iter().map(|d| d.id.clone()).collect::<Vec<_>>());
            let pipeline = pipeline.get_or_init(|| loaded);
            let _ = tx.send(Msg::Loaded(Box::new(scene), true));
            // ponytail: one context per defect, one after the other (about half a second each on GR035); the
            // stations of each run in parallel. Run several defects at once if the registry grows.
            for (k, id) in ids.iter().enumerate() {
                if tx.send(Msg::Defect(k, measure(pipeline, id, stride))).is_err() {
                    break; // the interface is gone
                }
            }
        }
        Err(e) => {
            let _ = tx.send(Msg::Failed { error: format!("{e:#}"), hint: real::hint(&e, &opts) });
        }
    }
}

fn interactive(cli: &Cli) -> Result<()> {
    let mut app = if cli.explores() { App::explore(cli.explore()?) } else { App::loading() };
    app.preset = real::legacy_ids(&cli.legacy)?;
    cli.arrange(&mut app, crossterm::terminal::size().map_or(120, |size| size.0))?;
    let (tx, rx) = mpsc::channel();
    let (asks, requests) = mpsc::channel();
    let pipeline = Arc::new(OnceLock::new());
    let (opts, shared, sender) = (cli.options(), pipeline.clone(), tx.clone());
    if app.explore.is_some() {
        let worker = cli.worker();
        std::thread::spawn(move || explore::worker::run(worker, requests, sender));
    } else {
        std::thread::spawn(move || load(opts, shared, sender));
    }

    let truecolor =
        !cli.no_truecolor && std::env::var("COLORTERM").is_ok_and(|v| v.contains("truecolor") || v.contains("24bit"));
    let mut terminal = ratatui::init();
    let _ = execute!(stdout(), EnableMouseCapture);
    let wires = Wires { rx, tx, pipeline, asks };
    let result = run(&mut terminal, &mut app, truecolor, cli, &wires);
    let _ = execute!(stdout(), DisableMouseCapture);
    ratatui::restore();
    result?;
    // a scene that could not be built is also said where it stays readable
    if let Some((error, hint)) = &app.failed {
        let hint = hint.as_ref().map_or(String::new(), |h| format!("\nhint: {h}"));
        bail!("{error}{hint}");
    }
    Ok(())
}

/// What connects the event loop to the background workers.
struct Wires {
    /// What the workers say, and the end they say it into.
    rx: Receiver<Msg>,
    tx: Sender<Msg>,
    /// The pipeline of an experiment, once it is loaded.
    pipeline: Arc<OnceLock<Pipeline>>,
    /// Requests to the worker of explore mode.
    asks: Sender<(u64, Request)>,
}

fn run(
    terminal: &mut ratatui::DefaultTerminal,
    app: &mut App,
    truecolor: bool,
    cli: &Cli,
    wires: &Wires,
) -> Result<()> {
    let Wires { rx, tx, pipeline, asks } = wires;
    // a planned experiment opened from the Plan tab has a pipeline and a loader of its own
    let (mut pipeline, mut loader) = (pipeline.clone(), None::<Receiver<Msg>>);
    let size = terminal.size()?;
    app.size = (size.width, size.height);
    let mut last = Instant::now();
    let mut effect: Option<Effect> = None;
    let (mut script, mut pressed) = (cli.keys.iter(), Instant::now());
    while !app.quit {
        let dt = last.elapsed();
        last = Instant::now();
        let (screen, tab, booting) = (app.screen, app.explore.as_ref().map(|e| e.tab), app.boot.is_some());
        rx.try_iter().for_each(|msg| app.apply(msg));
        loader.iter().flat_map(Receiver::try_iter).for_each(|msg| app.apply(msg));
        // the proposals of an agent are read again when their file changes on disk
        if let Some(e) = &mut app.explore
            && e.plan.poll()
        {
            e.refresh();
        }
        if let Some(opts) = app.depart() {
            let (opts, (sender, receiver)) = (cli.planned(opts), mpsc::channel());
            // (a loader still measuring the museum of an earlier plan stops when it finds its channel closed)
            (pipeline, loader) = (Arc::new(OnceLock::new()), Some(receiver));
            let shared = pipeline.clone();
            std::thread::spawn(move || load(Some(opts), shared, sender));
        } else if app.explore.is_some() {
            loader = None;
        }
        // a changed set of enabled defects: the pipeline recomputes in its own thread
        if let Some((generation, ids)) = app.request.take() {
            let (pipeline, tx) = (pipeline.clone(), tx.clone());
            std::thread::spawn(move || {
                let Some(pipeline) = pipeline.get() else { return };
                let _ = tx.send(Msg::Legacy(generation, pipeline.change(&ids, 1).map_err(|e| e.to_string())));
            });
        }
        app.tick(dt.as_secs_f64());
        // explore mode: what the state now needs goes to its worker
        if let Some(ask) = app.explore.as_mut().and_then(|e| e.request.take()) {
            let _ = asks.send(ask);
        }
        if booting && app.boot.is_none() {
            effect = Some(ui::boot_fade());
        }
        terminal.draw(|f| {
            ui::view(app, f);
            let area = ui::content(f.area());
            if let Some(e) = effect.as_mut().filter(|e| e.running()) {
                e.process(tachyonfx::Duration::from_millis(dt.as_millis() as u32), f.buffer_mut(), area);
            }
            if !truecolor {
                theme::downgrade(f.buffer_mut());
            }
        })?;
        // the scripted keys, once there is a scene to steer (or none will come)
        let scripted = script.len() > 0;
        let ready = app.boot.is_none() || app.failed.is_some();
        if scripted && ready && pressed.elapsed() >= Duration::from_millis(600) {
            press(app, *script.next().unwrap_or(&KeyCode::Null));
            pressed = Instant::now();
        }
        // ~30 frames per second while something moves or is on its way, otherwise wait for input.
        let busy = app.animating() || scripted || effect.as_ref().is_some_and(Effect::running);
        // (a real-time clock in explore mode moves once a second: four frames are plenty)
        let calm =
            app.explore.as_ref().is_some_and(|e| !e.busy()) && app.boot.is_none() && SPEEDS[app.speed].abs() <= 1.0;
        let moving = effect.as_ref().is_some_and(Effect::running) || scripted;
        let wait = Duration::from_millis(if calm && !moving {
            250
        } else if busy {
            33
        } else {
            500
        });
        if event::poll(wait.saturating_sub(last.elapsed()))? {
            update(app, event::read()?);
            while event::poll(Duration::ZERO)? {
                update(app, event::read()?);
            }
        }
        if app.screen != screen {
            effect = Some(ui::transition(app.screen.index() > screen.index()));
        }
        let now = app.explore.as_ref().map(|e| e.tab);
        if now != tab {
            effect = Some(ui::transition(now.map(Tab::index) > tab.map(Tab::index)));
        }
    }
    Ok(())
}

/// The settings in force, as the file that would say the same.
fn print_settings(cli: &Cli, path: Option<PathBuf>, found: bool) {
    let from = match (path, found) {
        (Some(path), true) => format!("{}, then the command line", path.display()),
        (Some(path), false) => format!("the defaults ({} is not there), then the command line", path.display()),
        (None, _) => "the defaults (no home directory to look for crema.toml in), then the command line".to_string(),
    };
    println!("# crema settings: {from}\n# CREMA_SETTINGS=<file> names another file\n\n{}", cli.set.to_toml());
}

fn inspect(cli: &Cli, path: &std::path::Path) -> Result<()> {
    use doppio::doppio_image::MAS;
    use doppio::image::{ImageOptions, ReconstructionRequest, Selection};
    let args = &cli.imaging;
    doppio::image::check_image_outputs(path, cli.export_svg.as_deref())?;
    if cli.snapshot.as_deref().or(cli.screen.as_deref()).is_some_and(|name| name != "image") {
        bail!("use --snapshot image or --screen image with --image");
    }
    let selection = Selection { source: args.source.clone(), ..Default::default() };
    let opt = ImageOptions { n: args.npix.unwrap_or(256), cell: args.cell.map(|c| c * MAS), ..Default::default() }
        .with_backend(args.backend.as_deref().unwrap_or("cpu"))?;
    let request = ReconstructionRequest {
        deconvolve: args.deconvolve.as_deref(),
        iterations: args.iterations,
        threshold: args.threshold,
        regularization: args.regularization,
        smoothness: args.smoothness,
        self_cal: args.self_cal,
    };
    if args.export_view.is_some() && opt.n > 512 {
        bail!("--export-view supports up to 512 pixels per side");
    }
    let headless = cli.snapshot.is_some() || cli.export_svg.is_some() || args.export_view.is_some();
    if !headless {
        if !stdout().is_terminal() {
            bail!("use --snapshot image or --export-svg FILE outside a terminal");
        }
        eprintln!("Imaging calibrated visibilities and fitting the source…");
    }
    let mut view = doppio_tui::image::View::open(path, &selection, &opt, request)?;
    if let Some(output) = args.export_view.as_deref() {
        view.export_view(output).with_context(|| format!("cannot save {}", output.display()))?;
        if cli.snapshot.is_none() {
            return Ok(());
        }
    }
    view.arrange(cli.mode.unwrap_or(0), cli.zoom.unwrap_or(0), cli.help_overlay);
    for key in &cli.keys {
        if !view.key(*key) {
            return Ok(());
        }
    }
    if headless {
        let area = ratatui::layout::Rect::new(0, 0, cli.size.0, cli.size.1);
        let mut buf = ratatui::buffer::Buffer::empty(area);
        view.render(&mut buf, area);
        return emit_buffer(cli, buf);
    }
    let color =
        !cli.no_truecolor && std::env::var("COLORTERM").is_ok_and(|v| v.contains("truecolor") || v.contains("24bit"));
    let mut terminal = ratatui::init();
    let result = (|| -> Result<()> {
        loop {
            terminal.draw(|f| {
                let area = f.area();
                view.render(f.buffer_mut(), area);
                if !color {
                    theme::downgrade(f.buffer_mut());
                }
            })?;
            if let Event::Key(key) = event::read()?
                && key.kind != event::KeyEventKind::Release
                && ((key.modifiers.contains(KeyModifiers::CONTROL) && key.code == KeyCode::Char('c'))
                    || !view.key(key.code))
            {
                return Ok(());
            }
        }
    })();
    ratatui::restore();
    result
}

fn main() -> ExitCode {
    let mut cli = Cli::parse();
    match cli.settle() {
        Ok((path, found)) if cli.settings => {
            print_settings(&cli, path, found);
            return ExitCode::SUCCESS;
        }
        Ok(_) => {}
        Err(e) => {
            eprintln!("error: {e:#}");
            return ExitCode::from(1);
        }
    }
    let result = if let Some(path) = cli.imaging.image.as_deref() {
        inspect(&cli, path)
    } else {
        match cli.snapshot.is_some() || cli.export_svg.is_some() {
            true => frame(&cli).map_err(|e| {
                // what to do about it, as the interface would say on its boot screen
                match cli.options().and_then(|opts| real::hint(&e, &opts)) {
                    Some(hint) => e.context(format!("hint: {hint}")),
                    None => e,
                }
            }),
            false => interactive(&cli),
        }
    };
    let Err(e) = result else { return ExitCode::SUCCESS };
    // the cause first, a hint (the outermost context) last
    let mut chain: Vec<String> = e.chain().map(ToString::to_string).collect();
    let hint = if chain[0].starts_with("hint: ") { Some(chain.remove(0)) } else { None };
    eprintln!("error: {}", chain.join(": "));
    hint.iter().for_each(|h| eprintln!("{h}"));
    // as `doppio`: 3 for data missing from the store or a name that is not known, 1 otherwise
    let missing = e.chain().any(|c| matches!(c.downcast_ref::<Error>(), Some(Error::Missing(_))));
    ExitCode::from(if missing { 3 } else { 1 })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn command_line_is_well_formed() {
        use clap::CommandFactory;
        Cli::command().debug_assert();
        let cli = Cli::parse_from([
            "crema",
            "x.vix",
            "--spacecraft",
            "mex",
            "--near-field",
            "M36*,MEXFLYBY",
            "--keys",
            "3,enter,q",
        ]);
        assert_eq!(cli.keys, [KeyCode::Char('3'), KeyCode::Enter, KeyCode::Char('q')]);
        let opts = cli.options().unwrap();
        assert_eq!((opts.near_field.len(), opts.step), (2, 120.0));
        assert!(Cli::parse_from(["crema"]).options().is_none() && Cli::parse_from(["crema"]).explores());
        // the synthetic scene: on request, or when one of its screens is asked for by name
        assert!(!Cli::parse_from(["crema", "--demo"]).explores());
        assert!(!Cli::parse_from(["crema", "--snapshot", "globe"]).explores());
        // (the settings of whoever runs the test are not read: an empty file stands in)
        // SAFETY: no other thread of this test binary reads or writes the environment.
        unsafe { std::env::set_var("CREMA_SETTINGS", std::env::temp_dir().join("crema-no-such-settings.toml")) };
        let parse = |args: &[&str]| {
            let mut cli = Cli::parse_from(args);
            cli.settle().unwrap();
            cli
        };
        let cli = parse(&["crema", "--snapshot", "sites", "--at", "2013-12-29T07:00:00", "--station", "Hh"]);
        assert!(cli.explores() && cli.at == Some(1_388_300_400.0) && cli.set.tab == "sites");
        assert_eq!(cli.explore().unwrap().sites[cli.explore().unwrap().site].name, "HARTRAO");
        // experiment options make no sense without an experiment
        assert!(Cli::try_parse_from(["crema", "--spacecraft", "mex"]).is_err());
        // the Plan tab: its array from the command line; and a planned experiment names a spacecraft of the library
        let cli = parse(&["crema", "--screen", "plan", "--stations", "Hh,On", "--keys", "o,backspace"]);
        assert!(cli.explores() && cli.explore().unwrap().plan.picked.len() == 2 && cli.keys[1] == KeyCode::Backspace);
        assert!(parse(&["crema", "--stations", "nowhere"]).explore().is_err());
        // the command line over the settings: switches with and without a value, the pins, and what they reach
        let cli = parse(&["crema", "--auto-update=false", "--extrapolate", "--network", "VLBA"]);
        assert!(
            !cli.set.auto_update && cli.set.extrapolate && cli.set.station == "EFLSBERG" && cli.set.tab == "spacecraft"
        );
        assert_eq!(cli.explore().unwrap().pin_network.as_deref(), Some("VLBA"));
        assert!(!parse(&["crema", "x.vex", "--extrapolate=false"]).options().unwrap().extrapolate);
        assert!(parse(&["crema", "--station", "nowhere"]).explore().is_err());
        assert!(parse(&["crema", "--proposals", "no-such-file.json"]).explore().is_err());
        assert!(Cli::try_parse_from(["crema", "x.vex", "--proposals", "p.json"]).is_err());
        let planned = Cli::parse_from(["crema", "x.vex", "--craft", "juice", "--step", "60"]);
        let opts = planned.planned(Options { vex: "y.vex".into(), ..planned.options().unwrap() });
        assert_eq!((opts.craft.as_deref(), opts.step, opts.vex.to_str()), (Some("juice"), 60.0, Some("y.vex")));
    }
}
