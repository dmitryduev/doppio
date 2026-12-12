//! `App`: plain state. `update` folds terminal events into it, `apply` what the background workers send, `tick`
//! advances the clocks. No drawing and no computing here.

use crossterm::event::{Event, KeyCode, KeyEventKind, KeyModifiers, MouseButton, MouseEventKind};

use crate::explore::{self, Explore};
use crate::real::Options;
use crate::scene::{Change, Measured, Scene};
use crate::screens::uv::Beam;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Screen {
    Mission,
    Orrery,
    Globe,
    Wavefront,
    Observables,
    Uv,
    Museum,
    Data,
    Papers,
}

/// Number of screens.
pub const SCREENS: usize = 9;

impl Screen {
    pub const ALL: [Screen; SCREENS] = [
        Screen::Mission,
        Screen::Orrery,
        Screen::Globe,
        Screen::Wavefront,
        Screen::Observables,
        Screen::Uv,
        Screen::Museum,
        Screen::Data,
        Screen::Papers,
    ];
    pub fn index(self) -> usize {
        self as usize
    }
    /// Name on the command line and in snapshot file names.
    pub fn slug(self) -> &'static str {
        ["mission", "orrery", "globe", "wavefront", "observables", "uv", "museum", "data", "papers"][self.index()]
    }
    pub fn title(self) -> &'static str {
        ["Mission", "Orrery", "Globe", "Wavefront", "Observables", "uv-plane", "Museum", "Data", "Papers"][self.index()]
    }
    pub fn from_slug(s: &str) -> Option<Screen> {
        Screen::ALL.into_iter().find(|x| x.slug() == s)
    }
    /// Number of zoom levels (`z`) and of overlay modes (`t`).
    pub fn zooms(self) -> usize {
        [2, 3, 3, 7, 4, 4, 2, 1, 3][self.index()]
    }
    pub fn modes(self) -> usize {
        [2, 2, 3, 3, 3, 2, 2, 1, 1][self.index()]
    }
    /// One sentence on what the screen is for (help overlay).
    pub fn about(self) -> &'static str {
        match self {
            Screen::Mission => {
                "Who can see the target when, who observes, who is transmitting, and what the link is doing right now."
            }
            Screen::Orrery => "Where everything is, with light pulses that take the true light time there and back.",
            Screen::Globe => "The Earth from the spacecraft: day and night, who has it in the sky, and the baselines.",
            Screen::Wavefront => {
                "Why near-field VLBI needs its own model: a curved wavefront against a quasar's plane wave."
            }
            Screen::Observables => {
                "Delay of the selected baseline and Doppler of the selected station, and the fringes."
            }
            Screen::Uv => "The uv coverage as it accumulates, and the beam it synthesises.",
            Screen::Museum => {
                "Every defect of the legacy software, and what it does to this experiment, station by station."
            }
            Screen::Data => "The files behind the scene: ephemerides, Earth orientation, media, schedule.",
            Screen::Papers => "The two published residual offsets against what doppio can and cannot explain.",
        }
    }
    /// The keys with a meaning of their own on this screen: (key, word for the status bar, what it does).
    pub fn keys(self) -> &'static [(&'static str, &'static str, &'static str)] {
        match self {
            Screen::Mission => &[
                ("z", "span", "timeline over the whole window / 6 h around now"),
                ("t", "colours", "colour the timeline by elevation / by what the station is scheduled on"),
                ("enter", "tracks", "timeline and elevation tracks on the full screen"),
            ],
            Screen::Orrery => &[
                ("z", "scale", "inner solar system / the target's planet / Earth and Moon"),
                ("t", "orbits", "orbits on / off"),
                ("[ ]", "light", "slower / faster light: it follows the simulated clock"),
            ],
            Screen::Globe => &[
                ("z", "view", "view from the spacecraft / above the selected station / above the north pole"),
                ("t", "arcs", "baselines of the selected station / all co-visible / none"),
                ("r", "swap", "swap the selected and the reference station"),
            ],
            Screen::Wavefront => &[
                ("z Z", "curvature", "curvature exaggeration, from true scale (×1) to ×20000"),
                ("t", "fronts", "curved and plane fronts / curved only / plane only"),
                ("r", "swap", "measure the delays from the other station"),
            ],
            Screen::Observables => &[
                ("z", "span", "whole window / 8 h / 2 h / 30 min around now"),
                ("t", "view", "totals / term by term / legacy − modern"),
                ("w", "fringes", "fringe source: curvature / tropo / iono / gravity / legacy defects"),
                ("enter", "", "fringe waterfall on the full screen"),
            ],
            Screen::Uv => &[
                ("z", "field", "beam field of view ±2 / ±4 / ±8 / ±16 mas"),
                ("t", "tracks", "all baselines / only those of the reference station"),
                ("r", "swap", "swap the selected and the reference station"),
            ],
            Screen::Museum => &[
                ("↑↓", "defect", "select a defect"),
                ("enter", "toggle", "switch the selected defect on / off: the observables are recomputed with it"),
                ("t", "matrix", "station matrix of the delay / of the Doppler change"),
                ("z", "panel", "curves / station matrix (below 150 columns)"),
            ],
            Screen::Data => &[("↑↓", "row", "select a row")],
            Screen::Papers => &[("z", "paper", "both papers / GR035 (Mars Express) / EM081c (Venus Express)")],
        }
    }
}

/// Simulated seconds per wall-clock second: `[` and `]` walk this ladder, through zero into the past.
pub const SPEEDS: [f64; 15] =
    [-14_400.0, -3600.0, -900.0, -300.0, -60.0, -10.0, -1.0, 0.0, 1.0, 10.0, 60.0, 300.0, 900.0, 3600.0, 14_400.0];
/// Where real time and the speed an experiment starts at (×300) are on the ladder.
pub const REAL_TIME: usize = 8;
pub const BRISK: usize = 11;
/// The status bar shows what a background job could not do for this long [s].
pub const FAILURE_SECS: f64 = 8.0;
/// Length of the boot animation [s].
pub const BOOT_SECS: f64 = 2.8;
/// Number of fringe-waterfall sources (`w`).
pub const WATERFALLS: usize = 5;

/// What the background workers tell the interface.
pub enum Msg {
    /// One line of what is being done right now.
    Progress(String),
    /// The scene is there; `live`: a pipeline stands behind it and recomputes on request.
    Loaded(Box<Scene>, bool),
    /// The scene could not be built.
    Failed { error: String, hint: Option<String> },
    /// What defect `0` does to this experiment.
    Defect(usize, Measured),
    /// The observables with the enabled defects, for request number `0`: legacy minus modern on the full grid.
    Legacy(u64, Result<Change, String>),
    /// What the worker of explore mode has to say.
    Explore(explore::Reply),
}

/// The legacy-against-modern overlay of the enabled defects.
pub enum Legacy {
    /// No defect is switched on.
    Off,
    /// The pipeline is recomputing the observables.
    Computing,
    /// Legacy minus modern on the full time grid.
    Ready(Change),
    Failed(String),
}

pub struct App {
    /// Explore mode: no experiment, the library and the stations instead (`scene` is then the empty one).
    pub explore: Option<Explore>,
    /// The way from the Plan tab to the experiment screens: the planned experiment the event loop is to load
    /// ([`App::depart`]), and explore mode as it was left, for the way back (backspace).
    pub open: Option<Options>,
    pub parked: Option<Explore>,
    pub scene: Scene,
    pub screen: Screen,
    /// Simulated time [s since the scene epoch].
    pub t: f64,
    pub playing: bool,
    /// Index into `SPEEDS`.
    pub speed: usize,
    /// Wall-clock seconds since start: drives ambient animation, frozen in snapshots.
    pub anim: f64,
    /// Seconds into the boot animation, `None` once it is over.
    pub boot: Option<f64>,
    /// The scene is still being built: the boot screen stays up and shows `progress`.
    pub loading: bool,
    /// What the loader said, oldest first.
    pub progress: Vec<String>,
    /// Why there is no scene: (error, what to do about it).
    pub failed: Option<(String, Option<String>)>,
    /// Selected and reference receiving stations (indices into `scene.stations`); together they are "the" baseline.
    pub sel: usize,
    pub reference: usize,
    /// Per-screen zoom level and overlay mode.
    pub zoom: [usize; SCREENS],
    pub mode: [usize; SCREENS],
    /// Main visual maximised.
    pub focus: bool,
    pub help: bool,
    pub quit: bool,
    /// Bug museum: selected defect and which defects are switched on.
    pub defect: usize,
    pub enabled: Vec<bool>,
    /// Defect ids to switch on as soon as the scene is there (`--legacy`).
    pub preset: Vec<String>,
    pub legacy: Legacy,
    /// A pipeline recomputes the observables when the enabled set changes; without one (the demo) the enabled
    /// defects' own series are added up.
    pub live: bool,
    /// Number of the latest recomputation request, and the request the event loop has yet to hand to the pipeline.
    pub generation: u64,
    pub request: Option<(u64, Vec<String>)>,
    pub data_row: usize,
    pub waterfall: usize,
    /// Dirty-beam accumulator of the uv screen (derived state, see `refresh`).
    pub beam: Beam,
    /// Terminal size in cells, for mouse hit-testing.
    pub size: (u16, u16),
    /// The last thing a background job could not do, and the `anim` time it said so: the status bar shows it
    /// for [`FAILURE_SECS`].
    pub failure: Option<(String, f64)>,
    /// What a background job has to report that is not a failure (an orbit that was fetched again), shown likewise.
    pub news: Option<(String, f64)>,
}

impl App {
    pub fn new(scene: Scene) -> Self {
        let code = |c: &str| scene.stations.iter().take(scene.n_rx()).position(|s| s.code == c);
        App {
            sel: code("Hh").unwrap_or(0),
            reference: code("Ys").unwrap_or(1.min(scene.n_rx().saturating_sub(1))),
            enabled: vec![false; scene.defects.len()],
            explore: None,
            open: None,
            parked: None,
            scene,
            screen: Screen::Mission,
            t: 0.0,
            playing: true,
            speed: BRISK,
            anim: 0.0,
            boot: Some(0.0),
            loading: false,
            progress: vec![],
            failed: None,
            zoom: [0, 0, 0, 5, 0, 1, 0, 0, 0],
            mode: [0; SCREENS],
            focus: false,
            help: false,
            quit: false,
            defect: 0,
            preset: vec![],
            legacy: Legacy::Off,
            live: false,
            generation: 0,
            request: None,
            data_row: 0,
            waterfall: 0,
            beam: Beam::default(),
            size: (80, 24),
            failure: None,
            news: None,
        }
    }
    /// An app whose scene is still on its way (see [`Msg::Loaded`]).
    pub fn loading() -> Self {
        App { loading: true, ..App::new(Scene::empty()) }
    }
    /// An app in explore mode: the clock runs in real time.
    pub fn explore(explore: Explore) -> Self {
        App { explore: Some(explore), speed: REAL_TIME, ..App::new(Scene::empty()) }
    }
    /// Leaves explore mode for the planned experiment of [`App::open`]: the boot screen is up until its scene
    /// arrives as [`Msg::Loaded`]. Returns what to load.
    pub fn depart(&mut self) -> Option<Options> {
        let opts = self.open.take()?;
        (self.parked, self.loading, self.boot, self.failed) = (self.explore.take(), true, Some(0.0), None);
        (self.screen, self.speed, self.playing, self.focus) = (Screen::Mission, BRISK, true, false);
        self.progress.clear();
        Some(opts)
    }
    /// Back to explore mode as [`App::depart`] left it.
    pub fn back(&mut self) {
        if let Some(e) = self.parked.take() {
            (self.explore, self.speed, self.scene) = (Some(e), REAL_TIME, Scene::empty());
            (self.loading, self.boot, self.failed, self.focus) = (false, None, None, false);
            (self.enabled, self.legacy, self.request) = (vec![], Legacy::Off, None);
        }
    }
    /// Folds a message of a background worker into the state.
    pub fn apply(&mut self, msg: Msg) {
        let failed = match &msg {
            Msg::Failed { error, .. } => Some(error.clone()),
            Msg::Defect(_, Measured::Unavailable(why)) | Msg::Legacy(_, Err(why)) => Some(why.clone()),
            Msg::Explore(reply) => reply.failure(),
            _ => None,
        };
        if let Some(why) = failed {
            self.failure = Some((why, self.anim));
        }
        if let Msg::Explore(explore::Reply::Refreshed { news, .. }) = &msg {
            self.news = Some((news.clone(), self.anim)).filter(|n| !n.0.is_empty());
        }
        match msg {
            Msg::Explore(reply) => {
                // (the worker of explore mode may still answer while an experiment is on screen)
                if let Some(e) = self.explore.as_mut().or(self.parked.as_mut()) {
                    e.apply(reply);
                }
            }
            Msg::Progress(line) => self.progress.push(line),
            Msg::Failed { error, hint } => self.failed = Some((error, hint)),
            Msg::Loaded(scene, live) => {
                let fresh = App::new(*scene);
                (self.scene, self.sel, self.reference) = (fresh.scene, fresh.sel, fresh.reference);
                self.enabled = self.scene.defects.iter().map(|d| self.preset.contains(&d.id)).collect();
                (self.loading, self.live, self.t, self.beam) = (false, live, 0.0, Beam::default());
                self.defect = self.enabled.iter().position(|on| *on).unwrap_or(0);
                self.recompute();
            }
            Msg::Defect(k, measured) => {
                if let Some(d) = self.scene.defects.get_mut(k) {
                    d.measured = measured;
                    // without a pipeline the overlay is the sum of the defects' own series
                    if !self.live && self.enabled.get(k) == Some(&true) {
                        self.recompute();
                    }
                }
            }
            Msg::Legacy(generation, result) if generation == self.generation => {
                self.legacy = match result {
                    Ok(change) => Legacy::Ready(change),
                    Err(why) => Legacy::Failed(why),
                };
            }
            Msg::Legacy(..) => {} // an answer to a request that has been overtaken
        }
        self.refresh();
    }
    /// Ids of the defects switched on.
    pub fn enabled_ids(&self) -> Vec<String> {
        self.scene.defects.iter().zip(&self.enabled).filter(|(_, on)| **on).map(|(d, _)| d.id.clone()).collect()
    }
    /// Brings the legacy overlay in line with the enabled defects: asks the pipeline, or adds the series up.
    fn recompute(&mut self) {
        self.generation += 1;
        let ids = self.enabled_ids();
        self.request = None;
        self.legacy = if ids.is_empty() {
            Legacy::Off
        } else if self.live {
            self.request = Some((self.generation, ids));
            Legacy::Computing
        } else {
            let mut sum = Change::default();
            for (d, _) in self.scene.defects.iter().zip(&self.enabled).filter(|(_, on)| **on) {
                if let Measured::Done(change) = &d.measured {
                    sum.add(change);
                }
            }
            Legacy::Ready(sum)
        };
    }
    /// Switches defect `k` on or off.
    pub fn toggle(&mut self, k: usize) {
        if let Some(on) = self.enabled.get_mut(k) {
            *on = !*on;
            self.recompute();
        }
    }
    /// The legacy overlay, when there is one to show.
    pub fn overlay(&self) -> Option<&Change> {
        match &self.legacy {
            Legacy::Ready(change) => Some(change),
            _ => None,
        }
    }
    /// Fractional sample index of the current time.
    pub fn idx(&self) -> f64 {
        self.scene.time.index(self.t)
    }
    /// Nearest sample index of the current time.
    pub fn i(&self) -> usize {
        self.scene.time.nearest(self.t)
    }
    pub fn zoom(&self) -> usize {
        self.zoom[self.screen.index()]
    }
    pub fn mode(&self) -> usize {
        self.mode[self.screen.index()]
    }
    /// Fractional-sample window of `hours` around the current time, kept inside the grid; `None` is everything.
    pub fn window(&self, hours: Option<f64>) -> (f64, f64) {
        let last = self.scene.time.n.saturating_sub(1) as f64;
        let half = hours.map_or(f64::INFINITY, |h| h * 1800.0 / self.scene.time.step);
        if 2.0 * half >= last {
            return (0.0, last);
        }
        let lo = (self.idx() - half).clamp(0.0, last - 2.0 * half);
        (lo, lo + 2.0 * half)
    }
    /// True while something moves on screen without input, or a background worker may report.
    pub fn animating(&self) -> bool {
        let measuring = self.live && self.scene.defects.iter().any(|d| d.measured.pending());
        self.boot.is_some()
            || self.explore.as_ref().is_some_and(Explore::busy)
            || self.failing().is_some()
            || (self.playing && SPEEDS[self.speed] != 0.0)
            || self.screen == Screen::Wavefront
            || measuring
            || matches!(self.legacy, Legacy::Computing)
    }
    /// What runs in the background right now, one short label a job: the status bar shows the first and counts
    /// the rest.
    pub fn jobs(&self) -> Vec<String> {
        if let Some(e) = &self.explore {
            return e.jobs();
        }
        let mut jobs = vec![];
        let (n, left) = (self.scene.defects.len(), self.scene.defects.iter().filter(|d| d.measured.pending()).count());
        if self.live && left > 0 {
            jobs.push(format!("measuring the museum · {} of {n}", n - left));
        }
        if matches!(self.legacy, Legacy::Computing) {
            jobs.push(format!("recomputing with {} defects", self.enabled.iter().filter(|on| **on).count()));
        }
        jobs
    }
    /// The failure the status bar still shows.
    pub fn failing(&self) -> Option<&str> {
        self.failure.as_ref().filter(|f| self.anim - f.1 < FAILURE_SECS).map(|f| f.0.as_str())
    }
    /// The news the status bar still shows.
    pub fn reporting(&self) -> Option<&str> {
        self.news.as_ref().filter(|n| self.anim - n.1 < FAILURE_SECS).map(|n| n.0.as_str())
    }
    /// One step along [`SPEEDS`].
    pub fn shift_speed(&mut self, up: bool) {
        self.speed = if up { (self.speed + 1).min(SPEEDS.len() - 1) } else { self.speed.saturating_sub(1) };
    }
    /// Advances the clocks by `dt` wall-clock seconds.
    pub fn tick(&mut self, dt: f64) {
        self.anim += dt;
        if let Some(b) = &mut self.boot {
            *b += dt;
            if *b >= BOOT_SECS && !self.loading {
                self.boot = None;
            }
        }
        if let Some(e) = self.explore.as_mut().filter(|_| self.playing && self.boot.is_none()) {
            e.tick(dt * SPEEDS[self.speed]);
        } else if self.playing && self.boot.is_none() {
            self.t = (self.t + dt * SPEEDS[self.speed]).rem_euclid(self.scene.time.span().max(1.0));
        }
        self.refresh();
    }
    /// Brings derived state in line with the plain state. Call after changing time or screen by hand.
    pub fn refresh(&mut self) {
        if let Some(e) = &mut self.explore {
            e.refresh();
        } else if self.screen == Screen::Uv && !self.loading {
            self.beam.update(&self.scene, self.i(), crate::screens::uv::fov_mas(self.zoom()));
        }
    }
    /// Freezes the app on a deterministic frame: screen `name` (or `boot`) at fraction `t` of the observing window
    /// (of the animation for `boot`), ambient animation clock fixed.
    pub fn still(&mut self, name: &str, t: f64) -> Result<(), String> {
        self.anim = 2.0;
        self.boot = None;
        if name == "boot" {
            self.boot = Some(t * BOOT_SECS);
        } else if let Some(e) = &mut self.explore {
            e.tab = explore::Tab::from_slug(name).ok_or_else(|| format!("unknown tab `{name}`"))?;
        } else {
            self.screen = Screen::from_slug(name).ok_or_else(|| format!("unknown screen `{name}`"))?;
            self.t = t.clamp(0.0, 1.0) * self.scene.time.span();
        }
        self.refresh();
        Ok(())
    }
    fn scrub(&mut self, fraction: f64) {
        let span = self.scene.time.span();
        self.t = (self.t + fraction * span).clamp(0.0, span);
    }
    fn select(&mut self, step: isize) {
        let wrap = |i: usize, n: usize| (i as isize + step).rem_euclid(n.max(1) as isize) as usize;
        match self.screen {
            Screen::Museum => self.defect = wrap(self.defect, self.scene.defects.len()),
            Screen::Data => self.data_row = wrap(self.data_row, self.scene.data.len()),
            _ => {
                self.sel = wrap(self.sel, self.scene.n_rx());
                if self.sel == self.reference {
                    self.sel = wrap(self.sel, self.scene.n_rx());
                }
            }
        }
    }
    fn go(&mut self, screen: Screen) {
        self.screen = screen;
    }
}

/// Folds one terminal event into the state.
pub fn update(app: &mut App, ev: Event) {
    match ev {
        Event::Key(k) if k.kind != KeyEventKind::Release => key(app, k.code, k.modifiers),
        Event::Mouse(_) if app.loading => {}
        Event::Mouse(m) => match m.kind {
            MouseEventKind::ScrollDown | MouseEventKind::ScrollUp if app.explore.is_some() => {
                let step = if m.kind == MouseEventKind::ScrollDown { 600.0 } else { -600.0 };
                app.explore.iter_mut().for_each(|e| e.clock += step);
            }
            MouseEventKind::ScrollDown => app.scrub(0.005),
            MouseEventKind::ScrollUp => app.scrub(-0.005),
            MouseEventKind::Down(MouseButton::Left) if m.row == 0 => {
                let width = app.size.0;
                if let Some(e) = &mut app.explore {
                    e.tab = explore::tab_at(e, width, m.column).unwrap_or(e.tab);
                } else if let Some(s) = crate::ui::tab_at(app, m.column) {
                    app.go(s);
                }
            }
            _ => {}
        },
        Event::Resize(w, h) => app.size = (w, h),
        _ => {}
    }
    app.refresh();
}

fn key(app: &mut App, code: KeyCode, mods: KeyModifiers) {
    // a filter being typed takes every character, `q` included
    let typing = app.explore.as_ref().is_some_and(|e| e.typing) && app.boot.is_none() && !app.help;
    let quit =
        (code == KeyCode::Char('q') && !typing) || (code == KeyCode::Char('c') && mods.contains(KeyModifiers::CONTROL));
    // with no scene, any key but a pending one leaves: back to the plan it was to come from, else out
    if app.failed.is_some() && app.loading && app.parked.is_some() && !quit {
        return app.back();
    }
    if quit || (app.failed.is_some() && app.loading) {
        app.quit = true;
        return;
    }
    if app.loading {
        return; // nothing to steer yet
    }
    if app.boot.take().is_some() {
        return; // any key skips the boot animation
    }
    if app.help {
        app.help = false;
        return;
    }
    if typing {
        return app.explore.iter_mut().for_each(|e| e.type_key(code));
    }
    if app.explore.is_some() {
        return explore::key(app, code, mods);
    }
    let s = app.screen.index();
    let big = if mods.contains(KeyModifiers::SHIFT) { 10.0 } else { 1.0 };
    match code {
        KeyCode::Esc => app.focus = false,
        KeyCode::Char(c @ '1'..='9') => app.go(Screen::ALL[c as usize - '1' as usize]),
        KeyCode::Tab => app.go(Screen::ALL[(s + 1) % SCREENS]),
        KeyCode::BackTab => app.go(Screen::ALL[(s + SCREENS - 1) % SCREENS]),
        KeyCode::Char(' ') => app.playing = !app.playing,
        KeyCode::Char('[') => app.shift_speed(false),
        KeyCode::Char(']') => app.shift_speed(true),
        // now, when the experiment is on the air
        KeyCode::Char('0') => {
            let t = explore::now() - app.scene.time.epoch_unix;
            if (0.0..=app.scene.time.span()).contains(&t) {
                app.t = t;
            }
        }
        KeyCode::Left => app.scrub(-0.005 * big),
        KeyCode::Right => app.scrub(0.005 * big),
        KeyCode::Home => app.t = 0.0,
        KeyCode::End => app.t = app.scene.time.span(),
        KeyCode::Up | KeyCode::Char('k') => app.select(-1),
        KeyCode::Down | KeyCode::Char('j') => app.select(1),
        KeyCode::Enter if app.screen == Screen::Museum => app.toggle(app.defect),
        KeyCode::Enter => app.focus = !app.focus,
        KeyCode::Char('z' | '+' | '=') => app.zoom[s] = (app.zoom[s] + 1) % app.screen.zooms(),
        KeyCode::Char('Z' | '-') => app.zoom[s] = (app.zoom[s] + app.screen.zooms() - 1) % app.screen.zooms(),
        KeyCode::Char('t') => app.mode[s] = (app.mode[s] + 1) % app.screen.modes(),
        KeyCode::Char('w') => app.waterfall = (app.waterfall + 1) % WATERFALLS,
        KeyCode::Char('r') => std::mem::swap(&mut app.sel, &mut app.reference),
        KeyCode::Char('?') => app.help = true,
        KeyCode::Backspace => app.back(),
        _ => {}
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crossterm::event::KeyEvent;

    fn press(app: &mut App, code: KeyCode) {
        update(app, Event::Key(KeyEvent::new(code, KeyModifiers::NONE)));
    }

    #[test]
    fn keys_drive_the_state() {
        let mut app = App::new(Scene::demo());
        press(&mut app, KeyCode::Char('x')); // skips the boot animation, nothing else
        assert!(app.boot.is_none() && app.screen == Screen::Mission);
        press(&mut app, KeyCode::Char('4'));
        assert_eq!(app.screen, Screen::Wavefront);
        press(&mut app, KeyCode::BackTab);
        assert_eq!(app.screen, Screen::Globe);
        press(&mut app, KeyCode::Char('9'));
        assert_eq!(app.screen, Screen::Papers);
        press(&mut app, KeyCode::Tab);
        assert_eq!(app.screen, Screen::Mission);
        press(&mut app, KeyCode::Char(' '));
        assert!(!app.playing);
        let t = app.t;
        app.tick(1.0);
        assert_eq!(app.t, t, "paused clock must not move");
        press(&mut app, KeyCode::Right);
        assert!(app.t > t);
        press(&mut app, KeyCode::Home);
        press(&mut app, KeyCode::Left);
        assert_eq!(app.t, 0.0, "scrubbing clamps at the window start");
        for _ in 0..40 {
            press(&mut app, KeyCode::Down);
            assert!(app.sel < app.scene.n_rx() && app.sel != app.reference);
        }
        for _ in 0..10 {
            press(&mut app, KeyCode::Char('z'));
            press(&mut app, KeyCode::Char('t'));
            press(&mut app, KeyCode::Char(']'));
        }
        assert!(app.zoom() < app.screen.zooms() && app.mode() < app.screen.modes() && app.speed < SPEEDS.len());
        press(&mut app, KeyCode::Char('q'));
        assert!(app.quit);
    }

    /// `[` and `]` walk the ladder one step at a time: down through real time and zero into the past and back,
    /// stopping at its ends; the clock follows the sign.
    #[test]
    fn the_speed_ladder_runs_through_zero() {
        assert!(SPEEDS.is_sorted() && SPEEDS[REAL_TIME] == 1.0 && SPEEDS[BRISK] == 300.0);
        assert!(SPEEDS.iter().zip(SPEEDS.iter().rev()).all(|(a, b)| *a == -b), "the ladder is its own mirror image");
        let mut app = App::new(Scene::demo());
        app.boot = None;
        let mut seen = vec![];
        for _ in 0..20 {
            press(&mut app, KeyCode::Char('['));
            seen.push(SPEEDS[app.speed]);
        }
        assert_eq!(seen[..6], [60.0, 10.0, 1.0, 0.0, -1.0, -10.0]);
        assert_eq!(seen[19], -14_400.0, "the ladder ends");
        app.t = 1000.0;
        app.tick(0.01);
        assert_eq!(app.t, 1000.0 - 144.0, "time runs backwards");
        for _ in 0..7 {
            press(&mut app, KeyCode::Char(']'));
        }
        let t = app.t;
        app.tick(1.0);
        assert!(SPEEDS[app.speed] == 0.0 && app.t == t && !app.animating(), "×0 holds the clock");
        for _ in 0..20 {
            press(&mut app, KeyCode::Char(']'));
        }
        assert_eq!(SPEEDS[app.speed], 14_400.0);
        // explore mode: the same keys, and 0 is now at real time
        let mut app = App::explore(Explore::new(1_388_300_400.0));
        app.boot = None;
        assert_eq!(SPEEDS[app.speed], 1.0);
        press(&mut app, KeyCode::Char('['));
        press(&mut app, KeyCode::Char('['));
        app.tick(2.0);
        assert_eq!((SPEEDS[app.speed], app.explore.as_ref().unwrap().clock), (-1.0, 1_388_300_398.0));
        press(&mut app, KeyCode::Char(' '));
        press(&mut app, KeyCode::Char('0'));
        let late = explore::now() - app.explore.as_ref().unwrap().clock;
        assert!(app.playing && SPEEDS[app.speed] == 1.0 && (0.0..5.0).contains(&late), "{late}");
    }

    /// What a background job could not do stays in the status bar for a few seconds; running jobs are listed.
    #[test]
    fn failures_and_jobs_reach_the_status_bar() {
        let mut app = App::new(Scene::demo());
        (app.boot, app.live) = (None, true);
        app.scene.defects[0].measured = Measured::Pending;
        app.scene.defects[1].measured = Measured::Pending;
        press(&mut app, KeyCode::Char('7'));
        press(&mut app, KeyCode::Enter);
        let n = app.scene.defects.len();
        assert_eq!(
            app.jobs(),
            [format!("measuring the museum · {} of {n}", n - 2), "recomputing with 1 defects".into()]
        );
        app.anim = 10.0;
        app.apply(Msg::Legacy(app.generation, Err("no kernel".into())));
        assert_eq!((app.failing(), app.jobs().len()), (Some("no kernel"), 1));
        let frame = crate::export::text(&crate::export::frame(&app, 120, 30));
        let footer = frame.lines().last().unwrap();
        assert!(footer.contains("✗ no kernel") && !footer.contains("measuring"), "{footer}");
        app.anim = 10.0 + FAILURE_SECS;
        assert_eq!(app.failing(), None);
        let frame = crate::export::text(&crate::export::frame(&app, 120, 30));
        assert!(frame.lines().last().unwrap().contains(&format!("measuring the museum · {} of {n}", n - 2)), "{frame}");
    }

    /// Toggling a defect: without a pipeline the overlay is there at once (the defect's own series); with one,
    /// a request goes out and only its own answer is taken.
    #[test]
    fn toggles_ask_for_a_recomputation() {
        let mut app = App::new(Scene::demo());
        app.boot = None;
        press(&mut app, KeyCode::Char('7'));
        assert!(matches!(app.legacy, Legacy::Off));
        press(&mut app, KeyCode::Enter);
        assert!(app.enabled[0] && app.request.is_none());
        let Measured::Done(own) = &app.scene.defects[0].measured else { panic!() };
        assert_eq!(app.overlay().map(|c| c.delay[3][10]), Some(own.delay[3][10]));
        press(&mut app, KeyCode::Enter);
        assert!(matches!(app.legacy, Legacy::Off));

        app.live = true;
        press(&mut app, KeyCode::Enter);
        let (generation, ids) = app.request.take().expect("a request for the pipeline");
        assert!(matches!(app.legacy, Legacy::Computing) && ids == ["double-shapiro"] && app.animating());
        app.apply(Msg::Legacy(generation - 1, Ok(Change::default())));
        assert!(matches!(app.legacy, Legacy::Computing), "a stale answer is ignored");
        app.apply(Msg::Legacy(generation, Err("no data".into())));
        assert!(matches!(&app.legacy, Legacy::Failed(why) if why == "no data"));
    }

    /// While the scene is on its way only quitting works, and the boot screen stays up.
    #[test]
    fn loading_then_loaded() {
        let mut app = App::loading();
        app.preset = vec!["earth-shapiro".into()];
        press(&mut app, KeyCode::Char('3'));
        app.tick(10.0);
        assert!(app.boot.is_some() && app.loading && app.screen == Screen::Mission);
        app.apply(Msg::Progress("reading".into()));
        app.apply(Msg::Loaded(Box::new(Scene::demo()), false));
        assert!(!app.loading && app.scene.n_rx() == 29 && app.progress == ["reading"]);
        assert!(app.enabled[2] && app.defect == 2 && app.overlay().is_some(), "--legacy ids are switched on");
        app.tick(0.1);
        assert!(app.boot.is_none());

        let mut app = App::loading();
        app.apply(Msg::Failed { error: "missing kernel".into(), hint: None });
        press(&mut app, KeyCode::Char('x'));
        assert!(app.quit);
    }
}
