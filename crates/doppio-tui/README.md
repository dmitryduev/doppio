# crema

The terminal UI of doppio. doppio is a double espresso (DOPPler + Interferometric Observables); crema is the layer
on top.

```sh
cargo run -p doppio-tui                                   # explore: the spacecraft library and the stations, now
cargo run -p doppio-tui -- --at 2027-03-01 --craft juice --screen plan --stations Ef,Hh,On,Mc,Ys   # plan
cargo run -p doppio-tui -- --proposals plans.json         # the candidate plans of an agent, and the decision back
cargo run -p doppio-tui -- --settings                     # the settings in force (~/.doppio/crema.toml)
cargo run -p doppio-tui -- gr035.vix --spacecraft mex --near-field 'M36*,MEXFLYBY' --uplink ramp.mex
cargo run -p doppio-tui -- --demo                         # the built-in synthetic scene, badged DEMO
cargo run -p doppio-tui -- --help
```

`crema <VEX>` runs on the real pipeline: the VEX file goes through the facade crate `doppio` (the options are
those of `doppio delay`: `--spacecraft`, `--near-field`, `--config`, `--legacy`, `--uplink`, `--stations`, `--step`,
`--data-dir`, `--offline`), and every number on screen is a result of it: positions from the ephemerides, one
near-field and one plane-wave delay per station and sample, three-way Doppler from the uplink table, the schedule,
the files of the data store with their checksums. The scene is built off the interface thread; the boot screen shows
what the loader is doing. Data that is not in the store is fetched unless `--offline` is given; a missing file is
the pipeline's own error (file, store, URL) with a hint at `doppio data fetch <VEX>`.

`crema --demo` shows `Scene::demo()`: a synthetic stand-in for GR035 from simple self-contained models, with a
DEMO badge on every frame. It needs no data and is what the snapshot tests of the nine screens run on.

## Images and positions

![BL Lac, 2019-06-13. CLEAN map and point fit on the original MOJAVE visibilities](docs/image.svg)

```sh
crema --image 2200+420.u.2019_06_13.uvf --cell 0.1 --deconvolve clean --threshold 0.003 --iterations 1000 --zoom 1
crema --image calibrated.FITS --source J2202+4216 --deconvolve rml
```

Use `--export-view field.json` for the same maps and fit in an [MCP App or local browser](../../docs/IMAGE_VIEWER.md).
Open a calibrated UVFITS file or a FITS-IDI field locally. The default is a
256 × 256 dirty Stokes I map. For a [restored map](../../docs/DECONVOLUTION.md)
use CLEAN or RML. The point fit uses the original visibilities even when
`--self-cal` changes the map registration. Its statistical errors omit
structure, propagation and reference position errors. A fit with a large
reduced χ² deserves particular scrutiny.

* **Tab** or **1–5** selects a plane. The blue edge marks locate the sample.
  **Arrows** pan by one pixel, **p** goes to the strongest absolute signal
  and **r** resets the field.
* **+** and **−** zoom. **l** switches between linear and inverse hyperbolic
  sine scaling. The strongest sample in each bin sets its color. Gold is
  positive and blue is negative. The slice spans the whole input field.
* The line above the keys counts every warning and names those that qualify a
  position: ambiguous, registration lost after `--self-cal`, or a reconstruction
  that stopped at its cap. **w** or **?** opens the full text and **j**/**k** scroll it.
* **Relative to** names the calibrator of a file from `doppio phaseref`, or says
  `reference not recorded`.
* **q** exits. Use `--snapshot image` for
  a text frame or `--export-svg field.svg --size 160x48` for a figure.
  Choose new files for the SVG and viewer outputs. Image snapshots are
  created with owner-only permissions on Unix.
  Set `CREMA_BL_LAC` to the public [MOJAVE](https://www.cv.nrao.edu/MOJAVE/)
  UVFITS file to regenerate the example with `docs/render.sh`.

## Explore

`crema` without an experiment browses what there is to observe and with what, at a clock that starts now
(`--at 2027-03-01T12:00`, `--craft juice`, `--station Ef` set the start; [settings](#settings) pin the station,
the network and the tab). Three tabs share the clock, the selected spacecraft and the selected station:

| | |
|---|---|
| ![spacecraft](docs/explore-spacecraft.svg) 1 Spacecraft: library, solar system, card | ![sky](docs/explore-sky.svg) the sky around it, with calibrators |
| ![sites](docs/explore-sites.svg) 2 Sites: the built-in catalog on the globe | ![fan](docs/explore-fan.svg) the baseline fan of the listed stations |
| ![plan](docs/explore-plan.svg) 3 Plan: who sees the target when, and the windows | ![calibrators](docs/explore-plan-calibrators.svg) the calibrators along the track |
| ![schedule](docs/explore-plan-schedule.svg) the schedule, scan by scan | ![uv](docs/explore-plan-uv.svg) predicted uv coverage and beam |
| ![orbit](docs/explore-solar-orbit.svg) the solar-system view about Mars: an orbit to scale | ![wide](docs/explore-solar-wide.svg) ... and at its widest, ±238 au |
| ![juice](docs/explore-juice.svg) a mission that is flying: JUICE on 2027-03-01 | ![juice sky](docs/explore-juice-sky.svg) the sky around it, 3C 279 under two degrees away |
| ![evn](docs/explore-juice-evn.svg) `--network evn`: the EVN on the globe | ![juice plan](docs/explore-juice-plan.svg) JUICE from five stations, a day from noon |

**Spacecraft.** The library of `doppio::library` as a list (the curated table first, then the rest of the JPL
Horizons index; `/` filters as you type), and for the selected entry a schematic drawing, what the table knows
(a value it does not know is absent) and the numbers at the clock time from the geocenter: range, light time,
range rate, one-way Doppler at its downlink (its own carrier, else the center of its band, and the card says
which), Sun-Earth-probe angle, rate on the sky. `v` switches the view: the solar system from above; the sky around
it (equatorial grid, ecliptic, Sun, Moon, planets, its track with day ticks, the calibrators of the RFC sized by
their unresolved flux density, the three nearest in numbers); the sky of the selected station with its path over
the next 24 h and rise, transit and set; the uv coverage of the listed stations over 24 h (up to 40 stations).

**The solar system** is one picture at any scale. `z` zooms in and `Z` out, one step at a time over 59 steps, a
third wider each, from ±2000 km (a low orbit about the Moon) to ±238 au (past the Voyagers); `c` centers it on
the Sun, the Earth, the selected spacecraft or the body that spacecraft is bound to; `f` is the fit, which it
starts with: the closest step that holds the spacecraft and, about the Sun, the Earth (about the spacecraft: the
body it orbits). What is drawn:

- the Sun, the planets and the Moon with their orbits, each as soon as its orbit is more than a blob about its
  primary at that scale, and as disks to scale once the view is that close (dimmed, so that an orbit in front of
  one shows);
- distance rings about the center at round distances, each with what light needs to cross it;
- the selected spacecraft, always: marked and named in the picture, or by an arrow at the edge with how far it is.
  With it the path it flies in the days loaded (solid: days; in the frame of the body the view rides on, so about
  Mars it is the orbit about Mars), the two-body orbit through its state about the body it is bound to (dashed:
  the years in cruise, with its period; `open` for a hyperbola), and the line of sight from the Earth with its
  length and light time;
- the other spacecraft of the library the store has orbits for (`▪`, named where they do not crowd each other);
  online, a coarse table per curated spacecraft is fetched for ten days at a time.

The dashed orbit is a two-body orbit, not the mission's trajectory: it says where the spacecraft goes if nothing
happens, and knows no flyby and no maneuver. Which body a spacecraft is bound to is decided by its state: the
Moon or the planet inside whose sphere of influence it is with negative two-body energy, else the Sun.

**Sites.** Every station of the built-in catalog: the card (names, codes, geodetic and ITRF position and where
they come from, mount, axis offset, dish, and with the planner catalog of `doppio data fetch plan` networks,
limits, slew rates and SEFDs; an SEFD estimated from the dish says so), the globe (`a d w s` turn it, `c` centers
on the selection, `z` zooms; day and night once the ephemeris is there), the sky above the station at the clock
time with Sun, Moon, planets and every library spacecraft that has an orbit for the day, and the baseline fan:
great-circle arcs to the listed stations with length and fringe spacing at X band, bright where both ends see
the selected spacecraft now. `/` filters by name, code, country or network (`vlba`, `dss`), `n` lists one network.

**Plan.** An observation before any VEX file exists: `doppio::plan` (the planner of `doppio plan`, see
[docs/CLI.md](../../docs/CLI.md#plan)) in pictures. The left column is the request and the array. `↑` `↓` select a
row; `h` `l` change it (`H` `L` in larger steps): the spacecraft, the band, the start of the range (`t`: the hour
of the clock) and its length, the length of the observation to place, the elevation limit, the angle from the
Sun, the calibrator search radius and flux limit, the least number of stations, the calibrator (the best one, or
any candidate), phase-referenced or Doppler only. Under it the array: `x` takes the selected station in or out,
`/` filters the stations, `n` takes one network of the planner catalog (with that catalog in the store the
array starts as the EVN; `--stations Ef,Hh,On` sets it from the command line). The plan is recomputed in the
worker on every change and `v` goes through what came back:

- **visibility**: one row per station over the range, shaded by elevation while the station is up (the requested
  limits and its own), the number of stations up, the windows of the array ranked by baseline-hours (1 is the
  one scheduled), and the stations in numbers (`~`: an SEFD estimated from the dish);
- **calibrators**: the sky around the target with its track, the candidates numbered by rank and the fringe
  finders, and the table behind the ranking: separation at the start, middle and end of the window, the path
  error that ranks them, flux densities and the SNR of one scan on the weakest, median and best baseline;
- **schedule**: who observes what when (`z`: all of it, 2 h, 30 min from the clock) and the scans in a table;
- **uv and beam**: every baseline in the middle of every target scan, the dirty beam of that coverage with its
  FWHM, and the precision after Reid & Honma (2014), labeled RULE OF THUMB: it is not an error budget.

`e` writes the VEX file into the working directory (`mex13362.vex`; the summary shows the path) and `o` writes it
and opens it on the nine experiment screens: the file goes through `Pipeline::load` like any VEX file, with the
orbit the planner used and on a planning context (`doppio::library::planning_context`: IERS Earth orientation and
predictions where they reach, the UT1 = UTC stand-in beyond, GPT3 troposphere, no ionosphere) and without an
uplink table, so there is no Doppler. Every frame is badged PLANNED, or PLANNING GRADE beyond the predictions;
`backspace` returns to the plan. The same from the command line, for a file written earlier or by `doppio plan`:
`crema juic27060.vex --craft juice --near-field 'JUIC*'`. The frequency setup of the file is a template and
nothing validated it against a field system (see the CLI page). `e` and `o` write the plan for the request on
screen and no other: while the plan that is held still answers the request before the last change, or the array
is empty, nothing is written and the status line says why.

![opened](docs/explore-plan-opened.svg)

**Proposals.** `crema --proposals plans.json` opens the Plan tab on the candidate plans of an agent or a script
(the two JSON files of `doppio::proposals`: what is proposed, and what was decided). Its sixth view lists the
proposals; for the one on screen it shows the rationale, the request in the proposer's words, and the numbers the
proposer claims beside those crema's own planner computes for the same request, in the background, the one on
screen first. A claim is held against the planner's number of the same name: `window_start` (within a quarter of
an hour), `calibrator` (its J2000 or IVS name), and within 5 %: `window_h`, `stations`, `baseline_hours`,
`max_baseline_km`, `min_sun_deg`, `separation_deg` (in mid-window), `flux_jy`, `calibrator_snr` (median baseline),
`scans`, `on_target_h`, `beam_mas`. One that does not hold is marked `✗ contradicted`; a claim under any other
name is shown and left unchecked. `p` `P` go through the proposals, `enter` takes the one on screen into the
request. There it stands exactly as proposed (limits between the steps of the rows, a cycle time, a network) until
a row is changed, and then only that field is replaced. `e` (or `o`) writes the VEX file and with it the decision,
`plans.decision.json` beside the proposals: which proposal, whether it was edited, the request as planned, the VEX
file. A plan made without taking a proposal is a decision too (`chosen` is null). The proposals file is read again
whenever it changes on disk, so candidates can be added while one looks; a version that cannot be read leaves the
last good one on screen and says why.

![proposals](docs/explore-proposals.svg)

Positions are never computed on the interface thread. A worker (`src/explore/worker.rs`) keeps one
`doppio::library::planning_context` per UTC day of the clock and answers with series the views interpolate:
directions, light time, Doppler, elevations and uvw are observation-level calls of the pipeline. Orbits come from
the data store: kernels or a Horizons table that covers the day, whatever span it was fetched for. A missing one
is fetched in the background unless `--offline` is given or `auto_update` is off (for the selected spacecraft the
Horizons table before a mission's kernels, for the views that show the whole library a coarse Horizons table per
curated spacecraft); what the worker is doing is in the status bar. A date beyond the Earth-orientation products
or the leap-second table puts a PLANNING GRADE badge on every frame and the assumption in the card. With no data
store at all the library, the drawings, the station cards and the globe still work.

**Beyond the end of an orbit.** When no source reaches the day of the clock (the network is away or switched
off, or the trajectory ends):

- in cruise, a coarser table of the store that covers the day is taken as the orbit (about the Sun nothing
  happens in the half hour between its nodes; about a planet a pericenter does, so there it is not);
- else an **active** mission is continued as the two-body orbit through its nearest real state, about the body
  that state is bound to (`doppio::library::extrapolate`; the `extrapolate` setting, on by default). Every frame
  that shows it carries an EXTRAPOLATED badge in the header; the picture, the card and the Plan tab say when the
  last real state is from, which source it is from and how far the clock is from it; the path is drawn in another
  color. Such an orbit reaches the planner, the VEX file and the experiment screens only with the same warning:
  it is a table in the data store (`extrapolated/<slug>/…oem`, one per span, never pruned) whose first line says
  what it is, `planning_context` writes that line into the provenance of everything computed from it, the notes
  of the plan and the header of the VEX file carry it, and the experiment screens show the badge;
- a mission that has ended, or one the library knows nothing about, is never continued: it is drawn where it was
  last known to be, with the date.

The last real state is a node of a Horizons table: online the end of the trajectory Horizons has, offline the
nearest end of the tables in the store (kernels of the ESA SPICE Service that reach further are not looked at).
What such a continuation is worth, measured against the real orbits (the largest error up to each age;
`cargo test -p doppio two_body_against_real_orbits -- --nocapture` with `DOPPIO_DATA`, measured 2026-11-23):

| JUICE in cruise, about the Sun, from 2026-11-22 | position | velocity | direction from the geocenter |
|---|---|---|---|
| 1 day | 2.3 km | 0.05 m/s | 0.01″ |
| 10 days | 210 km | 0.46 m/s | 0.64″ |
| 30 days | 1550 km | 1.0 m/s | 4.1″ |
| 100 days | 9200 km | 1.4 m/s | 21″ |
| 365 days | 74 100 km | 6.9 m/s | 21″ |

| Mars Express in its 7-h orbit, about Mars, from 2013-12-27 | position | velocity | direction from the geocenter |
|---|---|---|---|
| 1 hour | 24 km | 13 m/s | 0.02″ |
| 7 hours (one revolution) | 120 km | 57 m/s | 0.09″ |
| 1 day | 441 km | 342 m/s | 0.36″ |
| 5 days | 2450 km | 1.8 km/s | 2.0″ |
| 30 days | 10 900 km | 5.9 km/s | 12″ |

At X band 1 m/s is 28 Hz of one-way Doppler. In cruise the continuation points an antenna for weeks; an orbiter
is somewhere on its orbit after a few days, so its Doppler is off by tens of kilohertz while its direction stays
within the planet's neighborhood. No number of this kind survives a maneuver or a flyby, and nothing here knows
whether one happened: Tianwen-1, whose Horizons trajectory ends at its arrival at Mars on 2021-02-10, is
continued from a state that is a flyby of Mars, about the Sun, away from the planet it has orbited since the
capture burn. The badge is the only thing right about that picture after a few days.

Keys of explore mode: `1` `2` `3` `Tab` tabs; `↑` `↓` `PgUp` `PgDn` select; `/` filter (`enter` keeps, `esc`
clears); `v` `V` view; `z` `Z` zoom (the solar system: in / out); `c` `f` the center and the fit of the solar
system; `n` `N` network; `a` `d` `w` `s` `c` globe; `space` run / hold the clock, `[` `]` its speed, through ×0
into the past; `←` `→` ten minutes (`Shift`: a day), `0` (or `Home`) now, in real time; `enter` maximize; `?`
help; `q` quit; `r` asks upstream whether the orbit of the selected spacecraft was revised (`R`: every orbit of
the store). On the Plan tab also `h` `l` `H` `L` change the selected row, `x` takes a station in or out, `t`
starts the range at the clock, `e` writes the VEX file, `o` opens it on the experiment screens (`backspace`
there: back to the plan), `p` `P` and `enter` go through the proposals and take one.

## Settings

`~/.doppio/crema.toml` (`CREMA_SETTINGS=<file>` names another one). A file that is not there is the defaults; a
key that is not one of these is an error that names it. The command line overrides the file, and `crema
--settings` prints what is in force, as a file that would say the same.

| key | default | what it does | command line |
|---|---|---|---|
| `auto_update` | `true` | explore mode fetches in the background what the data store lacks: orbits, the Horizons index, the catalogs, Earth orientation (which the store also fetches again when it has grown old). `false`: only what the store has is used | `--auto-update[=BOOL]`; `--offline` |
| `orbit_refresh` | `"daily"` | when upstream is asked whether the orbit of the selected spacecraft was revised (a table that held predictions is then fetched again): `daily`, at most once a day per spacecraft; `never`, only when `r` is pressed; `always`, whenever the spacecraft or the day changes. Nothing is asked offline or with `auto_update` off | |
| `extrapolate` | `true` | an active mission beyond its orbit is continued as a two-body orbit, badged EXTRAPOLATED. `false`: its last known position is shown, with its date | `--extrapolate[=BOOL]` |
| `station` | `"EFLSBERG"` | the station selected at start: name, code or alias | `--station NAME` |
| `network` | `""` | the network the Sites list and the array of the Plan tab start as, once the planner catalog is in the store (`""`: every station, and the EVN) | `--network NAME` |
| `tab` | `"spacecraft"` | the tab explore mode starts on: `spacecraft`, `sites`, `plan` | `--screen TAB` |

**Fresh orbits.** An orbit in the store that held predictions when it was fetched goes stale when upstream
revises the trajectory. Once the track of the selected spacecraft is on screen, the worker asks upstream whether
that happened: one small request (the data sheet of JPL Horizons, the meta-kernel of the ESA SPICE Service), at
most once a day per spacecraft (`orbit_refresh`). What was revised is fetched again beside the old file and
replaces it only when it checked out; the day is then computed anew. `r` asks at once for the selected spacecraft,
`R` for every spacecraft the store has an orbit of. The card says which revision the orbit is from, when it was
fetched, when upstream was last asked, and how far the last refresh moved the spacecraft at the clock time
(kilometers, and arcseconds from the geocenter); the status bar says it when it happens, and if a refresh fails
it says so and the old orbit stays in use. An arc that was already fitted to tracking data is not fetched again.
The same from the command line: `doppio data refresh` ([docs/CLI.md](../../docs/CLI.md#keeping-orbits-fresh),
also for what this cannot see).

```toml
auto_update = false     # a laptop on a train
station = "Hh"
network = "EVN"
tab = "plan"
```

## Status bar

On the left the clock: `▸` running, `‖` held or at ×0, `◂` running backward with the speed in blue (`×−10`).
Right of it, in both modes, what runs in the background: a spinner with the job (fetching an orbit, ephemerides
and Earth orientation for a day, planning, measuring the museum `12 of 33`, recomputing with the enabled defects)
and `+2` when two more run or wait; what a job could not do replaces it for eight seconds (`✗ no plan: …`), and
so does what one has to report (`✓ mpo moved 168.382 km · 0.1689″: its orbit was revised and fetched again`). Then
the scrub bar and the keys of the screen.

## Screens

The pictures are 160x48 frames of the real GR035 scene (Mars Express Phobos flyby, 2013-12-28/29, 29 telescopes,
three-way X-band Doppler), written by `docs/render.sh`.

| | |
|---|---|
| ![mission](docs/mission.svg) 1 Mission control | ![orrery](docs/orrery.svg) 2 Orrery |
| ![globe](docs/globe.svg) 3 Globe | ![wavefront](docs/wavefront.svg) 4 Wavefront |
| ![observables](docs/observables.svg) 5 Observables | ![uv](docs/uv.svg) 6 uv-plane |
| ![museum](docs/museum.svg) 7 Bug museum | ![data](docs/data.svg) 8 Data |
| ![papers](docs/papers.svg) 9 Papers | ![museum-toggled](docs/museum-toggled.svg) 7 with two defects on |

More: [Mars system at the flyby](docs/orrery-mars.svg), [Earth and Moon](docs/orrery-moon.svg),
[term breakdown](docs/observables-terms.svg), [help overlay](docs/help.svg), [boot](docs/boot.svg).

**Museum.** The 33 defects of `doppio::legacy` with what each one does to the loaded experiment: every defect is
switched on alone in a fresh context and the delays (geocenter to station) and Doppler predictions are compared
with the modern ones on a coarse grid, in the background, row by row. The list quotes the peaks over the array, the
matrix shows which stations are hit, the curves the selected baseline and station. `enter` switches a defect on:
the pipeline recomputes the observables with the enabled set on the full grid, a LEGACY badge appears, and the
other screens show legacy against modern (Mission, Globe and Wavefront as a readout, Observables with `t` as
curves and with `w` as fringes).

**Papers.** The two published residual offsets against what doppio can and cannot explain, as sky plots and
against time. The numbers are constants of `src/papers_data.rs`, which `assets/make_papers.py` copies from
`docs/verification/gr035_offsets.json` and `em081c_offsets.json`; the published points of GR035 are the digitized
Fig. 14 of the validation tests. `tests/papers.rs` re-reads the JSON files.

## Keys

| key | action |
|---|---|
| `1`-`9`, `Tab`, `Shift-Tab` | switch screen |
| `space` | play / pause the simulated clock |
| `[` `]` | slower / faster: ×14400 … ×1, ×0, ×−1 … ×−14400 (the clock runs backward) |
| `←` `→` | scrub time (`Shift`: x10; `Home` / `End`); `0`: now, when the experiment is on the air |
| `↑` `↓` | select station, defect or row |
| `r` | swap the selected and the reference station (together they are "the" baseline) |
| `enter` | maximize the main view (`esc` restores it); in the museum, toggle the selected defect |
| `z` `Z` | zoom: time span, scale, view, field of view, paper; on the wavefront, the curvature exaggeration |
| `t` | what is drawn: colors, orbits, baseline arcs, fronts, totals / terms / legacy − modern |
| `w` | fringe waterfall source |
| `?` | help: what the current screen is for and what `z`, `t` and friends do on it |
| `q` | quit |
| mouse | wheel scrubs, click a tab |

The status bar shows the current screen's own keys first.

## Headless frames

```sh
crema --demo --snapshot globe --size 120x40 --t 0.5   # plain text to stdout (the demo scene)
crema --snapshot sites --at 2013-12-29T07:00:00 --station Hh --mode 2   # explore: tab, clock, selection, view
crema --snapshot plan --at 2013-12-28T18:00 --stations Hh,On,Ur,Hb,Ys,T6 --mode 2      # the calibrators of a plan
crema --snapshot plan --at 2013-12-28T18:00 --stations Hh,On,Ur,Hb,Ys,T6 --keys o,3   # ... opened, on the globe
crema --snapshot spacecraft --craft voyager1 --zoom 58   # the solar system at its widest, Voyager 1 marked
crema --snapshot spacecraft --at 2013-12-29T07:00 --keys c,c,c   # ... about Mars: the orbit of Mars Express
crema gr035.vix --spacecraft mex --near-field 'M36*' --snapshot wavefront --size 200x60 --ansi
crema gr035.vix --spacecraft mex --near-field 'M36*' --export-svg uv.svg --screen uv --size 160x48
crema gr035.vix --spacecraft mex --near-field 'M36*' --legacy double-shapiro --snapshot museum
```

`--t` is the fraction of the observing window, `--zoom` and `--mode` pick what `z` and `t` cycle through, `--focus`
maximizes the main view, `--help-overlay` adds the help overlay, `--keys 7,down,enter` presses keys before the
frame is taken (interactively: one every 0.6 s, e.g. for a scripted tour that ends with `q`), and `--no-truecolor`
shows the xterm-256 fallback palette. A museum frame measures all defects first (a few seconds). In explore mode
`--snapshot` / `--screen` name a tab (`spacecraft`, `sites`, `plan`), `--mode` is the view (`v`), `--zoom` its
zoom (the solar system: a step of its ladder, 0 the closest; without it the fit), and the frame is taken once the
worker has answered (online that includes the downloads). The worker answers before every key, so `--keys c,c,c`
centers the solar system on the body the spacecraft orbits, and on the Plan tab `--keys down,down,down,h,o,7`
shortens the range by an hour, writes the VEX file into the working directory, loads it and shows the museum of
the planned observation.

## Layout

`Scene` (`src/scene.rs`) is the only interface between data and views: plain structs, SI units and radians, every
field documented. `real.rs` fills it from the pipeline, `demo.rs` synthesizes it. `App` (`src/app.rs`) is plain
state changed by `update` (events), `apply` (messages of the background workers) and `tick` (clocks);
`ui::render` and `screens::<name>::view` are pure functions of it. `main.rs` owns the threads: one loads the scene
and then measures the museum, one recomputes whenever the set of enabled defects changes. The settings are
`settings.rs`. Explore mode is
`App::explore`: its state `explore::Explore`, its views `explore::{spacecraft, sites, plan}`, its worker thread
`explore::worker::run`, with `explore::Request` going one way and `Msg::Explore(explore::Reply)` the other. The
way from the Plan tab to the experiment screens is `App::open` (what to load, set by `o`), `App::depart` (the
event loop takes it and starts a loader of its own for it) and `App::back`. Truecolor throughout,
with an xterm-256 fallback applied to the finished frame when `COLORTERM` does not advertise 24-bit color.

The globe draws the Natural Earth 110 m coastlines (`assets/coast110.bin`) over a 0.5 degree land mask
(`assets/land.bin`, built from the same coastlines by `assets/make_land.py`).

## Tests

```sh
cargo test -p doppio-tui                                  # demo and explore snapshots, papers, consistency; real: SKIP
DOPPIO_DATA=data cargo test -p doppio-tui                 # also the real GR035 scene and explore positions (offline)
INSTA_UPDATE=always cargo test -p doppio-tui              # accept changed snapshots
```

`tests/snapshots.rs` holds the deterministic frames of the demo scene at three sizes. `tests/real.rs` builds GR035
from the data store and checks delays, their terms, Doppler, pointing and one museum row against direct calls of
the facade; without `DOPPIO_DATA` it prints SKIP and passes. `tests/consistency.rs` checks that the pictures agree
with the scene (the light time shown is range / c, the wavefront reaches the stations in the order of the baseline
delays, no frame size panics). `tests/explore.rs` holds the frames of the explore tabs from bundled data at a
fixed clock, draws every view from a made-up track at every size, and with `DOPPIO_DATA` checks the numbers of
Mars Express on 2013-12-29 (light time, Doppler, direction, Sun angle, elevation at Hartebeesthoek) against
direct calls of the pipeline. The Plan tab is tested on a plan made offline (an orbiter in the analytic solar
system of `doppio_model::mock`, as in the planner's own test): its frame, the keys of the request and the array,
the VEX file and the way to the experiment screens and back; with `DOPPIO_DATA` the plan of Mars Express for
2013-12-28/29 from six stations is a frame of its own and is then loaded through `Pipeline::load` and drawn on
all nine screens. The solar-system view: its zoom ladder, the keys that walk it and cycle through its centers, and
frames at four scales; an extrapolated orbit and a last known position, as frames and by what they must say; the
status bar with a job and with a failure; the proposals from the file through `enter` and an edited row to the
decision file, and the file read again when it changes. With `DOPPIO_DATA` (and the ends of two Horizons
trajectories in the store, else SKIP) Tianwen-1 is continued two days beyond its trajectory and Rosetta is not.
`CREMA_FRAMES=<dir>` makes these tests write the frames no command line reaches (activity, proposals,
extrapolated) as SVG pictures.
