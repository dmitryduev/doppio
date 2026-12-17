# doppio

*DOPPler + Interferometric Observables. Also a double espresso.*

doppio computes what it takes to observe a spacecraft with radio telescopes: VLBI delays in the far and
the near field, Doppler, pointings, uvw, the delay tables of the SFXC correlator, and the observation
plan that comes before all of that. On 6344 observations of quasars its delay agrees with Calc/Solve, the
reference software of geodetic VLBI, to 0.035-0.060 ps rms (geometry and gravitation, on the same
Earth-rotation matrices). Light travels 15 micrometres in 0.05 ps; a human hair is about 70 micrometres
thick.

![crema, the terminal UI of doppio: mission control for the Mars Express fly-by of Phobos](crates/doppio-tui/docs/mission.svg)

*`crema` on experiment GR035, the Mars Express fly-by of Phobos of 2013-12-28/29: 29 telescopes, the
spacecraft 1.39 au (208 million km) away, 11 min 35 s of light time one way. Yes, it is a terminal.*

| ![crema, the globe: the Earth as Mars Express sees it, with the telescopes of GR035](crates/doppio-tui/docs/globe.svg) | ![crema, the orrery: the Mars system as seen from Earth at the fly-by of Phobos](crates/doppio-tui/docs/orrery-mars.svg) |
|---|---|
| The Earth as Mars Express saw it at 06:05 UTC, and who had the spacecraft in the sky | 07:09:49 UTC: Mars Express meets Phobos, seen from Earth, to scale |
| ![crema, the spacecraft library: JUICE in the solar system on 2027-03-01, with its card](crates/doppio-tui/docs/explore-juice.svg) | ![crema, the station catalogue: the European VLBI Network on the globe, Effelsberg selected](crates/doppio-tui/docs/explore-juice-evn.svg) |
| JUICE on 2027-03-01, 0.56 au away: one of 31 spacecraft in the library | The EVN: 24 of the 238 stations in the catalogue |

*Still a terminal. The positions in it come from the code that computes the delays; click a picture to read it.*

One install gives three ways in: `doppio` on the command line, `doppio` in Python, and `crema`, the
terminal UI on top. It is a rewrite, in Rust, of [pypride](https://github.com/dmitryduev/pypride), my
PhD-era Python 2 and Fortran code; [why](#why-it-exists) is below. Version 0.3, MIT, written with an AI coding
assistant: the fine print is [further down](#before-you-rely-on-it), at full size.

## Try it

```
uv pip install vlbi                                      # in a venv; just the programs: uv tool install vlbi
crema --demo                                             # a built-in synthetic scene: needs no data
doppio museum                                            # needs no data either
doppio plan juice --stations Ef,Mc,On,Ys,Hh --from 2027-03-01 --to 2027-03-02 --duration 6 -o juice.vex
```

No Rust needed: one 20 MB wheel carries the Python package (3.11 or later) and both programs, for Linux
(x86_64 and aarch64, glibc 2.28 or later) and macOS (arm64 and x86_64). Windows has never been tried.
No Python needed either: the two programs alone are in the archives of a
[release](https://github.com/dmitryduev/doppio/releases). It is called `vlbi` on PyPI because `doppio`
and `crema` were taken: coffee is a crowded namespace. Radio astronomy, it turns out, is not: `vlbi`
was free. In 2026. I checked twice and took it before anybody noticed.

The last line plans six hours on JUICE from five stations and writes a draft VEX file (its frequency
set-up is a template that no station has been asked about). Some of what it prints:

```
JUICE (juice), X band, carrier 8425.000 MHz (band centre), orbit from esa:JUICE
target 2027-03-01 00:00 .. 2027-03-02 00:00: 0.561 au, Sun 146.0 deg, 1.23 arcsec/min on the sky (geocentric)
...
windows, by baseline-hours:
#              from                to  hours  stations  baseline-h  longest[km]  Sun[deg]
1  2027-03-01 00:00  2027-03-01 06:00    6.0       3-5        58.0         8505     146.0
...
phase calibrators along the track (11 found; < scheduled), SNR of one 120 s scan:
...
schedule 2027-03-01 00:00 .. 2027-03-01 05:59: 164 scans (4 fringe finder, 82 calibrator, 78 target), 2.6 h on the target
```

![crema, the Plan tab: JUICE from five stations over a day from 2027-03-01 12:00 UTC](crates/doppio-tui/docs/explore-juice-plan.svg)

*The same question in pictures, over a day from noon: `crema --craft juice --at 2027-03-01T12:00
--stations Ef,Mc,On,Ys,Hh --screen plan`. Who sees JUICE when, the window worth having, and a calibrator
1.3° away.*

It fetches what it needs, once, into `~/.doppio`: 65 MB in 17 s when I ran it from an empty store. That
is the planetary ephemeris, Earth orientation and leap seconds (42 MB; `doppio data fetch core` gets them
ahead of time), the orbit of JUICE and a table of antenna sensitivities. Positions of stations, sources
and calibrators ship inside. `doppio data update` refreshes what went stale, and with `DOPPIO_OFFLINE=1`
nothing touches the network.

## Affogato, the FX correlator

Two telescopes record the same quasar. How much earlier did the wavefront reach one than the other? Run [`doppio fx`](docs/CORRELATOR.md) with `--live` or call [`doppio.fx`](docs/PYTHON.md#correlating-recordings) from Python to watch the fringe appear. Both entry points are experimental and require a build from this checkout. The [agent guide](docs/AGENT.md#correlate-recordings) includes the downloads and exact commands.

![Affogato in a terminal after correlating two seconds of J0442-0017 on Cambridge and Defford with CUDA](docs/benchmarks/affogato-gpu.png)

*Two seconds of [JIVE N24L2](docs/CUDA.md#live-display), inner RR, one RTX PRO 6000 Blackwell. The display clock stops at the last integration. The entire command took 1.14 s including startup, the live display, the event log and the JSON report.*

![Affogato showing one second of telemetry from lunar orbiter DSLWP-B received at Dwingeloo and Shahe](docs/benchmarks/affogato-lunar-ui.png)

*Same correlator, different target. The spike is a lunar orbiter. This [interactive viewer](docs/AFFOGATO.md) shows the last second of a 15 s recording. Across all 15 seconds, tracking the orbit gave a coherent peak 19.1 times the stronger of two controls. [Replay it from the original IQ](docs/DSLWP.md).*

## What it computes

The technique is PRIDE (Planetary Radio Interferometry and Doppler Experiment): radio telescopes across
the Earth listen to a spacecraft, and the delays between them and the Doppler shift of its carrier say
where it is and how it moves. A quasar's radio waves arrive flat. A spacecraft is close enough that its
waves arrive curved (the near field), and it moves.

```
                  .               .
                    \               \
                     )               )
  spacecraft  *       )               )  A   a wave crest reaches telescope A
                     )               )
                    /               /
                  '               ' ---> B   and B a moment later: the delay
```

From 1.39 au the wavefront still bulges by up to 97 m across the Earth, 325 ns of delay. Treat Mars
Express as a quasar and you can be off by nearly a football pitch.

![crema, the wavefront screen: the curved front of Mars Express against the plane wave of a quasar](crates/doppio-tui/docs/wavefront.svg)

*The same drawing from the real numbers, curvature exaggerated 10,000 times so that there is something
to see. At 06:05 UTC the curved front and the plane wave disagree by 44 ns between Yebes and
Hartebeesthoek: 13 m of path, 371 turns of phase.*

| you need | you run | you get |
|---|---|---|
| delays, far and near field | `doppio delay` | every contribution in its own column |
| Doppler, one-, two- and three-way | `doppio doppler` | predictions for the spacecraft scans |
| pointings and uvw | `doppio pointing`, `doppio uvw` | where every station points; baseline coordinates |
| correlator input | `doppio sfxc`, `doppio info del` | the delay tables SFXC reads, one per station; what is in one, and how two differ |
| raw VLBI (experimental, source build) | [`doppio fx` and `doppio correlate`](docs/CORRELATOR.md) | two-bit frame inspection, live FX visibilities, clock search, carrier tracking and comparison with SFXC |
| correlator output | `doppio fringe` | residual delays and connected phases from the spectra (frifit's successor) |
| a plan, before any schedule exists | `doppio plan` | when each station sees the target, calibrators, a schedule, a VEX file |
| the old answers | `doppio museum`, `--legacy` | pypride's behaviour back, one defect at a time |

Six ESA missions load by name (`--spacecraft mex`, `vex`, `juice`, `mpo`, `tgo`, `rosetta`); any other
orbit (SPICE kernels, a Horizons table, a CCSDS OEM file) is a `[[spacecraft]]` table in the
configuration. `doppio plan` knows 31 spacecraft and takes anything JPL Horizons has. An uplink antenna
the catalogue lacks (DSS-53, -54 and -55 at Madrid, say) comes from a SPICE station kernel:
`[stations] kernels = ["earthstns"]`.

Parquet files and SFXC tables record every data file that went into them, with its SHA-256 and, for what
doppio downloaded, its URL. Ten years from now "which ephemeris was that" will have an answer. For the
2016 paper it had to be inferred.

## Is it for you

Yes, if you schedule, correlate or analyse PRIDE-style observations and need near-field delays, SFXC
delay tables or Doppler predictions; if you want to know when an array sees a spacecraft before a
schedule exists; or if you have pypride results and wonder what each of its defects was worth.

No, if you need a geodetic analysis package (doppio is measured against Calc/Solve and does not
replace it), orbit determination (doppio takes orbits as given), delay tables for a correlator other
than SFXC, space-borne stations or GNSS targets.

Coming from pypride: VEX goes in; Parquet, JSON, SFXC `.del` tables and VEX come out. pypride's text
products are not written, and `--legacy all` switches all 33 defects back on (pypride as its public
history has it, not a replay of a particular run).

**Upgrading to 0.3.0** — The u, v and w columns in SFXC `.del` files now match the sign of
SFXC's own generator. Remove any sign reversal you applied to those files. Parquet and library
UVW values keep their previous convention. Doppler phase correction is opt-in. See the
[SFXC guide](https://github.com/dmitryduev/doppio/blob/v0.3.0/docs/CLI.md#4-the-delay-tables-for-sfxc).

## How good it is

- **Delay, against Calc/Solve on quasars: 0.035-0.060 ps rms** (0.15 ps at most) for the geometric and
  gravitational part, on 6344 observations in five IVS sessions, when both use Calc's Earth-rotation
  matrices. The complete model on Calc's own a priori differs by 1.4-11.9 ps rms, attributed term by
  term to conventions (the reference pole of the pole tide, the interpolation of Earth orientation, the
  solid tide). This is a comparison on quasars, not a claim about where a spacecraft is.
- **Doppler, between two stations: -0.14 mHz** on real two- and three-way Doppler of Mars Express at
  8.4 GHz (DSS-63 three-way minus New Norcia two-way, where the orbit cancels); 5-minute means scatter by
  0.54 mHz. That is 1.7 parts in 10^14, a few micrometres per second along the line of sight. Absolute
  residuals are limited by the spacecraft's orbit solution (arc means of -10.7 to +1.9 mHz on ESOC's
  operational orbit).
- **The near field** is checked by that Doppler (it is the same light-time solution) and by independent
  re-implementations that share no code with doppio. On [raw DSLWP-B voltages](docs/DSLWP.md), the model-assisted and blind differential Doppler estimates agreed to 1.46 mHz. Two stations alone cannot establish a calibrated spacecraft position.
- **Speed: 5.3 s on a 16-core laptop** for the complete delay tables of GR035: 29 telescopes, 796,404
  delays at a 1 s step, 301,911 of them near field. The signal itself needed 11 min 35 s.

The model: the IERS consensus delay for quasars, a light-time solution in the barycentric frame for the
spacecraft, Doppler as its exact time derivative; ITRF2020, IAU 2006/2000A, VMF3, CODE ionosphere maps,
DE440. Budgets, what was refuted and what cannot be known:
[docs/VERIFICATION.md](docs/VERIFICATION.md).

## Why it exists

The two papers written with pypride (Duev et al. 2012 and 2016) each report the spacecraft about 1 mas
off its a priori position, a one-euro coin seen from about 4800 km, and neither explains why. I rewrote
the whole thing to find out whether that was a bug.

- **Mars Express, 2016: not a bug of the delay model, as far as it can be reconstructed.** Two a
  priori inputs of the time, the DE405 ephemeris and the calibrator's catalogue position, reproduce the
  offset to 0.2-0.5 mas.
- **Venus Express, 2012: 1.3 mas in declination, still not explained.** Rewriting it in Rust does not
  explain Venus. [The suspects](docs/VERIFICATION.md).
- **Found on the way: 33 places** where pypride deviated from the current model or used an input that has
  since been superseded. Each is measured and kept behind a switch that brings it back, so that old
  results can be re-derived term by term.

```
$ doppio museum double-shapiro
double-shapiro
  Gravitational delay of all bodies but the Earth counted twice in the near-field (Moyer) delay
  affects   delay
  pypride   vintlib.py:16923 (also 16561, 16894-16910)
  measured  +-479 ps diurnal on a geocentre-station baseline at the GR035 (MEX) geometry, +-593 ps at EM081c (VEX)
  enable    --legacy double-shapiro   or   [legacy] enable = ["double-shapiro"] in the configuration
```

Line 16923. It was a long PhD.

## Three ways in

**`doppio`, to compute.** It takes a schedule (a VEX file). Yours will do; the samples are in the
repository:

```
git clone https://github.com/dmitryduev/doppio && cd doppio
VEX=crates/doppio-io/tests/data                          # GR035.vix, em081c.vex, ramp.mex, ...
doppio data fetch $VEX/GR035.vix --spacecraft mex        # optional: ahead of time, what the run would fetch anyway
doppio delay $VEX/GR035.vix --scan No0122,No0123 --stations Hh,Ur --step 30 \
       --spacecraft mex --near-field 'M36*,MEXFLYBY'
```

```
                    utc  scan    station  source                delay[s]  tropo[ps]  iono[ps]  axis[ps]  thermal[ps]  el[deg]
2013-12-28T22:49:30.000  No0122  Ur       J1232-0224  -0.013791912954560     9376.1     247.6       6.1        -6.03   40.303
2013-12-28T22:50:00.000  No0122  Ur       J1232-0224  -0.013804029756465     9367.9     247.5       6.1        -6.03   40.346
...
GR035: 20 delays (10 near field) against the geocentre in 0.0 s; ephemeris de440s, EOP rows final 4 / rapid 0 / predicted 0
...
```

`--spacecraft mex` loads the orbit of the ESA mission; `--near-field` says which sources of the schedule
are the spacecraft. In GR035, `--near-field @target` also works because all sources marked
`source_type = target` are Mars Express. Leave both
out and Mars Express is promoted to a quasar, with a note only because this schedule marks its targets;
the silence for one that does not is on the list of known gaps. A station that neither the builtin
catalogue nor the fetched one of SCHED has runs on its VEX coordinates, an antenna without a known
mount on the mount of the VEX file, and the run says so. Doppler, SFXC tables, Parquet with
provenance and `--json` on everything:
[docs/CLI.md](docs/CLI.md), every command with its real output.

**`crema`, to look.** The picture at the top is this command:

```
crema $VEX/GR035.vix --spacecraft mex --near-field 'M36*,MEXFLYBY' --uplink $VEX/ramp.mex
```

It has nine screens, mission control and the museum among them. Without a file `crema` browses the
spacecraft and the stations, and its Plan tab is `doppio plan` in pictures. `?` explains a screen, `q` quits.

| ![crema, the orrery: the inner solar system on 2013-12-29](crates/doppio-tui/docs/orrery.svg) | ![crema, the solar-system view about Mars: the orbit of Mars Express](crates/doppio-tui/docs/explore-solar-orbit.svg) |
|---|---|
| The inner solar system on the day: Mars 11.6 light-minutes from Earth | The orbit of Mars Express about Mars, 7 hours a lap, to scale |
| ![crema, the sky around JUICE with calibrators and its track over four days](crates/doppio-tui/docs/explore-juice-sky.svg) | ![crema, the uv-plane: coverage of GR035 and its dirty beam](crates/doppio-tui/docs/uv.svg) |
| The sky around JUICE: calibrators of the RFC, 3C 279 under two degrees away | The uv coverage of GR035 on Mars Express and the beam it makes, 0.83 × 0.65 mas |

The rest of the gallery, every screen with its keys: [crates/doppio-tui/README.md](crates/doppio-tui/README.md).

**`import doppio`, to script.** This runs from the plain install and fetches what it needs (for this
fly-by about 100 MB, and 19 s the first time):

```python
import doppio

config = {"spacecraft": [{"name": "mex", "mission": "mex"}]}
ctx = doppio.Context(config, start="2013-12-28T17:40:00", stop="2013-12-29T18:30:00")

d = ctx.delay(doppio.GEOCENTRE, "HARTRAO", "mex", "2013-12-29T02:00:00", frequency=8.42e9)
print(d.total, d.geometric, d.troposphere, d.ionosphere, d.axis_offset)   # seconds, each term separate

f = ctx.doppler("HARTRAO", "mex", "2013-12-29T02:00:00", uplink=7_166_445_042.992,
                turnaround=880 / 749, tx="NWNORCIA", count=10.0)
print(f.frequency, f.frequency - f.vacuum)                                # Hz
```

Whole experiments come back as Arrow tables, and every number is the Rust pipeline's:
[docs/PYTHON.md](docs/PYTHON.md).

**Agents.** Use the [LLM guide](docs/AGENT.md) to propose observations for review in `crema` or [work with recordings](docs/AGENT.md#correlate-recordings). Keep the JSON report for analysis. Follow progress in a terminal, an offline HTML snapshot or a [local MCP App](docs/AFFOGATO.md).

## Before you rely on it

- The first release was on 2026-11-30. Developed on macOS with CI on Linux.
- The SFXC tables were read back by two independent readers, and their u, v, w agree with a table of
  SFXC's own generator. On [N24L2](docs/N24L2-REFERENCE.md), native delays missed the 10% SNR tolerance for both LL bands. With shared station tables and the CPU reference correction, all four lags matched a fresh SFXC run and the relative complex L2 error stayed below 2.55 ppm.
- doppio and its [verification reports](docs/VERIFICATION.md) were written with AI coding assistants
  (Claude Code and Codex) under my direction. A "referee" in those reports is an independent automated pass that
  re-derived the numbers with separate code or checked the provenance; it is not a human reviewer.
- Everything else is in [docs/GROUNDS.md](docs/GROUNDS.md), the grounds at the bottom of the cup: what
  changed since pypride, the long list of known gaps, the data store, the crates, building from source.

## Documents

- **Using it**: [command line](docs/CLI.md), [Python](docs/PYTHON.md),
  [crema](crates/doppio-tui/README.md), [agents](docs/AGENT.md).
- **Believing it**: [verification](docs/VERIFICATION.md), [what comes from where](REFERENCES.md).
- **Changing it**: [architecture](docs/ARCHITECTURE.md), [contributing](CONTRIBUTING.md),
  [releasing](docs/RELEASING.md).

## How to cite

If doppio ends up in a paper, please cite the two it descends from (`CITATION.cff` has both):

- Duev, D. A., Molera Calvés, G., Pogrebenko, S. V., et al. 2012, "Spacecraft VLBI and Doppler tracking:
  algorithms and implementation", A&A 541, A43 (arXiv:1203.4408)
- Duev, D. A., Pogrebenko, S. V., Cimò, G., et al. 2016, "Planetary Radio Interferometry and Doppler
  Experiment (PRIDE) technique: A test case of the Mars Express Phobos fly-by", A&A 593, A34
  (arXiv:1606.05841)

doppio corrects defects of pypride, so its results are not interchangeable with pypride results at the
level of those defects.

## Licence

MIT (`LICENSE`). Third-party material keeps its own terms and is credited where it is used and in
[REFERENCES.md](REFERENCES.md).
