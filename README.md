# doppio

*DOPPler + Interferometric Observables. Also a double espresso.*

doppio is a Swiss army knife for spacecraft VLBI. Point radio telescopes at a spacecraft and it has a
blade for every step: the plan before a schedule exists, delays in the far and the near field,
Doppler, pointings, uvw and the delay tables the SFXC correlator reads. Then it takes the recordings
and correlates them, finds clock offsets, tracks the carrier and fits fringes. With a nearby
calibrator it can measure a target's position and reconstruct the sky. If somebody
else's correlator got the spacecraft wrong, it re-models their output and finds the fringes anyway.

The delay model is the heart of it. On 6,344 observations of quasars it agrees with Calc/Solve, the
reference software of geodetic VLBI, to 0.035-0.060 ps rms (geometry and gravitation, on the same
Earth-rotation matrices). Light travels 15 micrometers in 0.05 ps. A human hair is about 70.

![crema, the terminal UI of doppio: mission control for the Mars Express flyby of Phobos](crates/doppio-tui/docs/mission.svg)

*`crema` on GR035, the Mars Express flyby of Phobos of 2013-12-28/29: 29 telescopes, the spacecraft
1.39 au (208 million km) away, 11 min 35 s of light time one way. Yes, it is a terminal.*

| ![crema, the globe: the Earth as Mars Express sees it, with the telescopes of GR035](crates/doppio-tui/docs/globe.svg) | ![crema, the orrery: the Mars system as seen from Earth at the flyby of Phobos](crates/doppio-tui/docs/orrery-mars.svg) |
|---|---|
| The Earth as Mars Express saw it at 06:05 UTC, and who had the spacecraft in the sky | 07:09:49 UTC: Mars Express meets Phobos, seen from Earth, to scale |
| ![crema, the spacecraft library: JUICE in the solar system on 2027-03-01, with its card](crates/doppio-tui/docs/explore-juice.svg) | ![crema, the station catalog: the European VLBI Network on the globe, Effelsberg selected](crates/doppio-tui/docs/explore-juice-evn.svg) |
| JUICE on 2027-03-01, 0.56 au away: one of 31 spacecraft in the library | The EVN: 24 of the 238 stations in the catalog |

*Still a terminal. Every position in it comes from the code that computes the delays. Click a picture to read it.*

One install, three ways in: `doppio` on the command line, `import doppio` in Python, and `crema`, the
terminal UI on top. It is the Rust rewrite of [pypride](https://github.com/dmitryduev/pypride), the
Python 2 and Fortran code I wrote during my PhD; [why I rewrote it](#why-it-exists) is below. Version
0.5.0, MIT, built with AI coding assistants under my direction:
[read this before you rely on it](#before-you-rely-on-it).

## Try it

```
uv pip install vlbi                                      # in a venv; just the programs: uv tool install vlbi
crema --demo                                             # a built-in synthetic scene: needs no data
doppio museum                                            # needs no data either
doppio plan juice --stations Ef,Mc,On,Ys,Hh --from 2027-03-01 --to 2027-03-02 --duration 6 -o juice.vex
```

The last line plans six hours on JUICE from five stations and writes a draft VEX file
([what it prints](docs/USE-CASES.md#plan-an-observation)). It fetches what it needs, once, into
`~/.doppio`: 65 MB in 17 s when I ran it from an empty store. `doppio data update` refreshes what went
stale, and `DOPPIO_OFFLINE=1` keeps it off the network.

One wheel carries the Python package (3.11 or later) and both programs,
for Linux (x86_64 and aarch64, glibc 2.28 or later) and macOS (arm64 and x86_64). Nobody has tried
Windows. No Python needed either: a [release](https://github.com/dmitryduev/doppio/releases) has the
two programs on their own. It is `vlbi` on PyPI because `doppio` and `crema` were taken: coffee is a
crowded namespace. Radio astronomy, it turns out, is not. `vlbi` was free. In 2026! I checked twice
and grabbed it. Now the tool has to live up to the name.

## The core in one command

A schedule goes in, a table comes out. Here a quasar in the far field and Mars Express in the near
field, seen from Hartebeesthoek, with every contribution in its own column:

```
$ doppio delay GR035.vix --scan No0122,No0123 --stations Hh --step 60 --spacecraft mex --near-field @target
                    utc  scan    station  source                delay[s]  tropo[ps]  iono[ps]  axis[ps]  thermal[ps]  el[deg]
2013-12-28T22:49:30.000  No0122  Hh       J1232-0224  -0.003539591500108    42163.8     974.2  -22309.5         0.97    9.576
...
2013-12-28T22:52:00.000  No0123  Hh       M362-2250   -0.002991793643916    49198.0     974.0  -22315.5         1.03    8.082
...
GR035: 6 delays (3 near field) against the geocenter in 0.0 s; ephemeris de440s, EOP rows final 4 / rapid 0 / predicted 0
```

Tables for people, `--json` or Parquet for machines, and the same model in Python:

```python
import doppio
ctx = doppio.Context({"spacecraft": [{"name": "mex", "mission": "mex"}]},
                     start="2013-12-28T17:40:00", stop="2013-12-29T18:30:00")
d = ctx.delay(doppio.GEOCENTER, "HARTRAO", "mex", "2013-12-29T02:00:00", frequency=8.42e9)
d.total, d.troposphere        # -0.0160315931449569 s, of which 9687.9 ps of troposphere
```

## What you can do with it

Each row is a worked example with real output in [docs/USE-CASES.md](docs/USE-CASES.md).

| you need | you run | you get |
|---|---|---|
| [a plan, before any schedule exists](docs/USE-CASES.md#plan-an-observation) | `doppio plan`, `crema` | when each station sees the target, calibrators, a schedule, a VEX file |
| [delays, pointings and uvw](docs/USE-CASES.md#predict-delays-pointings-and-uvw) | `doppio delay`, `pointing`, `uvw` | far and near field, every contribution in its own column |
| [a carrier frequency](docs/USE-CASES.md#predict-a-carrier-frequency) | `doppio doppler` | one-, two- and three-way Doppler for the spacecraft scans |
| [correlator input](docs/USE-CASES.md#write-the-delay-tables-for-sfxc) | `doppio sfxc`, `doppio info del` | the delay tables SFXC reads; what is in one, and how two differ |
| [a look at a recording](docs/USE-CASES.md#check-a-recording) | `doppio correlate inspect` | format, start and gaps of two-bit VDIF and Mark 5B |
| [fringes from raw data](docs/USE-CASES.md#correlate-and-watch-the-fringe) | `doppio fx --live` | FX visibilities, watched as they form, on a CPU or an NVIDIA GPU |
| [a station clock offset](docs/USE-CASES.md#find-a-station-clock-offset) | `doppio correlate clock` | a candidate delay per station, withheld when the evidence disagrees |
| [a spacecraft carrier](docs/USE-CASES.md#track-a-spacecraft-carrier) | `doppio correlate tone` | residual line, phase and rate against the orbit, with controls |
| [fringe fits](docs/USE-CASES.md#fit-the-fringes) | `doppio fringe` | residual delays, rates and connected phases (frifit's successor), with noise flagged as noise |
| [fringes somebody else's correlator smeared](docs/USE-CASES.md#fit-the-fringes) | `doppio fringe exp.FITS --model doppio` | a DiFX FITS-IDI file re-referenced to doppio's delay model, then fitted |
| [an image and a position](docs/USE-CASES.md#image-a-source-and-measure-its-position) | `doppio image`, `doppio position` | a dirty or restored map, the beam and a fit to the visibilities with statistical errors |
| [a weak calibrator near a strong carrier](docs/INVERSE.md) | `doppio.astrometry` in Python | station phases from the line and a position from all continuum visits |
| [a target relative to its calibrator](docs/USE-CASES.md#reference-a-target-to-its-calibrator) | `doppio phaseref` | station solutions on the calibrator, transferred to the target; turns between scans counted from the whole run where two scans cannot; a check source says what the error bar is worth |
| [a calibrator too weak for one band](docs/USE-CASES.md#a-calibrator-too-weak-for-one-band) | `doppio phaseref --combine all` | all bands and both hands of a station in one fit, aligned on a bright source, feed rotation taken out, linear feeds made into circular hands; a coherence figure says whether they add up |
| [a second opinion](docs/USE-CASES.md#compare-with-sfxc) | `doppio correlate reference` | your visibilities against SFXC's, bin for bin |
| [the old answers](docs/USE-CASES.md#bring-back-an-old-answer) | `doppio museum`, `--legacy` | pypride's behavior back, one defect at a time |

`doppio fx` and `doppio correlate` remain experimental.

![Affogato in a terminal: two seconds of J0442-0017 on Cambridge and Defford, a fringe at lag +1](docs/shots/fx-live.svg)

*Affogato, the FX correlator, on two seconds of [JIVE's N24L2](docs/CORRELATOR.md): two telescopes, one
quasar, and the fringe one sample off center. 4.2 s on a laptop CPU, start-up and report
included; [1.14 s on a GPU](docs/CUDA.md#live-display).*

![Affogato showing one second of telemetry from lunar orbiter DSLWP-B received at Dwingeloo and Shahe](docs/benchmarks/affogato-lunar-ui.png)

*Same correlator, different target. The spike is a lunar orbiter. This [interactive viewer](docs/AFFOGATO.md)
shows the last second of a 15 s recording; tracking the orbit gave a coherent peak 19.1 times the
stronger of two controls. [Replay it from the original IQ](docs/DSLWP.md).*

![doppio phaseref in a terminal: the star AM Her located against a calibrator in the EVN experiment EG069F](docs/shots/phaseref-eg069f.svg)

*[Phase referencing](docs/USE-CASES.md#reference-a-target-to-its-calibrator) on the EVN's public EG069F: the 0.3 mJy star AM Her, placed
against a calibrator 0.56 deg away. The check source lands 0.6 mas from its published position, several of its
errors, so the output says the formal errors are too small.*

![BL Lac in the image viewer, with a restored map, beam and a cut through the jet](docs/benchmarks/crema-image.png)

*The jet of BL Lac at 15 GHz. Open calibrated visibilities in `crema --image FILE`,
[reconstruct the field](docs/DECONVOLUTION.md) and inspect the residuals
[in an MCP App or offline](docs/IMAGE_VIEWER.md).*

## Why the near field matters

The technique is PRIDE (Planetary Radio Interferometry and Doppler Experiment): radio telescopes across
the Earth listen to a spacecraft, and the delays between them and the Doppler shift of its carrier say
where it is and how it moves. A quasar's radio waves arrive flat. A spacecraft is close enough that its
waves arrive curved (the near field), and it moves. From 1.39 au the wavefront still bulges by up to
97 m across the Earth, 325 ns of delay. Treat Mars Express as a quasar and you can be off by nearly a
football field.

![crema, the wavefront screen: the curved front of Mars Express against the plane wave of a quasar](crates/doppio-tui/docs/wavefront.svg)

*Drawn from the real numbers, curvature exaggerated 10,000 times so that there is something
to see. At 06:05 UTC the curved front and the plane wave disagree by 44 ns between Yebes and
Hartebeesthoek: 13 m of path, 371 turns of phase.*

## How good it is

- **Delay, against Calc/Solve on quasars: 0.035-0.060 ps rms** for geometry and gravitation, on 6,344
  observations in five IVS sessions. The complete model on Calc's own a priori differs by 1.4-11.9 ps
  rms, attributed term by term to conventions. That is a comparison on quasars; it says nothing about
  where a spacecraft is.
- **Doppler, between two stations: -0.14 mHz** on real two- and three-way Doppler of Mars Express at
  8.4 GHz, where the orbit cancels: 1.7 parts in 10^14. Absolute residuals are limited by the orbit.
- **The near field** is checked by that Doppler, by independent re-implementations that share no code,
  and on [raw voltages of a lunar orbiter](docs/DSLWP.md), where model and blind search agree to 1.46 mHz.
- **The correlator, against SFXC**: on [N24L2](docs/N24L2-REFERENCE.md), with shared delay tables and
  SFXC's delay correction, all four lags match a fresh SFXC run and the complex spectra differ by less
  than 3 ppm. With doppio's own delays two of four SNRs miss the published ones by more than 10%.
- **The fringe fit, against frifit**: `--frifit all` reproduces frifit as it stood in 2015 to rounding,
  on the one GR035 baseline whose visibilities survive. Without it, frifit's seven defects are fixed.
- **Speed: 5.3 s on a 16-core laptop** for the complete delay tables of GR035: 29 telescopes, 796,404
  delays, 301,911 of them near field. The signal itself needed 11 min 35 s.

Budgets, what was refuted and what cannot be known: [docs/VERIFICATION.md](docs/VERIFICATION.md).

## Is it for you

Yes, if you schedule, correlate or analyze PRIDE-style observations and need near-field delays, SFXC
delay tables or Doppler predictions. Yes, if you want to know when an array sees a spacecraft before a
schedule exists, if you have two recordings and want a fringe tonight, or if DiFX left your
spacecraft fringes turning. And yes, if you wonder what each of pypride's defects was worth.

No, if you need a geodetic analysis package (doppio is measured against Calc/Solve and does not
replace it), orbit determination (orbits are taken as given), delay tables for a correlator other
than SFXC, a production correlator (Affogato is checked against SFXC, not a substitute for it),
space-borne stations or GNSS targets.

## Why it exists

The two papers written with pypride (Duev et al. 2012 and 2016) each report the spacecraft about 1 mas
off its a priori position, a one-euro coin seen from about 4800 km, and neither explains why. I rewrote
the whole thing to find out whether that was a bug. Mars Express, 2016: not a bug of the delay model,
as far as it can be reconstructed. Venus Express, 2012: 1.3 mas in declination, still not explained;
rewriting it in Rust does not explain Venus. Found on the way: 33 places where pypride deviated from
the current model, each measured and kept behind a switch. One of them is at line 16923 of a single
file. It was a long PhD. [The long version](docs/GROUNDS.md#why-it-exists).

## Before you rely on it

- doppio is young: first release on 2026-11-30, developed on macOS with CI on Linux.
- doppio and its [verification reports](docs/VERIFICATION.md) were written with AI coding assistants
  (Claude Code and Codex) under my direction. A "referee" in those reports is an independent automated
  pass that re-derived the numbers with separate code. It is not a human reviewer.
- The correlator is experimental. Its evidence is one public two-station scan, one lunar packet and
  archived spectra; [what each does and does not establish](docs/CORRELATOR.md).
- See the [0.5.0 upgrade notes](docs/GROUNDS.md#upgrading-to-050) for JSON keys, file conventions
  and calibration checks. The [0.4](docs/GROUNDS.md#upgrading-to-040) and
  [0.3](docs/GROUNDS.md#upgrading-to-030) notes cover fringe detection, clocks and uvw signs.
- Everything else is in [docs/GROUNDS.md](docs/GROUNDS.md), the grounds at the bottom of the cup: what
  changed since pypride, the long list of known gaps, the data store, the crates, building from source.

## Documents

- **To compute**: [`doppio`, the command line](docs/CLI.md), every command with its real output.
- **To look**: [`crema`](crates/doppio-tui/README.md), nine screens, mission control and the bug museum
  among them. `?` explains a screen, `q` quits.
- **To script**: [`import doppio`](docs/PYTHON.md): single observations, whole experiments as Arrow
  tables, the planner, the correlator, the fringe fit.
- **For agents**: [the toolbox](docs/AGENT.md), written for an LLM with a shell: which command answers
  which question, what to read in the JSON, what to leave to the scientist. Then
  [planning with a scientist](docs/AGENT-PLANNING.md) and [checking a fringe](docs/CORRELATION-CHECKS.md).
- **All of it**: [a tour](docs/TOUR.md), every capability with its commands and its evidence.
- **By job**: [what you can do with it](docs/USE-CASES.md), [the correlator](docs/CORRELATOR.md),
  [first commands for each way in](docs/GROUNDS.md#three-ways-in-at-length).
- **Believing it**: [verification](docs/VERIFICATION.md), [against SFXC](docs/N24L2-REFERENCE.md),
  [what comes from where](REFERENCES.md).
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

## License

MIT (`LICENSE`). Third-party material keeps its own terms and is credited where it is used and in
[REFERENCES.md](REFERENCES.md).
