# A tour of doppio

This page walks through what doppio does, one chapter per capability, with the commands to run. Each chapter is marked by the evidence behind it: real data, simulated data only, or experimental. Unless a step says that it was not run, every command was run on a build of commit e0cb80a, version 0.5.0; outputs are left out to keep the page short. The data are public and are listed below.

## The data

| data | size | source | how to get it |
|---|---:|---|---|
| GR035, Mars Express flyby of Phobos | 130.3 MB of store files; the rest ships with the repository | [repository](../crates/doppio-io/tests/data) | mostly in the repository; the rest is fetched into the data store |
| EVN EG069F | 944 MB | [archive](https://doi.org/10.48717/4796-nx26) | download it yourself from the source |
| MOJAVE BL Lac, 13 June 2019 | 2.5 MB | [archive](https://www.cv.nrao.edu/MOJAVE/) | download it yourself from the source |
| EVN N24L2 | 345.7 MB | [docs](N24L2-REFERENCE.md) | fetch it yourself: `python3 tools/n24l2.py DIR` |
| DSLWP-B, lunar orbiter | 12.9 MB on disk, from a 170 MB download | [archive](https://data.camras.nl/dslwp-b/) | fetch it yourself: `python3 tools/fetch_dslwp.py DIR` |

Some chapters also need these, which you make or fetch yourself:

* VMF3 site file for 23 May 2024 (vmf3/site/2024/2024144.vmf3_r and its neighbors): run the `doppio fx` command of [CORRELATOR.md](CORRELATOR.md) once online; without it the correlator chapters run with the GPT3 troposphere.
* VMF3 1 x 1 degree grid files, for uplink stations outside the site list: run the `doppio doppler` command with `--uplink ramp.mex` once online.
* Planner station catalog: `doppio data fetch plan`.
* ESA orbit kernels for the second plan example of the docs (65 MB from an empty store): the first online run of the second `doppio plan` example in [USE-CASES.md](USE-CASES.md#plan-an-observation).
* Superseded inputs: DE405, DE421, C04 05/08/14, IGS maps, VMF1: `doppio data fetch legacy-de` for the ephemerides, the rest on the first online run of `doppio museum --experiment`.

## Chapters

| chapter | evidence | command | Python | crema | Claude (MCP) |
|---|---|---|---|---|---|
| [Install and fill the data store](#install-and-fill-the-data-store) | real data | doppio data, doppio config | import doppio | screen 8 (Data) | – |
| [Plan an observation of a spacecraft](#plan-an-observation-of-a-spacecraft) | real data | doppio plan | doppio.plan(...) | explore mode, Plan tab | – |
| [Delays, pointings and baselines](#delays-pointings-and-baselines) | real data | doppio delay, doppio pointing, doppio uvw | Context.delay_table, pointing_table, uvw_table | screens 4 to 6 (Wavefront, Observables, uv-plane) | – |
| [Predict a carrier frequency](#predict-a-carrier-frequency) | real data | doppio doppler | Context.doppler_table | screen 5 (Observables) | – |
| [Delay tables for the SFXC correlator](#delay-tables-for-the-sfxc-correlator) | real data | doppio sfxc, doppio info del | doppio.read_del(...) | – | – |
| [Check a recording](#check-a-recording) | experimental | doppio correlate inspect | – | – | – |
| [Correlate and watch the fringe](#correlate-and-watch-the-fringe) | experimental | doppio fx, doppio correlate fx | doppio.fx(...) | – | tools/affogato.py, tool correlation_status |
| [Find a station clock offset](#find-a-station-clock-offset) | experimental | doppio correlate clock | – | – | – |
| [Track a spacecraft carrier](#track-a-spacecraft-carrier) | experimental | doppio correlate fx, doppio correlate tone | – | – | – |
| [Compare with SFXC](#compare-with-sfxc) | experimental | doppio correlate reference | – | – | – |
| [Run the correlator on a simulated recording](#run-the-correlator-on-a-simulated-recording) | simulated data only | doppio correlate inspect, fx, tone, clock | doppio.fx(...) | – | tools/affogato.py, tool correlation_status |
| [Fit the fringes](#fit-the-fringes) | real data | doppio fringe | doppio.fringe(...) | – | – |
| [Reference a target to its calibrator](#reference-a-target-to-its-calibrator) | real data | doppio phaseref | doppio.phaseref(...) | – | – |
| [Put bands and hands together](#put-bands-and-hands-together) | real data | doppio phaseref --combine all | doppio.phaseref(..., combine="all") | – | – |
| [Stations with linear feeds](#stations-with-linear-feeds) | simulated data only | doppio phaseref --combine all [--feeds] | doppio.phaseref(..., feeds=...) | – | – |
| [Measure a position and count the lobes](#measure-a-position-and-count-the-lobes) | real data | doppio position | doppio.position(...) | crema --image FILE | tools/image_view.py, tool inspect_image |
| [Make an image: dirty, CLEAN, RML](#make-an-image-dirty-clean-rml) | real data | doppio image | doppio.image(...) | crema --image FILE | tools/image_view.py, tool inspect_image |
| [Phase self-calibration](#phase-self-calibration) | real data | doppio image --self-cal | doppio.image(..., self_cal=True) | crema --image FILE --self-cal | – |
| [Crema, the terminal interface](#crema-the-terminal-interface) | real data | crema | – | crema | – |
| [The browser page and the assistant](#the-browser-page-and-the-assistant) | real data | crema --export-view, python tools/image_view.py | – | – | tools/image_view.py, tool inspect_image |
| [Use the spacecraft as the calibrator](#use-the-spacecraft-as-the-calibrator) | simulated data only | python -m doppio.astrometry | doppio.astrometry.inverse(...) | – | – |
| [Fit the leftover atmosphere with the position](#fit-the-leftover-atmosphere-with-the-position) | simulated data only | – | doppio.nuisance.fit_position(...) | – | – |
| [Several calibrators around the target](#several-calibrators-around-the-target) | simulated data only | – | doppio.multiview.transfer(...) | – | – |
| [Bring back an old answer](#bring-back-an-old-answer) | real data | doppio museum, --legacy ID on any command | doppio.DEFECTS | screen 7 (Museum) | – |
| [What it refuses](#what-it-refuses) | simulated data only | doppio phaseref, image, position | the same checks and warnings | – | – |

---

**Plan and predict**

## Install and fill the data store

Get the two programs and the Python module, and know which reference files a prediction stands on.

**Evidence: real data.** The store used for the tour holds 13 public files, 130.3 MB, and all 13 match their recorded checksums.

The install command of the README. It needs the network, so it was not run for the tour, which used a build from source.

```bash
uv pip install vlbi                                      # in a venv; just the programs: uv tool install vlbi
```

Both programs report their version.

```bash
doppio --version && crema --version
```

```
doppio 0.5.0
crema 0.5.0
```

The Python module has the same version.

```bash
python -c "import doppio; print(doppio.__version__)"
```

```
0.5.0
```

Everything the program can do, one line per command.

```bash
doppio --help
```

What the store holds, when each file was fetched and from which host.

```bash
doppio data ls
```

Check every file against the checksum recorded when it was fetched.

```bash
doppio data verify
```

```
13 files match the manifest, 0 missing, 0 changed
```

What to check:

* 0 missing and 0 changed in the verify line
* With DOPPIO_OFFLINE=1 a missing file is an error that names the file and its source, never a silent download

Known limits:

* Without DOPPIO_OFFLINE=1 a command fetches what it lacks from the public archives.
* Files placed in the store by hand are not listed.

More: [The data store](CLI.md#data), [How it behaves](CLI.md#how-it-behaves), [Building from source](GROUNDS.md#building-from-source)

## Plan an observation of a spacecraft

Say which telescopes and which night; get the windows, the calibrators along the track, a schedule and a VEX file.

**Evidence: real data.** Planned for the night of the real experiment GR035: the planner ranks its calibrator J1232-0224 second, and rise and set at two stations agree with astropy to 1.5 s (docs/CLI.md).

Six telescopes, eight hours of the night Mars Express flew by Phobos: find the best four hours and write the schedule.

```bash
doppio plan mex --stations Hh,On,Ur,Hb,Ys,T6 --from 2013-12-28T22:00 --to 2013-12-29T06:00 --duration 4 -n 6 -o mex.vex
```

What to check:

* The window line: 00:50 to 04:50, 4 to 6 stations, 34.3 baseline-hours
* A ~ marks a number estimated from the dish diameter: the planner station catalog was not in the store of the tour
* J1232-0224, the calibrator of the real experiment, is second

Known limits:

* Positions and calibrator separations are geocentric: fine for a planetary probe, not for the Moon or an Earth orbiter.
* The VEX file is a plan with a template setup, not validated against a station field system, SCHED or a correlator.
* The precision line is a rule of thumb, not an error budget.
* No cable wrap: azimuth slews take the shorter way around.

More: [doppio plan](CLI.md#plan), [Use case](USE-CASES.md#plan-an-observation), [Planning with an agent](AGENT-PLANNING.md)

## Delays, pointings and baselines

Read the schedule of an experiment and get the delay of every station with each contribution in its own column, the pointing and the baseline coordinates.

**Evidence: real data.** Geometry and gravitation agree with Calc/Solve to 0.035 to 0.060 ps rms on 6,344 quasar observations (docs/VERIFICATION.md); the near field is checked by Doppler and by lunar voltages.

`GR035.vix` is in `crates/doppio-io/tests/data/`.

What is in the schedule: 579 scans, 29 stations, and which sources are the spacecraft.

```bash
doppio info experiment GR035.vix
```

One quasar scan and one spacecraft scan at Hartebeesthoek. @target takes the sources the schedule itself marks as the spacecraft.

```bash
doppio delay GR035.vix --scan No0122,No0123 --stations Hh --step 60 --spacecraft mex --near-field @target
```

Where two dishes point at that moment, refraction included.

```bash
doppio pointing GR035.vix --scan No0123 --stations Hh,Ur --step 60 --spacecraft mex --near-field 'M36*,MEXFLYBY'
```

The same scan as baseline coordinates from Urumqi.

```bash
doppio uvw GR035.vix --scan No0123 --stations Hh,Ur --step 60 --spacecraft mex --near-field 'M36*,MEXFLYBY' --reference Ur
```

What to check:

* Troposphere grows as the source sets: 42 ns at 9.6 deg of elevation
* The axis offset of Hartebeesthoek is 22 ns and nearly constant
* The last stderr lines name the orbit release and the ephemeris used

Known limits:

* Input is a VEX file; a single epoch is a library call.
* The provenance does not identify the VEX file by a hash.
* JSON Lines of a whole experiment is large: use Parquet.

More: [doppio delay](CLI.md#delay), [Pointing and uvw](CLI.md#pointing-and-uvw), [Checked against](VERIFICATION.md#what-doppios-own-model-was-checked-against)

## Predict a carrier frequency

Give the spacecraft frequency or the uplink history; get the frequency each telescope will receive.

**Evidence: real data.** On real Mars Express Doppler at 8.4 GHz two stations agree to -0.14 mHz, 1.7 parts in 10^14, where the orbit cancels (docs/VERIFICATION.md).

`GR035.vix` and `ramp.mex` are in `crates/doppio-io/tests/data/`. `ramp-nno.mex` is not in the repository.

One-way: a constant frequency on board.

```bash
doppio doppler GR035.vix --scan No0123 --stations Hh --step 60 --spacecraft mex --near-field 'M36*,MEXFLYBY' --downlink 8.42e9
```

Three-way: a constant uplink from New Norcia, received at Hartebeesthoek.

```bash
doppio doppler GR035.vix --scan No0123 --stations Hh --step 60 --spacecraft mex --near-field 'M36*,MEXFLYBY' --uplink 7166430851.9995 --tx NWNORCIA
```

The recorded uplink history. ramp-nno.mex is the New Norcia part of the ramp.mex the repository ships.

```bash
doppio doppler GR035.vix --scan No0123 --stations Hh,Ur --step 30 --spacecraft mex --near-field 'M36*,MEXFLYBY' --uplink ramp-nno.mex --count 10 -n 6
```

The whole table fails here: it also names Malargue, whose troposphere needs a grid file that was not in the store of the tour.

```bash
doppio doppler GR035.vix --scan No0123 --stations Hh,Ur --step 30 --spacecraft mex --near-field 'M36*,MEXFLYBY' --uplink ramp.mex --count 10 -n 6
```

```
[long line omitted]
hint: `doppio data fetch <VEX>` with the same --config, --spacecraft and --legacy, and none of the command's own options, fetches what a run needs (over the network); `doppio data ls` shows what the store holds
(exit status 3)
```

What to check:

* tropo and iono columns: what the atmosphere adds, 173 mHz at 8 deg of elevation
* The recorded uplink moves the prediction only by the drift of its frequency: 5 mHz in the first row

Known limits:

* One-way takes a constant on-board frequency.
* Two- and three-way pick the transmitter from the round-trip light time at the scan start.
* The uplink table is taken as it is: that of GR035 is wrong at three places, which only the verification corrects by hand.

More: [doppio doppler](CLI.md#doppler), [Verification on GR035](VERIFICATION.md#mars-express-gr035-2013-12-2829-duev-et-al-2016-fig-14), [Numbers behind the second chart](verification/gr035_doppler.md)

## Delay tables for the SFXC correlator

Write the .del file SFXC needs for each station, and read any such file back.

**Evidence: real data.** All 29 tables of GR035, 796,404 delays with 301,911 in the near field, took 3.9 s in the tour run; the README says 5.3 s.

`GR035.vix` and `EC094A_Ef.del` are in `crates/doppio-io/tests/data/`.

One table per station for the whole experiment.

```bash
doppio sfxc GR035.vix -d del --spacecraft mex --near-field 'M36*,MEXFLYBY'
```

Read one back: blocks, time span and the range of every column.

```bash
doppio info del del/GR035_Hh.del
```

Compute it again and compare row by row: every difference must be zero.

```bash
doppio info del del/GR035_Hh.del --vex GR035.vix --spacecraft mex --near-field 'M36*,MEXFLYBY'
```

The same reader on a table written by JIVE for another experiment.

```bash
doppio info del EC094A_Ef.del
```

What to check:

* 0.000 ps in the comparison with a fresh computation
* Phase 0 and amplitude 1: the tables carry delays only unless --doppler-phase is given

Known limits:

* The tables were checked by reading them back and against a table of SFXC own generator, not by running SFXC on them.
* No dispersive terms unless --ionosphere group or phase asks for them.
* No text products of pypride (vdm, azel, GBT tables).

More: [The delay tables](CLI.md#4-the-delay-tables-for-sfxc), [doppio info del](CLI.md#info-del)

---

**Correlate**

## Check a recording

Is this file what the schedule says: format, rate, start, gaps?

**Evidence: experimental.** Run on the public EVN recordings N24L2: 173 MB are read in about 0.02 s; Cambridge has no missing, invalid or duplicate frame, Defford 2 missing out of 21,506. The program is experimental, the data are real.

`tools/n24l2.py` fetches the recordings. Here `cm.vdif` and `de.vdif` stand for `n24l2_cm_no0004.vdif` and `n24l2_de_no0004.vdif`. `n24l2_ef_no0004.part` keeps its name.

Cambridge, two-bit VDIF. The sample rate of one channel is an argument: 128 million real samples per second.

```bash
doppio correlate inspect cm.vdif --rate 128000000
```

```
{"bits":2,"channels":1,"duplicates":0,"end":"2024-05-23T12:41:49.331500000Z","frame":2574,"frame_bytes":8032,"frames":21504,"frames_per_second":4000,"invalid":0,"missing":0,"start":"2024-05-23T12:41:46.643500000Z","station_id":17261,"threads":[0,1]}
```

Defford. Two frames are missing; none of them is in the two seconds correlated in the next chapter, which gives every valid sample.

```bash
doppio correlate inspect de.vdif --rate 128000000
```

```
{"bits":2,"channels":1,"duplicates":0,"end":"2024-05-23T12:41:49.288750000Z","frame":2402,"frame_bytes":8032,"frames":21504,"frames_per_second":4000,"invalid":0,"missing":2,"start":"2024-05-23T12:41:46.600500000Z","station_id":17509,"threads":[0,1]}
```

A piece of the Effelsberg recording: eight channels in one thread, 1.25 ms long. Enough to see the format.

```bash
doppio correlate inspect n24l2_ef_no0004.part --rate 64000000
```

```
{"bits":2,"channels":8,"duplicates":0,"end":"2024-05-23T12:41:47.652625000Z","frame":10422,"frame_bytes":8032,"frames":20,"frames_per_second":16000,"invalid":0,"missing":0,"start":"2024-05-23T12:41:47.651375000Z","station_id":20033,"threads":[0]}
```

What to check:

* missing, invalid and duplicates should be zero or explained before anything is correlated
* The start and end must cover the seconds to be correlated: all of 12:41:47 to 12:41:49 is in both long files

Known limits:

* Two-bit real VDIF and Mark 5B only.
* A header cannot tell which polarization or sideband a thread carries: that comes from the station.

More: [Use case](USE-CASES.md#check-a-recording), [Formats and limits](BASEBAND.md)

## Correlate and watch the fringe

Two telescopes, one quasar: is there a fringe, and at which lag?

**Evidence: experimental.** Run on the public EVN recordings N24L2 with the GPT3 troposphere: a clear fringe in all four products, SNR 28.7 to 52.8 at lags 1 to 3. The shared-table comparison is two chapters on. The program is experimental, the data are real.

`n24l2.vix` and the recordings come from `tools/n24l2.py`. Here `cm.vdif` and `de.vdif` stand for `n24l2_cm_no0004.vdif` and `n24l2_de_no0004.vdif`. `tools/check_correlator.py` is run from the repository root. `gpt3.toml` is not part of the repository; it holds two lines:

```toml
[media]
troposphere = "gpt3"
```

The first try is refused: the default troposphere of that day was not in the offline store of the tour, and the message says which file to fetch.

```bash
doppio fx n24l2.vix --scan No0004 --start 2024-05-23T12:41:47 --input Cm=cm.vdif --input De=de.vdif --zero-clock --channel CH02 --band outer -o ll-outer.json --events events.jsonl
```

```
[long line omitted]
hint: `doppio data fetch <VEX>` with the same --config, --spacecraft and --legacy, and none of the command's own options, fetches what a run needs (over the network); `doppio data ls` shows what the store holds
(exit status 3)
```

So take the built-in climatology instead: gpt3.toml holds the two lines [media] and troposphere = "gpt3". Two hands, two halves of the band, two seconds each.

```bash
for h in rr:CH01 ll:CH02; do for b in inner outer; do doppio fx n24l2.vix -c gpt3.toml --scan No0004 --start 2024-05-23T12:41:47 --input Cm=cm.vdif --input De=de.vdif --zero-clock --seconds 2 --channels 1024 --channel ${h#*:} --band $b --events ${h%:*}-$b.jsonl -o ${h%:*}-$b.json; done; done
```

SNR, lag and valid samples of the four products.

```bash
jq -r '.integrations[0].baselines[0] | [.stations[0]+"-"+.stations[1], .snr, .lag, .valid_samples] | @tsv' rr-inner.json rr-outer.json ll-inner.json ll-outer.json
```

A control: one second of inner RR, then the same with Defford read one second late. The fringe goes away; what is left is the highest noise peak.

```bash
for s in "" "--shift De=1"; do doppio fx n24l2.vix -c gpt3.toml --scan No0004 --start 2024-05-23T12:41:47 --input Cm=cm.vdif --input De=de.vdif --zero-clock --seconds 1 --channels 1024 --channel CH01 --band inner -q $s | jq -r ".integrations[0].baselines[0] | [.snr, .lag] | @tsv"; done
```

```
21.485099574098637	1
5.593367104673495	22
```

Compare with the numbers JIVE published for this scan. With delays of our own the check fails, as the docs say it does.

```bash
python tools/check_correlator.py --scope n24l2 --n24l2 rr-inner.json --n24l2 rr-outer.json --n24l2 ll-inner.json --n24l2 ll-outer.json > check.json; jq -c '{status, checks: [.checks[] | {check, status, value, limit}]}' check.json
```

```
(exit status 1)
{"status":"failed","checks":[{"check":"n24l2_relative_snr_error","status":"failed","value":0.22855372796616757,"limit":0.1},{"check":"n24l2_lag_error","status":"failed","value":2.0,"limit":0}]}
```

What to check:

* One narrow peak near zero lag, far above everything else
* 127998976 valid samples of 128000000 in every product
* The control: 21.5 falls to 5.6 and the lag jumps to 22
* The SNR is a diagnostic: it has no calibrated false-alarm probability

Known limits:

* Experimental. Its evidence is one public two-station scan, one lunar packet and archived spectra.
* With delays of its own the SNRs miss the published ones by up to 23 % in this run and 51 % in the docs, and the lag by up to two; shared delay tables fix it.
* Short spectra can give large fitted SNRs on noise alone: run a time-shift control.

More: [Use case](USE-CASES.md#correlate-and-watch-the-fringe), [The correlator](CORRELATOR.md), [Affogato](AFFOGATO.md)

## Find a station clock offset

The fringe is off center: what would I add to the clock of that station?

**Evidence: experimental.** Run on the four N24L2 spectra of the previous chapter: the two hands give -33.24 ns and -18.00 ns for Defford, and the joint search refuses to average them. The program is experimental, the data are real.

The four reports `rr-inner.json` to `ll-outer.json` are written in [Correlate and watch the fringe](#correlate-and-watch-the-fringe).

Right hand alone, both halves of the band.

```bash
doppio correlate clock --reference Cm rr-inner.json rr-outer.json | jq -r '.stations[] | [.station, .residual_s, .joint.status] | @tsv'
```

```
De	-3.323810910289637E-8	candidate
```

Left hand alone.

```bash
doppio correlate clock --reference Cm ll-inner.json ll-outer.json | jq -r '.stations[] | [.station, .residual_s, .joint.status] | @tsv'
```

```
De	-1.8001905953852313E-8	candidate
```

Both hands together: no number, because they disagree by about one lag.

```bash
doppio correlate clock --reference Cm rr-inner.json rr-outer.json ll-inner.json ll-outer.json | jq -r '.stations[] | [.station, .residual_s, .joint.status] | @tsv'
```

```
De		disagreement
```

Turn it around, with Defford as the reference: the same number with the other sign.

```bash
doppio correlate clock --reference De rr-inner.json rr-outer.json | jq -r '.stations[] | [.station, .residual_s, .joint.status] | @tsv'
```

```
Cm	3.323810910289282E-8	candidate
```

What to check:

* disagreement is the feature: the number is withheld
* The power of a candidate should be far above its threshold

Known limits:

* Experimental. Its evidence is one public two-station scan, one lunar packet and archived spectra.
* A candidate is not a clock: geometry, propagation and instrumental delay are in it too.
* The search never edits a schedule and estimates no clock rate.

More: [Use case](USE-CASES.md#find-a-station-clock-offset), [How the search works](CORRELATOR.md#search-for-residual-clock-delays)

## Track a spacecraft carrier

A lunar orbiter and two amateur stations 7,250 km apart: is the fringe the orbiter?

**Evidence: experimental.** Run on public voltages of DSLWP-B: with the orbit the peak is 19.1 times the stronger control, and the Doppler agrees with a blind search of the raw signal to 1.5 mHz. The program is experimental, the data are real.

`tools/dslwp.py` is run from the repository root. `lunar` is the directory filled by `python3 tools/fetch_dslwp.py lunar`.

Replay the two recordings three times: with the orbit, with a fixed direction, and with one station read a second late. The script belongs to the repository and calls doppio correlate fx; at the end it prints its summary.

```bash
python tools/dslwp.py lunar run
```

What to check:

* The replay fails unless the peak beats each control fivefold
* fx_hz and raw_iq_hz: two routes to the same Doppler

Known limits:

* Agreement on one packet is consistency, not accuracy.
* Two receivers cannot test closure.
* Predicted lines must stay more than 1 kHz from the band edges.

More: [Use case](USE-CASES.md#track-a-spacecraft-carrier), [The lunar replay](DSLWP.md), [Track a carrier](CORRELATOR.md#2-track-a-carrier)

## Compare with SFXC

Same recordings, same delay tables: do the visibilities equal those of SFXC, bin for bin?

**Evidence: experimental.** Run against a fresh SFXC run on the same recordings: with shared tables and the SFXC delay correction the complex spectra of all eight products differ by at most 2.23 parts in a million. The program is experimental, the data are real.

`n24l2.vix` and the recordings come from `tools/n24l2.py`. Here `cm.vdif` and `de.vdif` stand for `n24l2_cm_no0004.vdif` and `n24l2_de_no0004.vdif`. `make_ctrl.py` is not part of the repository; the Python block in [N24L2-REFERENCE.md](N24L2-REFERENCE.md) writes the same `zero.vix` and control files. The SFXC container is not part of the repository either; the same page says how to build it, and `sfxc.cor` and `calc/` are its output. The last step reads four reports, `ref-calc-*.json`: the parallel hands correlated with the CALC tables and `--sfxc-delay-correction`, 2 s at 1024 channels, as in the comparison loop of that page. `gpt3.toml` is not part of the repository; it holds two lines:

```toml
[media]
troposphere = "gpt3"
```

Write a schedule with zero clocks and the control files of SFXC, and make delay tables of our own. make_ctrl.py is not part of the repository; it follows [N24L2-REFERENCE.md](N24L2-REFERENCE.md).

```bash
python make_ctrl.py && doppio sfxc n24l2.vix -c gpt3.toml --scan No0004 --stations Cm,De --dir doppio-tables
```

Inside the SFXC container (JIVE commit 0e7d614d, built as in [N24L2-REFERENCE.md](N24L2-REFERENCE.md)): the CALC delay tables, then SFXC twice, once per set of tables. The tour ran it on an emulated processor, in about a minute and a half.

```bash
cd /work
for st in Cm De; do
  qemu-i386 "$(command -v generate_delay_model)" zero.vix "$st" "calc/N24L2_$st.del" 2024y144d12h41m47s 2024y144d12h41m49s
done
for model in calc doppio; do
  mpirun --allow-run-as-root --oversubscribe --bind-to none -np 7 sfxc "/work/$model-full.ctrl" /work/zero.vix
  python3 /opt/sfxc/sfxc/utils/print_corfile.py "$model-full.cor" > "$model-full.txt"
done
```

Correlate with the delay tables SFXC used and its way of correcting the delay in blocks of 256 samples. sfxc.cor and calc are the output of the container.

```bash
doppio fx n24l2.vix --scan No0004 --start 2024-05-23T12:41:47 --input Cm=cm.vdif --input De=de.vdif --zero-clock --channel CH02 --band outer --del-dir calc --sfxc-delay-correction -o ll-outer-calc.json
```

Join with the SFXC output.

```bash
doppio correlate reference sfxc.cor ll-outer-calc.json --source J0442-0017 --frequency 1 -o ll-outer-join.json
```

The comparison of outer LL.

```bash
jq -c '.comparisons[0] | {coherence, amplitude_ratio, phase_rad, doppio: (.doppio | {snr, lag}), sfxc: (.sfxc | {snr, lag})}' ll-outer-join.json
```

```
{"coherence":0.999999999998386,"amplitude_ratio":0.9999990553404137,"phase_rad":-6.037777336336192E-9,"doppio":{"snr":30.35740322673612,"lag":1},"sfxc":{"snr":30.35740581440223,"lag":1}}
```

And with the numbers JIVE published: with the CALC tables the check passes, with exit status 0.

```bash
python tools/check_correlator.py --scope n24l2 --n24l2 ref-calc-CH01-inner.json --n24l2 ref-calc-CH01-outer.json --n24l2 ref-calc-CH02-inner.json --n24l2 ref-calc-CH02-outer.json > check-calc.json; jq -c '{status, checks: [.checks[] | {check, status, value, limit}]}' check-calc.json
```

```
(exit status 0)
{"status":"pass","checks":[{"check":"n24l2_relative_snr_error","status":"pass","value":0.0011065689430128645,"limit":0.1},{"check":"n24l2_lag_error","status":"pass","value":0.0,"limit":0}]}
```

What to check:

* The same lag in all eight and six digits of SNR
* coherence 0.999999999998 and a mean phase of -6 nrad

Known limits:

* Holds for the 256-sample delay correction of SFXC on the CPU with shared tables.
* The default algorithm reaches a coherence of 0.995 to 0.998.
* Two stations give no closure triangle.

More: [Use case](USE-CASES.md#compare-with-sfxc), [N24L2 against SFXC](N24L2-REFERENCE.md), [Acceptance checks](CORRELATION-CHECKS.md)

## Run the correlator on a simulated recording

Walk the same commands on three made-up stations whose answer is known, and with a triangle that two real stations cannot give.

**Evidence: simulated data only.** A tone put in with phases 0.2, -0.35 and 0.7 rad comes back as 0.570, -0.477 and -1.047 rad on the three baselines, against 0.55, -0.50 and -1.05.

`make_voltages.py` is not part of the repository, so the commands on `sim/` cannot be repeated from the repository alone. `tools/affogato.py` is run from the repository root.

Make three two-bit recordings, a schedule and delay tables. The script, a NumPy version of the generator in the tests of the program, is not part of the repository.

```bash
python make_voltages.py sim && ls sim
```

Is the file what the schedule says?

```bash
doppio correlate inspect sim/aa.vdif --rate 32000 | jq -c .
```

```
{"bits":2,"channels":1,"duplicates":0,"end":"2024-01-01T00:00:05.000000000Z","frame":0,"frame_bytes":1032,"frames":40,"frames_per_second":8,"invalid":0,"missing":0,"start":"2024-01-01T00:00:00.000000000Z","station_id":0,"threads":[0]}
```

Correlate three seconds; print SNR, lag and valid samples. A pure tone has no single lag: the peak is in the spectrum.

```bash
doppio fx sim/test.vix --scan N --start 2024-01-01T00:00:01 --del-dir sim --input Aa=sim/aa.vdif --input Bb=sim/bb.vdif --input Cc=sim/cc.vdif --channels 128 --seconds 3 --events fx.jsonl -o fx.json; jq -r '.integrations[0].baselines[] | [.stations[0]+"-"+.stations[1], .snr, .lag, .valid_samples] | @tsv' fx.json
```

```
Aa-Bb	2.3045639530841053	6	95872
Aa-Cc	2.3944513150773528	0	95872
Bb-Cc	2.305558972710657	7	95872
```

Track the tone: phase, residual rate and SNR of each baseline.

```bash
doppio correlate tone sim/test.vix --scan N --start 2024-01-01T00:00:01 --del-dir sim --input Aa=sim/aa.vdif --input Bb=sim/bb.vdif --input Cc=sim/cc.vdif --tone-hz 10008000 --seconds 3 -o tone.json; jq -r '.integrations[0].baselines[] | [.stations[0]+"-"+.stations[1], .phase_rad, .rate_hz, .corrected_snr] | @tsv' tone.json
```

```
Aa-Bb	0.5704439538786362	0.0019720962392296335	91.53711806076574
Aa-Cc	-0.4767786410685052	-0.0011715289543374752	100.20819675747504
Bb-Cc	-1.046734430898492	-0.0029799629291566987	72.43748840089161
```

Give one station a clock error of 523.4375 us on top of its delay and search for it.

```bash
python make_voltages.py sim2 clock && for b in inner outer; do doppio fx sim2/test.vix --scan N --start 2024-01-01T00:00:01 --del-dir sim2 --input Aa=sim2/aa.vdif --input Bb=sim2/bb.vdif --input Cc=sim2/cc.vdif --band $b --channels 128 --seconds 1 --integrations 2 -o $b.json; done; doppio correlate clock --reference Aa inner.json outer.json | jq -r '.stations[] | [.station, .residual_s, .joint.status] | @tsv'
```

```
Bb	-0.0006479800231543748	candidate
Cc	0.00006881355451377403	candidate
```

Freeze the event log into one HTML page.

```bash
python tools/affogato.py fx.jsonl --html monitor.html && wc -c monitor.html
```

```
   17781 monitor.html
```

What to check:

* The phases close: 0.570 - 1.047 = -0.477 rad
* The clock comes back within 2 % of a lag

Known limits:

* Simulated voltages: they show that the commands work, not how the correlator does on a sky signal.
* Experimental. Its evidence is one public two-station scan, one lunar packet and archived spectra.

More: [The correlator](CORRELATOR.md), [The generator in the tests](../crates/doppio-cli/tests/correlate.rs)

---

**Fringes**

## Fit the fringes

The correlator is done: residual delay, phase and SNR for every interval.

**Evidence: real data.** With all of frifit switched back on it reproduces frifit of 2015 to rounding on the one GR035 baseline whose spectra survive (docs/VERIFICATION.md).

`GR035.vix` is in `crates/doppio-io/tests/data/` and `gr035/` in `crates/doppio-fringe/tests/data/`. `eg069f_1_1.IDI` is the EVN EG069F file of the data table above.

Spectra of one baseline of GR035, shipped with the repository.

```bash
doppio fringe gr035/noion/T6Zc.CAL5.sub5 --vex GR035.vix -n 3
```

The calibrator of EG069F on Effelsberg-Onsala, 30 scans. --n-av 10 averages 10 spectra; the default of 20 skips the scans with 28 or 29 spectra.

```bash
doppio fringe eg069f_1_1.IDI --source J1818+5017 --band 0 --baseline EF-ON --n-av 10
```

The same with the default averaging: 12 of 30 scans are skipped, and the output says so.

```bash
doppio fringe eg069f_1_1.IDI --source J1818+5017 --band 0 --baseline EF-ON -n 12
```

The weak target itself, 0.3 mJy: 114 of 115 fits find nothing on one baseline, and the fits are flagged.

```bash
doppio fringe eg069f_1_1.IDI --source AMHER --band 0 --baseline EF-ON -n 6
```

What to check:

* detection of 7 or more; the first fit of the run has 3.4 and a delay of 353 ns, and is flagged
* A steady residual delay of a few ns
* The rate column is 0 unless a rate was needed to find the fringe

Known limits:

* Phase connection gives a wrong turn without warning when the phase moves by more than a quarter turn between kept points.
* SFXC .cor files are not read directly.
* --model doppio refuses a file from SFXC: only the model tables of DiFX are understood.

More: [doppio fringe](CLI.md#fringe), [Against frifit](VERIFICATION.md#fringe-fitting-frifit-gr035-t6-zc-2013-12-28)

---

**Calibrate and locate**

## Reference a target to its calibrator

A star too faint for a fringe, a calibrator next to it: get calibrated visibilities, the position of the star, and a verdict from a check source.

**Evidence: real data.** AM Her at 46 and 29 mas from its catalog place is recovered to 0.09 and 0.42 mas of the published position, against errors of 0.50 and 0.31 mas (docs/VERIFICATION.md).

`eg069f_1_1.IDI` is the EVN EG069F file of the data table above. `nodding.fits` is written by the last command, run from a checkout.

The file as it is. The check source is 18.7 mas from its catalog place, so the program refuses to vouch for the star.

```bash
doppio phaseref eg069f_1_1.IDI --calibrator J1818+5017 --target AMHER --check J1809+5007
```

Tell it where the check source really is. It now fits to 0.6 mas, still 7.7 of its own errors, so the warning stays.

```bash
doppio phaseref eg069f_1_1.IDI --calibrator J1818+5017 --target AMHER --check J1809+5007 --check-position 18:09:15.0691825 +50:07:28.20155 -o am-her
```

A simulated run with a known answer, +0.8 and -0.5 mas, for comparison: no warning.

```bash
cargo run --release -p doppio --example nodding -- nodding.fits && doppio phaseref nodding.fits --calibrator CAL --target TARGET --check CHECK -o calibrated
```

What to check:

* connection: 1550 of 1550 gaps bridged
* DO NOT TRUST: the check source is off by more than its errors, so the formal errors of the target are too small
* What remains on the check source, 0.3 mas east and 0.6 south, is not explained (docs/VERIFICATION.md)

Known limits:

* Phases only: no amplitude or bandpass calibration, no flag table.
* Troposphere and ionosphere that differ between calibrator and target are neither fitted nor in the errors.
* Checked on simulated files and on one public EVN observation; no DiFX or AIPS file was run through it.
* One calibrator, taken for a point.

More: [doppio phaseref](CLI.md#phaseref), [EG069F in detail](VERIFICATION.md#a-public-observation-eg069f), [Use case](USE-CASES.md#reference-a-target-to-its-calibrator)

## Put bands and hands together

A calibrator too weak for one band: fit all bands and both hands of a station at once.

**Evidence: real data.** On EG069F it keeps a coherence of 1.00 at every station and cuts the error of the target by a third (docs/VERIFICATION.md).

`eg069f_1_1.IDI` is the EVN EG069F file of the data table above. `weak.fits` is written by the second command, run from a checkout.

EG069F again, all 8 bands and both hands in one fit. The mount of Yebes in the file is corrected by hand.

```bash
doppio phaseref eg069f_1_1.IDI --calibrator J1818+5017 --target AMHER --check J1809+5007 --check-position 18:09:15.0691825 +50:07:28.20155 --combine all --mount YS=nasmyth-right
```

A simulated weak calibrator, each band alone: one station is never found and the target lands on a wrong lobe.

```bash
cargo run --release -p doppio --example weak -- weak.fits && doppio phaseref weak.fits --calibrator CAL --target TARGET --check CHECK
```

The same file with everything together: +0.801 and -0.502 mas for a source put at +0.8 and -0.5.

```bash
doppio phaseref weak.fits --calibrator CAL --target TARGET --check CHECK --combine all
```

What to check:

* coherence near 1.00 at every station; below 0.90 is a warning
* The alignment is measured on another bright source, here NRAO512
* EG069F still says DO NOT TRUST: 7.1 sigma on the check source

Known limits:

* The electronics of a band and hand are taken as the same on every source and linear in time.
* Leakage between hands is left alone.
* A mount that the file has wrong must be named by hand: Yebes here.

More: [Bands and hands together](VERIFICATION.md#bands-and-hands-together), [Use case](USE-CASES.md#a-calibrator-too-weak-for-one-band), [Connection over the run](VERIFICATION.md#connection-over-the-whole-run)

## Stations with linear feeds

Feeds X and Y under labels that say R and L: find them, follow their phase and make circular hands.

**Evidence: simulated data only.** In a simulated run the cross hands drop from 2.52 to 0.02 of the parallel hands and the 0.3 Jy target comes back at 0.3014 Jy.

`linear.fits` is in `crates/doppio-py/tests/fixtures/`.

A simulated file of the repository, all three stations linear, labeled circular.

```bash
doppio phaseref linear.fits --calibrator CAL --target TARGET --check CHECK --combine all
```

What to check:

* The feeds line: cross hands 2.52 as labeled, 0.02 after
* AMBIGUOUS in the fit line: an hour with three stations does not single out a lobe

Known limits:

* Simulated data only.
* In 8 of 2,400 simulated scan-edge cases an integration survived on the wrong side of a step.
* A step cannot say which feed changed.

More: [Use case](USE-CASES.md#a-calibrator-too-weak-for-one-band), [X-Y diagnostics](XY_DIAGNOSTICS.md), [Limits](CLI.md#limits)

## Measure a position and count the lobes

Fit a compact source to its visibilities; get the offset, honest errors and a warning when another fringe lobe fits as well.

**Evidence: real data.** On EG069F the star AM Her comes out 0.1 mas east-west and 0.4 mas north-south from its published position (docs/VERIFICATION.md).

`2200+420.u.2019_06_13.uvf` is the MOJAVE file of the data table above. `am-her/AMHER.uvf` is written in [Reference a target to its calibrator](#reference-a-target-to-its-calibrator) and `weak.fits` in [Put bands and hands together](#put-bands-and-hands-together).

BL Lac: one lobe stands alone. The bootstrap over scans is 12 to 15 times the Fisher error, because a point is a poor model of a core with a jet.

```bash
doppio position 2200+420.u.2019_06_13.uvf
```

The star of EG069F, after phase referencing. The warning travels with the file.

```bash
doppio position am-her/AMHER.uvf
```

A simulated weak run with one baseline: the fit says AMBIGUOUS and lists the rivals.

```bash
doppio phaseref weak.fits --calibrator CAL --target TARGET --check CHECK -q -o weak-band > /dev/null; doppio position weak-band/TARGET.uvf
```

What to check:

* The lobes line: the best stands alone, or AMBIGUOUS
* Fisher against bootstrap: take the larger
* The relative to line: an error of the calibrator moves the position by as much

Known limits:

* One source and one pointing per run, no w-term, no primary beam.
* Not in the errors: delay error times the separation from the calibrator, ionosphere, calibrator position and structure.

More: [doppio position](CLI.md#position), [Use case](USE-CASES.md#image-a-source-and-measure-its-position)

---

**Image**

## Make an image: dirty, CLEAN, RML

Turn calibrated visibilities into a map with a beam, a model and a residual.

**Evidence: real data.** On MOJAVE data of BL Lac the CLEAN map correlates with the survey own map at 0.99924 and RML at 0.99930; both were computed again for the tour.

`2200+420.u.2019_06_13.uvf` and the survey map `2200+420.u.2019_06_13.icn.fits` are MOJAVE files.

The dirty map and its beam: 44,344 visibilities.

```bash
doppio image 2200+420.u.2019_06_13.uvf --npix 256 --cell 0.1 -o dirty.fits --beam-output beam.fits
```

CLEAN down to 3 mJy/beam.

```bash
doppio image 2200+420.u.2019_06_13.uvf --npix 256 --cell 0.1 --deconvolve clean --iterations 1000 --threshold 0.003 -o clean.fits --model-output clean-model.fits --residual-output clean-residual.fits
```

Regularized maximum likelihood: slower, and no beam subtraction.

```bash
doppio image 2200+420.u.2019_06_13.uvf --npix 256 --cell 0.1 --deconvolve rml --iterations 1600 --regularization 0.002 --smoothness 0.001 -o rml.fits --model-output rml-model.fits --residual-output rml-residual.fits
```

Compare with the map of the survey, aligned on the reference pixels, nothing fitted. compare.py is not part of the repository; bllac-self.fits and the two scr files are made in the next chapter.

```bash
python compare.py 2200+420.u.2019_06_13.icn.fits dirty.fits clean.fits bllac-self.fits rml.fits scr-clean.fits scr-self.fits
```

What to check:

* CLEAN converged at 295 iterations with 1.914 Jy in the model; the survey has 1.933
* Residual 0.887 mJy/beam is seven times the thermal noise: calibration, not noise, sets the floor

Known limits:

* The bright core dominates the correlation, so it says little about the faint jet.
* A converged RML model can still spread flux: smoothness raised 1.97 to 2.56 Jy on an injected sky.
* No w-term, no primary beam, one source and pointing per run.

More: [Imaging beyond the dirty map](DECONVOLUTION.md), [Public data check](DECONVOLUTION.md#public-data-check), [doppio image](CLI.md#image)

## Phase self-calibration

Station phases still wander: let the image correct them, when the source is bright enough to carry it.

**Evidence: real data.** On BL Lac as published it changes little (correlation 0.99924 either way); with its phases turned by 0.5 rad rms on purpose, it lifts the correlation with the survey from 0.815 to 0.906.

`2200+420.u.2019_06_13.uvf` is the MOJAVE file of the data table above. `scramble.py` is not part of the repository.

The survey data are calibrated already: peak 1.4527 against 1.4518 Jy/beam without.

```bash
doppio image 2200+420.u.2019_06_13.uvf --npix 256 --cell 0.1 --deconvolve clean --iterations 1000 --threshold 0.003 --self-cal -o bllac-self.fits
```

Spoil the real data on purpose: a random phase per station and scan. The script is not part of the repository.

```bash
python scramble.py 2200+420.u.2019_06_13.uvf scrambled.uvf 0.5 7
```

```
5551 groups, 9 scans, 9 stations turned by 0.5 rad rms
```

CLEAN on the spoiled data: the peak drops to 1.13 Jy/beam.

```bash
doppio image scrambled.uvf --npix 256 --cell 0.1 --deconvolve clean --iterations 1000 --threshold 0.003 -o scr-clean.fits
```

The same with self-calibration: 1.27 Jy/beam, better but not healed. One pass is all it does.

```bash
doppio image scrambled.uvf --npix 256 --cell 0.1 --deconvolve clean --iterations 1000 --threshold 0.003 --self-cal -o scr-self.fits
```

What to check:

* CLEAN stopped at its cap of 1000 iterations on the spoiled data, and says so
* The peak moved by 0.06 to 0.09 mas: absolute position is lost, and the output warns about it

Known limits:

* It can fit noise, absorb structure and shift the apparent position: not for astrometry.
* Phases only, one per scan, two imaging passes.
* Start from CLEAN on a sparse array: RML turns wrong phases into flux that self-calibration keeps.

More: [Phase-only self-calibration](DECONVOLUTION.md#phase-only-self-calibration)

---

**View**

## Crema, the terminal interface

See the experiment, the sky and an image in a terminal, or write any screen to a file.

**Evidence: real data.** It shows for BL Lac the same peak as doppio image, 1.45178 Jy/beam, from the same 44,344 visibilities.

`GR035.vix` is in `crates/doppio-io/tests/data/`. `tools/image_view.py` is run from the repository root.

The mission screen of GR035 as text, for a moment of the flyby. Without --snapshot the same screen is interactive.

```bash
crema GR035.vix --spacecraft mex --near-field 'M36*,MEXFLYBY' --at 2013-12-29T06:05 --snapshot mission --size 130x42
```

One frame of the image screen as an SVG file, 160 by 48 characters: its size and its first tags.

```bash
crema --image 2200+420.u.2019_06_13.uvf --cell 0.1 --deconvolve clean --threshold 0.003 --iterations 1000 --export-svg bllac.svg --size 160x48 && wc -c bllac.svg && head -c 330 bllac.svg
```

Export the field for the browser page and the assistant of the next chapter.

```bash
crema --image 2200+420.u.2019_06_13.uvf --cell 0.1 --deconvolve clean --threshold 0.003 --iterations 1000 --export-view field.json && python tools/image_view.py field.json --html field.html && wc -c field.json field.html
```

```
 5984591 field.json
 1763197 field.html
 7747788 total
```

No data at hand: the built-in scene, marked DEMO.

```bash
crema --demo --snapshot mission --size 120x40
```

What to check:

* Keys 1 to 9 change the screen, ? shows the help
* Plain text drops the colors, so maps need the SVG or a real terminal

Known limits:

* A field in units far below 1 Jy, such as the EG069F output, prints its peak and flux as 0.00000.

More: [crema](../crates/doppio-tui/README.md), [Images and positions](../crates/doppio-tui/README.md#images-and-positions)

## The browser page and the assistant

Hand a field to someone without doppio, or let Claude read it next to you.

**Evidence: real data.** The page and the server were run for the tour on BL Lac: the tool returns the fit 0.0004 mas west and 0.0052 mas south, as doppio position does.

`tools/image_view.py` is run from the repository root. `mcp_call.py` is not part of the repository.

Export the field and make one self-contained HTML file. No server, no network.

```bash
crema --image 2200+420.u.2019_06_13.uvf --cell 0.1 --deconvolve clean --threshold 0.003 --iterations 1000 --export-view bllac.json && python tools/image_view.py bllac.json --html bllac.html && wc -c bllac.json bllac.html
```

```
 5984591 bllac.json
 1763197 bllac.html
 7747788 total
```

Start the server for a local assistant. Command and arguments quoted from docs/IMAGE_VIEWER.md: use absolute paths. The first run of uv installs the pinned MCP SDK.

```bash
uv run --script /checkout/tools/image_view.py /observations/field.json
```

The same as an entry for Claude Code. This line was worded for the tour from that configuration and was not run. Then ask Claude to call inspect_image and compare the offsets with the Fisher and bootstrap errors.

```bash
claude mcp add crema-image -- uv run --script /checkout/tools/image_view.py /observations/field.json
```

What an assistant receives, asked over stdio by a small script, not part of the repository, that plays the host.

```bash
python mcp_call.py inspect_image uv run --script tools/image_view.py bllac.json
```

What to check:

* relative_to: this file has no calibrator name, so the viewers say reference not recorded
* ambiguous false: only one lobe fits

Known limits:

* The exported file and the page contain the observation itself: share them only where the data may go.
* The tool takes no arguments: the field is chosen when the server starts.
* A second server, tools/affogato.py, does the same for a running correlation.

More: [Inspect a field](IMAGE_VIEWER.md), [Connect an assistant](IMAGE_VIEWER.md#connect-an-assistant), [Affogato](AFFOGATO.md)

---

**Hard cases**

## Use the spacecraft as the calibrator

The quasar is too weak to calibrate on, the spacecraft carrier is strong: turn the method around.

**Evidence: simulated data only.** Checked on simulated data only: over 300 realizations the errors are 1.12 and 1.13 times those quoted.

`make_inverse.py` is not part of the repository, so `inverse.fits` cannot be made from the repository alone. The script writes the file that `test_same_idi_weak_calibrator_in_both_directions` in `crates/doppio-py/tests/test_astrometry.py` builds. `tests` is the directory `crates/doppio-py/tests`.

Write the simulated file of the test suite: a weak calibrator, a strong line in channel 16. The script is not part of the repository; it calls the generator of the tests.

```bash
python make_inverse.py tests && wc -c inverse.fits
```

```
  578880 inverse.fits
```

Ordinary phase referencing finds nothing to calibrate with.

```bash
doppio phaseref inverse.fits --calibrator CAL --target TARGET
```

Calibrate on the line and search within 2 mas: one position.

```bash
python -m doppio.astrometry inverse.fits --model-applied --carrier TARGET --calibrator CAL --reference AA --hand R --channels 16 --max-gap-s 75 --max-rate-hz 0.002 --delay-sigma-ns 1 --initial-mas 0 0 --prior-mas 2
```

Search within 10 mas, the default: two lobes fit, and no position is given. Exit status 5.

```bash
python -m doppio.astrometry inverse.fits --model-applied --carrier TARGET --calibrator CAL --reference AA --hand R --channels 16 --max-gap-s 75 --max-rate-hz 0.002 --delay-sigma-ns 1
```

What to check:

* Read status first: ok or ambiguous
* The offset is that of the spacecraft; seen on the calibrator it has the opposite sign

Known limits:

* Verified on simulated data only, not yet on real recordings.
* The command line cannot join several pointings of a moving source or replace the correlator model.
* Uncorrected atmosphere can still favor a wrong lobe.

More: [Inverse phase referencing](INVERSE.md), [The lobe search](INVERSE.md#the-lobe-search), [Known limits](INVERSE.md#known-limits)

## Fit the leftover atmosphere with the position

A few picoseconds of wet delay and some electrons are left at every station: fit them along, with honest errors.

**Evidence: simulated data only.** In 120 simulated observations the errors are 1.01 and 1.05 times those quoted; without the atmosphere 4.08 and 3.34 times.

Run pytest from `crates/doppio-py/`. `nuisance_demo.py` is not part of the repository.

24 simulated check sources, each fitted twice. The script is not part of the repository; the observations come from the generator of the tests.

```bash
python nuisance_demo.py
```

The tests of the repository, with the 120 runs behind the evidence line.

```bash
python -m pytest -q -s -p no:cacheprovider tests/test_nuisance.py
```

```
..check source RMS [1.0072002  1.05089936] thermal only [4.08214319 3.3388959 ]
....
6 passed in 0.12s
```

What to check:

* chi2 near 1 in both fits: it does not tell you that the atmosphere is missing

Known limits:

* After a line transfer there is no delay term: with 1 ns of residual delay the 95 % ellipse covered the truth in 6 % of runs.
* The fit can settle in a wrong minimum as the wet delay grows: coverage 93.5 % at 0.8 cm, 78 % at 5 cm.
* With priors three times too tight coverage is 30 to 59 %.

More: [Position with residual station delays](NUISANCE.md), [Known limits](NUISANCE.md#known-limits)

## Several calibrators around the target

Three or more calibrators measure the slope of the atmosphere across the sky; take it out at the target.

**Evidence: simulated data only.** Simulated only: the phase left after transfer is 0.0031 rad rms over twenty trials.

Run pytest from `crates/doppio-py/`. `multiview_demo.py` is not part of the repository.

Four simulated calibrators around a target whose own phase is -0.42 rad. The script is not part of the repository; the fields come from the generator of the tests.

```bash
python multiview_demo.py
```

```
A-B: before -2.48 to +2.75 rad; after -0.4189 rad mean, 0.0103 rms; 30 of 30 samples usable
C-A: before -3.06 to +3.03 rad; after -0.4227 rad mean, 0.0084 rms; 30 of 30 samples usable
B-C: before -2.98 to +2.86 rad; after -0.4183 rad mean, 0.0123 rms; 30 of 30 samples usable
```

The tests of the repository.

```bash
python -m pytest -q -s -p no:cacheprovider tests/test_multiview.py
```

```
.station plane RMS 0.003073375113836506
.....
6 passed in 0.06s
```

What to check:

* After transfer the phase is flat at the value put in
* Samples without a safe solution get zero weight; here all 30 are usable

Known limits:

* The reported error is thermal only: with a quadratic or turbulent atmosphere the 95 % ellipse covered the truth in 22 % and 52 % of runs.
* The calibrators must surround the target.

More: [MultiView](MULTIVIEW.md), [Known limits](MULTIVIEW.md#known-limits)

## Bring back an old answer

What was each defect of pypride worth, and can an old result be reproduced?

**Evidence: real data.** 33 defects, each with its place in the old code and its size on a real experiment.

`GR035.vix` is in `crates/doppio-io/tests/data/`. `ramp-nno.mex`, the New Norcia part of `ramp.mex` there, is not in the repository.

The register.

```bash
doppio museum
```

One of them: where it lived and what it was worth.

```bash
doppio museum double-shapiro
```

Switch two on and compute the delay as pypride did.

```bash
doppio delay GR035.vix --scan No0123 --stations Hh --step 60 --spacecraft mex --near-field 'M36*' --legacy double-shapiro,earth-shapiro -n 2
```

Measure every one on GR035. A row of dashes lacks its old input file in the store of the tour.

```bash
doppio museum --experiment GR035.vix --spacecraft mex --near-field 'M36*,MEXFLYBY' --stations Hh,Ur --step 120 --uplink ramp-nno.mex --count 10
```

What to check:

* double-shapiro: up to 400 ps in the near field, nothing in the far field

Known limits:

* Seven rows need superseded inputs (old Earth orientation, DE405, DE421, IGS maps, VMF1) that were not in the store of the tour.

More: [doppio museum](CLI.md#museum), [The pypride defects](VERIFICATION.md#the-pypride-defects-with-measured-sizes)

---

**Trust**

## What it refuses

Five ways to get a wrong answer, and what the program does instead.

**Evidence: simulated data only.** All files here are simulated; the refusals on real data are the DO NOT TRUST lines of the phase-referencing chapter.

`guard.fits` is a copy of `crates/doppio-py/tests/fixtures/linear.fits`. `short-run.idi`, `noise.uvf`, `point.uvf` and `inverse.fits` are simulated files that are not in the repository.

Write the solutions over the input: refused, and the checksum before and after is the same.

```bash
shasum -a 256 guard.fits; doppio phaseref guard.fits --calibrator CAL --target TARGET --combine all --solutions guard.fits; shasum -a 256 guard.fits
```

Too few calibrator scans to count the turns of phase: no position for either source.

```bash
doppio phaseref short-run.idi --calibrator CAL --target TARGET --check CHECK
```

An image of pure noise with self-calibration asked for: no source is made.

```bash
doppio image noise.uvf --npix 128 --deconvolve clean --self-cal -o noise-self.fits
```

A 1 Jy point source with noise, imaged with RML: the model holds 1.014 Jy.

```bash
doppio image point.uvf --npix 256 --deconvolve rml --iterations 3000 -o point-rml.fits
```

Two fringe lobes fit equally well: status ambiguous, no position.

```bash
python -m doppio.astrometry inverse.fits --model-applied --carrier TARGET --calibrator CAL --reference AA --hand R --channels 16 --max-gap-s 75 --max-rate-hz 0.002 --delay-sigma-ns 1
```

What to check:

* Exit status: 2 for the refused path, 1 when nothing could be calibrated, 5 for the ambiguous inverse fit; the empty image ends with 0 and a warning
* NO SIGNIFICANT EMISSION and the reason for skipping self-calibration

Known limits:

* A refusal covers what the program can see: atmosphere that differs between calibrator and target shows only on a check source.
* The peak on the peak line is interpolated; the warning quotes the brightest pixel.

More: [What is checked](CLI.md#what-is-checked), [What counts as a detection](DECONVOLUTION.md#what-counts-as-a-detection), [Limits](CLI.md#limits)
