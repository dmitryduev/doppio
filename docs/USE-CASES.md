# What you can do with it

Twelve jobs, from "when can we see it" to "does my correlator agree with SFXC". Each has the question,
the command, a few lines of what came back, what the answer does not establish, and where the detail
is. The [README](../README.md) has the short version; agents have [their own page](AGENT.md).

Unless a block says otherwise it was run on 2026-12-20 on a laptop (Apple M5 Pro, macOS) with the
programs of this commit, offline, on the public N24L2 excerpts that
[`tools/n24l2.py`](CORRELATOR.md#0-check-the-recordings) downloads and checks (346 MB), in a directory
that holds them under short names:

```sh
python3 tools/n24l2.py raw && doppio data fetch sched-locations   # the rest is fetched on first use
ln -s raw/n24l2.vix n24l2.vix; ln -s raw/n24l2_cm_no0004.vdif cm.vdif; ln -s raw/n24l2_de_no0004.vdif de.vdif
```

`doppio fx`, `doppio correlate`, `doppio fringe` on FITS-IDI files and DE432s by name arrived in
0.4.0. Imaging and phase referencing require 0.5.0. Check `doppio --version` first.

| before the observation | with a schedule | with recordings | with correlator output |
|---|---|---|---|
| [Plan an observation](#plan-an-observation) | [Predict delays, pointings and uvw](#predict-delays-pointings-and-uvw) | [Check a recording](#check-a-recording) | [Fit the fringes](#fit-the-fringes) |
| | [Predict a carrier frequency](#predict-a-carrier-frequency) | [Correlate and watch the fringe](#correlate-and-watch-the-fringe) | [Image a source and measure its position](#image-a-source-and-measure-its-position) |
| | [Write the delay tables for SFXC](#write-the-delay-tables-for-sfxc) | [Find a station clock offset](#find-a-station-clock-offset) | [Compare with SFXC](#compare-with-sfxc) |
| | | [Track a spacecraft carrier](#track-a-spacecraft-carrier) | [Reference a target to its calibrator](#reference-a-target-to-its-calibrator) |
| | | | [A calibrator too weak for one band](#a-calibrator-too-weak-for-one-band) |
| | | | [Bring back an old answer](#bring-back-an-old-answer) |

## Plan an observation

*When do five European dishes see JUICE, for how long, and what do I calibrate on?*

```
$ doppio plan juice --stations Ef,Mc,On,Ys,Hh --from 2027-03-01 --to 2027-03-02 --duration 6 -o juice.vex
JUICE (juice), X band, carrier 8425.000 MHz (band center), orbit from esa:JUICE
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

![crema, the Plan tab: JUICE from five stations over a day from 2027-03-01 12:00 UTC](../crates/doppio-tui/docs/explore-juice-plan.svg)

*The same question in pictures, over a day from noon: `crema --craft juice --at 2027-03-01T12:00
--stations Ef,Mc,On,Ys,Hh --screen plan`. Who sees JUICE when, the window worth having, and a calibrator
1.3° away.*

The VEX file is a plan, not a schedule to observe with: its frequency setup is a template, the
carrier here is the band center because none is on record, and nobody has asked the stations.
(Block from the README, run online; the first run fetches 65 MB.) More: [`doppio plan`](CLI.md#plan),
[the planning loop with an agent](AGENT-PLANNING.md).

## Predict delays, pointings and uvw

*What should the correlator expect on this scan, term by term?*

```
$ doppio delay n24l2.vix --scan No0004 --stations Cm,De --step 60 -n 2
                    utc  scan    station  source                delay[s]  tropo[ps]  iono[ps]  axis[ps]  thermal[ps]  el[deg]
2024-05-23T12:32:00.000  No0004  Cm       J0442-0017  -0.013000371287229    13199.0   31659.7   -3973.6            -   37.572
2024-05-23T12:33:00.000  No0004  Cm       J0442-0017  -0.013001559593643    13197.7   31672.2   -3973.4            -   37.576
2 of 22 rows; -n 0 prints all, -o FILE.parquet or --json give every column
N24L2: 22 delays (0 near field) against the geocenter in 0.0 s; ephemeris de440s, EOP rows final 4 / rapid 0 / predicted 0
...
$ doppio pointing n24l2.vix --scan No0004 --stations Cm,De --step 120 -n 1
                    utc  scan    station  source        ra[deg]   dec[deg]   az[deg]  el[deg]  refraction[arcsec]
2024-05-23T12:32:00.000  No0004  Cm       J0442-0017  70.661086  -0.295395  178.3401  37.5716                87.1
...
```

A quasar's waves arrive flat. A spacecraft's arrive curved, and that is the near field:

```
                  .               .
                    \               \
                     )               )
  spacecraft  *       )               )  A   a wave crest reaches telescope A
                     )               )
                    /               /
                  '               ' ---> B   and B a moment later: the delay
```

`doppio uvw` gives the baseline coordinates the same way. `--json` prints every column in SI units,
`-o FILE` writes Parquet with the SHA-256 of every input in its metadata. For a spacecraft add
`--spacecraft mex --near-field 'M36*'`: without it the target is treated as a quasar, and at 1.39 au
that is wrong by up to 325 ns, 97 m of path. A delay is a model: on quasars it agrees with Calc/Solve to
0.035-0.060 ps rms for geometry and gravitation, and says nothing about where a spacecraft is.
More: [products](CLI.md#products), [whole experiments in Python](PYTHON.md#a-whole-experiment-arrow-tables).

## Predict a carrier frequency

*What frequency arrives at Hartebeesthoek, two-way through New Norcia? And how much does the choice
of planetary ephemeris move it?*

```
$ doppio doppler $VEX/GR035.vix --scan No0123 --stations Hh --step 60 --spacecraft mex --near-field 'M36*,MEXFLYBY' --uplink 7166430851.9995 --tx NWNORCIA
                    utc  scan    station  source     tx_station    frequency[Hz]       vacuum[Hz]  tropo[mHz]  iono[mHz]  el[deg]  light_time[s]
2013-12-28T22:52:00.000  No0123  Hh       M362-2250  NWNORCIA    8420769770.6166  8420769770.4438     172.912     -0.584    8.082     696.261243
...
```

(From [the command-line guide](CLI.md#doppler), which needs the 260 MB Mars Express pack.) The
ephemeris is one line of configuration. For JUICE at Hobart on 3 August 2024, with the kernels of the
[JUICE check](verification/juice.md):

```python
from pathlib import Path
import doppio

kernels = Path("juice").resolve()  # the kernel folder of docs/verification/juice.md
orbit = {"name": "JUICE", "id": -28, "kernels": [str(kernels / "juice_orbc_000101_230414_310721_v01.bsp")]}
for planets in ("de440s", "de432s"):
    config = {"ephemeris": {"planets": str(kernels / f"{planets}.bsp")}, "spacecraft": [orbit],
              "media": {"troposphere": "off", "ionosphere": "off"}}
    ctx = doppio.Context(config, start="2024-08-03T19:00:00", stop="2024-08-03T21:30:00")
    f = ctx.doppler("HOBART12", "JUICE", "2024-08-03T20:00:00", frequency=8.4e9)
    print(planets, f"{f.vacuum - 8.4e9:+.4f} Hz")
```

```
de440s +82568.3401 Hz
de432s +82568.3388 Hz
```

With a store that has them, `planets = "de432s"` by name does the same (`doppio data fetch de432s`).
1.3 mHz between two ephemerides; a half-second mistake in the time tag is worth up to 0.4 Hz on that
pass, so check the tags first.

![Digitized topocentric carriers of JUICE and RMS station differences in two withheld windows](verification/juice.png)

*The same model against published PRIDE station traces of JUICE, August 2024.*

Agreement with an independent CSPICE calculation (0.29 mHz rms) tests the implementation, not the
orbit. A count that spans a VEX clock change is refused, not averaged. More:
[`doppio doppler`](CLI.md#doppler), [the JUICE checks](verification/juice.md).

## Write the delay tables for SFXC

*Give SFXC its `.del` files, and tell me how they differ from the ones I was handed.*

```
$ doppio sfxc n24l2.vix --scan No0004 --stations Cm,De -d del
station  file              scans  rows
Cm       del/N24L2_Cm.del      1   603
De       del/N24L2_De.del      1   603
N24L2: 2 SFXC delay tables (1206 delays, 0 near field) in 0.0 s; provenance in del/N24L2.provenance.json; ephemeris de440s, EOP rows final 4 / rapid 0 / predicted 0
note: stations without ocean loading (no coefficients): CAMB32, DEFFORD
note: stations on the gridded VMF3 (not in the troposphere site product): CAMB32
$ doppio info del del/N24L2_Cm.del calc/N24L2_Cm.del
scan    source      rows  delay rms[ps]  max[ps]  u rms[m]  max[m]  v rms[m]  max[m]  w rms[m]  max[m]  phase rms[rad]  max[rad]  only first  only second
No0004  J0442-0017   603        273.533  288.119     0.036   0.037     0.191   0.203     0.051   0.055        0.000000  0.000000           0            0
...
```

`calc/` holds the tables of SFXC's own CALC 10 generator for the same scan
([how they were made](N24L2-REFERENCE.md#replay-the-observation)). The 274 ps is two delay models
differing, not a file format: on the baseline 155 ps of it survives, enough to move a fringe peak by
a lag. Read the `note:` lines: no ocean loading at either station here. Tables are geocentric, as
SFXC wants them, and carry no clocks. More:
[the delay tables for SFXC](CLI.md#4-the-delay-tables-for-sfxc), [`info del`](CLI.md#info-del).

## Check a recording

*Is this file what the schedule says: format, rate, start, gaps?*

```
$ doppio correlate inspect cm.vdif --rate 128000000
{"bits":2,"channels":1,"duplicates":0,"end":"2024-05-23T12:41:49.331500000Z","frame":2574,"frame_bytes":8032,"frames":21504,"frames_per_second":4000,"invalid":0,"missing":0,"start":"2024-05-23T12:41:46.643500000Z","station_id":17261,"threads":[0,1]}
```

13 ms for 173 MB. `missing`, `invalid` and `duplicates` should be zero or explained
before anything is correlated. Two-bit real VDIF and Mark 5B only. A header cannot tell you which
polarization or sideband a thread carries: that comes from the station. More:
[check the recordings](CORRELATOR.md#0-check-the-recordings), [formats and limits](BASEBAND.md).

## Correlate and watch the fringe

*Two telescopes, one quasar. Is there a fringe, and at which lag?*

![Affogato in a terminal: two seconds of J0442-0017 on Cambridge-Defford, outer LL, SNR 45.96 at lag +1](shots/fx-live.svg)

*Affogato, the live view of `doppio fx`. Two seconds of 64 MHz data, one 32 MHz product, 4.2 s on the
laptop's CPU, startup and report included. Drawn from the real run by
[`docs/shots/render.sh`](shots/render.sh).*

The four products of that integration, from the saved reports:

```
$ jq -r '.integrations[0].baselines[0] | [.stations[0]+"-"+.stations[1], .snr, .lag, .valid_samples] | @tsv' rr-inner.json rr-outer.json ll-inner.json ll-outer.json
Cm-De	37.33054305444613	2	127998976
Cm-De	51.7431579399137	2	127998976
Cm-De	35.746414693524066	1	127998976
Cm-De	45.96160297750546	1	127998976
```

From Python it is `doppio.fx("n24l2.vix", {"Cm": "cm.vdif", "De": "de.vdif"}, scan="No0004", ...)`,
which returns the report as a dictionary. `--events FILE` feeds a browser view and a read-only MCP
tool:

![The browser export of the same run](benchmarks/affogato-monitor-ui.png)

The SNR on screen is a diagnostic of the real-lag peak, with no calibrated false-alarm probability.
These native-model numbers miss JIVE's published SNRs by
up to 51% and one lag: [why, and what fixes it](CORRELATOR.md#1-correlate-a-calibrator). More:
[the correlator](CORRELATOR.md), [Affogato](AFFOGATO.md), [`doppio.fx`](PYTHON.md#correlating-recordings),
[on a GPU](CUDA.md).

## Find a station clock offset

*The fringe is two lags off center. What would I add to Defford's clock?*

```
$ doppio correlate clock --reference Cm rr-inner.json rr-outer.json | jq -r '.stations[] | [.station, .residual_s, .joint.status] | @tsv'
De	-3.3198358284913355E-8	candidate
$ doppio correlate clock --reference Cm ll-inner.json ll-outer.json | jq -r '.stations[] | [.station, .residual_s, .joint.status] | @tsv'
De	-1.796308383268297E-8	candidate
$ doppio correlate clock --reference Cm rr-inner.json rr-outer.json ll-inner.json ll-outer.json | jq -r '.stations[] | [.station, .residual_s, .joint.status] | @tsv'
De		disagreement
```

−33.2 ns on RR, −18.0 ns on LL, and no joint answer: the hands disagree by about one lag, so the
search withholds the number instead of averaging them. That is the feature.

![N24L2 candidate delays by hand and the rejected joint estimate](benchmarks/n24l2-clock.png)

A candidate is not a clock: geometry, propagation and instrumental delay are in it too, and why R and
L differ here is not known. Reverse the reference (the sign flips), repeat on another calibrator and
ask the station before a schedule is edited. The search never edits one. More:
[search for residual clock delays](CORRELATOR.md#search-for-residual-clock-delays).

## Compare with SFXC

*Same recordings, same delay tables: do my visibilities equal SFXC's, bin for bin?*

```
$ doppio fx n24l2.vix --scan No0004 --start 2024-05-23T12:41:47 --input Cm=cm.vdif --input De=de.vdif \
      --zero-clock --channel CH02 --band outer --del-dir calc --sfxc-delay-correction -o ll-outer-calc.json
$ doppio correlate reference sfxc.cor ll-outer-calc.json --source J0442-0017 --frequency 1 -o ll-outer-check.json
$ jq -c '.comparisons[0] | {coherence, amplitude_ratio, phase_rad, doppio: (.doppio | {snr, lag}), sfxc: (.sfxc | {snr, lag})}' ll-outer-check.json
{"coherence":0.999999999998386,"amplitude_ratio":0.9999990553404137,"phase_rad":-6.037777336336192E-9,"doppio":{"snr":30.35740322673612,"lag":1},"sfxc":{"snr":30.35740581440223,"lag":1}}
```

`sfxc.cor` is the output of a fresh SFXC run on the same two files (JIVE's SFXC at commit 0e7d614d,
in a container). Six digits of SNR, the same lag, 6 nrad of mean phase.

![N24L2 parallel-hand results and channel residuals against SFXC](benchmarks/n24l2-sfxc.png)

This holds for SFXC's 256-sample delay correction on the CPU with shared tables. The default
algorithm reaches a coherence with SFXC of 0.995 to 0.998, and the native delay model moves the
peak. Two stations give no closure triangle. A [checker](CORRELATION-CHECKS.md) turns the
comparison with JIVE's published numbers into an exit status: 1 (failed) on the native reports above,
0 with the CALC tables. More: [N24L2 against SFXC](N24L2-REFERENCE.md), [the join](SFXC-OUTPUT.md),
[acceptance checks](CORRELATION-CHECKS.md).

## Track a spacecraft carrier

*A lunar orbiter, two amateur stations 7,250 km apart, 15 seconds of public IQ. Is the fringe the
orbiter?*

```sh
python tools/fetch_dslwp.py ../lunar          # 170 MB from the CAMRAS archive, checked by SHA-256
python tools/dslwp.py ../lunar ../lunar/run   # near field, a fixed direction, and one station read 1 s late
```

| Model or control | Peak | Phase coherence |
|---|---:|---:|
| Near-field orbit | 33.658 | 0.991 |
| Fixed direction | 1.763 | 0.613 |
| Near field, Shahe read 1 s late | 1.754 | 0.536 |

![DSLWP-B visibility spectrum, amplitudes and residual fringe rate for the near-field model and two controls](benchmarks/dslwp-b.png)

The orbit model gives a peak 19.1 times the stronger control, and the differential Doppler agrees
with a blind search of the raw IQ to 1.5 mHz. The replay fails unless the peak beats each control
fivefold. (Numbers from [the lunar replay](DSLWP.md); not rerun for this page.) `doppio correlate
tone` does the same job for a deep-space carrier with a real uplink; its offline test synthesizes
three stations, closes the triangle and shifts one by a second. Agreement on one packet is
consistency, not accuracy, and two receivers cannot test closure. More: [the lunar replay](DSLWP.md),
[track a carrier](CORRELATOR.md#2-track-a-carrier), [spectra from the EVN archive](evn/README.md).

## Fit the fringes

*The correlator is done. Residual delay, phase and SNR per interval, please.*

```
$ doppio fringe gr035/noion/T6Zc.CAL5.sub5 --vex $VEX/GR035.vix -n 3
                    utc  scan    delay[ns]  phase[rad]  connected[rad]   snr  detection  rate[Hz]  interval[s]
2013-12-28T22:42:12.999  No0119    -22.494      2.4696          2.4696  22.3       30.0   0.00000         20.0
2013-12-28T22:42:32.999  No0119    -24.179      2.7043          2.7043  15.2       20.7   0.00000         20.0
2013-12-28T22:42:52.999  No0119    -20.969      2.6596          2.6596  22.8       26.6   0.00000         20.0
T6Zc.CAL5.sub5: T6-Zc CAL5, 2 scans, 10 fringes (0 flagged, 0 of them not detected), 0 scans skipped, 0 spectra outside scans, 0.00 s
```

(`gr035` is `crates/doppio-fringe/tests/data/gr035`, `$VEX` is `crates/doppio-io/tests/data`: both in
the repository.)

![Residual delays of Mars Express and J1232-0224 on Torun-Svetloe, frifit's flags, and how far frifit's reported phases are from the measured ones](verification/gr035_fringe.svg)

Spectra as NumPy files, one baseline per call, or a correlator's FITS-IDI file with all its
baselines, sources and bands: `doppio fringe exp.FITS`, and `--model doppio` to fit against doppio's
delay model in place of the correlator's. SFXC `.cor` is not read directly yet. Phase connection
holds while the phase moves by less than a quarter turn between kept points, and gives a wrong turn
without warning beyond. More: [`doppio fringe`](CLI.md#fringe),
[against frifit](VERIFICATION.md#fringe-fitting-frifit-gr035-t6-zc-2013-12-28).

## Image a source and measure its position

*The visibilities are calibrated. What does the source look like, where is it, and how sure is that?*

```
$ doppio image 2200+420.u.2019_06_13.uvf --npix 1024 --cell 0.1 -o bllac.fits
visibilities  44344 (64 flagged in the file), 9 scans, longest baseline 386.1 Mlambda
beam          1.1655 x 0.6794 mas at -33.3 deg
peak          1.4648 Jy/beam at east -0.0021, north -0.0060 mas
rms           61.367 mJy/beam over the dirty image (sidelobes included); thermal 0.131 mJy/beam from the weights
$ doppio position 2200+420.u.2019_06_13.uvf
offset east   -0.00044 mas  +- 0.00021 (Fisher), 0.00251 (bootstrap)
offset north  -0.00525 mas  +- 0.00026 (Fisher), 0.00371 (bootstrap)
reference     the phase center of the data, 22h02m43.2913709s 42d16'39.979870" (J2000): ...
epoch         2019-06-13T19:52:54.880: the mean time of the visibilities by their weights, in the time system of the file
lobes         1121 maxima of the likelihood in the field of 45.59 mas, 5 fitted; the best stands alone
flux          1.4648 Jy  +- 0.0009 (Fisher), 0.0207 (bootstrap)
chi2          reduced 42.605 with the weights of the file; the Fisher errors are scaled to 1
```

(BL Lac at 15 GHz on the VLBA, 2019-06-13: the calibrated visibilities the
[MOJAVE](https://www.cv.nrao.edu/MOJAVE/) survey publishes, 1.2 MB, not in the repository. Run on
2026-12-21 with a release build, 0.05 s and 0.16 s; some lines cut.)

![doppio image and doppio position in a terminal on BL Lac at 15 GHz: beam, peak and rms, then offsets with Fisher and bootstrap errors](shots/image-position.svg)

*The same two commands with nothing cut (`-q` silences stderr). Run on 2026-12-24 and drawn by
[`docs/shots/render.sh`](shots/render.sh).*

![BL Lac at 15 GHz: the dirty beam, the dirty image, and the image with the fitted point source taken out, which leaves the jet to the south](verification/bllac_dirty.png)

The survey's CLEAN image of the same file has a beam of 1.163 x 0.645 mas at -33.8 deg, a peak of
1.441 Jy/beam at the phase center and a noise of 0.131 mJy/beam. The image above includes the dirty beam's sidelobes.
Try [CLEAN or RML](DECONVOLUTION.md#public-data-check) on the same data. On the aligned
256 × 256 field, CLEAN raises the pixel correlation with the survey map from 0.538 to 0.99924.

```sh
crema --image 2200+420.u.2019_06_13.uvf --cell 0.1 --deconvolve clean --iterations 1000 --threshold 0.003
```

The position is fitted to the visibilities. Its two errors answer different questions. Fisher assumes a point source in
white noise; the scan bootstrap does not, and with a jet in the data (third panel, chi^2 of 43) it
is twelve times larger: believe it. The offset is counted from the phase center of the data, at
the mean time of the visibilities; with nine antennas no other lobe of the likelihood comes
close, and with three the output says `AMBIGUOUS` and lists them. Both errors are statistical. For a phase-referenced spacecraft the
reference dominates (delay error times the separation from the calibrator, ionosphere, calibrator
position and structure), and that is not in them. More: [`doppio image`](CLI.md#image),
[`doppio position`](CLI.md#position), [from Python](PYTHON.md#imaging-and-positions).

## Reference a target to its calibrator

*The telescopes nodded between a calibrator and the target. Where is the target relative to the
calibrator, and what is that error bar worth?*

```
$ cargo run --release -p doppio --example nodding -- nodding.fits
nodding.fits: 8700 visibilities of 2 bands x 16 channels, 5 stations, 2.9 h, 2.8 MB
$ doppio phaseref nodding.fits --calibrator CAL --target TARGET --check CHECK -o calibrated
calibrator    CAL  10h00m00.0000000s 30d00'00.000000" (J2000), taken for a point at these coordinates
solutions     reference MK; 49 intervals (one per scan) x 2 bands: 392 station solutions, 0 not detected, 0 without data
connection    384 of 384 gaps between solutions bridged with the rates

target        TARGET  10h00m00.0000000s 32d00'00.000000" (J2000)
visibilities  5760 calibrated in 24 scans, 0 left out
offset east   +0.8003 mas  +- 0.0026 (Fisher), 0.0025 (bootstrap), 0.0003 (calibration)
offset north  -0.4959 mas  +- 0.0067 (Fisher), 0.0057 (bootstrap), 0.0007 (calibration)

check         CHECK  10h04m00.0000000s 28d30'00.000000" (J2000)
offset east   -0.0029 mas  +- 0.0026 (Fisher), 0.0022 (bootstrap), 0.0003 (calibration)
offset north  +0.0112 mas  +- 0.0066 (Fisher), 0.0064 (bootstrap), 0.0007 (calibration)
verdict       from its phase center: -1.1 sigma east, +1.7 sigma north; the errors cover it
$ doppio position calibrated/TARGET.uvf
relative to   the calibrator CAL at 10h00m00.0000000s 30d00'00.000000" (J2000), as it was assumed when the phases
              were referenced to it: an error of these coordinates moves the position by as much
```

(A simulated run, not an observation: five stations nod for three hours between a 2 Jy
calibrator, a 0.2 Jy target 2 deg north of it, put 0.8 mas east and 0.5 mas south of its phase
center, and a check source, with station clocks up to 42 ns off and running. Run on 2026-12-23,
0.08 s; some lines cut.)

![Simulated phase referencing: the station delays found on the calibrator, the dirty image of the calibrated target, and the errors of the fitted positions of target and check source with and without a zenith-delay error at one station](verification/phaseref.png)

Each station's phase, delay and rate against the reference station are fitted on every scan of
the calibrator (left: the clocks that were put in, found), joined in time with the help of the
rates, and applied to the other sources at the time and frequency of each visibility; the target
is never calibrated on itself. A gap in which the number of turns is not certain is not bridged:
what is in it is left out and counted. What the calibrator and the target share is removed, the
clocks exactly, and the position comes back within its error. What they do not share stays, and
the errors know nothing of it. Leave 200 ps of zenith delay in the model of one station
(`--zenith-delay-ps 200`, the orange points): the target moves by 0.012 mas, the check source by
0.11 mas, 4 sigma east and 4.6 north, and the `verdict` line says `MORE THAN 3 SIGMA`. That
is what a check source is for, and estimating such errors is the next stage. The position is
relative to the calibrator's assumed coordinates, which every output names.

On a real observation, the EVN's public EG069F at 5 GHz, the same command puts the 0.3 mJy
star AM Her 45.93 mas west and 28.38 mas north of where the file was correlated, 0.1 and 0.4 mas
from the published position, within its error of 0.3 to 0.5 mas; the check source at 1.5 deg
is 0.3 mas east and 0.5 mas south of its published position, 4 to 7 of its errors, so the output
says not to rely on the formal errors of the star. That is what a check source is there to show
([the numbers](VERIFICATION.md#a-public-observation-eg069f)). More:
[`doppio phaseref`](CLI.md#phaseref), [from Python](PYTHON.md#phase-referencing),
[predicted against measured bias](VERIFICATION.md#phase-referencing).

![doppio phaseref in a terminal on EG069F with --combine all: AM Her 45.70 mas west and 28.47 mas north of its phase center, marked DO NOT TRUST because the check source is 7.1 sigma from its published position](shots/phaseref-eg069f.svg)

*EG069F with all bands and both hands [in one fit](#a-calibrator-too-weak-for-one-band) (2026-12-25), so the
numbers differ a little from those above: AM Her 45.70 mas west and 28.47 mas north. The file has the check
source 19 mas from its published position, which `--check-position` gives: what is left is 0.6 mas, and the
`DO NOT TRUST` is for that.*

## A calibrator too weak for one band

*Small dishes, a faint calibrator: in one band and one hand a scan shows nothing. Can the bands
and both hands be put together?*

```
$ cargo run --release -p doppio --example weak -- weak.fits
weak.fits: 2355 visibilities of 4 bands x 32 channels in RR and LL, 3 stations, 1.0 h, 5.0 MB
$ doppio phaseref weak.fits --calibrator CAL --target TARGET --check CHECK
solutions     reference AA; 11 intervals (one per scan) x 4 bands: 44 station solutions, 44 not detected, 0 without data
              --combine bands, hands or all fits the bands and hands of a station together: more is detected, and the rates say more
connection    40 of 40 gaps between solutions bridged (0 by the rates of two scans, 40 by the whole run)
              the whole run takes the turns that are unique by a chi-square of 36 against the next best, for every stiffness of the phase that the run allows ...
              the phases miss the predictions by 76.3 deg rms, 1.0 times the errors of the fits (40 gaps, bridged or not)
visibilities  1060 calibrated in 5 scans, 2120 left out: 0 in gaps that are not bridged, 0 outside the calibrator scans, 2120 of stations without solutions
offset north  -12.836 mas  +- 0.441 (Fisher), 0.492 (bootstrap), 0.471 (calibration)
fit           0.3239 +- 0.0131 Jy, reduced chi2 0.984, 5 scans; AMBIGUOUS: another lobe fits nearly as well
$ doppio phaseref weak.fits --calibrator CAL --target TARGET --check CHECK --combine all
data          FITS-IDI, RR and LL, 3 stations, 4 bands of 32 channels, 8.4000 to 8.5280 GHz
alignment     on BRIGHT (chosen), 2 scans: 3 of 3 stations aligned; median error 1.00 deg
solutions     reference AA; 11 intervals (one per scan) x 1 fit of all 4 bands, RR and LL together: 22 station solutions, 0 not detected, 0 without data
              median errors: phase 3.67 deg, delay 0.276 ns, rate 0.0696 ps/s
coherence     together over one by one: BB 1.00, CC 1.01
connection    20 of 20 gaps between solutions bridged (14 by the rates of two scans, 6 by the whole run)
              the whole run takes the turns that are unique by a chi-square of 36 against the next best, for every stiffness of the phase that the run allows (found: over a cycle of 300 s the rates wander by 0.5 deg of phase, the phases scatter by 2.0 deg beyond their errors, and the errors of the rates are borne out)
              the phases miss the predictions by 45.8 deg rms, 1.0 times the errors of the fits (20 gaps, bridged or not)

target        TARGET  10h00m00.0000000s 31d30'00.000000" (J2000)
visibilities  3180 calibrated in 5 scans, 0 left out
offset east   +0.801 mas  +- 0.028 (Fisher), 0.015 (bootstrap), 0.021 (calibration)
offset north  -0.502 mas  +- 0.046 (Fisher), 0.036 (bootstrap), 0.023 (calibration)
fit           0.3037 +- 0.0054 Jy, reduced chi2 0.991, 5 scans

check         CHECK  10h04m00.0000000s 29d00'00.000000" (J2000)
offset east   -0.0150 mas  +- 0.0087 (Fisher), 0.0230 (bootstrap), 0.0213 (calibration)
offset north  +0.004 mas  +- 0.014 (Fisher), 0.019 (bootstrap), 0.023 (calibration)
verdict       from its phase center: -0.5 sigma east, +0.1 sigma north; the errors cover it
note: the rotation of the feeds is taken out, by mount: altaz AA BB, equatorial CC; a mount that the file has wrong can be named
note: bands and hands are aligned on BRIGHT (chosen: its alignment has the smallest errors over the stations, bands and hands): its scans of 01:00:01 to 01:02:58, 01:54:31 to 01:57:28. ...
```

(A simulated run, not an observation: three 12 m stations, two on alt-azimuth mounts and one
equatorial, observe 4 bands of 32 MHz at 8.4 GHz in RR and LL for an hour. The calibrator has
60 s every 300 s at a signal to noise, per band and hand, of 9 on one baseline and 3.6 on the
other two; a bright source is observed for 3 minutes at the start and at the end. The target is
0.3 Jy, 0.8 mas east and 0.5 mas south of its phase center. Run on 2026-12-25, 0.10 and 0.08 s;
some lines cut.)

![Simulated run on a weak calibrator: the detection of the weak station per scan with each band and hand alone and with all together, the error of a station phase against the number of bands and hands in one fit, and the share of gaps between calibrator scans that are bridged by two scans and by the whole run](verification/combine.png)

Each band by itself, the third station is never found, and the rates of the second are too
uncertain for two scans to say how many turns lie between them: the target has one baseline
of three, and its position is on a wrong lobe and marked ambiguous. `--combine all` fits one phase, one delay across the
whole 128 MHz and one rate per station from the 4 bands and 2 hands at once. Three things make
that possible. The feeds of a station turn against the sky as it tracks, which shifts RR and LL
in opposite directions and differently on every source: that is taken out by the mount of each
station. The electronics give every band and hand a phase and a delay of their own: those are
measured on the bright source (found by itself here; `--align` names one) and taken out. And the
delay across separated bands has ambiguities, which the delay inside each band settles or the
station has no solution. Then the errors fall as the square root of what is joined (middle: 6.2
deg in one band and hand, 2.1 deg in all eight, a gain of 2.9), the weak station is found in
every scan, and two scans bridge all gaps of the stronger station and 4 of 10 of the weak
one. The `coherence` line is the check: the amplitude of everything together over the sum of the parts,
1.00 when the alignment is right, and a warning below 0.90. It is a check because the alignment
comes from another source: aligned on the calibrator itself (`--align CAL`) it is 1 by
construction, and the line says so.

RR and LL are one signal in two copies for circular feeds only. One product of linear feeds
holds a source by the cosine of the angle between the feeds of its two stations, and the rest
is in the cross products. Where a file has all four products, the run finds the stations with
linear feeds (as `--feeds` names them, as the file says, or by their cross hands under
circular labels), measures the phase between X and Y of each on the bright source and makes
the four products into circular hands before joining anything: the amplitude is kept at every
feed angle, on mixed baselines too. A `feeds` line says what was done. That phase drifts and
steps during a run, so it is followed in time: on the bright scans, on the calibrator's own
scans, and, where the target is a spacecraft carrier, on the carrier itself
(`--target-circular R`, with `--tone-file ZOOM.FITS` where the carrier is in another file of
the run). Steps are found and not smoothed over, and what has no phase is left out and counted.
Where that leaves too little, `--combine bands` on one labeled product still works as before. The line
under `connection` says how far the phases miss what the rates predict, bridged or not: at
104 deg rms they are random, the rates carry nothing across the cycle, and no setting helps. A
target whose fitted flux is below 5 of its errors is `NOT DETECTED` and gets no position.

The weak station's other six gaps are open to two scans: 60 s at this signal do not give a
rate good enough to count turns over 300 s. They are decided from the whole run. All eleven
scans of a station are fitted with a phase that changes smoothly, how smoothly being found
from the scans themselves, and a gap is bridged only where one number of turns stands clear
of every other (a chi-square of 36) however stiff the run allows the phase to be. Here that
is all six: the target keeps 3180 visibilities for 1908, and its position, `AMBIGUOUS` with a
bootstrap error of 1.5 mas on the gaps of two scans alone (`--no-connect-run`), is single to
0.03 mas. Per band (the first command) the phases miss what two scans predict by 76 deg rms,
which is what the errors of the fits say (1.0 times them): that is no warning, and the run
bridges all 40 gaps. A warning comes when the misses are beyond the errors, or when the run
finds the rates off by 1.5 times their errors or more; it then takes the errors that much
larger. Where the run does not decide, the gaps stay open and the output says the least
cycle, scan length or bandwidth that could close them. The third error, `calibration`, is the noise of
the solutions and of the alignment carried to the position; here it is as large as the Fisher
error, and over 120 simulated runs the positions scatter by the two together (0.91 to 1.02 of
them).

On the EVN's EG069F, where the calibrator is strong, `--combine all` puts both sources between
the positions of the two hands per band, with an error a third smaller for the target, and has
a coherence of 1.00 at every station ([the numbers](VERIFICATION.md#bands-and-hands-together)). More:
[`doppio phaseref`](CLI.md#phaseref), [from Python](PYTHON.md#phase-referencing).

With linear feeds the same command does the conversion first. `linear.fits` is a simulated file in
the repository (`crates/doppio-py/tests/fixtures/linear.fits`): the run above with linear feeds at
all three stations, its four products labeled as circular ones.

```
$ doppio phaseref linear.fits --calibrator CAL --target TARGET --check CHECK --combine all
feeds         linear at AA, BB, CC: X-Y phase followed on CAL 19, BRIGHT 12 (measurements); delay first from BRIGHT (chosen); cross hands 2.52 of the parallel hands as labeled, 0.02 after (in 24 fringes with two products or more detected)
coherence     together over one by one: BB 1.00, CC 1.01
connection    20 of 20 gaps between solutions bridged (12 by the rates of two scans, 8 by the whole run)
fit           0.3014 +- 0.0054 Jy, reduced chi2 1.022, 5 scans; AMBIGUOUS: another lobe fits nearly as well
```

The stations were found by their cross hands, whatever the labels say, and the `feeds` line says
what was done. The target's flux comes back (0.301 Jy for the 0.3 Jy put in), which one labeled
product of linear feeds would not give. An hour with three stations still does not single out one
lobe: the `fit` line says `AMBIGUOUS`, and its offsets are not to be quoted.

![doppio phaseref in a terminal on a simulated file with linear feeds: the feeds line, the connection, and a target marked AMBIGUOUS](shots/phaseref-linear.svg)

*The whole output (2026-12-24, simulated data), drawn by [`docs/shots/render.sh`](shots/render.sh).*

## Bring back an old answer

*The 2016 paper used pypride. What was each of its defects worth, and can I have them back?*

```
$ doppio museum double-shapiro
double-shapiro
  Gravitational delay of all bodies but the Earth counted twice in the near-field (Moyer) delay
  affects   delay
  pypride   vintlib.py:16923 (also 16561, 16894-16910)
  measured  +-479 ps diurnal on a geocenter-station baseline at the GR035 (MEX) geometry, +-593 ps at EM081c (VEX)
  enable    --legacy double-shapiro   or   [legacy] enable = ["double-shapiro"] in the configuration
```

Line 16923. It was a long PhD.

![crema, the bug museum with two defects switched on](../crates/doppio-tui/docs/museum-toggled.svg)

33 defects, each measured, each behind `--legacy ID`; `--legacy all` is pypride as its public history
has it, not a replay of a particular run. Older inputs are a name away too: `planets = "de432s"`,
`de421`, `de405`. More: [`doppio museum`](CLI.md#museum),
[were the offsets of the two papers a bug?](VERIFICATION.md)
