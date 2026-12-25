# doppio for agents

For an LLM with a shell, or a script. doppio is one tool with many blades: it plans an observation,
predicts what the telescopes should see, writes the correlator's delay tables, correlates the
recordings, searches for clocks and carriers, fits the fringes and checks the result against an
independent correlator. This page says which blade answers which question, what to read in its
output, and where you stop and hand the decision to the scientist.

The agent searches and computes. The scientist chooses. People have the same material with pictures
in [what you can do with it](USE-CASES.md).

- [Ground rules](#ground-rules)
- [Which command](#which-command)
- [How output is laid out](#how-output-is-laid-out)
- Playbooks: [plan](#plan-an-observation), [predict](#predict-what-the-stations-see),
  [delay tables](#write-and-compare-delay-tables), [correlate](#correlate-recordings),
  [clocks](#search-for-a-clock-offset), [carriers](#track-a-carrier),
  [judge a fringe](#judge-a-fringe), [fringe fits](#fit-fringes),
  [image and position](#image-and-locate-a-source),
  [phase referencing](#reference-a-target-to-a-calibrator), [monitor](#monitor-a-run),
  [old answers](#reproduce-an-old-answer)
- [What the agent must not decide alone](#what-the-agent-must-not-decide-alone)
- [Instructions for an agent](#instructions-for-an-agent)

## Ground rules

1. **Every number you state comes from a doppio result of this session.** None from memory, none
   rounded into a nicer one, no score of your own. Quote the command that produced it.
2. **Read stderr.** Results go to stdout; the summary line and the `note:` lines go to stderr and say
   what the result rests on (which ephemeris, how many Earth-orientation rows are predictions, which
   stations ran without ocean loading). Pass on what matters.
3. **Use `--json`, check the exit status, then read the file.** A finished progress display is not a
   finished run.
4. **A fresh output directory for every run, outside the source tree.** Reports are never overwritten:
   `-o` on an existing file is an error. Keep failed and inconclusive results beside the successful
   ones.
5. **Say what will be fetched before a run that fetches** (orbit kernels are tens to hundreds of MB).
   With `DOPPIO_OFFLINE=1` nothing is fetched and a missing file is an error that names it and its URL.
6. **Recordings, schedules and logs of an observation belong to its investigators.** Keep them and
   anything derived from them out of the repository, out of issues and out of any service the
   scientist did not name.
7. **Never edit a clock, a schedule or a delay table on your own.** Propose the change with its
   evidence and its sign convention.
8. **A detection needs controls.** Wrong second, wrong direction, shorter exposure, the other hand,
   another calibrator. Report them with the detection, not instead of it.
9. **Say what you did not check.**

## Which command

| the question | run | read | before you answer |
|---|---|---|---|
| When can an array see a spacecraft, and what calibrates it? | `doppio plan SC --stations A,B,.. --from T --to T --json` | `windows[]`, `calibrators[]`, `scans[]`, `setup`, `notes` | the notes: template setup, undocumented carrier, estimated SEFDs ([planning](AGENT-PLANNING.md)) |
| What does a VEX file contain? | `doppio info experiment VEX --json` | `stations`, `sources`, `modes`, `scans`, `start`, `stop` | station clocks are listed in the table view |
| What delay, pointing or uvw should a station see? | `doppio delay\|pointing\|uvw VEX --scan S --stations A,B --json` | per row: `delay`, `geometric`, `troposphere`, `ionosphere`, `clock`, `near_field`, `el` | `near_field` is true for the spacecraft rows; `clock` is reported, never added to `delay` |
| What carrier frequency arrives? | `doppio doppler VEX --spacecraft SC --near-field PAT --uplink .. \| --downlink HZ --json` | `frequency`, `vacuum`, `tx_station`, light times | the link is the real one (uplink history, turnaround); a count must not span a clock change |
| What goes into SFXC? | `doppio sfxc VEX --scan S --stations A,B -d DIR` | `DIR/EXP_St.del`, `DIR/EXP.provenance.json` | `doppio info del A.del B.del` against the tables you were given |
| Is this recording usable? | `doppio correlate inspect FILE --rate HZ` | `start`, `end`, `frames`, `missing`, `invalid`, `duplicates`, `threads` | zero gaps, or an explanation; hand and sideband come from the station |
| Is there a fringe? | `doppio fx VEX --scan S --start T --input A=f --input B=f -o R.json` | `integrations[].baselines[]`: `snr`, `lag`, `valid_samples`, `fit` | a shifted control (`--shift B=1`) kills it; channel count is at least 1,024 |
| Is a station clock off? | `doppio correlate clock --reference A R1.json R2.json` | `stations[].residual_s`, `stations[].joint.status` | `candidate` only; null means withhold; reverse the reference |
| Is the spacecraft carrier there? | `doppio correlate tone VEX .. --spacecraft SC --near-field SC --uplink ..` | `integrations[].lines[]`: `residual_hz`, `corrected_snr`; `baselines[]`: `phase_rad`, `rate_hz`, `corrected_snr` | corrected SNR of 7 or more on every line and baseline; the controls |
| Does it agree with SFXC? | `doppio correlate reference REF.cor R.json --source SRC --frequency N` | `comparisons[]`: `coherence`, `amplitude_ratio`, `phase_rad`, `doppio.lag`, `sfxc.lag` | same tables, clocks and time range in both runs |
| Does the evidence hold together? | `python tools/check_correlator.py ..` | `status`, `checks[]`: `check`, `status`, `value`, `limit`, `reason` | exit 0 pass, 1 failed, 2 untested; report all three kinds |
| What are the residual delays and phases? | `doppio fringe DIR --vex VEX --json`, `doppio fringe FILE.FITS --json` | per row: `delay`, `phase`, `phase_connected`, `snr`, `flagged`; from FITS-IDI also `baseline`, `source`, `band` | a directory is one baseline; `--model doppio` fits a DiFX file against doppio's model (`model_shift`); watch for phase jumps across gaps |
| What does a calibrated source look like? | `doppio image FILE --json` | `beam`, `peak`, `rms_jy_per_beam`, `noise_jy_per_beam`, `input`, `warnings` | the file is calibrated; the image is dirty (no deconvolution), so sidelobes are in it |
| Where is a compact source in calibrated data? | `doppio position FILE --json` | `offset`, `reference`, `epoch`, `fisher`, `bootstrap`, `ambiguous`, `lobes`, `chi2_reduced`, `relative_to`, `warnings` | `ambiguous` is false; the larger error; what the offset is counted from |
| Where is a target relative to its calibrator? | `doppio phaseref FILE --calibrator C --target T --check K --json` (`--check-position RA DEC` where the file has `K` at the wrong place, `--combine bands\|hands\|all`, `--feeds STATION=linear\|circular`) | `sources[]` (`role`, `left_out`, `position`), `connection`, `coherence`, `feeds`, `notes`, `warnings` | exit status; the check source's `position.offset_in_sigma`; `ambiguous`, `not_detected`; gaps left out |
| What was an old result worth? | `doppio museum ID --json`, `--legacy ID` | `title`, `affects`, `effect`, `pypride` | `--legacy all` is pypride's public history, not a particular run |
| What is in the store? | `doppio data ls`, `doppio data verify` | files, sizes, sources | `verify` exits 4 on a missing or changed file |

## How output is laid out

- **Streams.** stdout carries the result. stderr carries one summary line, `note:` lines and
  progress. `-q` silences stderr. An error is one `error:` line, with a `hint:` where doppio knows the
  next step.
- **Exit codes.** 0 success. 1 failure (computation, I/O, download, a report file that exists). 2
  usage (bad arguments, configuration or input file). 3 not found (data missing from the store,
  unknown station, source or defect). 4 `doppio data verify` found missing or changed files.
- **JSON.** Product tables (`delay`, `doppler`, `pointing`, `uvw`, `fringe`) print JSON Lines, one
  object per row, SI units, the epoch as `mjd` and `sec`. Everything else prints one document.
  `-o FILE` writes Parquet for the tables and JSON for the correlator.
- **Units.** Seconds, hertz, radians, meters. `residual_s` of 3.3e-8 is 33 ns. Elevations in JSON are
  radians; the tables for people print degrees.
- **Provenance.** Parquet metadata, `EXP.provenance.json` and the `provenance` object of a correlator
  report hold the configuration, every data file with its SHA-256 and URL, the kinds of
  Earth-orientation rows used and the stations that ran without a model. Correlator reports add
  `vex_sha256`, `del_sha256`, `recordings[]` and `model` (`native` or `del`). Keep them with the
  result: they are how two runs are shown to be comparable.
- **Environment.** `DOPPIO_DATA` (the store, else `~/.doppio`), `DOPPIO_OFFLINE=1`, `DOPPIO_CONFIG`.
- **Python.** `import doppio` gives the same pipeline: `doppio.Context(config, start=, stop=)` with
  `ctx.delay`, `ctx.doppler`, tables as Arrow, `doppio.plan`, `doppio.fx`. Errors are exceptions
  (`doppio.MissingError` for exit code 3). [Python guide](PYTHON.md).
- **Versions.** `doppio fx`, `doppio correlate` and `doppio fringe` on FITS-IDI files arrived in
  0.4.0. If `doppio fx --help` fails, the installed build predates them: `pip install -U vlbi`.
  Imaging, source positions, phase referencing and the three Python workflows below require
  0.5.0. Check `doppio --version` and `doppio.__version__` separately. Fetch the matching
  repository for the `tools/` scripts.

## Plan an observation

```
doppio plan juice --stations Ef,Mc,On,Ys,Hh --from 2027-03-01 --to 2027-03-02 --duration 6 --json -q
```

Read `windows[0]`, `calibrators[]` (with `snr.weakest`), `scans[]` and every entry of `notes`. The
VEX file it writes is a plan, never a schedule to observe with. Geometry first, several arrays and
windows, three to five candidates that are best in different ways, written to a proposals file the
scientist opens with `crema --proposals FILE`: the whole loop, with real output and the wording to
use, is in [planning an observation with an agent](AGENT-PLANNING.md).

## Predict what the stations see

```
doppio delay n24l2.vix --scan No0004 --stations Cm,De --step 60 --json -q | head -1 | jq -c '{mjd, sec, station, delay, geometric, troposphere, clock}'
```

```
{"mjd":60453,"sec":45120.0,"station":"Cm","delay":-0.013000371287228776,"geometric":-0.013000412172354738,"troposphere":1.3199014605341803E-8,"clock":-0.000012559723763999999}
```

- A spacecraft needs its orbit and the names of its VEX sources: `--spacecraft mex --near-field
  'M36*'` (six ESA missions by name; any other orbit is a `[[spacecraft]]` table in a TOML
  configuration). Without `--near-field` the target is computed as a quasar and only a note says so.
  Check `near_field` in the rows.
- Doppler needs the link: `--uplink TABLE`, `--uplink HZ --tx STATION` or `--downlink HZ`, and
  `--turnaround`. Never substitute the planning band center for a confirmed transmitter frequency.
- Clocks follow the VEX `$CLOCK` entry valid at each row. A counted Doppler row that spans a clock
  change is an error: shorten the count.
- The planetary ephemeris is `[ephemeris] planets` (`de440s` by default; `de432s`, `de421`, `de405`
  and others by name, or a path). Say which one a number used.

Detail: [products](CLI.md#products), [Python](PYTHON.md#one-observation-at-a-time).

## Write and compare delay tables

```
doppio sfxc n24l2.vix --scan No0004 --stations Cm,De -d del
doppio info del del/N24L2_Cm.del calc/N24L2_Cm.del
```

The second command prints the rms and largest difference of delay, u, v, w and phase per scan (here
273.5 ps rms against a CALC 10 table of the same scan). A difference of that size is two models, not
an error in either file, and it can move a fringe peak by a lag. Say which model a correlation used.
Tables are geocentric and carry no station clocks. [SFXC tables](CLI.md#4-the-delay-tables-for-sfxc).

## Correlate recordings

Start with one public control before working on a new scan. The JIVE N24L2 excerpts take 346 MB;
[`tools/n24l2.py`](CORRELATOR.md#0-check-the-recordings) fetches and verifies them. Keep the run
directory, versions, checksums, UTC interval, station order, clock policy, orbit, delay tables,
commands, exit codes and stderr with the reports.

```bash
set -eu
cargo build --locked -p doppio-cli
export PATH="${CARGO_TARGET_DIR:-target}/debug:$PATH"
run=$(mktemp -d)
printf 'Run directory %s\n' "$run"
python3 tools/n24l2.py "$run/raw"
doppio data fetch sched-locations
doppio correlate inspect "$run/raw/n24l2_cm_no0004.vdif" --rate 128000000
for hand in CH01 CH02; do
  for band in inner outer; do
    doppio fx "$run/raw/n24l2.vix" --scan No0004 --start 2024-05-23T12:41:47 \
      --input "Cm=$run/raw/n24l2_cm_no0004.vdif" --input "De=$run/raw/n24l2_de_no0004.vdif" \
      --zero-clock --channel "$hand" --band "$band" --channels 1024 --seconds 2 \
      --live --events "$run/$hand-$band.jsonl" -o "$run/$hand-$band.json"
  done
  doppio correlate clock --reference Cm "$run/$hand-inner.json" "$run/$hand-outer.json"
done
doppio correlate clock --reference Cm "$run"/CH0[12]-{inner,outer}.json
python3 tools/affogato.py "$run/CH02-outer.jsonl" --html "$run/monitor.html"
```

What that scan returns on the CPU with the native model and zero clocks (CH01 is RR, CH02 is LL):

| product | `snr` | `lag` | `valid_samples` |
|---|---:|---:|---:|
| inner RR | 37.33 | 2 | 127,998,976 |
| outer RR | 51.74 | 2 | 127,998,976 |
| inner LL | 35.75 | 1 | 127,998,976 |
| outer LL | 45.96 | 1 | 127,998,976 |

- **One real Nyquist channel per station, one file per station**, matching rate, sideband and edge.
  `--channel` is the VEX channel; `--input St:CH02=FILE` overrides it for one station. Verify each
  thread, sideband, hand and IF against the station logs.
- **`valid_samples` counts FFT windows times channels**, the weight SFXC reports, not recorded
  samples. Compare `windows` with `total_windows` for losses.
- **With two or more integrations** each baseline has `fit` (`delay_s`, `phase_rad`, `snr`) or
  `fit_error` (a 16-channel run has too few background lags and reports the error). `fit.snr` is a
  diagnostic with no calibrated false-alarm probability: keep 1,024 channels or more, and run
  shifted controls at your channel count.
- **Negative control**: add `--shift De=1`. On one second of inner RR the SNR falls from 27.43 to 5.56.
- **`doppio.fx`** in Python returns the same report as a dictionary and raises
  `subprocess.CalledProcessError` on failure. [Python](PYTHON.md#correlating-recordings).
- **CUDA** is a build feature and an option; results are compared with the CPU in [CUDA](CUDA.md).

Detail and conventions (signs, sidebands, what an LSB spectrum needs): [the correlator](CORRELATOR.md).

### A lunar downlink

In the same shell with NumPy and Astropy, download about 170 MB from the [public archive](DSLWP.md) and replay the packet.

```bash
python3 tools/fetch_dslwp.py "$run/lunar"
python3 tools/dslwp.py "$run/lunar" "$run/lunar/run"
cat "$run/lunar/run/summary.json"
```

Report the near-field peak alongside the fixed-direction and one-second-shifted controls. For the
public packet the peak ratio is 19.1× over the stronger control, and the replay exits with an error
below 5×. The Dwingeloo minus Shahe Doppler estimates differ by 1.46 mHz between the near-field FX
path and a blind search of the original IQ. This checks agreement on the same data. Absolute accuracy
still depends on the orbit, station clocks and propagation. Quote the 15 s coherent result separately
from the display's one-second broadband SNR.

## Search for a clock offset

```
doppio correlate clock --reference Cm rr-inner.json rr-outer.json | jq -r '.stations[] | [.station, .residual_s, .joint.status] | @tsv'
```

| reports | `residual_s` | `joint.status` |
|---|---:|---|
| RR, inner and outer | −3.3198e-8 | `candidate` |
| LL, inner and outer | −1.7963e-8 | `candidate` |
| all four | null | `disagreement` |

- `residual_s` is a **candidate addition** to the applied station clock relative to the reference.
  Positive means the station clock is early. Reversing the reference reverses the sign.
- **Null means withhold.** Never substitute zero, never average the hands. A weak peak (`weak`), a
  rival peak, a maximum near the wrap and a shifted control withhold too; inspect `joint` and each
  entry of `spectra`.
- Geometry, propagation and instrumental delay are in the number too. Verify on another calibrator
  and get the station's confirmation before a schedule is edited. The search estimates no rate.
- The search is periodic in `ambiguity_period_s` (32 µs at 1,024 channels and 32 MHz, a span of
  ±16 µs). A larger offset aliases: raise `fx --channels` and check that the delay persists.

[Search for residual clock delays](CORRELATOR.md#search-for-residual-clock-delays).

## Track a carrier

```
doppio correlate tone "$vix" --scan "$scan" --start "$utc" --seconds 10 --integrations 2 \
  --spacecraft juice --near-field juice --uplink "$ramp" --turnaround "$ratio" \
  --input "$station_a" --input "$station_b" --input "$station_c" -o tone.json
```

A template: every variable comes from the scan and the station logs. Read `integrations[].lines[]`
(per station: `sky_hz`, `residual_hz`, `snr`, `corrected_snr`) and `baselines[]` (`phase_rad`,
`rate_hz`, `corrected_snr`). `corrected_snr` already pays for the search: it is
√max(0, SNR² − 2 ln trials). A made-up frequency on a quasar scan returns `corrected_snr` 0.

- Start with the offline test, `cargo test --locked -p doppio-cli --test correlate`: three synthetic
  stations, both sidebands, a closed triangle, a ramp and a one-second shift.
- `--tone-hz HZ` is for a known injected signal. A manual frequency leaves the Doppler check untested.
- Three stations or more, so that the triangle can close.
- Controls: a shorter exposure (SNR should grow as √T), `--shift St=1`, and `--far-field`.
- A pure stable tone can survive a time shift. Investigate before calling it a detection.
- The carrier constrains phase and rate. It does not give a broadband group delay.

[Track a carrier](CORRELATOR.md#2-track-a-carrier).

## Judge a fringe

Against SFXC, on the same recordings with the same tables:

```
doppio fx n24l2.vix --scan No0004 --start 2024-05-23T12:41:47 --input Cm=cm.vdif --input De=de.vdif \
    --zero-clock --channel CH02 --band outer --del-dir calc --sfxc-delay-correction -o ll-outer-calc.json
doppio correlate reference sfxc.cor ll-outer-calc.json --source J0442-0017 --frequency 1 -o ll-outer-check.json
```

`comparisons[0]` then has `coherence` 0.999999999998, `amplitude_ratio` 0.99999906, `phase_rad`
−6.0e-9, and `snr` 30.357403 against SFXC's 30.357406 at the same `lag` 1. Compare weights, complex
bins and integer lags before fitting anything. `--sfxc-delay-correction` is the CPU mode that mirrors
SFXC's 256-sample correction; the default algorithm acts differently on the two-bit samples and
reaches a coherence with SFXC of 0.995 to 0.998, which is not a failure.

Then the checker:

```
python tools/check_correlator.py --scope n24l2 --n24l2 rr-inner.json --n24l2 rr-outer.json --n24l2 ll-inner.json --n24l2 ll-outer.json
```

On the four native-model reports above it exits 1: `n24l2_relative_snr_error` 0.512 against a limit
of 0.1, and `n24l2_lag_error` 1 against 0. That is the documented result of the native delay model.
Keep it. With `--del-dir calc --sfxc-delay-correction` on all four products the same command exits 0
(0.0011 and 0). For a tracking scan the checker also wants tone,
short-tone, shifted and far-field reports, a calibrator, and both SFXC comparisons with the FX reports
they were made from (`--reference-fx`); anything not supplied is `untested`, exit 2.

Two stations give no closure triangle. Distinguish station detections, archived visibilities and
independent correlations of raw recordings, and say which one you have. In an archive a source label
names the scheduled pointing, not the transmitter: the [EVN example](evn/README.md) is a line that the
label calls Mars Express and the frequency does not.

[N24L2 against SFXC](N24L2-REFERENCE.md), [the join](SFXC-OUTPUT.md), [acceptance checks](CORRELATION-CHECKS.md).

## Fit fringes

```
doppio fringe gr035/noion/T6Zc.CAL5.sub5 --vex GR035.vix --json -q | head -1 | jq -c 'keys'
```

```
["delay","flagged","interval","mjd","phase","phase_connected","scan","sec","snr"]
```

Input is one directory per baseline, source and sub-band with `time.npy`, `weight.npy` and `data.npy`.
`phase_connected` is right while the phase moves by less than a quarter turn between kept points and
wrong without warning beyond: look at the gaps. `--peak poly9` is for a spacecraft tone and has not
been compared with frifit. [`doppio fringe`](CLI.md#fringe).

## Image and locate a source

For calibrated visibilities: a UVFITS file of one source, or a FITS-IDI file (`--source` picks one
of several).

```
doppio image 2200+420.u.2019_06_13.uvf --npix 1024 --cell 0.1 -o bllac.fits
doppio position 2200+420.u.2019_06_13.uvf --json
```

On the [MOJAVE](https://www.cv.nrao.edu/MOJAVE/) file of BL Lac (not in the repository) the first
prints a beam of 1.1655 x 0.6794 mas and a peak of 1.4648 Jy/beam. The second has `ambiguous` false,
`lobes.competing` 0 and `chi2_reduced` 42.6: a point model on a source with a jet.

- The position is fitted to the visibilities, not read off the image. It is an `offset` from
  `reference` at `epoch`; quote all three.
- `fisher` assumes a point source in white noise; `bootstrap` resamples whole scans. Report both and
  lean on the larger.
- `AMBIGUOUS` in the text (`ambiguous` true in JSON) means other lobes fit nearly as well. The exit
  status is still 0: check it yourself, and do not quote one lobe as the position.
- `rms_jy_per_beam` is over the dirty image with its sidelobes; `noise_jy_per_beam` is thermal.

`--weighting natural|uniform|robust` (with `--robust R`, -2 to 2) shapes the image's beam and
noise; natural is the default. It does not change the offset `position` fits.

For a restored image, try the [BL Lac recipe](DECONVOLUTION.md#public-data-check).
Inspect `reconstruction.converged`, the residuals and `warnings`. A small gradient in an RML
fit cannot guarantee a reliable flux with sparse coverage. Preserve the original calibrated
data for astrometry. Phase self-calibration loses absolute position.

```sh
crema --image 2200+420.u.2019_06_13.uvf --cell 0.1 --deconvolve clean \
  --threshold 0.003 --iterations 1000 --export-view field.json
python tools/image_view.py field.json --html field.html
```

Use a fresh output path for each [snapshot](IMAGE_VIEWER.md). Keep local data local.

Detail: [`doppio image`](CLI.md#image), [`doppio position`](CLI.md#position).

## Reference a target to a calibrator

A file with calibrator, target and, where there is one, a check source. This one is simulated and in
the repository (linear feeds, a weak calibrator):

```
doppio phaseref crates/doppio-py/tests/fixtures/linear.fits --calibrator CAL --target TARGET \
    --check CHECK --combine all
```

```
feeds         linear at AA, BB, CC: X-Y phase followed on CAL 19, BRIGHT 12 (measurements); delay first from BRIGHT (chosen); cross hands 2.52 of the parallel hands as labeled, 0.02 after (in 24 fringes with two products or more detected)
coherence     together over one by one: BB 1.00, CC 1.01
connection    20 of 20 gaps between solutions bridged (12 by the rates of two scans, 8 by the whole run)
verdict       from its phase center: -0.3 sigma east, +0.5 sigma north; the errors cover it
```

The target of this run is also `AMBIGUOUS`, so its offsets are not a result, whatever the `verdict`
on the check source says.

- **Start without `--combine`.** Each band is then solved alone, with no assumption about the
  electronics. Where that gives `not detected` or `NOT BRIDGED`, `--combine bands|hands|all` joins
  what the file has.
- **`connection`.** Gaps that are not bridged are left out and counted (`left_out` per source). The
  next line says how far the phases miss their predictions; `THAT IS WHAT RANDOM PHASES GIVE`
  (`connection.miss_is_random`) means no `--connect-sigma` will help.
- **`coherence`** (with `--combine`): 1.00 when bands and hands add up; a warning below 0.90
  (`below_limit`). Aligned on the calibrator itself it is 1 by construction and checks nothing.
- **`feeds`** appears when linear feeds were found or named: which stations, the source of the X-Y
  phase, the cross hands before and after. Linear feeds are converted with `--combine hands` or
  `all` and need all four products. Where the data do not tell the kinds apart, the run is refused
  and prints the `--feeds` sets to choose from.
- **`verdict`** is for the check source: its offset in units of its error
  (`position.offset_in_sigma`). `MORE THAN 3 SIGMA` means the errors do not cover it, or its
  coordinates are off by that much. If they are known to be, give its position with
  `--check-position RA DEC` and it is counted from there.
- **Three errors.** Fisher (noise of the source in the fit), bootstrap (scatter over scans) and
  calibration (noise of the solutions); `position.errors_with_calibration_mas` combines them.
  Troposphere and ionosphere differences are in none of them.
- **`NOT DETECTED`** (`position.not_detected`): no position. For the target the exit status is 1.
- Every position is relative to the calibrator's assumed coordinates. Say which were assumed
  (`calibrator`).

Detail: [`doppio phaseref`](CLI.md#phaseref), [from Python](PYTHON.md#phase-referencing).

For linear feeds examine `feeds.measurements` alongside `feeds.track`. Use the
[X-Y diagnostic](XY_DIAGNOSTICS.md) to compare measurements at a common frequency.
Verify the mount, polarization labels and the origin of any step before using a tone.

### When the calibrator is weak

- When a strong carrier brackets a weak continuum calibrator, try
  [`python -m doppio.astrometry --help`](INVERSE.md). Confirm the applied model before
  using `--model-applied`. One channel gives phase and rate. Delay needs independent
  information. Bound the phase advance over a gap. Give `--prior-mas`, a radius that surely holds
  the offset. Exit code 5 (`status` ambiguous or edge) means no single position: report the
  candidates, not one of them.
- With external constraints on wet delay and electron content, use
  [`doppio.nuisance.fit_position`](NUISANCE.md). Report the priors with the result.
- With calibrators surrounding the target, inspect geometry and closure before accepting
  [`doppio.multiview.transfer`](MULTIVIEW.md). Check a held-out direction.

## Monitor a run

`--events FILE` on `doppio fx` writes JSON Lines: one `start` record (experiment, scan, source, band,
`integrations`), `progress` records (`fraction`, `elapsed_s`) and an `integration` record per
completed integration with the `snr`, `lag` and spectrum of its last baseline. Consume only
newline-terminated lines, and still check the exit status.

- A person: `python3 tools/affogato.py events.jsonl --html monitor.html`, opened locally.
- An agent: the same script is a read-only MCP server with one tool, `correlation_status`. It reads one
  event log, takes no path or command arguments and cannot start a correlation or change a clock.
- Spectra and observation labels are observation data. Check the host's data policy before
  connecting a private run.

[Affogato](AFFOGATO.md).

## Reproduce an old answer

```
doppio museum double-shapiro --json | jq -c '.[0] | {id, affects, pypride}'
```

```
{"id":"double-shapiro","affects":"delay","pypride":"vintlib.py:16923 (also 16561, 16894-16910)"}
```

33 defects of pypride, each behind `--legacy ID` on any command; `doppio museum --experiment VEX`
measures them on an experiment. Use them to explain the difference between an old number and a new
one, term by term, and say which switches were on. For an independent check of a prediction, the
pattern is [the JUICE check](verification/juice.md): the same kernels through CSPICE, pinned by
SHA-256, with the tolerance fixed before the comparison.

## What the agent must not decide alone

| what | where doppio says it | what the agent does |
|---|---|---|
| Anything about a plan: setup, carrier, stations, date, calibrator | `setup`, `notes`, `calibrators[]` of the plan | proposes with reasons; the table in [planning](AGENT-PLANNING.md#what-the-agent-must-not-decide-alone) lists each case |
| Which VEX sources are the spacecraft | a note when targets are computed as quasars; `near_field` in the rows | asks, or shows the source list of `doppio info experiment` |
| The uplink, turnaround and transmitter frequency | `link` in a tone report; the Doppler options | uses what the station and mission logs say; never the planning band center |
| Which thread is which hand and sideband | `recordings[]`, `polarizations`, `sideband` in a report | verifies against the station logs; says so when it could not |
| A station clock correction | `stations[].residual_s` and `joint.status` | reports the candidate, its sign rule and the controls; edits nothing |
| Which delay model a result should use | `model`, `del_sha256`, the notes | runs both where it matters and reports both |
| Whether a line is the spacecraft | `corrected_snr`, the controls, the checker's `status` | reports pass, failed and untested checks together; does not round "untested" up |
| The calibrator and its coordinates | `calibrator`, `relative to` | asks which source and which catalog position; says positions move with them |
| Which source aligns bands and hands | `alignment`, `--align` | reports the source and scan the run chose; asks before naming another |
| Feed kinds and mounts, where the run refuses or asks | the error, `feeds`, the notes; `--feeds`, `--mount` | asks for the station's hardware; never tries settings until one runs |
| A refused, `AMBIGUOUS` or `NOT DETECTED` result | exit status, `ambiguous`, `not_detected`, `left_out` | reports it as such; never forces it with a lower `--detection` or `--connect-sigma`, or a higher `--max-jump` |
| Who may see the data | not in doppio | asks before anything leaves the machine |

## Instructions for an agent

To be given as they are. The planning method alone, at greater length, is in
[planning](AGENT-PLANNING.md#instructions-for-an-agent).

```
You work with doppio, a toolbox for spacecraft VLBI, for a scientist who decides. You search and
compute; you do not choose.

Tools, in a shell. Add --json for machine output and -q to silence notes.
  doppio plan SC --stations A,B|--network N --from UTC --to UTC [--duration H]   a plan (windows,
      calibrators, scans, notes); the VEX it writes is a plan, not a schedule
  doppio info experiment|station|source|body|del ...                              look things up
  doppio delay|doppler|pointing|uvw VEX --scan S --stations A,B                   predictions, one
      JSON object per row, SI units; a spacecraft needs --spacecraft/--near-field, Doppler a link
  doppio sfxc VEX --scan S --stations A,B -d DIR                                  SFXC delay tables
  doppio correlate inspect FILE --rate HZ                                         frames, gaps
  doppio fx VEX --scan S --start UTC --input A=file --input B=file -o R.json      FX correlation
      (--channel, --band, --seconds, --integrations, --del-dir, --zero-clock, --shift St=SEC)
  doppio correlate clock --reference A R1.json R2.json                            candidate clocks
  doppio correlate tone VEX ... --spacecraft SC --near-field SC --uplink ...      carrier tracking
  doppio correlate reference REF.cor R.json --source SRC --frequency N            against SFXC
  python tools/check_correlator.py ...                                            exit 0 pass,
      1 failed, 2 untested
  doppio fringe DIR --vex VEX                                                     fringe fits
  doppio image FILE [--source S]                                                  dirty image and
      beam of calibrated visibilities
  doppio position FILE [--source S]                                               position of a
      compact source, two errors, AMBIGUOUS when lobes compete
  doppio phaseref FILE --calibrator C --target T [--check K]                      target relative
      to its calibrator (--combine bands|hands|all, --feeds, --mount, --align)
  crema --image FILE --deconvolve clean                                         inspect a map
  python -m doppio.astrometry --help                                            inverse referencing
  doppio museum [ID], --legacy ID                                                 pypride's defects
  doppio data ls|fetch|verify                                                     the data store
In Python: import doppio (Context, delay, doppler, plan, fx). Exit codes: 0 ok, 1 failure, 2 usage,
3 something is missing (the error names it), 4 the store failed verification.

Method.
1. Find the command that answers the question; run it with --json; check the exit status; read the
   notes on stderr. If something is missing, say what would be fetched and how large it is.
2. Before recordings are correlated: inspect every file, confirm channel, hand and sideband per
   station, and run the public N24L2 control once on this machine.
3. For every result that will be quoted, run its control: a shifted second, the far field, a
   shorter exposure, the other hand or sub-band, another calibrator, the other delay model.
4. Report in the scientist's terms: the number, its unit, the command, the model and inputs it
   used, the controls and their results, and what was not checked.

Rules.
- Every number you state comes from a doppio result of this session. No number from memory, no
  rounding into a nicer one, no score of your own.
- A refused, AMBIGUOUS or NOT DETECTED result is reported as such, never forced with looser
  settings. A phase-referenced position is relative to the calibrator's assumed coordinates.
- A null or withheld result stays null. Never substitute zero and never average two results that
  the tool refused to combine.
- A clock residual is a candidate. Never edit a clock, a schedule or a delay table; propose, with
  the sign rule (positive: the station clock is early; reversing the reference flips the sign).
- An SNR from the live display or a fit is a diagnostic without a false-alarm probability. Do not
  call a line or a fringe a detection without its controls, and do not claim a spacecraft from a
  source label.
- Keep failed and inconclusive checks with the successful ones. "Untested" is not "pass".
- Do not decide for the scientist: the frequency setup, the carrier, the link, which stations
  are available, the date, the calibrator, the delay model, who may see the data.
- A fresh output directory per run, outside the repository. Recordings and what is derived from
  them stay on this machine unless the scientist says otherwise.
- Say what you did not explore.
```
