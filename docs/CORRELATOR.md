# Experimental correlation of station recordings

`doppio correlate inspect`, `fx`, `tone`, `clock` and `reference` are newer than the 0.3.0 release. Until the next release is published, build the checkout with `cargo build --locked -p doppio-cli` and put `target/debug` first on PATH. [Worked examples](USE-CASES.md#correlate-and-watch-the-fringe) show what each returns. Use the CPU first. See [CUDA](CUDA.md) for the optional backend.

**Current evidence.** The [N24L2 comparison](N24L2-REFERENCE.md) separates the station delays from the FX algorithm. Using the same delays and CPU reference correction, all four lag peaks and weights match SFXC with either set of station tables. The default CPU and CUDA algorithms agree with each other. The [lunar replay](DSLWP.md) checks differential Doppler against a blind search on raw IQ from two stations. The [RM012C replay](evn/README.md) tests analysis of archived SFXC output. Its MEX source label identifies the scheduled pointing. The transmitter remains unconfirmed.

## Watch a correlation

`doppio fx` is shorthand for `doppio correlate fx`. Add `--live` for Affogato, an inline terminal monitor. Use `-o fx.json` to keep the full report off the display. The command below uses the inputs from section 1.

```sh
doppio fx ../raw/n24l2.vix --scan No0004 --start 2024-05-23T12:41:47 \
  --input Cm=../raw/n24l2_cm_no0004.vdif --input De=../raw/n24l2_de_no0004.vdif \
  --zero-clock --channel CH02 --band outer --live -o fx.json --events events.jsonl
```

The progress bar follows processed FFT windows. Speed divides observation time processed by elapsed wall time including preparation. The spectrum, absolute real lag profile and SNR update from the last baseline of each completed integration. `--live` writes only to terminal stderr, respects `NO_COLOR` and stays silent with `--quiet`, a redirected stderr or `TERM=dumb`. No raw keyboard mode is required. Without `-o` the report still goes to stdout.

Optional `--events FILE` creates a separate JSON Lines stream even without a terminal. The first record identifies the run and grid. Progress records give the completed fraction and elapsed seconds. Each integration record gives the completed count, elapsed time and the last baseline with its full spectrum before scan fitting. Only consume newline-terminated records. A finished event stream covers processing, so also check command exit status and use the final report for analysis.

![Affogato after a two-second CUDA correlation on Cm–De](benchmarks/affogato-gpu.png)

See the [viewer guide](AFFOGATO.md) for the offline HTML export and local MCP tool.

## 0. Check the recordings

Keep recordings, VEX files, credentials and derived data outside the source tree. Start with the [workshop data](https://archive.jive.nl/sfxc-workshop/n24l2/) or the [EVN inventory](evn/README.md). The downloaded workshop files are excerpts. Check their digests with the same script using `--offline`.

```sh
python3 tools/n24l2.py ../raw
doppio correlate inspect ../raw/n24l2_ef_no0004.part --rate 64000000
doppio correlate inspect ../raw/n24l2_cm_no0004.vdif --rate 128000000
doppio data fetch ../raw/n24l2.vix
```

The first Ef frame is 10422, with eight channels, two bits, 8032 bytes and a start of 2024-05-23T12:41:47.651375Z. For Mark 5B add `--mark5b-channels N --reference-mjd DAY`. [Baseband](BASEBAND.md) gives the format limits and the independent decoder comparison.

Each command takes one real Nyquist channel per station, one file per station, with matching rate, sideband and edge. Use the correlated VEX. Channel selection follows the station's mode and frequency setup, BBC and IF polarization, VEX 2 DATASTREAMS or JIVE THREADS, Mark 5B BITSTREAMS, or an unambiguous VDIF TRACKS mapping. Supply `--input Ef:CH02=FILE` to override the common channel for one station. Verify each physical thread, sideband, hand and IF against the logs. A header station ID can be numeric or shared. Preserve raw checksums separately. Reports include header statistics, recording layout, schedule and delay-table hashes, clocks and the native model provenance where applicable.

## 1. Correlate a calibrator

Reproduce the [first Cm–De integration of the JIVE tutorial](https://jive-vlbi.github.io/sfxc_workshop_2025/sfxc-basic-tutorial.html). The downloadable VIX includes nonzero clocks. The tutorial begins with zero clocks and uses Ef as its setup station. The 64 MHz Cm and De channels split into two 32 MHz products. The inner half starts at 1626.49 MHz USB and the outer half starts at 1690.49 MHz LSB.

```sh
mkdir -p ../results
for hand in CH01 CH02; do
  for band in inner outer; do
    doppio correlate fx ../raw/n24l2.vix --scan No0004 --start 2024-05-23T12:41:47 \
      --input Cm=../raw/n24l2_cm_no0004.vdif --input De=../raw/n24l2_de_no0004.vdif \
      --zero-clock --channel "$hand" --band "$band" --channels 1024 --seconds 2 \
      -o "../results/$hand-$band.json"
  done
done
python tools/check_correlator.py --scope n24l2 \
  --n24l2 ../results/CH01-inner.json --n24l2 ../results/CH01-outer.json \
  --n24l2 ../results/CH02-inner.json --n24l2 ../results/CH02-outer.json
```

Measurements with DE440s, final EOP, VMF3, the SCHED coordinates and no ocean loading at either station follow. Each valid sample weight is 127,998,976. With the native model the check exits 1. Repeat with `--del-dir path/to/calc --sfxc-delay-correction` on the CPU using the [CALC tables generated here](N24L2-REFERENCE.md#replay-the-observation) to pass the workshop check.

| Product | Doppio SNR | JIVE SNR | Relative difference | Doppio lag | JIVE lag |
|---|---:|---:|---:|---:|---:|
| inner RR | 37.33 | 34.95 | +6.8% | 2 | 3 |
| outer RR | 51.74 | 56.37 | −8.2% | 2 | 2 |
| inner LL | 35.75 | 29.90 | +19.6% | 1 | 2 |
| outer LL | 45.96 | 30.39 | +51.2% | 1 | 1 |

The station tables explain the bin shifts. At the midpoint, CALC minus Doppio for Cm minus De gives −155 ps, mostly ocean loading and troposphere. That rotates the visibility by about 1.6 rad, enough to move the largest absolute real inverse FFT sample even though the delay change is just 0.01 lag. With CALC tables alone LL gives 29.96 and 30.76. Matching SFXC's 256-sample correction and byte-aligned shifts brings those to 29.88634 and 30.35740. See the [eight spectra and reproduction commands](N24L2-REFERENCE.md#compare-complex-bins) for a fresh SFXC run on the same recordings. JIVE's original complex output was unavailable.

For a negative control, repeat inner RR with `--seconds 1`, then add `--shift De=1`. The measured SNR drops from 27.43 to 5.56. For a serialization check, generate plain tables with `doppio sfxc ../raw/n24l2.vix --scan No0004 --stations Cm,De -d ../del` and compare `--seconds 1 --integrations 2` with and without `--del-dir ../del`. On the same native model the two fitted delays agreed within 0.001 ps and phases within 0.000001 rad. Both routes use Doppio physics. Reserve the independent comparison for tables generated by SFXC.

### Conventions and failure modes

Times refer to geocentric UTC. The delay is station arrival minus geocentre, plus VEX clock early, including rate. A missing clock is represented by a null offset and contributes zero. Split at clock jumps. Native delays use a padded one-second grid and four-point interpolation. The default excludes ionosphere and solar plasma, as for ordinary SFXC tables. Native Earth orientation comes from Doppio's store. Use supplied tables to reproduce the exact upstream model. External files must be named `EXPERIMENT_St.del` and contain a unique, covering block of at least four uniformly spaced rows at most one second apart, with no extra phase or amplitude corrections.

The start and integration duration must fall on the recording sample grid. FX centres the complete FFT windows within each integration and leaves any unused edge samples out of the weights.

FX uses integer alignment, a half-overlapped Hann window, time-domain fringe rotation about the band centre, then LO phase and fractional-delay slope correction. Each cross product uses the first station times the conjugate of the second. Invalid windows drop out of both the cross power and its two normalization sums. An empty baseline fails the integration. The output has N+1 bins ordered away from the output LO, including both endpoints. The LSB complex spectrum must be conjugated for sky phase. `valid_samples` is the SFXC-style window weight, excluding unused edges. Reports are bounded to two million complex bins. Split longer scans into consecutive runs and preserve absolute time.

For a CPU comparison with SFXC using `fft_size_delaycor=256`, add `--sfxc-delay-correction` to `correlate fx`. Use the same station tables (`--del-dir`), clocks and time range in both runs. This mode places integer sample slips on the byte boundaries of the two-bit station stream and applies the fractional delay and fringe rotation to 256-sample blocks before Hann windowing. It requires a continuous, real USB recording, a correlation FFT of at least 512 samples and a whole number of half-FFT hops per integration. Reversed outer-band output is supported. The JSON report records `"sfxc_delay_correction": true` when enabled.

Fit results for two or more integrations use `fit_scan` on sky-ordered spectra. Inspect the weights, fitted SNR and any `fit_error`. The fitted SNR needs at least eight background lags for the degree-six noise model. A 16-channel run has only six, so it keeps the spectra and reports a fit error. The noise window wraps around the FFT boundary to keep both sides of a peak near the edge. Treat `fit.snr` as a diagnostic. It has no calibrated false-alarm probability.

Short spectra can give large fitted SNRs on noise alone. In 512 synthetic scans per width on an Apple M4 Max with Rust 1.92, each scan had two integrations of independent uniform complex noise, unit weights, no averaging and `min(25, channels / 8)` masked channels per edge. Of the fits returned, 395 of 968 at 32 channels reached 10, compared with 0 of 1,022 at 1,024 channels. These numbers apply to the fitted SNR only. Run noise and time-shift controls at your actual channel count before selecting a detection threshold.

### Search for residual clock delays

On a broadband calibrator, hold one reference station fixed and search each of its direct baselines. One integration suffices. Combine simultaneous reports only when they use the same stations, model, integration grid, channel count (at least 64) and bandwidth. Use disjoint subbands within each parallel hand.

```sh
doppio correlate clock --reference Cm ../results/CH01-inner.json ../results/CH01-outer.json
doppio correlate clock --reference Cm ../results/CH02-inner.json ../results/CH02-outer.json
doppio correlate clock --reference Cm ../results/CH0[12]-inner.json ../results/CH0[12]-outer.json
```

Read `stations[].residual_s` as a **candidate addition** to the applied station clock relative to the reference, in seconds. For `--zero-clock` the applied value is zero. Positive means the station clock is early. The sign follows the phase slope of reference times conjugated station and is opposite to the SFXC real lag. Reversing the reference reverses the sign. Geometry, propagation and instrumental delays also enter this measurement. Verify on another calibrator and re-correlate before changing clocks. The search never edits a schedule or estimates clock rate.

For the two-second N24L2 zero-clock scan, the saved CUDA reports give De relative to Cm near −33.2 ns on RR and −18.0 ns on LL. Combining all four spectra flags `disagreement` and leaves `residual_s` null. The R/L separation is about one output lag. Its origin requires independent calibration. The one-second shifted RR control returns `weak`.

![N24L2 candidate delays by hand and the rejected joint estimate](benchmarks/n24l2-clock.png)

The search puts lower sidebands in ascending sky frequency by reversing and conjugating. It drops both endpoints and clips amplitudes at six times the interior median. For each spectrum it takes the squared magnitude of an 8N analytic FFT divided by the sum of squared input amplitudes. Summing these powers tolerates independent phase rotations. A local parabola refines the maximum. For N channels and bandwidth B in Hz the lag is 1/(2B) seconds and the search spans ±N/(2B), periodic in N/B. With 1,024 channels at 32 MHz that is ±16 µs. Larger offsets can alias or decorrelate. Increase `fx --channels` and verify that the delay persists.

Inspect `joint` and each entry of `spectra`. A weak peak, another peak with at least half its power outside one resolution element (1/B), a maximum within 1/B of the wrap, or a spread over half a lag among credible peaks withholds the common delay. Shifted controls always withhold it. For K spectra the weak threshold is twice the white-noise gamma tail bound K + √(2Kt) + t, with t = ln(1000 × 8N). This is a screening heuristic. Hann windows, bandpass structure and interference affect its distribution. Use time-shift controls and check the individual hands, especially with weak data.

## 2. Track a carrier

Begin with the fully offline `cargo test --locked -p doppio-cli --test correlate`. It synthesizes three two-bit recordings, delays the RF before mixing, checks both sidebands against FX, closes a triangle, injects a ramp and shifts one station by one second. For a known injected signal, use `--tone-hz HZ` and optionally `--drift HZ_PER_SECOND`. The frequency is the received sky frequency at run start, common to all stations.

For physical tracking, load the orbit and explicitly associate the selected VEX phase centre with the body. The following shell template needs confirmed station files and a real link. Replace each variable from the scan and station logs.

```sh
doppio correlate tone "$vix" --scan "$scan" --start "$utc" --seconds 10 --integrations 2 \
  --spacecraft juice --near-field juice --uplink "$ramp" --turnaround "$ratio" \
  --input "$station_a" --input "$station_b" --input "$station_c" -o ../results/tone.json
```

When one station transmits and receives, its VEX clock rates cancel only if they agree at transmission and reception. Tone tracking uses the earlier rate for the outgoing signal and rejects an integration if its transmitted interval crosses a clock jump. Use `--zero-clock` only for a deliberate control.

Each station variable holds `CODE:CHANNEL=PATH`. For a fixed uplink replace the ramp file with its frequency and specify `--tx STATION`. For a one-way link use only `--downlink HZ` in place of the uplink options. Never substitute the planning band centre for a confirmed transmitter frequency. For an orbit already configured in TOML, `--near-field NAME` suffices. For the adjacent quasar omit both target switches.

Station oscillator phases integrate Doppio's received frequencies minus the LO, in counts no longer than 0.25 s. The ADC time shift includes clock early, while prediction uses physical UTC and the station rate. A fixed integer delay at integration centre aligns the narrow stream. Phase is referenced to that centre in sky convention. A 0.5 ms boxcar makes 2,000 complex samples/s for the line search. A second boxcar makes 20 samples/s for the cross products. Each cross box needs all samples at both stations. Use 1–600 s exposures in multiples of 50 ms and rates divisible by 2000. Keep predicted lines more than 1 kHz from the edges. Check station peaks first. The boxcars have sidelobes and the baseline search aliases outside ±10 Hz. Large residuals, rapid ramp changes, gaps or interference need separate investigation. A fourfold interpolated Hann spectrum and a median background estimate give trial-adjusted diagnostics. The carrier constrains phase and rate. It cannot by itself establish a broadband group delay.

## 3. Decide what the observation supports

Run FX on the target and adjacent calibrator, then [join the calibrator against SFXC](SFXC-OUTPUT.md) using delivered and native delays in separate runs. Repeat tone tracking with a shorter exposure, the wrong second, and `--far-field` using the VEX direction while retaining the spacecraft Doppler model. A stationary pure tone may survive a time shift. See the [acceptance checks](CORRELATION-CHECKS.md) for report matching, clock and orbit allowances, closure, phase agreement, SNR growth and failure handling. Archive the failed and inconclusive checks alongside the successful ones.

## 4. Test acceleration

On one RTX PRO 6000 Blackwell, the two-second inner RR command fell from 2.160 s to 1.080 s across five timed CUDA runs per revision. This is 1.85× real time for one hand and one 32 MHz band, including device setup, VDIF indexing and JSON output. See the [timings and correlation plots](CUDA.md#a-complete-scan) for all four products and the reproduction command.
