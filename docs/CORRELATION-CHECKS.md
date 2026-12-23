# Test a candidate spacecraft fringe

Run `tools/check_correlator.py` on saved JSON reports with Python 3.10+ and NumPy 1.24+. It reads local files. Every check records the criterion, worst measurement and location, or why a measurement is unavailable. Locations use integer UTC nanoseconds since the Unix epoch and ordered station codes. Exit status is 0 for `pass`, 1 for `failed` and 2 for `untested` when evidence is missing. A failure takes precedence. A pass applies only to the selected reports and tolerances.

## Start with the public continuum test

Use [JIVE's workshop example](https://jive-vlbi.github.io/sfxc_workshop_2025/sfxc-basic-tutorial.html) for the first integration of N24L2 scan No0004 on J0442-0017. Select Cm then De, start 2024-05-23T12:41:47Z, 2 s, `--channels 1024 --zero-clock`. Produce one FX report for each combination of `--channel CH01` (RR) or `CH02` (LL) and `--band inner` (USB) or `outer` (LSB).

```sh
python tools/check_correlator.py --scope n24l2 \
    --n24l2 rr-inner.json --n24l2 rr-outer.json \
    --n24l2 ll-inner.json --n24l2 ll-outer.json
```

All four SNRs must agree within 10% at the published exposure. All four integer offsets must match the tutorial exactly. For this reproduction use the [same CALC10 station tables](N24L2-REFERENCE.md) with `--del-dir` and CPU `--sfxc-delay-correction`. The absolute real peak depends strongly on the model phase. A different station delay can change the winning bin. Full phase and fractional-delay verification requires complex reference data.

## Check a tracking scan and its calibrator

Use at least three stations in the same order throughout. Keep the inputs, clocks, band, hands and phase conventions fixed. Check one sub-band at a time. Retain the original schedules, processing parameters and report files for review.

```sh
python tools/check_correlator.py \
    --tone tone.json --short-tone short.json \
    --shifted wrong-second.json --far-field plane.json \
    --fx spacecraft.json --calibrator calibrator.json \
    --reference ref-del.json --reference ref-native.json \
    --reference-fx calibrator-del.json > checks.json
```

- For `--tone`, run `doppio correlate tone` with a spacecraft and physical link. A manual test frequency leaves the Doppler check untested. For `--short-tone`, partition the same UTC exposure into shorter integrations by changing `--seconds` and `--integrations`, e.g. 2 × 10 s and 4 × 5 s. Baseline SNR should scale as √T within 25% of the mean short-exposure prediction. Different flagging or variable transmitter power can upset this test.
- The minimum corrected SNR is 7 for every station line and baseline. The checker recomputes √max(0, SNR² − 2 ln trials) using four times the sample count for that exposure. It checks the full grid at 2,000 samples/s per station and 20 samples/s per baseline. Missing samples are zero-filled and at least half the samples must be valid. This assumes a locally white complex Gaussian background. It omits any extra searches across datasets, clock settings, bands or candidate models. Treat interference, gaps, short integrations and trials outside that search separately. The station residual limit is 0.1 Hz. The baseline residual-rate limit is the mean predicted sky frequency times a fractional clock budget of 10⁻¹² (8.4 mHz at 8.4 GHz).
- Repeat the tone run with e.g. `--shift De=1`. Baselines touching the shifted station must fall below threshold. Unaffected baselines must remain detected. A stable unmodulated carrier may survive this test. Investigate such a result before claiming a detection. Repeat with `--far-field` and the same spacecraft link. For first station times conjugate of second, compare the measured phase change with 2π(ν₁Δτ₁ − ν₂Δτ₂) using the midpoint delay changes and station frequencies. This is a first-order prediction for small time offsets. An unresolved change within tolerance is inconclusive. Both runs must detect a fringe.
- Supply a spacecraft FX report over the **same** integrations as the long tone report and a matching FX calibrator report on a different source. Use at least two integrations for the fringe fits. Every triangle must close in wrapped tone phase and in fitted FX delay. The two reports must share the schedule, delay model and clock rates. Each target delay must match the calibrator's median on that baseline within 0.1 lag plus any specified `--orbit-ns` allowance. One lag is 1/(2 bandwidth) seconds, or 31.25 ns at 16 MHz. A narrow line alone leaves group delay poorly determined. Inspect the spectrum and ambiguity window before trusting the fit.
- The tone/FX phase test accounts for fringe rotation before the FFT. Each FX row must include `delay_rates_s_s` in station order. Regenerate older FX reports for this check. Each rate *r* is the station delay change in seconds per geocentric second, including clock rate, over one FFT span at the integration midpoint. For each station, add *f* × *r* / (1 + *r*) Hz to the predicted received `sky_hz`, where *f* is the center frequency in Hz of the selected FX band. The checker takes the nearest bin to the mean of the two corrected frequencies and conjugates LSB spectra to sky convention. An edge, out-of-band or empty bin is an error. Inspect adjacent bins when the line drifts or the bin has low SNR.
- Generate both calibrator comparisons using [the SFXC reference command](SFXC-OUTPUT.md), once with the supplied station delay tables and once with native delays. Use the exact FX file passed as `--calibrator` when generating the comparison for its delay model, and pass the calibrator FX report of the other model as `--reference-fx`. The checker verifies both SHA-256 digests and checks each report against the compared products and UTC coverage. Paired reports must agree on schedule, clocks, recording metadata, channels and delay correction mode. Regenerate a comparison if you rerun FX or reformat the JSON. A comparison whose FX report is absent leaves `reference_provenance` untested. Require the same SFXC products, SNR agreement within 10%, independent continuum delays within 0.1 lag, and band-center sky phases within 3°. Check the identity of the input tables and physical frequency setup separately. File provenance and orbit accuracy cannot be established from the outputs alone.

Use `--scope tone` for the tone checks or `--scope reference` for the two calibrator comparisons alone. The default `all` checks the complete tracking experiment. The separate workshop test runs when requested. Options include `--snr`, `--fx-snr` (default 10 for continuum and FX fits), `--snr-fraction`, `--growth-fraction`, `--line-hz`, `--clock`, `--phase-deg`, `--delay-lags` and `--orbit-ns` (default 0). Choose tolerances from the observing setup before examining the result. These thresholds support diagnostics only. Astrometric uncertainties and discovery claims require independent calibration.

Run the synthetic pass, failure and missing-input tests with `python -m unittest discover -s tools -p test_check_correlator.py`.
