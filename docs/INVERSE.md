# Inverse phase referencing

A weak continuum source may give no fringe in a single visit. A strong
nearby carrier can still supply station phase and rate. Transfer those
phases to all visits to the continuum calibrator, then fit its complex
visibilities together. The apparent offset on the calibrator has the
opposite sign to the spacecraft offset for nearby directions.

For a file **already correlated with the intended model**, for example:

```sh
python -m doppio.astrometry example.fits --model-applied --carrier TARGET \
  --calibrator CAL --check CHECK --reference AA --hand R --channels 16 \
  --max-gap-s 75 --max-rate-hz 0.002 --delay-sigma-ns 1
```

The numbers illustrate the synthetic test. Use measured bounds for each
experiment. Select a hand R or L and channels in the order stored, starting
at zero across all bands. For a linear recording with circular labels add
`--linear`. All four products are combined by the same X-Y conversion as
`phaseref` before selecting a circular hand. Inspect the feed diagnostics
and verify the carrier polarization independently.

## Replace the model before transfer

Use the Python API with a Doppio context covering the file, station metadata,
an orbit and the original IDI delay model. Keep the source names of the file.
An asterisk is supported at the end of a pointing prefix.

```python
from doppio.astrometry import read_idi, solve_carrier, inverse

fields = read_idi("example.fits", carrier="P01", calibrator="CAL", hand="R",
                  linear=True, context=ctx, near_field={"P*": "probe"})
line = fields["P01"]
track = solve_carrier(line, [16], reference="AA", max_gap_s=75,
                      max_rate_hz=0.002, delay_s=delays, ionosphere_rad=iono)
fit = inverse(track, fields["CAL"], check=fields["CHECK"], delay_sigma_ns=1.,
              initial_mas=(0., 0.), carrier_direction=line.direction)
print(fit.offset_mas, fit.covariance_mas2, fit.check_mas)
```

The reader evaluates the difference between Doppio and the correlator per
station at each epoch. Taking second minus first cancels a common model
error. Feed rotation is removed separately for each baseline. The fit uses
the file's tangent-plane projections. Check those for a near-field target,
especially for a large separation or short range. This gives a local
relative angle, not an orbit fit. Use the same station order and UTC origin
throughout. Each pointing has its own geometry. Do not silently join phase
centers with different model errors.

## What must be known independently

- The channel is known in advance. The line stays inside the selected
  channels, with a common phase across that narrow interval after applying
  the model. The input weights must be inverse variances **per quadrature**.
  Normalize fractional correlator weights with line-free noise first.
  Rows with zero weight stay flagged. The detection threshold is for the
  selected channel or coherent sum. It does not account for a frequency
  search.
- A single line gives no group delay. Supply station delays in seconds
  (positive for late arrival) and ionospheric **phase** in radians at the
  line frequency, as constants or arrays of shape (epochs, stations).
  They default to zero residual. Phase from path delay scales with
  frequency. Plasma phase varies inversely with frequency. A residual
  station delay is fitted on the continuum with a Gaussian prior in ns,
  centered on zero. A zero prior holds those delays fixed.
- The initial residual phase of each station relative to the reference
  must lie within half a turn, also after a gap. Otherwise a missed turn
  becomes a different delay alias on another frequency. The rate bound in
  cycles/s must be justified externally. Gaps that admit half a turn
  including four measurement errors, or exceed the time limit, are
  flagged. No extrapolation. The slope of each accepted interval is
  `track.rate` in rad/s. The same piecewise linear phase model is used
  for transfer. A phase excursion between samples is unobservable.
- `inverse` fits a compact source on a known fringe lobe, starting at
  `initial_mas` (spacecraft east and north). Check alternative lobes
  independently. Formal covariance includes the delay prior and the
  line phase noise shared across visits. Differential wet delay, electron
  content, structure, orbit and catalog errors are **additional**.
  `check_mas` is the independently fitted check offset minus the fitted
  calibrator offset. Use a distinct check direction at a
  comparable separation. In Python, supply `carrier_direction` to check
  for reuse of the carrier as well as the calibrator. A single check
  cannot determine every systematic. Use `track.transfer(fields["CAL"])`
  to inspect or model the calibrated visibilities.

## Reproducible checks

Run `pytest -s crates/doppio-py/tests/test_astrometry.py` on the built
wheel with Astropy. In one IDI file, 40 calibrator scans at 3 sigma each
gave zero calibrated target visibilities in the ordinary direction.
Referencing to the 50 sigma line in 10 s integrations gave 19.27 sigma
over 360 continuum rows. For (+0.34, -0.26) mas put in, the result was
(+0.355, -0.213) mas. Across 300 noise realizations with station slopes
and a dispersive term, rms errors divided by their formal errors were
1.12 east and 1.13 north. The fit is mildly optimistic in that test.
A separate Rust test, `fits_idi_rereferenced_to_doppios_model`, checks
the model sign on a quasar and two pointings on a moving orbiter.
