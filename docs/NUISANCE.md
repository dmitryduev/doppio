# Position with residual station delays

Use this local fit after phase transfer, with a known point-like check source first.
The model estimates one east and north offset, one positive flux, and constant
zenith wet delay and vertical total electron content corrections at every
station. The station priors supply information even when a narrow band or small
elevation range cannot separate the two delays.

```python
from doppio.nuisance import fit_position

calibrated = track.transfer(check)
fit = fit_position(
    calibrated,
    reference_elevation=track.elevations(check),
    reference_frequency_hz=line_hz,
    zenith_sigma_ps=25.0,
    tec_sigma=0.4,
    initial_mas=(0.0, 0.0),
)
print(fit.offset_mas, fit.sigma_mas, fit.chi2 / fit.dof)
print(dict(zip(check.stations, zip(fit.zenith_ps, fit.tec))))
```

Choose the two prior widths from independent knowledge of the *residual*
atmosphere after the correlator and any earlier corrections. The numbers above
are illustrative. Each width may be one positive finite number for the array
or a vector in station order. A TEC unit is 10¹⁶ electrons per square meter.
To fit a field calibrated at each channel's own frequency, omit
`reference_frequency_hz`. Use `reference_elevation=None` only for visibilities
that still include the full atmospheric terms. Rows with zero weight do not
contribute. All retained station elevations must be above the horizon.

For station elevation e, the wet path scales as 1/sin(e). The plasma path
maps through a thin shell 450 km above a spherical Earth. The wet phase is
−2π f times wet delay, and the plasma phase is +2π (40.3×10¹⁶/c) TEC / f.
The fit subtracts the reference at the corresponding elevations. A phase
transferred from frequency f₀ is multiplied by f/f₀, so its plasma term
scales as f/f₀². Each baseline takes station b minus station a. The sky term
is −2π f times u east + v north, with uv coordinates in seconds and sky
offsets in radians.

The fit uses the real and imaginary samples directly, including weak
individual samples. A positive common flux is estimated at each step.
The returned covariance inverts the joint local information matrix with
the prior precision included. Parameter order is east, north in mas, all
delays in ps, then all vertical TECs. The cost includes the squared prior
residuals. With independent quadrature weights the nominal degrees of
freedom are twice the number of weighted complex samples minus three.

Start within the right fringe lobe. The local covariance excludes competing
lobes, source structure, time-varying screens, errors shared by transferred
calibration samples and an incorrect prior. Inspect the posterior widths
against the priors before interpreting an individual station. A posterior
that reproduces its prior provides little new information. Compare the check
source with its independent position and repeat with plausible wider priors
before quoting a target uncertainty.

## Known limits

- The recipe above, run after a carrier (line) transfer, has no station delay term. With
  continuum bands on one side of the line and residual station delays of 1 ns, the 95 % ellipse
  covered the truth in 6 % of simulated runs while chi-square per degree of freedom stayed at 1.0,
  so the fit does not flag it. Until a delay term exists, use the recipe only when residual delays
  are known to be well under 1 ns or the bands straddle the line.
- After that transfer `offset_mas` is the apparent offset of the continuum source.
  `inverse().offset_mas` is the spacecraft offset and has the opposite sign; `initial_mas` differs
  in the same way.
- The fit can settle in a wrong minimum as the wet delay grows. With correct priors the 95 %
  ellipse covered the truth in 93.5 % of simulated runs at 0.8 cm of wet delay and 78 % at 5 cm;
  with priors three times too tight, in 30 to 59 %.

## Verification

Run `pytest -s crates/doppio-py/tests/test_nuisance.py` with the built package.
In 120 simulated observations of a fixed check source with independent
atmospheres and receiver noise, the whitened east and north errors had rms
1.01 and 1.05. Fixing both atmospheric corrections effectively to zero gave
4.08 and 3.34 times the quoted marginal errors. Separate injections exercise
a scaled reference line, reversed baselines, masks and absolute atmospheric
delays. These tests assess the stated model on simulated data.
