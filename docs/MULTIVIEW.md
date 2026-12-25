# MultiView phase transfer

Use three or more compact calibrators around a target to measure a local phase
gradient across the sky. The input visibilities must share a frequency grid,
station order, UTC origin and hand. Put each calibrator at its known phase
center and remove any known structure. A position error on a calibrator
looks like a real sky gradient.

```python
from doppio.multiview import transfer

corrected = transfer(
    target, [east, west, north, south], reference="B",
    max_gap_s=65.0, max_rate_hz=0.004, max_gradient_rad_per_rad=40.0,
)
print((corrected.weight > 0).sum(), "usable visibility samples")
```

Choose the bounds from independent information about the residual rate and
spatial gradient of each station relative to the reference. The example allows
0.004 cycles per second and 40 radians of phase per radian on the tangent
plane. Tighter bounds cannot rescue an ambiguous observation if the physical
phase actually moved faster. The method assumes the calibrator phases are
already stable enough that the bounds hold.

The solver works per channel. It requires an array connected to the named
reference by detections at or above `min_snr` (default 7) in each calibrator
integration. It checks closure and interpolates station phases in time on the
short arc between samples. An exact epoch needs no interpolation. A possible
half turn after allowing for measurement noise, a missing bracket, an
inconsistent closure or an excessive gap leaves the affected samples flagged.
Pre-average a weak continuum only where time and frequency smearing permit it.

The sky coordinates use a gnomonic projection centered on the target. The
calibrators must surround it. Each station and channel uses one affine
least-squares fit across all directions. A possible half turn across the field
fails the spatial check. With more than three sources, the solver also tests
the residuals of the plane. It removes the difference of the fitted station
intercepts from each target baseline. It never uses the target's own phase
to adjust the screen.

Zero weights mark rejected samples. The remaining weights describe receiver
noise alone. Reusing the same calibrator solution across baselines and times
correlates their errors. Test a check source with the same calibrators and
inspect the retained geometry before inferring an astrometric uncertainty.

## Known limits

The reported error is thermal only. With a quadratic or a turbulent atmosphere across the
calibrators, the 95 % ellipse covered the truth in 22 % and 52 % of simulated runs.

## Verification

Run `pytest -s crates/doppio-py/tests/test_multiview.py` with the built package.
The three-source test crosses the RA meridian and the phase branch cut while
preserving a target signal to numerical precision. Twenty noisy four-source
trials give a residual phase rms of 0.0031 radians. Additional tests cover
out-of-field directions, nonclosing phases, a disconnected channel, reordered
rows and unsafe temporal and spatial interpolation.
