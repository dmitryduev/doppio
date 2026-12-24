# Imaging beyond the dirty map

View the maps and the fit in [crema](../crates/doppio-tui/README.md#images-and-positions)
or a [local MCP App](IMAGE_VIEWER.md).

Start with calibrated visibilities of a single field. Check the [dirty image,
beam and warnings](CLI.md#image) first. Use enough pixels to cover the emission
and several pixels across the beam. A small field can leave sidelobes of
off-map sources. A coarse grid can split one source into several components.

```sh
doppio image cal.uvf --npix 512 --cell 0.05 --deconvolve clean --iterations 500 \
  --threshold 0.003 -o restored.fits --model-output model.fits \
  --residual-output residual.fits --beam-output psf.fits --json
```

```python
import doppio

im = doppio.image("cal.uvf", npix=512, cell_mas=0.05,
                  deconvolve="clean", iterations=500, threshold=0.003)
print(im.summary["reconstruction"])
im.write_fits("model.fits", plane="model")
```

| Plane | Units | Meaning |
| --- | --- | --- |
| `image` | Jy/beam | Model convolved with the fitted, peak-one Gaussian plus the residual |
| `beam` | peak one | Sampling response including sidelobes |
| `model` | Jy/pixel | Unconvolved sky estimate on the output grid |
| `residual` | Jy/dirty beam | Weighted image of what the model left unexplained |

Restoration requires a resolved main lobe. The residual is added with its
original normalization. Beam areas can differ, so measure flux from the
model and check for remaining emission in the residual before interpreting
a sum over the restored map. The whole-map rms includes sources.
`residual_rms_jy_per_beam` uses the residual median absolute deviation
scaled to Gaussian rms. Both differ from the thermal estimate from the
weights. Inspect the residual and the iteration count to see whether to run
longer or adjust the stopping level. For astrometry use [position](CLI.md#position)
on the phase-referenced visibilities. A restored peak can depend on the grid,
the algorithm and the beam.

## CLEAN

[Högbom CLEAN](https://casa.nrao.edu/Memos/s98book.pdf#page=178) subtracts
10% of the largest absolute residual, with its sign, times the dirty beam.
The beam spans every possible separation of two image pixels with the
original weighting. A point on one edge has the correct sidelobes on the
opposite edge. This uses more memory than a cropped or circular PSF.

The search covers the whole field. The default cap is 200 updates. Set
`--threshold` in Jy/beam to stop at a known noise floor. By default the
cutoff starts at four times the whole-map robust rms and is re-estimated
from the residual when crossed. Sidelobes and extended emission can bias
this estimate. A source-free field can also have noise peaks above it.

## Phase-only self-calibration

Use `--self-cal` or `self_cal=True` with deconvolution for high signal-to-noise
data with a credible initial sky model and slowly varying station phases.
Doppio images twice. It predicts the complex visibility of the first
unconvolved model, solves a unit complex gain per antenna and scan, removes
the gains from a copy of the data, and images that copy with the same
settings. The iteration count and model describe the second pass.
The original data are unchanged.

For baseline `ab`, the fitted visibility is `g_a conj(g_b) M_ab` with model
`M_ab`. Doppio cycles over antennas, replacing each gain by the unit phasor
of `sum_b weight_ab V_ab conj(M_ab) g_b`, the least-squares update with all
other gains fixed. The weights are the data weights. Every scan needs a
connected graph with two or more neighbors per antenna. File input uses the
usual scan boundaries. With arrays specify `antenna1`, `antenna2` and
`scan`. All frequencies in a scan share a phase. The phases of the gains
in radians relative to the lowest numbered antenna are in
`reconstruction.phases` in JSON.

[Self-calibration](https://casa.nrao.edu/aips2_docs/gettingresults/gettingresults/node3.html)
can fit noise, absorb source structure and shift the apparent position.
Compare images and residuals before and after. Avoid it on a faint target,
on incoherent scans and whenever the position relative to a calibrator is
the measurement. A self-calibrated FITS file retains the input tangent point
as a coordinate convention and warns in HISTORY about the loss of registration.

## Regularized maximum likelihood

```sh
doppio image cal.uvf --deconvolve rml --iterations 300 --regularization 0.01 \
  --smoothness 0.001 --model-output model.fits --residual-output residual.fits \
  -o restored.fits --json
```

```python
im = doppio.image("cal.uvf", deconvolve="rml", iterations=300,
                  regularization=0.01, smoothness=0.001)
print(im.summary["reconstruction"]["rml"])
```

Use RML on total intensity (Stokes I). It fits nonnegative pixels directly to
complex visibilities, with penalties for total flux and for differences between
neighboring pixels. Natural weighting gives the Gaussian likelihood for independent
data with the recorded variances. The [design note](RML_DESIGN.md) gives the
objective, references, assumptions and tests. For reconstructions the repeated
transforms use a gridded NUFFT unless you request `--method direct`.

* Raise `--regularization` for fewer faint components, at the cost of reducing
  the recovered flux. The default is 1% of the absolute dirty peak in Jy.
* Keep `--smoothness` at its default of zero for compact sources. Increase
  it to prefer smoother extended emission. On an array without short baselines
  a smooth halo can carry substantial flux while leaving a small residual.
  Check how the model changes with both penalties. The smoothness penalty
  at an isolated interior point of flux S is `2 × smoothness × S²`. When this
  rivals the sparsity cost `regularization × S`, broadening a point can
  decrease the objective even on noiseless data.
* The cap is 200 iterations by default, including up to eight single-pixel
  updates to initialize the model. The final unit-step projected gradient
  is reported as `reconstruction.rml.projected_gradient`, relative to the
  model norm for a nonzero model. The convergence tolerance is 1e-7 for a
  double-precision transform and 1e-5 for a single-precision grid. Check
  `reconstruction.converged` before trusting the result.
  Inspect the objective, model flux and residual and try increasing the cap
  to see whether the result is stable. CLEAN's `--threshold` applies only
  to CLEAN.

## Public data check

[MOJAVE](https://www.cv.nrao.edu/MOJAVE/) BL Lac, 2019-06-13, has both
calibrated UVFITS and a restored map with a component table. Here are results
for the same 44,344 Stokes I samples and natural weighting in each run.
For the comparison take the central 256 × 256 pixels at 0.1 mas/pixel.
Align on the FITS reference pixels (columns and rows numbered from one,
512 and 513 in the survey map). No shift was fitted. The last column is
the Pearson correlation of the two flattened arrays.

| Map | Peak (Jy/beam) | Model flux (Jy) | Correlation with survey |
| --- | ---: | ---: | ---: |
| MOJAVE | 1.44115 | 1.93269 | 1 |
| Dirty | 1.46484 | — | 0.53766 |
| CLEAN | 1.45178 | 1.91416 | 0.99924 |
| CLEAN with phase self-calibration | 1.45268 | 1.91025 | 0.99924 |
| RML | 1.44792 | 1.94430 | 0.99930 |

```sh
file=2200+420.u.2019_06_13.uvf
doppio image "$file" --npix 256 --cell 0.1 -o dirty.fits
doppio image "$file" --npix 256 --cell 0.1 --deconvolve clean --iterations 1000 --threshold 0.003 -o clean.fits
doppio image "$file" --npix 256 --cell 0.1 --deconvolve clean --iterations 1000 --threshold 0.003 --self-cal -o self.fits
doppio image "$file" --npix 256 --cell 0.1 --deconvolve rml --iterations 1600 --regularization 0.002 --smoothness 0.001 -o rml.fits
```

CLEAN reached the 3 mJy/beam cutoff in 295 iterations. RML converged in
1,217 updates, reducing the objective from 1.10515 to 0.00512. The fitted restoring
beams differ slightly from the survey beam. The bright core dominates the
correlation, so this comparison cannot establish the fidelity of faint jet
structure. Check the residuals before interpreting that emission.


### Check on an injected sky

Replacing the same UVFITS parallel hands with three point sources of 1.4,
0.45 and 0.12 Jy isolates the effects of the reconstruction. The sources
are at east and north offsets (9, −6), (−14, 13) and (−3, −18) in pixels
of 0.2 mas on a 128 × 128 grid. With 0.0001 Jy sparsity and the default
zero smoothness, RML converged to 1.96967 Jy in 16 updates. At 0.002 Jy
sparsity and zero smoothness, it converged to 1.96333 Jy in 12 updates.

For the latter case adding 0.001 smoothness raised the inferred flux to
2.56147 Jy even though the projected gradient dropped below 1e-7. A smooth
model spread emission over many pixels. On these baselines that model
has a smaller penalized objective than the injected sky. Convergence alone
cannot distinguish a physical extended component from this effect.
