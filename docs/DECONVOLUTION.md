# Imaging beyond the dirty map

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
