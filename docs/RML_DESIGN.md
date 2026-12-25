# A regularized estimate of the sky

## Decision

Fit **calibrated complex visibilities** on the existing tangent-plane grid.
Keep the unaltered phases by default. The spacecraft use case values position
relative to a calibrator. Under a translation the geometric phase is a
difference of antenna phases. Those phases cancel in a closure, so the
absolute shift cannot be recovered from closures alone. The method of
[Chael et al. (2018)](https://arxiv.org/abs/1803.07088) is attractive for
poorly calibrated arrays but loses exactly this information. Phase
self-calibration remains a separate, explicit choice. The visibility-domain
position fit and its errors remain the astrometric measurement.

## Model

Use one nonnegative brightness `x` in Jy/pixel for Stokes I, and the existing
Fourier operator `A`. For complex data `V`, minimize

```text
  1/2 sum_j w_j |(A x)_j - V_j|²
  + lambda sum_p x_p
  + gamma/2 sum_{p~q} (x_p - x_q)² .
```

Normalize the imaging weights to sum to one. Natural inverse-variance
weights give a rescaled Gaussian negative log likelihood. Uniform or robust
weighting changes the data term. Count each horizontal or vertical neighbor
pair once, without wrapping. This combines sparsity and total squared
variation as studied by [Kuramochi et al. (2018)](https://arxiv.org/abs/1802.05783).
Sparsity suits a compact carrier. The smoothness term helps with extended
emission and can be turned off for a point source. Compared with total
variation it gives a simple differentiable term, at the cost of smoothing
sharp edges. Positivity excludes signed polarization images.

`lambda` is in Jy and shrinks the recovered flux. `gamma` is dimensionless.
By default `lambda` is the height that noise alone exceeds in 0.1% of maps, or
1% of the dirty peak if that is larger, and `gamma` is zero. A pixel stays empty
while its gradient is below `lambda`, so noise alone gives an empty model. With
the default `lambda` the pixels found are then fitted again at `lambda = 0`,
which removes the shrinkage. Tune on held-out visibilities and inspect residuals. The
weights, pixel scale, source morphology and SNR affect the choice. There is
no claim of super-resolution or calibrated pixel errors.

## Solver and checks

Use accelerated proximal gradient with backtracking
([Beck & Teboulle, 2009](https://doi.org/10.1137/080716542)). The gradient
is a weighted adjoint of the visibility residual plus a graph Laplacian.
Use up to eight greedy single-pixel updates before extrapolating. With
the chosen normalization, a pixel with `d` neighbors has diagonal
curvature `1 + d gamma`, so its constrained line minimum is available
in closed form. Choose the move with the greatest decrease and charge
these steps to the iteration cap. This avoids activating thousands of
positive sidelobes on the first dense step. During subsequent iterations
use [gradient restart](https://arxiv.org/abs/1204.3982) when the
extrapolation points uphill. The proximal step subtracts `step × lambda` and clips to zero. No dense
Fourier or normal matrix is needed. Reuse the forward/adjoint plan on CPU
and CUDA. Report both objective values, penalties and iteration count.
Keep the model, the actual residual image and the same restoration convention
as CLEAN to compare the two algorithms.

Test direct transforms independently of gridding, compare the gradient
with finite differences, and check recovered flux, location and residuals
of injected compact and extended emission. Compare both transforms on a
GPU against the CPU reference. Inspect original and restored maps side by
side on public data. A smaller penalized objective alone cannot establish
scientific accuracy.
