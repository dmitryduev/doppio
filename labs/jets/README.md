# jets: thirty years of the BL Lac jet from MOJAVE visibilities

An image of BL Lac (2200+420) for each of the 263 MOJAVE 15 GHz VLBA epochs (1995-04-07 to
2026-07-19), made from the public calibrated visibilities with a small differentiable imaging code
(PyTorch, direct Fourier transform, regularized maximum likelihood), checked against MOJAVE's own
CLEAN maps, with an ensemble uncertainty per epoch, and two films.

Everything quoted below comes from one run on an Apple M4 Max (64 GB), torch 2.15, **MPS (float32)**
for the forward model, the fits, the restoring and the CLEAN-component chi-squared; the phase
matrices are formed on the CPU in float64.

## Run

```sh
uv venv .venv && uv pip install --python .venv/bin/python torch numpy astropy matplotlib wandb
P=".venv/bin/python -I"
$P fetch.py                 # 526 files, 1.5 GB into data/ (sequential, 0.3 s pause)
$P jets.py                  # self-check of the forward model
$P conventions.py           # sign / orientation check against CLEAN components
$P run_all.py tune          # regularizer weights by cross-validation (5 min)   -> out/lambda.json
$P run_all.py run           # all epochs + ensembles + comparison (22 min)      -> out/epochs/, out/results.csv
$P synth.py                 # synthetic test of the uncertainty                 -> out/synthetic.json
$P synth_knots.py 2012_03_04            # second synthetic test: core + two faint knots -> out/synthetic_knots_*.json
$P synth_knots.py 2012_03_04 0.004 0.4  # the same with station gain errors (0.4 %, 0.4 deg per scan); also 2019_08_15
$P movies.py validation     # out/validation.png, out/worst5.png, out/validation.json
$P movies.py jet            # out/bllac_1995_2026.mp4
$P movies.py sheet          # out/contact_sheet.png
$P movies.py forming 2016_06_03   # out/image_forming.mp4
```

Weights & Biases is used offline only (`wandb/`, seven runs: all epochs, one step per epoch; the
synthetic test; the five runs of the second synthetic test). Nothing is synced. `data/`, `out/`, `wandb/`, `.venv/` are not committed.
Downloaded files are only parsed with astropy.

Files: `jets.py` (reader, forward model, imager, restoring, comparison), `run_all.py`, `synth.py`,
`synth_knots.py`, `movies.py`, `conventions.py`, `fetch.py`.

An independent check of this work (conventions, flux and noise, leakage, uncertainty, films) was
made afterward; what it found and changed is in "Independent check" below, and the sections
"Synthetic test" and "Films" are updated accordingly.

## Conventions

- UVFITS random groups: u, v in seconds, multiplied by the frequency of each IF (`CRVAL(FREQ)` +
  `IF FREQ` from the FQ table); no conjugation; weight <= 0 means flagged.
- Stokes I = (RR + LL)/2 with weight 4/(1/w_RR + 1/w_LL); if one hand is flagged the other is used
  alone (pseudo-I). Eleven files between 1995 and 2001 carry a single parallel hand (LL in ten, RR
  in one), used as is.
- V(u, v) = sum over pixels of I exp(**+**2 pi i (u l + v m)), l toward east, m toward north.
- Images are stored FITS-like (row index increases to the north, column index to the west) and
  shown with north up, east **left**.
- Check (`conventions.py`, epoch 2006-04-05, weights as stored): the MOJAVE CLEAN components give
  chi2/(2K) = 1.17 with this convention, 41.97 rotated by 180 degrees, 8.18 mirrored east-west,
  40.60 mirrored north-south. The jet runs south from the core in every frame.
- The visibilities are self-calibrated by MOJAVE, so complex visibilities are fitted directly; no
  closure quantities are used and no gains are solved for.

## Method

- **Grid**: 100 x 192 pixels of 0.1 mas (east +5.9 to west -4.0, south -16.0 to north +3.1 mas),
  one pixel center exactly on the phase center, where MOJAVE's self-calibration puts the core.
  Chosen from the data (longest baseline 440 Mlambda, fringe spacing 0.47 mas) and from the
  published maps: pixels above 6 sigma in at least 10 % of the CLEAN maps lie within
  east 4.2, west -3.1, south -11.9, north 1.8 mas; the net CLEAN-component flux outside our window
  is -0.06 % of the total in the median (5-95 %: -0.5 to +1.2 %, at most 3.8 %).
  A 0.2 mas pixel was run first for all epochs and is too coarse: 54 epochs with chi2 > 2
  instead of 24, median flux ratio 1.056 instead of 1.010 (that run also had lam_l1 = 1);
  it was discarded.
- **Forward model**: direct Fourier transform, separable: `T = A @ I^T`, then a row-wise product
  with `B` (cos and sin parts; real arithmetic, no N_vis x N_pix matrix). Agrees with a brute-force
  complex DFT to 1e-7 (`jets.py`).
- **Pixel response**: not included; the model is a comb of point sources, as CLEAN components are.
  It matters at this pixel size (a 0.1 mas top hat multiplies the longest baselines by 0.93), and
  with it the fit is slightly worse (chi2 1.167 -> 1.227 for 2006-04-05, 1.227 -> 1.235 for
  1999-07-24, 1.167 -> 1.174 for 2016-06-03): the core is more compact than a pixel.
- **Imaging**: minimize chi2/(2K) + lam_l1 * sum(I)/F0 + lam_tsv * TSV(I/F0), with I = theta^2
  (positive by construction), L-BFGS, 200 iterations from the clipped dirty image.
  F0 = median amplitude on the shortest 3 % of baselines. (I = exp(theta) was tried first: it does
  not converge at this dynamic range.)
- **Noise**: sigma^2 = s2 / weight, with s2 per epoch from differences of visibilities adjacent in
  time on the same baseline and IF (model independent). s2: median 1.08, 5-95 % 0.41-1.73,
  range 0.22-2.95; within 0.8-1.25 in 168 epochs, below in 26, above in 69. So the stored weights
  are 1/sigma^2 only to within a factor of a few; all chi-squared values below use the rescaled ones.
- **Regularizer weights**: 4-fold cross-validation over whole scans on three epochs (1999-07-24,
  2009-12-17, 2019-06-13), grid lam_l1 in {0.1..3}, lam_tsv in {0.01..3}; rule: the most
  regularized pair whose pooled held-out chi-squared is within 1 % of the best. Result
  **lam_l1 = 3, lam_tsv = 0.03**, used for every epoch.
- **Ensemble** (per epoch): 10 members, block bootstrap of the visibilities (blocks = baseline x
  scan, Poisson multiplicities) and regularizer weights spread by +-1 dex, warm-started from the
  main image, 50 iterations; pixel-wise mean and standard deviation, in model pixels and after
  restoring with the common beam.

## Proof: against the MOJAVE CLEAN maps (263 of 263 epochs imaged)

Our model is convolved with the restoring beam of the epoch (FITS header) and compared with the
CLEAN map on the same 0.1 mas grid over the whole window. The CLEAN maps enter nowhere else
(only the window was chosen with them, once, for all epochs).

| quantity | median | 5-95 % | min | max |
|---|---|---|---|---|
| normalized cross-correlation, whole window | 1.0000 | 0.9999-1.0000 | 0.9993 | 1.0000 |
| same, core excluded (r > 1.5 mas) | 0.9997 | 0.9968-0.9999 | 0.9599 | 1.0000 |
| total flux, ours / CLEAN components | 1.010 | 0.988-1.047 | 0.961 | 1.114 |
| peak, ours / CLEAN (same beam) | 0.9982 | 0.9962-0.9995 | 0.9891 | 1.0003 |
| reduced chi2, ours | 1.26 | 1.11-2.52 | 1.02 | 441.8 |
| reduced chi2, all CLEAN components (102 mas map) | 1.12 | 1.05-1.97 | 0.95 | 485.0 |
| reduced chi2, CLEAN components inside our window | 1.32 | 1.11-3.06 | 1.05 | 484.1 |

Our chi-squared is lower than that of the CLEAN components restricted to the same window in 207
epochs; it is 8 % higher (median) than that of all CLEAN components, which include negative ones
(median -0.07 Jy per epoch) and components all over a 102 mas field. chi2 > 2: 24 epochs (ours),
13 (all CLEAN), 33 (CLEAN in window).

Worst five by cross-correlation (`out/worst5.png`): 1998-03-07 (0.9993; weights wrong by 1/0.36,
ripples over the whole CLEAN map), 2014-06-30 (0.9996, jet 0.960; 5112 visibilities in 4 scans;
chi2 4.4, CLEAN puts 0.17 Jy outside our window and -0.32 Jy in negative components),
2003-02-21 (0.9998; faintest state, flux ratio 0.961), 2014-02-08 (0.9998; 3688 visibilities),
2013-08-20 (0.9999). The differences are noise-level blobs and structure within about 1 mas
of the core at up to 2 % of the peak. Two epochs fit badly in absolute terms: 2023-02-04
(chi2 15.4; CLEAN reaches 1.9 only with -0.11 Jy of negative components within 1 mas of the core,
its positive components alone give 57.5) and 2024-01-28 (chi2 442, CLEAN 485: outlying visibilities).

## Synthetic test of the uncertainty

Seven Gaussian components (3.73 Jy; visibilities computed analytically, not on our grid) through
the (u, v) coverage and noise of 2006-04-05, five noise realizations, same pipeline, weights
handed over wrong by a factor 1.7 on purpose. Recovered: weight factor 1.64-1.74, chi2 1.01-1.04,
flux 3.65 Jy (2 % low: the l1 bias), cross-correlation with the truth 0.99998 or better.

Fraction of pixels with the truth within 1 and 2 sigma (Gaussian: 0.683, 0.954); mean and range
over the five realizations:

| domain, pixels, sigma | 1 sigma | 2 sigma | sigma too small by |
|---|---|---|---|
| restored 0.75 mas, on source (truth > 5 x thermal), ensemble std | 0.66 (0.60-0.72) | 0.92 (0.90-0.94) | x1.03 (68 %), x1.21 (95 %) |
| same, ensemble std (+) thermal noise | 0.72 (0.67-0.76) | 0.96 (0.95-0.97) | x0.94, x0.97 |
| restored, all pixels, ensemble std | 0.47 (0.19-0.62) | 0.69 (0.63-0.72) | x1.8, x8.3 |
| restored, all pixels, ensemble std (+) thermal noise | 0.84 (0.82-0.86) | 0.96 (0.95-0.97) | x0.43, x0.97 |
| model pixels (0.1 mas), on source, ensemble std | 0.11 (0.08-0.16) | 0.22 (0.15-0.28) | x14, x600 |

So: on the source and at the resolution of the films the ensemble is about right, with tails 20 %
too thin; off the source it is over-confident by a factor of about 2 (1 sigma) to 8 (2 sigma)
unless the thermal noise of the map is added in quadrature, which is what the films show; at the
scale of single 0.1 mas pixels it is over-confident by more than an order of magnitude and should
not be used. With a +-0.5 dex spread of the regularizer weights (first attempt, 0.2 mas grid)
the on-source coverage was 0.46-0.50 at 1 sigma; the spread was widened to +-1 dex after that.
The test has thermal noise only: no gain errors.

### Second test (independent check): a core and two faint knots, another epoch, gain errors

`synth_knots.py`: a 3.0 Jy core (0.2 mas FWHM, 0.02 / -0.03 mas off the pixel grid), a 30 mJy knot
(0.6 mas FWHM) 3 mas south and an 8 mJy knot (1.0 mas) 7 mas south (18 and 2.9 mJy/beam at the
film beam), through the coverage and noise of 2012-03-04 (52 342 visibilities) and of 2019-08-15
(6 542), eight noise realizations each; with thermal noise only, and with station gain errors drawn
per scan: 0.4 % and 0.4 deg rms, which bring chi2 to 1.21-1.29 on the coverage of 2012-03-04 (the
real data of that epoch give 1.20) and to 2.1-2.7 on that of 2019-08-15 (real: 1.78), and 1 %, 1 deg.
Fraction of on-source pixels (truth > 5 x thermal noise, film beam) with the truth within 1 / 2 sigma:

| test | chi2 | ensemble std | std (+) thermal (film before) | 1.5 std (+) 5 thermal (film now) | flux recovered, 30 mJy and 8 mJy knot |
|---|---|---|---|---|---|
| 2012-03-04, thermal noise only | 1.00-1.01 | 0.39 / 0.84 | 0.51 / 0.92 | 0.97 / 1.00 | 0.78, 0.41 |
| 2019-08-15, thermal noise only | 0.96-1.01 | 0.48 / 0.86 | 0.71 / 0.97 | 1.00 / 1.00 | 0.95, 0.74 |
| 2012-03-04, gains 0.4 %, 0.4 deg | 1.21-1.29 | 0.36 / 0.64 | 0.42 / 0.70 | 0.70 / 0.96 | 0.69, 0.36 |
| 2019-08-15, gains 0.4 %, 0.4 deg | 2.06-2.67 | 0.38 / 0.66 | 0.45 / 0.74 | 0.80 / 0.96 | 0.90, 1.13 |
| 2012-03-04, gains 1 %, 1 deg | 2.16-2.65 | 0.33 / 0.55 | 0.37 / 0.59 | 0.59 / 0.86 | 0.65, 0.65 |

So the uncertainty first shown in the film (ensemble std (+) thermal noise) was over-confident on
faint structure. With thermal noise only it is fine on the core (0.77 / 0.99) but not on the knots
(0.34-0.43 / 0.82-0.92 for 2012-03-04); with gain errors of the size the real chi-squared suggests,
sigma is too small on source by x1.8-1.9 (68 %) and x2.3-3.3 (95 %). The main error on a faint knot
is not scatter but bias: the l1 term removes up to 64 % of its flux, and the ensemble does not see
that. The films therefore use

    sigma^2 = (1.5 x ensemble std)^2 + (5 x thermal noise)^2.

On the grid {1, 1.5, 2, 3} x {1, 2, 3, 5, 8} the pairs that reach 0.683 / 0.954 in both tests with
0.4 % gain errors are (1.5, 5), (2, 5), (3, 5) and those with 8; (1.5, 5) was taken. It is
conservative when the noise is purely thermal (0.97 / 1.00) and still too small (0.59 / 0.86) when
the calibration errors are as large as in the worst epochs (chi2 > 2 in 24 of 263). The gain model
is a stand-in for whatever keeps the real chi2 above 1, not a measurement of it.

Real data, where the truth is known to be zero: in the parts of the window without source (north
of +2 mas, and the east and west margins above -6 mas; 49 film beams per epoch, all epochs) the
map value is within 1 / 2 sigma in 0.855 / 0.967 of the pixels with the first sigma, but 0.89 % are
above 3 sigma and 0.08 % above 5; with the recalibrated sigma 0.982 / 0.999, and 0.02 % above 3.

## Throughput

All 263 epochs with ensembles and the comparison: **22.3 min** wall (1339 s), 11.8 epochs per minute,
**1.06e11 visibility x pixel products per second** (forward + backward evaluations, ensemble members
counted, over wall time including I/O). Per epoch on average: 35 576 visibilities x 19 200 pixels x
785 evaluations (about 220 for the main fit, 10 x 56 for the ensemble); 4.3 s median imaging time.
The whole source is 1.4e14 such products; cost scales linearly in epochs, pixels, members.
The optimizer's own bookkeeping (torch L-BFGS on MPS) is about 60 % of the time of the main fit
(measured on one epoch of 52 616 visibilities: 3.4 s, of which 1.45 s are the 216 evaluations).

## Films

- `out/bllac_1995_2026.mp4` (1920x1080, 56 s): 7 days per frame at 30 fps (1 s = 0.57 yr), frames
  between epochs linearly interpolated; frames more than 60 days from any epoch (89 of 1633) are
  dimmed and labeled (the count was confirmed independently). Frames are registered on the core (northernmost local maximum above 10 % of
  the peak): this moves one epoch, 1996-02-28, whose MOJAVE map is centered on a jet knot, by
  (-0.2, -1.5) mas. Ensemble mean restored with one circular beam of 0.75 mas (median of
  sqrt(bmaj x bmin) of the MOJAVE beams). One color scale: logarithmic from 0.43 mJy/beam (median
  over epochs of the 99th percentile of the pixels north of +2 mas) to 12.0 Jy/beam (highest peak).
  Right panel: signal-to-noise = mean / sqrt((1.5 x ensemble std)^2 + (5 x thermal noise)^2), the
  recalibrated sigma of the second synthetic test; the factors are written on the panel.
  Left panel: the ensemble mean, drawn where that signal-to-noise exceeds 3 and fading linearly to
  nothing at 2. Before this, blobs that the data do not support flashed in single epochs (up to
  28 mJy/beam at 3.3 mas east, 8.1 mas south in 2014-06-30, an epoch of 4 scans, where MOJAVE's
  CLEAN components give 2 mJy/beam; color floor 0.43). With the fade, off-source pixels above 3 sigma remain in 3 epochs
  (2012-11-21, 2012-11-28, 2014-06-30; 0.2-0.4 mas^2 each). The price: of the area where the CLEAN
  components, at the same beam, exceed the same level, 9 % is hidden in the median epoch (38 % at
  the 95th percentile of epochs, 66 % in 2024-01-28), so the faint end of the jet comes and goes
  with the quality of the epoch. The color scale is unchanged and fixed.
  Changes between neighboring epochs, ours against the CLEAN components at the film beam, outside
  1.5 mas: the two difference maps correlate at 0.984 in the median (5th percentile 0.82, worst
  0.55 for 2023-12-15 to 2024-01-28).
  Scale bar: z = 0.0686 (Vermeulen et al. 1995, ApJ, 452, L5), H0 = 71, Om = 0.27, flat:
  1 mas = 1.30 pc projected.
- `out/image_forming.mp4` (20 s): epoch 2016-06-03 (101 305 visibilities, 11 scans over 23 h),
  data revealed in time order in 100 steps. Each frame is fitted to the visibilities recorded up to
  its time and to nothing else: the weight rescale, the flux scale F0 and the starting floor are
  computed from those visibilities too (in the first version they came from the whole observation;
  weight rescale 1.18 at 1 % of the data against 1.02 for all, F0 1.57 against 1.77 Jy). Fidelity
  (cross-correlation with the full-data image, whole image / jet only): 0.9974 / 0.924 at 1 %,
  0.9997 / 0.989 at 10 %, 0.9999 / 0.998 at 25 %; removing the leak changed the jet curve by at
  most 0.007. The right-hand image and the fidelity curve use all the data by design (reference).
- `out/contact_sheet.png`: twelve epochs, same beam, color scale and fade as the film.

## Limits

- Positivity and a fixed 10 x 19 mas window: what CLEAN fits with negative or far-away components
  (calibration errors, sidelobes) we cannot fit; chi-squared then stays above 1.
- No self-calibration of our own: the data carry the gains MOJAVE solved against its CLEAN model.
- The model image itself (0.1 mas) is speckled; only beam-convolved maps are meaningful. Noise
  appears as positive blobs (99th percentile of off-source pixels: 0.43 mJy/beam in the median
  epoch, 3.7 mJy/beam at the 95th percentile of epochs), visible in the noisier epochs of the film.
- Total flux is 1 % high in the median (up to 11 %) against CLEAN; 2 % low in the synthetic test.
- Faint compact features are biased low by the l1 term: 30 mJy and 8 mJy knots next to a 3 Jy core
  came out at 0.65-0.95 and 0.36-1.13 of their flux in the second synthetic test. The regularizer
  weights were not retuned for this.
- The noise scale depends on how it is measured: for four epochs, adjacent differences give
  1.07, 1.00, 1.24, 0.40 (median, as used) against 0.88, 1.58, 1.09, 0.61 from RR - LL at the same
  instant. Reduced chi-squared values are therefore known to a factor of about 1.1-1.6.
- The film interpolates brightness linearly, it does not track moving components. Per-epoch
  products in `out/epochs/` keep MOJAVE's phase center (the brightest feature); only the films
  are registered on the core, by whole pixels and with a simple rule.
- The noise rescale uses the median of adjacent differences and is blind to outliers (2024-01-28).
- Regularizer weights were tuned on three epochs; one synthetic model; ensembles of 10.

## Independent check

Made after the build, with separate code where it matters (a UVFITS reader and a direct dirty-image
sum written from scratch with astropy and numpy, float64 on the CPU; the CLEAN maps placed with
their FITS WCS). Re-imaging and the synthetic tests went through the pipeline on MPS (float32).

1. Conventions: for 2012-03-04 the dirty image (core subtracted at the phase center) correlates
   with the MOJAVE CLEAN map, outside 1.5 mas, at +0.61 as is, +0.01 rotated by 180 degrees, +0.37
   mirrored east-west, +0.02 mirrored north-south; our image against the CLEAN map: +1.000, -0.05,
   +0.26, -0.04. Jet centroid (east, north): -0.50, -2.59 mas in the dirty image, -0.44, -2.33 in
   the CLEAN map and in ours. Same verdict for 1995-10-09, 2019-08-15 and 2023-02-04. The CLEAN map
   resampled through its WCS equals the pipeline's resampling to 1e-7 Jy/beam. North is up, east
   is left, nothing is mirrored or point-reflected.
2. Flux and noise: chi2 recomputed with a plain complex sum equals the pipeline's to four decimals
   in the four epochs (1.1994, 1.5441, 1.7798, 15.3573), also for the CLEAN components, and the
   weight rescale is reproduced exactly; the weights are used as stated. 2012-03-04: model 6.630 Jy,
   CLEAN components 6.547 Jy, CLEAN map integral 6.571 Jy, median amplitude below 12.6 Mlambda
   6.398 Jy. On the shortest 3 % of baselines data / model amplitude is 0.992, 1.002 and 0.969
   (1995-10-09, 2019-08-15, 2023-02-04; CLEAN: 0.999, 1.001, 0.999). Over all epochs the model flux
   is 1.044 (median) of the median short-baseline amplitude, CLEAN's is 1.032: both extrapolate
   above the shortest baselines, ours by 1 % more. Residuals have heavier tails than Gaussian
   (0.96 % beyond 3 sigma for 2012-03-04).
3. Leakage: no code path of the imaging opens a CLEAN file; with every CLEAN file made unreadable
   the images of 2012-03-04 and 2019-08-15 come out bit-identical to the stored ones. The fixed
   window and the 0.75 mas film beam were derived from CLEAN maps and headers once, as stated. The
   image-forming film did use three numbers from the whole observation; fixed (see Films).
4. Uncertainty: second synthetic test above; the film's sigma was recalibrated by the stated factors.
5. Films: frames at five dates of each film were read after re-rendering. Calendar: 7 days per
   frame throughout, last frame held 2 s; 89 gap frames confirmed; 1 mas = 1.2956 pc recomputed;
   the scale bar is exactly 2 mas now (it was 6 % long through its line caps); credit line present
   in every frame read. The shift of 1996-02-28 is supported by MOJAVE's own map (peak 1.70 Jy/beam
   at the origin, a 0.96 Jy/beam feature 1.5 mas north of it, which is the core of the neighboring
   epochs).

<a id="acknowledgement"></a>
## Acknowledgment

This research has made use of data from the MOJAVE database that is maintained by the MOJAVE team
(Lister et al. 2018, ApJS, 234, 12).
