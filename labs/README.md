# labs: two studies built with doppio

Written 2026-11-24. This directory holds two studies built on a laptop (Apple M4 Max) and notes on
what a GPU cluster would add. Nothing here has run on a cluster. Runs are logged with Weights &
Biases in offline mode under `*/wandb/` and were never synced. Each study has its own README with
the method, the numbers and the limits; this file is the map and the to-do list.

| | what it is | state |
|---|---|---|
| [`jets/`](jets/README.md) | 31 years of BL Lac's jet imaged from MOJAVE's 263 public epochs with a differentiable imager; two films | done, independently checked |
| [`moon/`](moon/README.md) | design study: what one antenna on the Moon adds to an Earth VLBI array; 215-design sweep | first pass done, independently checked |
| GPU correlation of real baseband | an idea | not started; data and tool identified below |
| a spacecraft from raw voltages | an idea | not started; data identified below |

## Reproducing what exists

Both studies are plain Python with their own virtual environment (`uv venv .venv`, then the
`uv pip install` line in each README). Data, figures, films and W&B runs are not in git:

- `jets/`: `fetch.py` downloads 526 files (1.5 GB) from the MOJAVE archive; `run_all.py run` images
  everything in 22 minutes; `movies.py` renders the films. Commands: [jets/README.md](jets/README.md), "Run".
- `moon/`: four NAIF kernels are fetched by hand (listed in its README); `run.py all` takes about
  45 minutes, `check.py` about 20. Commands: [moon/README.md](moon/README.md), "Running it".
- `moon/` imports the forward model, regularisers and `device()` from `jets/jets.py`.

## Before anything runs on a cluster

1. **Device.** `jets.device()` now prefers CUDA, then MPS, then CPU, but only MPS and CPU have been
   run. The forward model uses real arithmetic in float32 (written that way for MPS); on CUDA it
   should work unchanged. First thing to do on a GPU node: `python jets.py` and `python sim.py`
   (their self-checks compare the fast forward model with a brute-force transform).
2. **A container.** Python 3.11+, `torch` (CUDA build), `numpy astropy matplotlib wandb spiceypy
   jplephem`, plus the kernels and, for `jets/`, the MOJAVE files on shared storage.
3. **W&B.** The code calls `wandb.init` with `WANDB_MODE=offline`. To sync runs, choose the entity
   and project and drop the offline mode.

## Moon study: what the cluster run should be

What the laptop pass found (details and caveats in [moon/README.md](moon/README.md)):

- A south-pole site never sees BL Lac, 3C 273, M87, OJ 287, 3C 84 or 3C 454.3 (smooth sphere,
  2028), and cannot image what it sees all month.
- Whether there is any signal is set by the source's brightness temperature: at most 2.2 mJy per
  10^12 K at the Earth-Moon distance, at any frequency.
- Imaging works for sources within about 10 deg of the lunar orbit plane and needs the days around
  the Moon's passage through the source direction, not a month (3C 279: fidelity 0.56 with Earth
  alone, 0.95 with four or five days around the passage).
- Near side, far side and lunar orbit barely differ; 12 m to 25 m barely matters.

In order of value, what to do next:

1. **Run the full grid.** `moon/sweep.yaml` is a W&B grid sweep of 142,560 designs (5 sites, 11
   sources, 3 dishes, 2 system temperatures, 4 frequencies, 3 bandwidths, 3 campaign lengths, 3 Earth
   arrays, 2 core brightness temperatures, 2 clocks). Measured here: 8.6 GPU-seconds per design with
   Earth-only parts shared inside one process, so about 340 GPU-hours of an M4 Max; run as
   independent processes a design costs 9-39 s (an estimate, not re-measured). `wandb sweep
   sweep.yaml`, then one `wandb agent` per GPU.
2. **More than one noise seed per design.** The laptop sweep has one; imaging far from the orbit
   plane scatters by up to 0.07 in fidelity with identical data.
3. **Scattering.** Not simulated. One model prediction says it multiplies the full-distance
   visibility by 0.34-0.62 at 8.4 GHz (0.86-0.93 at 22 GHz) and that the 4-7 uas separations the
   double test reports lie inside the scattering disc. This can change the headline numbers.
4. **Lunar topography.** A real horizon for polar sites from a lunar elevation model: at the pole,
   near-ecliptic sources sit 1-5 deg above an ideal horizon, so topography decides everything there.
5. **Time-dependent imaging.** A knot moving 1 uas/day is harmless in a week and shows in a month;
   5 % flux variability takes the month-long image from 0.97 to 0.86. No remedy was tried.
6. **Imager failures.** Three designs fail outright (1334-127, 2x10^12 K core, from orbit) and
   thirteen more do not converge; the cause is not understood.
7. **A real orbiter ephemeris.** The LOVEX comparison is only good to the size of Queqiao-2's orbit
   because its node and mean anomaly are not published.

## Jets: what comes next

- **A learned prior.** This version uses l1 and total-squared-variation regularisers; faint knots
  come out at 0.4-1.1 of their flux. A diffusion or score-based prior trained on jet images is the
  cluster-sized step. Training data: MOJAVE and the Boston University 43 GHz programme (both ask
  only for acknowledgement); the Astrogeo image database (145,481 images; cite Petrov and
  Kovalev 2025 and tell its author before publishing anything derived from it).
- **More sources.** MOJAVE has 176 epochs of 3C 279, 149 of 3C 273, 195 of 3C 120, 48 of M87. The
  pipeline is per-source and linear in epochs: BL Lac took 22 minutes here.
- **Our own self-calibration.** The visibilities carry gains MOJAVE solved against its own CLEAN
  model, so agreement with CLEAN (cross-correlation 1.0000 in the median) is not fully independent.
- **Known weak spots.** 24 epochs fit poorly, two badly (2023-02-04, 2024-01-28); the film hides
  real faint jet below S/N 3.

## Not started

Facts below were read on 2026-11-22/23; each needs a re-check before it is relied on.

**Correlate real baseband on GPUs and match the official correlator.**
- Data: JIVE's SFXC workshop sets at `archive.jive.nl/sfxc-workshop/`: n24l2 (Effelsberg,
  Hartebeesthoek, Cambridge, Defford; about 10 GB), fp003 (four stations, 4 x 5 GB), pr359a. The
  official correlator output of N24L2 (4.1 GB FITS-IDI) is public in the EVN archive, so there is a
  ground truth. No licence is stated on the baseband: ask JIVE.
- Tool: NVIDIA's cuPhoton xBeam (Apache-2.0, repository created 2026-08; a GPU FX correlator
  validated against DiFX). doppio would supply the delay model.

**A spacecraft from raw voltages.**
- Data: Allen Telescope Array recordings on Zenodo (SigMF, CC-BY-4.0): JUICE on 2023-04-15 with two
  antennas (43 GB each), Voyager 1 with two antennas, Artemis I Orion (74 GB, one antenna),
  Chang'e-5 at X band (more than ten sets). Baselines are about 300 m, so this shows the pipeline,
  not milliarcsecond positions.
- The positioning shot needs data that is not public: GR035 (Mars Express, 2013) is catalogued in
  the EVN archive with nothing downloadable; the public Venus Express files hold no spacecraft
  scans; AMSAT-DL and Bochum recorded more than 6 TB of Artemis II and have not said whether it is
  public. These are requests to people, not downloads.
- The planner refuses targets as close as the Moon (it works with geocentric directions); a lunar
  target needs per-station pointing first.
