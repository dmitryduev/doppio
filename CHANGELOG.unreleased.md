# Unreleased

## Added

- Interpolate station phases from surrounding calibrators in `doppio.multiview`. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/94)

- Fit residual zenith wet delays, ionospheric terms and sky position jointly in `doppio.nuisance`. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/93)

- Use a tracked carrier to measure a weak continuum source and its inverse position in `doppio.astrometry`. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/92)

- Inspect raw X-Y phase, native frequency and feed geometry per measurement. Keep simultaneous pointings separate. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/91)

- `doppio image FILE` and `doppio position FILE` (Python: `doppio.image`, `doppio.position`):
  calibrated visibilities (UVFITS of one source, or FITS-IDI) to a dirty image, its beam and the
  position of a compact source. The position is a point source or circular Gaussian fitted to the
  visibilities in double precision, with Fisher errors (weights scaled to a reduced chi^2 of 1)
  and a scan-wise bootstrap; systematics of phase referencing are named and not included. No
  deconvolution is applied by default.
- Restore signed CLEAN components and export the model and residual with `doppio image --deconvolve clean` or Python.
  (@dmitryduev in https://github.com/dmitryduev/doppio/pull/83)
- Solve antenna phases per scan against the reconstructed image with `--self-cal`. This loses absolute astrometry. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/84)
- Reconstruct nonnegative skies with a regularized visibility likelihood using `--deconvolve rml`.
  Check the convergence flag and the effect of smoothing on flux. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/86)
- Optionally grid visibilities and reconstruct images on NVIDIA GPUs with `--backend cuda`. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/88)
- Inspect maps, PSFs, cuts and fitted positions in the terminal with `crema --image FILE`. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/96)
- Export image snapshots to a read-only MCP App or an offline HTML viewer.
  Snapshots and offline HTML use new files with owner-only access on Unix. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/97)
- Crate `doppio-image`: visibility sets, natural/uniform/robust weighting, direct transform and a
  non-uniform FFT (grid, degrid, FFT behind a backend trait; CPU, `f32` and `f64`), beam fit,
  visibility-domain fit.
- `doppio_io::uvfits` (random-groups UVFITS, read and write) and `doppio_io::fits_image` (2-D FITS
  images with a tangent-plane WCS). (@dmitryduev in https://github.com/dmitryduev/doppio/pull/66)
- `doppio position` protects against the wrong lobe: it fits from the highest maxima of the
  likelihood in the field (`--lobes N`, and every one that could compete), lists them with their
  `delta chi2` and likelihood ratio against the best and their share of the scan resamplings, and
  marks the result `AMBIGUOUS` (`"ambiguous": true` in `--json`, `Position.ambiguous` in Python)
  when the best does not stand alone. The output names what the offset is from (`reference`: the
  phase center of the data, with its frame) and when (`epoch`). Warnings (`warnings` in `--json`
  and in Python) tell of a bootstrap over fewer than 5 scans, of replicates that failed, and of a
  file without a phase center. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/68)
- The UVFITS reader applies `BSCALE`/`BZERO`, takes the IF frequencies of the `AIPS FQ` row that
  `FREQSEL` names and the phase center of a numbered source from `AIPS SU`; FITS images carry the
  frame the data state. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/68)
- `doppio_image::synth`: stations on the Earth following a source (`Array`, `Track`), with clock,
  zenith-delay, ionosphere and phase-slip errors per station (`StationErrors`), for tests of
  calibration. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/68)
- `doppio phaseref FILE --calibrator NAME --target NAME [--check NAME]` (Python:
  `doppio.phaseref`): phase referencing from a multi-source FITS-IDI file with channels (DiFX,
  SFXC) or a multi-source UVFITS file. Station phases, delays and rates against a reference
  station are fitted on each scan of the calibrator from all baselines, joined in time with the
  help of the rates (a gap where the number of turns is not certain, or the phase jumps, is not
  bridged, and what is in it is left out and counted), and applied to the target and a check
  source at the time of each visibility and the frequency of each channel
  (`--target-channels` for a spacecraft carrier). It writes one calibrated UVFITS file per source
  and the table of solutions, and gives each position relative to the calibrator as assumed; the
  check source's offset in units of its error says what the error bars are worth. Without
  `--polarization` one hand of a correlator's file is read, not the mean of two that are not
  aligned; the run reports how far the phases miss their predictions between scans. Station
  errors that differ between calibrator and target are not estimated yet. Verified on simulated
  runs and on the public EVN observation EG069F (AM Her within 0.4 mas of its published
  position). (@dmitryduev in https://github.com/dmitryduev/doppio/pull/70)
- A detected station is not yet a solved one in `doppio phaseref`. The fit starts each station
  along the baselines that determine the most over the scan (a dish on source for the last
  seconds of a scan is detected on every baseline and determines no rate), tries every station
  at every other rate against the rest, and holds the result against each detected baseline. A
  station whose rate is not unique (fringes in two bursts, a dish sweeping across the source)
  or that its own baselines contradict has no solution and takes no other with it
  (`detected and NOT SOLVED`, with the reason; `unsure` and `unsure_why` in `--json`); a single
  baseline that does not close is left out and counted. Without `--reference` the reference is
  the station in most visibilities of the calibrator unless more solutions come out against
  another, and a note says so. Sources observed at the same time have scans of their own. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/70)
- `doppio_fringe::antenna` (station phase, delay and rate of a scan from all baselines) and
  `doppio_fringe::transfer` (their connection and interpolation); `doppio_image::synth` simulates
  nodding runs (`Nodding`, `Nodded`) with clock offsets and rates, zenith delays through a
  mapping function at each source's elevation, vertical TEC, a wandering troposphere and phase
  slips, and `doppio::phaseref::synthetic_idi` writes them as FITS-IDI
  (`cargo run -p doppio --example nodding`). (@dmitryduev in https://github.com/dmitryduev/doppio/pull/70)
- Calibrated UVFITS files name the calibrator they were phase-referenced to (`PHSREF`,
  `PHSREFRA`, `PHSREFDE`, `PHSREFEQ`); `doppio position` prints it as `relative to` and has
  `relative_to` in `--json`. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/70)
- Python: `doppio.position` and `doppio.image` take `scan`, or `antenna1` and `antenna2`, with
  arrays. With times alone the scans of the bootstrap are found from the steps between all
  times, and the result now says so: a `UserWarning` and a sentence in `warnings`. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/70)
- `doppio phaseref --combine bands|hands|all` (Python: `combine=`): the bands, RR and LL, or all
  of them of a station in one fit, for a calibrator too weak for a band and a hand alone: one
  phase at the middle of the bands, one delay across them, one rate, with the safeguards of the
  per-band fit. The bands and hands are aligned on the scans of a bright source (`--align NAME`,
  or the source of the file whose alignment has the smallest errors over all stations, bands
  and hands; the target is refused; two scans that disagree are interpolated and reported, and
  a scan that lacks a band or hand of a station is used with the rest and named), the rotation
  of the feeds is taken out by the mount the file
  states for each station (alt-azimuth, equatorial, X-Y, Nasmyth; `--mount STATION=TYPE`
  overrides, an unknown mount stops the run; `--feed-rotation` does it for one hand too), and a
  delay across separated bands that the bands themselves cannot settle is `delay_ambiguous`,
  not a solution. The output has a `coherence` figure per station (all together over the sum of
  the parts, warned below 0.90). Per band stays the default and names `--combine` where it
  fails. On a simulated run of three 12 m stations the weak station goes from 0 of 44 solutions
  to 11 of 11 scans and the phase errors fall by 2.9 (`cargo run -p doppio --example weak`). (@dmitryduev in https://github.com/dmitryduev/doppio/pull/71)
- `doppio phaseref` gives a third error for each position, `calibration`: the noise of the
  station solutions (and of the alignment) carried through the interpolation to the fitted
  offset (`PhaseRef.calibration_error()` in Python, `errors_with_calibration_mas` in `--json`).
  The verdict on the check source counts it. With a strong calibrator it is a tenth of the
  Fisher error; with a weak one the errors were a half to a third of the scatter without it. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/71)
- Joining bands or hands in `doppio phaseref` cannot make a rate look unique that is not: each
  band and hand of a joint fit that has the signal to answer is asked by itself whether another
  rate fits as well, since one that is noise at a station hides fringes in two bursts in the
  sum. On EG069F with `--combine hands` the Effelsberg scan at 17:34:40 is refused in all 8
  bands. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/71)
- `--combine hands` and `all` check that the feeds are circular where the file has the cross
  hands: RL and LR against RR and LL on the alignment source, per station (`cross_hands` in
  `--json`). (@dmitryduev in https://github.com/dmitryduev/doppio/pull/71)
- Linear feeds in `doppio phaseref --combine hands|all` (Python: `combine=`): the four products
  of every baseline of a linear station are made into circular hands, with the phase and the
  delay between its X and Y feeds measured on the bright source in each of its scans, and RR
  and LL then go through feed rotation, alignment and the joint fit as those of circular feeds:
  one total-intensity visibility per baseline at the noise of all four products, on baselines
  of two linear stations and of a linear and a circular one. Which stations are linear:
  `--feeds STATION=linear|circular` (`feeds={...}`), the file (products XX to YX, or X and Y in
  its antenna table), else the four products, whatever the labels; feeds a quarter turn from the
  axis of the mount are found. Kinds that the products do not tell (a linear and a circular
  station on one scan, linear feeds that are parallel or 45 deg apart) are not chosen: the run
  is refused and prints the `--feeds` to choose from. Refused with the reason too: no cross
  products, a phase between X and Y that nothing determines, a dead feed, cross hands above
  0.25 in any scan after the conversion (a bright source polarized by that much, or a phase
  that changed since it was measured). A `feeds` line and note, `feeds` in `--json`,
  `PhaseRef.feeds`. Leakage is not taken out: a tenth per feed moves the phase between X and Y
  by 11 deg in the median of the simulated runs and can move it by tens, and a warning names
  the stations it shows at. Files of circular feeds are untouched. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/72)
- `doppio_io::idi::Idi::feeds` (`POLTYA`, `POLTYB` of the `ANTENNA` table, read and written);
  `doppio_fringe::antenna::fringe` (the fringe of one baseline); `doppio::feed::Kind` and the
  response of a feed as a matrix; `doppio::phaseref::Hands` simulates linear feeds, leakage per
  feed and polarized sources. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/72)
- `doppio phaseref` always says how far the phases miss what the rates predict, over every gap
  with solutions on both sides, bridged or not, and when the misses are what random phases
  give (104 deg rms; `miss_is_random` in `--json`): the rates then carry nothing between scans
  and no `--connect-sigma` helps. Aligned on the calibrator itself, the coherence is 1 by
  construction, and the output says so (`alignment.on_calibrator`). (@dmitryduev in https://github.com/dmitryduev/doppio/pull/71)
- A calibrated source whose fitted flux is below 5 of its errors is `NOT DETECTED` and gets no
  position: `position.not_detected` in `--json`, `MissingError` from `PhaseRef.position()` in
  Python, exit code 1 for the target. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/71)
- `doppio_io::idi::write_products` writes several polarization products into one FITS-IDI file;
  `doppio::phaseref::synthetic_hands` simulates RR and LL with feed rotation and per-band
  electronics; `doppio_image::synth::Nodding::schedule` takes an explicit order of scans. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/71)

## Changed

- Fetch optional ITRF2020 catalogs from IGN first. The ocean pole tide grid uses a pinned copy
  and an archived IERS mirror. The embedded station catalogs are unchanged.
- Rewrote the README around what 0.4 does: a real delay table and Python call up front, the FITS-IDI fringe path in the list of jobs, the fringe fit in the verification list, and consistent numbers. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/65)
- doppio is written in American English: the documentation, the help, notes, tables and errors of `doppio` and `crema`. New names, with the old ones still read: `[stations] catalog` (`catalogue`), `--polarization` (`--polarisation`), `--reference geocenter` (`geocentre`), the legacy id `planet-center-barycenter` (`planet-centre-barycentre`), and in Python `doppio.GEOCENTER` and `doppio.BAND_CENTER` (`GEOCENTRE`, `BAND_CENTRE`). Machine output that changes: `in_catalog` in `doppio info --json` (was `in_catalogue`), `setup.polarization` in `doppio plan --json` and in Python's `plan()` (was `polarisation`), the text of the `doppio.product` metadata of a geocentric table, the `role` and station-coordinate texts in `doppio.provenance`, and descriptive values of the spacecraft library and the museum (`mass_kind` "fueled", "flyby"). A recorded configuration, its hash, the legacy ids and `doppio.reference = geocentre` are as before. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/67)
- `doppio_io::idi::Visibilities` has a field `uvw` (the `UU`/`VV`/`WW` columns of `UV_DATA`, in
  seconds; empty when the file has none), and the writer emits the columns when it is filled.
- Recheck two-scan phase connections, report planning margins and propagate uncertainty through long gaps. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/89)
- `doppio phaseref` decides the gaps that two calibrator scans leave open from the whole run:
  all scans of a station are fitted together with a phase whose rate wanders and whose scans
  scatter, by amounts found from the data, and a gap is bridged only where one number of turns
  is better than every other by a chi-square of 36 for every stiffness the run allows; a jump
  is found and left open. The errors of the rates are not taken at their word: the run finds
  by how much the rates miss (1 to 7 times their errors), takes the errors that much larger,
  opens the gaps that two scans bridged on the stated ones and would not have otherwise, and
  warns when half of the stations and bands find 1.5 times or more. Gaps that stay open come
  with the least cycle, scan length or bandwidth that could close them (a floor: less bridges
  next to nothing, and that much not all), and unrelated phases are still called random.
  Inside a gap that the run bridged, the error of the phase grows with the gap. The warning
  that turns are not certain is given when the misses are beyond the errors of the fits, not
  when a weak calibrator misses by what its errors say. Otherwise the gaps that two scans
  bridge are unchanged; `--no-connect-run` (`connect_run=False`) is the test of two
  scans alone. `"connection"."whole_run"` in the report, `whole_run` per gap in
  `solutions.json`; crate module `doppio_fringe::whole`. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/73)
- `doppio phaseref` follows the phase between X and Y of linear feeds in time (`doppio::xy`):
  on the bright scans, on the calibrator's own scans (all products and bands of a baseline
  searched together; `--no-xy-calibrator`), and on a target that is a circularly polarized
  tone, a spacecraft carrier (`--target-circular [R|L]`, `--tone-file FILE` for a zoom band in
  another file of the run; Python `target_circular`, `tone_file`, `xy_calibrator`). Steps are
  found and not smoothed over (a change that may be a step as well as a drift is given the
  error of not knowing which), a band follows the drift that the band of the tone shows, and
  visibilities without a phase are left out and counted (`feeds` in `--json`: `track`, `steps`,
  `tone`, `left_out`). A spacecraft tone can have one name per pointing. The automatic
  feed fit masks narrow peaks and keeps a bright source with detected continuum.
  Scans between bright references can resolve drifts beyond half a turn. Cross-band
  checks flag intervals where weak scans disagree with the reference phases. The tone says how the phase changes and the unpolarized scans what it is:
  what the tone has beyond them is solved per station, taken out and reported
  (`feeds.tone.levels`), so the other hand, a tone that is not all in one hand and one seen off
  the axis of a beam are warnings with figures and no error. A step names the sources of the
  scans on its two sides and warns that a change in X can invalidate alignment. A
  refusal of the labeled hands says why they were not taken for linear feeds, cross hands that
  are not detected are reported as such, and the `feeds` line says what its figures are from.
  (@dmitryduev in https://github.com/dmitryduev/doppio/pull/74)

## Fixed

- Read FITS-IDI files whose empty primary array has a zero-length axis after an Astropy round trip. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/90)
- FITS-IDI files as the JIVE correlator writes them are read: weights as the third component of
  the data without a `WEIGHT` column, the reference date with the array table, a primary header
  with `GROUPS = T` and no axes (it was taken for UVFITS). `doppio fringe`, `image`, `position`
  and `phaseref` all read through this. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/70)
- Preserve simultaneous FITS-IDI pointings and reject incompatible polarization or frequency tables. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/98)
- A FITS-IDI file has the phase convention opposite to a UVFITS file as AIPS writes it, with
  the same baseline (AIPS Memo 114): `doppio image` and `doppio position` (not released yet)
  read both alike, which mirrors the sky of a FITS-IDI file through its phase center. Found and
  verified on the public EVN observation EG069F against published positions. A UVFITS file is
  now conjugated on reading and on writing and its projections are kept, so station delays
  from one have the sign they have from FITS-IDI. `image`, `position` and `phaseref` check the
  projections of a FITS-IDI file against its own station coordinates: a file that counts its
  baselines the other way is turned around with a warning, and a file without coordinates is
  read as the format has it with a warning that it could not be checked. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/70)
- The position fit ends where a step no longer changes any parameter: on data almost without
  noise (single precision apart) it ran out of iterations and reported no minimum. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/70)
- A configuration that sets `[stations] catalog` beside a legacy id that sets it too is refused with a message that names the key as the file wrote it, not always `catalogue`. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/69)
- Reject nonfinite model and station inputs, repeated gravitating bodies, negative plasma densities
  and ambiguous spacecraft names before computing observables.
