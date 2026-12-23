# Unreleased

## Added

- `doppio image FILE` and `doppio position FILE` (Python: `doppio.image`, `doppio.position`):
  calibrated visibilities (UVFITS of one source, or FITS-IDI) to a dirty image, its beam and the
  position of a compact source. The position is a point source or circular Gaussian fitted to the
  visibilities in double precision, with Fisher errors (weights scaled to a reduced chi^2 of 1)
  and a scan-wise bootstrap; systematics of phase referencing are named and not included. No
  deconvolution yet.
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

## Changed

- Rewrote the README around what 0.4 does: a real delay table and Python call up front, the FITS-IDI fringe path in the list of jobs, the fringe fit in the verification list, and consistent numbers. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/65)
- doppio is written in American English: the documentation, the help, notes, tables and errors of `doppio` and `crema`. New names, with the old ones still read: `[stations] catalog` (`catalogue`), `--polarization` (`--polarisation`), `--reference geocenter` (`geocentre`), the legacy id `planet-center-barycenter` (`planet-centre-barycentre`), and in Python `doppio.GEOCENTER` and `doppio.BAND_CENTER` (`GEOCENTRE`, `BAND_CENTRE`). Machine output that changes: `in_catalog` in `doppio info --json` (was `in_catalogue`), `setup.polarization` in `doppio plan --json` and in Python's `plan()` (was `polarisation`), the text of the `doppio.product` metadata of a geocentric table, the `role` and station-coordinate texts in `doppio.provenance`, and descriptive values of the spacecraft library and the museum (`mass_kind` "fueled", "flyby"). A recorded configuration, its hash, the legacy ids and `doppio.reference = geocentre` are as before. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/67)
- `doppio_io::idi::Visibilities` has a field `uvw` (the `UU`/`VV`/`WW` columns of `UV_DATA`, in
  seconds; empty when the file has none), and the writer emits the columns when it is filled.

## Fixed

- A configuration that sets `[stations] catalog` beside a legacy id that sets it too is refused with a message that names the key as the file wrote it, not always `catalogue`. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/69)
