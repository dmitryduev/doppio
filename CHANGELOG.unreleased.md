# Unreleased

## Added

## Changed

- Rewrote the README around what 0.4 does: a real delay table and Python call up front, the FITS-IDI fringe path in the list of jobs, the fringe fit in the verification list, and consistent numbers. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/65)
- doppio is written in American English: the documentation, the help, notes, tables and errors of `doppio` and `crema`. New names, with the old ones still read: `[stations] catalog` (`catalogue`), `--polarization` (`--polarisation`), `--reference geocenter` (`geocentre`), the legacy id `planet-center-barycenter` (`planet-centre-barycentre`), and in Python `doppio.GEOCENTER` and `doppio.BAND_CENTER` (`GEOCENTRE`, `BAND_CENTRE`). Machine output that changes: `in_catalog` in `doppio info --json` (was `in_catalogue`), `setup.polarization` in `doppio plan --json` and in Python's `plan()` (was `polarisation`), the text of the `doppio.product` metadata of a geocentric table, the `role` and station-coordinate texts in `doppio.provenance`, and descriptive values of the spacecraft library and the museum (`mass_kind` "fueled", "flyby"). A recorded configuration, its hash, the legacy ids and `doppio.reference = geocentre` are as before. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/67)

## Fixed

- A configuration that sets `[stations] catalog` beside a legacy id that sets it too is refused with a message that names the key as the file wrote it, not always `catalogue`. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/69)
