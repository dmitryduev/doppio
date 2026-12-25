# Unreleased

## Added

- `doppio phaseref --check-position RA DEC` (`check_position=` in Python) counts the verdict of the check source, and the trust in the target, from its known position instead of the one in the file.
- Known limits in the docs for X-Y tracking, the atmosphere fit, MultiView and inverse referencing.

## Changed

- `doppio phaseref` prints `DO NOT TRUST` when the check source is more than 3 sigma off or the target's reduced chi-square exceeds 3, `NOT CHECKED` for short runs, and exits 1 when it gives no position. The same is recorded in the files it writes and shown by `doppio position`, `doppio image`, `crema --image` and Python.
- `python -m doppio.astrometry` exits 5 for an ambiguous or edge result. `--prior-mas` (default 10) sets the search radius.
- `doppio image` warnings appear in the text, the JSON and the FITS history. CLEAN warns at its cap. Visibility scatter that disagrees with the weights by more than 2x replaces them, with a warning.
- Viewers name the calibrator a position is relative to.

## Fixed

- No command writes an output over one of its inputs (`phaseref`, `delay`, `doppler`, `pointing`, `uvw`, `sfxc`, `plan`, `fringe`, and the Python write methods of a phase-referencing run). The same path, a symlink and a hard link are refused.
- Inverse phase referencing compares every fringe lobe inside the prior and reports `ambiguous` or `edge` instead of the lobe nearest the start. Weights that disagree with the scatter are reported and the errors enlarged.
- RML no longer puts noise into the model: the default penalty follows the thermal noise, with a refit on the pixels found. No signal gives an empty model.
- Self-calibration runs only on a significant first image and is otherwise skipped, with the reason.
- Phase referencing with fewer than five calibrator scans no longer bridges gaps on thermal rate errors alone. Their gaps carry an interpolation error, and a position whose lobe is not certain is withheld.
- `crema --image` keeps every caveat reachable at any terminal size.
