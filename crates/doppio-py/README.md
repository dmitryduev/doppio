# doppio

doppio (DOPPler + Interferometric Observables) computes what is needed to observe a spacecraft with
radio telescopes: VLBI delays in the far and the near field, one-, two- and three-way Doppler,
pointings and uvw, and the delay tables of the SFXC correlator. Use it to correlate recordings,
fit fringes, reference a target to a calibrator, reconstruct the sky and measure a position. It is a Rust rewrite
of pypride, the code behind the PRIDE experiments of Duev et al. (2012, A&A 541, A43; 2016, A&A 593,
A34), and of frifit, its fringe fitter.

One install gives three things:

- the Python package `doppio` (Python 3.11 or later; Rust and NumPy),
- the command line `doppio`,
- the terminal UI `crema`.

```
pip install vlbi                 # or: uv pip install vlbi; uv tool install vlbi for the two programs alone
doppio --version
crema --demo
python -c "import doppio; print(doppio.__version__)"
```

**New in 0.5.0** — Start with `doppio image FILE` on calibrated UVFITS, add `--deconvolve clean`
for a restored map and inspect it with `crema --image FILE --deconvolve clean`. Use
`doppio phaseref` on multi-source FITS-IDI. For a strong spacecraft carrier and a weak
calibrator, see [inverse phase referencing](https://github.com/dmitryduev/doppio/blob/main/docs/INVERSE.md).
Read the [upgrade notes](https://github.com/dmitryduev/doppio/blob/main/docs/GROUNDS.md#upgrading-to-050)
before comparing output with previous versions.

First steps that need nothing but the install (the first run downloads a planetary ephemeris and
Earth orientation, about 42 MB, into `~/.doppio`, and planning adds the spacecraft's orbit and a
station catalog; behind a proxy that inspects TLS set `DOPPIO_NATIVE_TLS=1`):

```
crema                                     # explore: spacecraft, stations, a planning tab
doppio museum                             # the 33 defects of pypride that doppio can switch back on
doppio plan juice --stations Ef,Mc,On,Ys,Hh --from 2027-03-01 --to 2027-03-02 --duration 6 -o juice.vex
python -c "import doppio; print(len(doppio.spacecraft()), 'spacecraft in the library')"
```

Static catalogs ship inside the package (station and source positions, antenna tables, ocean
loading, a troposphere climatology); what depends on time is downloaded on first use. Where each file and each ported algorithm comes from is in `REFERENCES.md`, which is
installed with the license files.

Wheels exist for Linux (x86_64 and aarch64, glibc 2.28 or later) and macOS (arm64 and x86_64). On
another platform pip builds from the source distribution, which needs a Rust toolchain and gives the
Python package without the two programs; those come from
`cargo install --git https://github.com/dmitryduev/doppio doppio-cli doppio-tui`.

Documentation, verification against real data and the terms of the third-party material:
https://github.com/dmitryduev/doppio (known gaps: `docs/GROUNDS.md` there)
