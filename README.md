# doppio

doppio (DOPPler + Interferometric Observables) computes what is needed to observe a spacecraft with
radio telescopes: VLBI delays in the far and the near field, one-, two- and three-way Doppler,
pointings and uvw, and the delay tables of the SFXC correlator. It is a Rust rewrite of
[pypride](https://github.com/dmitryduev/pypride), the Python 2 and Fortran code behind the PRIDE
experiments of Duev et al. (2012, 2016), with a command line (`doppio`), a Python package (`doppio`)
and a terminal UI (`crema`).

![crema, the terminal UI: the globe screen](crates/doppio-tui/docs/globe.svg)

Documents: [command line](docs/CLI.md), [Python](docs/PYTHON.md),
[architecture](docs/ARCHITECTURE.md), [verification](docs/VERIFICATION.md),
[what comes from where](REFERENCES.md), [releasing](docs/RELEASING.md), [contributing](CONTRIBUTING.md).

## Install

```
uv pip install vlbi                                      # or: pip install vlbi; uv tool install vlbi
crema --demo                                             # a built-in synthetic scene: needs no data
doppio museum                                            # needs no data either
python -c "import doppio; print(doppio.__version__)"
```

One wheel carries the Python package `doppio` (Python 3.11 or newer) and the two programs `doppio` and
`crema`, for Linux (x86_64 and aarch64, glibc 2.28 or later) and macOS (arm64 and x86_64). The
distribution on PyPI is called `vlbi` because `doppio` and `crema` are taken there; the import name and
the programs keep theirs. The two programs without Python are in the archives of a
[release](https://github.com/dmitryduev/doppio/releases) ([docs/RELEASING.md](docs/RELEASING.md)).

From a clone doppio needs Rust 1.92 or newer ([rustup.rs](https://rustup.rs)); it is developed on macOS
(arm64), and CI builds and tests it on Linux:

```
git clone https://github.com/dmitryduev/doppio && cd doppio
cargo install --locked --path crates/doppio-cli          # the program doppio, into ~/.cargo/bin
cargo install --locked --path crates/doppio-tui          # the program crema

uv tool install maturin                                  # or: pip install maturin
tools/build_wheel.sh && pip install dist/*.whl           # the wheel: doppio, crema and `import doppio`
```

Static catalogues ship inside doppio (station and source positions, calibrators with flux densities,
antenna tables, ocean loading, the troposphere climatology). Downloaded on first use (next section):
what depends on time (planetary and spacecraft ephemerides, Earth orientation, leap seconds, daily
atmosphere products) and the planner's station catalogue (antenna sensitivities; it is GPL-3.0 and
therefore not shipped). Behind a proxy that inspects TLS, set `DOPPIO_NATIVE_TLS=1`: downloads then trust
the certificates of the system. [REFERENCES.md](REFERENCES.md) says where every file and every ported
algorithm comes from.

## Quickstart

### Command line

doppio keeps the external data it needs (ephemerides, Earth orientation, troposphere and ionosphere
products, spacecraft orbits) in a data store, `$DOPPIO_DATA` or `~/.doppio`, and fetches into it on
demand. Sample schedules are in the repository.

```
VEX=crates/doppio-io/tests/data                          # GR035.vix, em081c.vex, ramp.mex, ...

doppio data fetch core                                   # once, a 42 MB download: DE440s, EOP, leap seconds
doppio data fetch $VEX/GR035.vix --spacecraft mex        # what this experiment needs
doppio data update                                       # later: what went stale in the store, and the orbits

doppio delay $VEX/GR035.vix --scan No0122,No0123 --stations Hh,Ur --step 30 \
       --spacecraft mex --near-field 'M36*,MEXFLYBY'
```

```
                    utc  scan    station  source                delay[s]  tropo[ps]  iono[ps]  axis[ps]  thermal[ps]  el[deg]
2013-12-28T22:49:30.000  No0122  Ur       J1232-0224  -0.013791912954560     9376.1     247.6       6.1        -6.03   40.303
2013-12-28T22:50:00.000  No0122  Ur       J1232-0224  -0.013804029756465     9367.9     247.5       6.1        -6.03   40.346
...
GR035: 20 delays (10 near field) against the geocentre in 0.0 s; ephemeris de440s, EOP rows final 4 / rapid 0 / predicted 0
```

GR035 is the Mars Express Phobos fly-by of 2013-12-28/29. `--spacecraft mex` loads the orbit of the
ESA mission; `--near-field` says which sources of the schedule are the spacecraft. Every other source
is a far-field source at its VEX coordinates.

```
# three-way Doppler from the real uplink history, 10 s counts
doppio doppler $VEX/GR035.vix --scan No0123 --stations Hh,Ur --step 30 \
       --spacecraft mex --near-field 'M36*,MEXFLYBY' --uplink $VEX/ramp.mex --count 10

# the delay tables SFXC reads, one per station, with a provenance file beside them
doppio sfxc $VEX/GR035.vix -d out/del --spacecraft mex --near-field 'M36*,MEXFLYBY'

# every contribution of every row, with provenance in the file metadata
doppio delay $VEX/GR035.vix --spacecraft mex --near-field 'M36*,MEXFLYBY' -o out/delays.parquet

doppio museum                                            # the 33 pypride defects doppio can switch back on
```

The two `data fetch` commands are from [docs/CLI.md](docs/CLI.md), where they took 10 s (the files of
a pack are downloaded side by side) and 15 s on an empty store; `data update` is from there too. The others were run for this README on the store of the repository with
`DOPPIO_OFFLINE=1`; the complete GR035 `sfxc` run (29 stations, 796 404 delays at 1 s, 301 911 of them
near field) took 5.3 s on a 16-core laptop.

### Python

In a virtual environment at `.venv` (commands from [docs/PYTHON.md](docs/PYTHON.md)):

```
uv pip install --python .venv/bin/python maturin pytest pyarrow polars
cd crates/doppio-py
VIRTUAL_ENV=$PWD/../../.venv ../../.venv/bin/maturin develop --uv
cd ../..                                                 # the paths below are relative to the repository
```

```python
import doppio, pyarrow as pa

config = {"spacecraft": [{"name": "mex", "mission": "mex"}]}
ctx = doppio.Context(config, start="2013-12-28T17:40:00", stop="2013-12-29T18:30:00")

d = ctx.delay(doppio.GEOCENTRE, "HARTRAO", "mex", "2013-12-29T02:00:00", frequency=8.42e9)
print(d.total, d.geometric, d.troposphere, d.ionosphere, d.axis_offset)   # seconds, each term separate

f = ctx.doppler("HARTRAO", "mex", "2013-12-29T02:00:00", uplink=7_166_445_042.992,
                turnaround=880 / 749, tx="NWNORCIA", count=10.0)
print(f.frequency, f.frequency - f.vacuum)                                # Hz

exp = doppio.Experiment("crates/doppio-io/tests/data/GR035.vix")
table = ctx.delay_table(exp, stations=["Hh"], step=60.0,
                        near_field={"M36*": "mex", "MEXFLYBY": "mex"})
print(pa.table(table).num_rows)                                           # an Arrow table, no copy
```

The bindings compute nothing themselves: every number comes from the Rust pipeline.

### crema

```
cargo build -p doppio-tui                                # target/debug/crema
VEX=crates/doppio-io/tests/data

# an experiment through the pipeline, with the options of `doppio delay`; ? explains a screen, q quits
target/debug/crema $VEX/GR035.vix --spacecraft mex --near-field 'M36*,MEXFLYBY' --uplink $VEX/ramp.mex

# one frame as text instead of the interactive UI
target/debug/crema $VEX/GR035.vix --spacecraft mex --near-field 'M36*,MEXFLYBY' --snapshot mission --size 110x30

target/debug/crema                                       # no VEX file: explore the library, the stations, and plan
target/debug/crema --at 2027-03-01 --craft juice --screen plan --stations Ef,Hh,On,Mc,Ys
target/debug/crema --demo                                # a built-in synthetic scene, badged DEMO
```

Screens: mission control, orrery, globe, wavefront, observables, uv-plane, the museum of pypride
defects, data, papers. With a VEX file the scene is computed by the pipeline from the data store
(GR035 loads in about a second); the built-in scene is synthetic and not for comparison with data.

Without a VEX file crema browses the spacecraft library and the station catalogue, and its Plan
tab is `doppio plan` in pictures: choose a spacecraft, an array and a time range, and it shows
when each station sees the target, the calibrators along its track, the schedule scan by scan and
the uv coverage with its beam. `e` writes the VEX file; `o` opens the planned observation on the
nine screens above through the same pipeline code as a real one, badged PLANNED.

![crema, the Plan tab: Mars Express from six stations on 2013-12-28/29](crates/doppio-tui/docs/explore-plan.svg)

See [crates/doppio-tui/README.md](crates/doppio-tui/README.md).

## What is new relative to pypride

| | pypride | doppio |
|---|---|---|
| language | Python 2.7 with a Fortran extension (f2py) | Rust (edition 2024); bindings for Python 3.11 and later |
| ephemerides | JPL binary files (DE403, 405, 421, 430) read by Fortran with the epoch in one double; spacecraft orbits from ESOC text files, interpolated component by component | NAIF SPK kernels read natively (DE440s by default), two-part epochs, one self-consistent ephemeris per run; orbits of ESA missions found through the ESA SPICE Service, or from SPK files, Horizons tables or CCSDS OEM files |
| Earth orientation | one IERS C04 file in the package (05, 08 or 14 C04 over the years); IERS 2010 sub-daily model; UT1-UTC interpolated without zonal-tide regularisation | 20 C04, finals2000A beyond its end; IAU 2006/2000A; zonal tides removed and restored around the interpolation; Desai-Sibois 2016 sub-daily model; UT1 libration; exact rotation rate for Doppler |
| station catalogue | `glo.sit` / `glo.vel`, solutions of 2005-2008 read at epoch 2000.0 | ITRF2020-u2024 with post-seismic deformation; Radio Fundamental Catalogue 2026c aligned to it for 61 stations outside ITRF2020; pypride rows as a third tier (17 stations); IVS antenna information |
| troposphere | VMF1 site product, or ray-traced slant delays | VMF3 site product, GPT3 climatology for stations the product lacks; VMF1 as a legacy input. Ray-traced delays are not implemented |
| ionosphere | IGS maps, interpolated at fixed longitude, applied with the group sign to delays and to Doppler | CODE maps rotated with the Sun between epochs; group sign in delays, phase sign in Doppler; optional solar plasma |
| data handling | catalogues and downloaded products inside the package directory | a data store with a manifest (URL, SHA-256), an offline mode, packs; a missing file is an error that names the file and its URL |
| outputs | SFXC `.del` tables and text tables | Arrow tables with every contribution in its own column, Parquet with the provenance of every input, JSON Lines, SFXC `.del` (v1, v0, legacy header). pypride's text products are not written |
| tests | no test suite in the repository | 382 Rust and 16 Python tests (counted on 2026-11-21), with oracles from independent implementations (ERFA, SPICE, IERS test cases, Calc); four verification experiments on real data, each checked by two automated referees (see Verification) |

Where pypride deviated from the correct model, doppio implements the current model and keeps a switch
that reproduces the defect, 33 in all (`doppio museum`, `--legacy`). That is how the old results can
be re-derived term by term.

## Verification

The question that started the rewrite: were the unexplained position offsets of the two papers a bug?

- **Mars Express, Duev et al. 2016, about 1 mas: not a bug of the delay model, as far as it can be
  reconstructed.** The offset agrees to 0.2-0.5 mas with two a priori inputs of the time, the DE405
  ephemeris and the catalogue position of the phase calibrator. Their sizes are confirmed; that they were
  the inputs used is inferred from code defaults, not recorded.
- **Venus Express, Duev et al. 2012, 1.3 mas in declination: not explained.** No a priori or model error
  that can be computed reproduces it; each is too small or has the wrong sign. A propagation error at low
  elevation, the paper's own suspicion, is plausible and not proven.

The geometric and gravitational part of doppio's delay agrees with Calc/Solve to 0.035-0.060 ps rms
(0.15 ps at most) on 6344 observations when given Calc's Earth-rotation matrices; the complete model on
Calc's a priori differs by 1.4-11.9 ps rms, attributed term by term to conventions. doppio's Doppler agrees
with real two- and three-way Doppler of Mars Express to -0.14 mHz between closed-loop stations (5-minute
means scatter by 0.54 mHz); absolute residuals are limited by the orbit (arc means of -10.7 to +1.9 mHz).
Independent re-implementations by the referees reproduce the experiments' numbers. Budgets, confidence
levels, what was refuted and what cannot be known: [docs/VERIFICATION.md](docs/VERIFICATION.md).

doppio and these reports were written with an AI coding assistant (Claude Code) under the author's
direction. A "referee" is an independent automated pass that re-derived the numbers with separate
code or checked the provenance; it is not a human reviewer.

## Data and provenance

- **The data store** (`$DOPPIO_DATA`, else `~/.doppio`) holds everything fetched: `doppio data fetch`,
  `update`, `ls`, `verify`, `refresh`, `prune`. `DOPPIO_OFFLINE=1` forbids the network; a run then stops at the first missing
  file and names it. The store is not part of the repository.
- **Provenance.** Every Parquet product carries, in its metadata, the configuration and its SHA-256,
  every data file with its role, its SHA-256 and (for files the store downloaded) its URL, the kinds of
  EOP rows used (final, rapid, predicted) and the stations that ran without a model (no ocean-loading
  coefficients, troposphere from the climatology, no known mount). `doppio sfxc` writes the same as
  `<EXPERIMENT>.provenance.json`.
- **In the repository**: catalogues and tables under `crates/*/data` (ITRF2020, ICRF3, IVS antenna
  files, pypride's legacy catalogues), the GPT3 grid and the Radio Fundamental Catalogue under
  `crates/doppio-data/bundled`, samples of
  real data under `crates/*/tests/data`. Origin and terms of each are in [REFERENCES.md](REFERENCES.md).

## Crates

| crate | what |
|---|---|
| `doppio-core` | constants, vectors, the typed two-part epoch, shared traits |
| `doppio-earth` | Earth orientation: EOP series, IAU 2006/2000A, rotation and its rate |
| `doppio-ephem` | SPK reader, kernel pool, tabulated and Kepler orbits |
| `doppio-station` | station and source catalogues, tides, loading, antenna models |
| `doppio-media` | troposphere, ionosphere, solar plasma |
| `doppio-io` | VEX, SFXC `.del`, uplink tables, DSN ODF, ESA level-2 Doppler, PRIDE detections |
| `doppio-data` | the data store |
| `doppio-model` | light time, far- and near-field delay, Doppler, pointing, uvw |
| `doppio-validate` | vgosDB and NGS readers, least squares, the verification experiments |
| `doppio` | the pipeline: configuration, legacy registry, context, tables, provenance |
| `doppio-cli`, `doppio-py`, `doppio-tui` | the binary `doppio`, the Python package `doppio`, the binary `crema` |

How they fit together: [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md).

## Status and known gaps

Version 0.1.0, assembled in November 2026, developed and run on macOS (arm64) only. The command line and
the library produce the products listed above for the two reference experiments (GR035 with 29
stations, EM081c with 11). What is missing or untested:

Model

- Not modelled: ocean pole tide loading (0.4-1.0 ps rms against Calc 11), atmospheric tidal and non-tidal
  loading, the second-order solar term of the consensus model (needed within about 2 deg of the Sun),
  light deflection in pointings, space-borne stations and GNSS targets.
- Troposphere: no gridded VMF3, so a station missing from the TU Wien site list runs on the GPT3
  climatology (for GR035: Cebreros, Malargue, Yamaguchi) and is named in the provenance; the site
  files carry no gradients; ray-traced delays are not implemented.
- The near-field (light-time) model fails for a body farther than the planetary ephemeris reaches back
  in light time (about 1e7 au). Natural sources go through the far-field model.
- One-way Doppler takes a constant on-board frequency only. The ramped uplink is covered by synthetic
  tests; no real observation of the test data falls on a ramp.
- Experiment-level Doppler takes the uplink table as it is. The legacy table of GR035 is wrong at three
  places; the verification experiment corrects them by hand, the pipeline does not.
- Under DE405 or DE421 the GMs remain those of DE440. SPK types 5, 10, 14, 15, 17 and 20 are not read.
- Undecided conventions: whether the diurnal solid-tide argument follows the IERS routine or the equation
  of the Conventions (0.04-0.25 ps); which ionospheric mapping is the default for CODE maps (6.9 % of the
  slant delay at 10 deg); the reference model of the IERS pole offsets (0.06-0.2 mas).

Stations

- Seventeen stations, among them the uplink stations New Norcia, Cebreros, Malargue and DSS-14, have
  catalogue coordinates taken from pypride, unverified (the public ESA kernel disagrees with the pypride
  row by 3 m for New Norcia). Agency values for New Norcia, DSS-63 and DSS-14 were derived for the Doppler
  experiment and are applied there as configuration overrides, not in the catalogue.
- An epoch outside every ITRF2020 solution interval of a station is an error (for example DSS-15 after
  2010-04-04, Mauna Kea before 2000-04-26, gaps at TIGO Concepcion).

Products and interfaces

- The SFXC tables were read back by two independent readers; no correlation was run on them. Their
  phase column is zero. The delay column leaves ionosphere and solar plasma out unless
  `--ionosphere group|phase` asks for them: a correlator applies one delay to the sample shift and to
  the fringe phase, and a dispersive delay has opposite signs for the two. pypride wrote the group
  sign, which moves the GR035 phase-referenced position by (-0.39, +0.05) mas with 0.25 mas scatter.
- pypride's text products are not written. There is no single-epoch mode on the command line.
- A spacecraft scan of a schedule is computed as a far-field source, without a warning, if `--spacecraft`
  is forgotten altogether.
- Python: the tests were run on Python 3.13 on macOS only. The release workflow builds wheels for Linux
  (x86_64, aarch64) and macOS (arm64, x86_64) and checks only that each installs and starts.
- crema is the newest part: it was connected to the pipeline on the day this was written, and only
  its text snapshots were exercised for this README.

Verification and housekeeping

- No visibilities of either paper were reprocessed, and the conclusions about the papers depend on
  configurations that were never recorded (see the verification page).
- Against Calc: delay rates, S band and mounts other than azimuth-elevation were not compared.
- CI (`.github/workflows/ci.yml`) runs fmt, clippy and the tests on Linux without a data store, so the
  data-dependent tests skip there; they have only been run on macOS. CI is pinned to Rust 1.92.
- All timings are from the optimised dev profile on one laptop.
- Several bundled catalogues and two ported algorithms come from sources that state no licence; they
  are redistributed with attribution ([REFERENCES.md](REFERENCES.md)).

## How to cite

If doppio is used in published work, please cite the papers that describe the models it descends from
(`CITATION.cff` has them in machine-readable form):

- Duev, D. A., Molera Calvés, G., Pogrebenko, S. V., et al. 2012, "Spacecraft VLBI and Doppler tracking:
  algorithms and implementation", A&A 541, A43 (arXiv:1203.4408)
- Duev, D. A., Pogrebenko, S. V., Cimò, G., et al. 2016, "Planetary Radio Interferometry and Doppler
  Experiment (PRIDE) technique: A test case of the Mars Express Phobos fly-by", A&A 593, A34
  (arXiv:1606.05841)
- pypride: https://github.com/dmitryduev/pypride

doppio corrects defects of pypride that are listed in `crates/doppio/src/legacy.rs`; results obtained
with it are not interchangeable with pypride results at the level of those defects.

## Licence

MIT (`LICENSE`). Third-party material keeps its own terms and is credited where it is used and in
[REFERENCES.md](REFERENCES.md).
