# doppio architecture

doppio computes radio-interferometric observables for natural sources and spacecraft: VLBI delays
(far-field and near-field), Doppler (1/2/3-way), pointings and uvw, and writes the delay tables of the
SFXC correlator. It is the Rust successor of [pypride](https://github.com/dmitryduev/pypride)
(Duev et al. 2012, A&A 541, A43; 2016, A&A 593, A34).

How to use it: [CLI.md](CLI.md), [PYTHON.md](PYTHON.md). What it was checked against:
[VERIFICATION.md](VERIFICATION.md). Third-party material: [../REFERENCES.md](../REFERENCES.md).

## Crates

One workspace (`Cargo.toml`, Rust 1.92, edition 2024), fifteen crates under `crates/`.

| crate | owns | workspace dependencies | notable external ones |
|---|---|---|---|
| `doppio-core` | constants, `Vec3`/`Mat3`, the typed two-part `Epoch<S>`, the leap-second table, `Body`, `Ramp`, the cross-crate traits (`Ephemeris`, `EarthOrientation`, `GroundSite`, `Worldline`), `Error` | - | thiserror |
| `doppio-earth` | EOP series (C04, finals2000A) and their interpolation, zonal tides, sub-daily EOP and libration, IAU 2006/2000A, the ITRS to GCRS rotation and its exact rate | core | sofars |
| `doppio-ephem` | DAF/SPK reader (types 1, 2, 3, 8, 9, 12, 13, 18, 19, 21), kernel pool, GMs, time ephemeris, tabulated and Kepler orbits | core | sofars |
| `doppio-station` | station and source catalogs (ITRF2020, ICRF3 and fallbacks), solid tide, pole tide, ocean loading, antenna models (axis offset, thermal and gravitational deformation), geodesy, az/el | core | - |
| `doppio-media` | troposphere (VMF3 site-wise and gridded, VMF1, GPT3 and older mapping functions), ionosphere (IONEX maps), solar plasma, refraction | core | flate2, newtua-lzw-z |
| `doppio-io` | two-bit VDIF and Mark 5B, VEX recording layouts, SFXC `.cor` and `.del` tables, FITS-IDI correlator output, UVFITS visibilities, FITS images, uplink ramp tables, DSN ODF, ESA level-2 Doppler, PRIDE Fdets | core | - |
| `doppio-data` | the data store: download, manifest with SHA-256, resource registry (EOP, kernels, ESA orbit kernels, IONEX, VMF, catalogs), packs | core | ureq, sha2, serde |
| `doppio-model` | light-time solver, far-field (consensus) and near-field delay, Doppler, station clocks, pointing, uvw | core | - |
| `doppio-fringe` | FX correlation and narrow-band tracking, fringe fitting of correlated spectra (lag transform, peak, SNR), outlier flagging, phase connection (wrapped Kalman filter), the phase-referenced astrometric solve (dirty image, ambiguities, least squares, Gaussian fit), station phase, delay and rate of a scan from all baselines (`antenna`) and their connection and transfer in time (`transfer`); frifit's defects as switches; feature `gpu`: the dirty image on the GPU | core | rustfft, wgpu and cudarc (both optional backends) |
| `doppio-image` | calibrated visibilities to a dirty image and a position: the visibility set, natural, uniform and robust weighting, the direct transform and a non-uniform FFT (FINUFFT's kernel; grid, degrid and FFT behind a `Backend` trait with a CPU implementation, generic over `f32`/`f64`, coordinates prepared in `f64`), the fitted beam, the point-source and Gaussian fit to the visibilities with Fisher and scan-bootstrap errors and a comparison of the competing lobes of the likelihood; `synth`: synthetic observations and nodding runs between several sources, with station clock, troposphere, ionosphere and phase-slip errors, for tests here and of the calibration | core | rustfft, rayon |
| `doppio-validate` | readers of netCDF-3, vgosDB and NGS files, a least-squares fit, the Calc "stage A" check; under `examples/`, the verification experiments | core (the examples: the pipeline) | - |
| `doppio` | the pipeline: configuration, legacy-defect registry, `Context`, the observation-level calls, experiment tables (Arrow), Parquet with provenance, `.del` writer, fringe tables from spectra and a schedule or from a FITS-IDI file, re-referenced to doppio's model on request, UVFITS and FITS-IDI files to a visibility set, an image and a position, phase referencing of a target to its calibrator (`phaseref`) | core, earth, ephem, station, media, io, data, model, fringe, image | arrow, parquet, rayon, toml |
| `doppio-cli` | the binary `doppio` | doppio | clap, anyhow |
| `doppio-py` | the Python package `doppio` (a `cdylib`, built with maturin) | doppio | pyo3, numpy, pyo3-arrow |
| `doppio-tui` | the binary `crema`, a terminal UI: with a VEX file its scene is computed by the pipeline, without one it shows a built-in synthetic scene (badged DEMO) | doppio | ratatui, crossterm |

```
                 +-- doppio-earth ----+
                 +-- doppio-ephem ----+
                 +-- doppio-station --+
doppio-core -----+-- doppio-media ----+---- doppio ----+-- doppio-cli   (doppio)
                 +-- doppio-io -------+                +-- doppio-py    (Python: doppio)
                 +-- doppio-data -----+                +-- doppio-tui   (crema)
                 +-- doppio-model ----+
                 +-- doppio-fringe ---+
                 +-- doppio-image ----+
                 +-- doppio-validate   (readers and fit; its examples run the pipeline)
```

Rules that the graph enforces:

* The library crates depend on `doppio-core` only and never on each other. They exchange values through
  the traits of `doppio-core` (a station is a `GroundSite`, an orbit is a `Worldline`, ...).
* The physics crates never touch the network or the clock: they take bytes, paths and typed values.
  Only `doppio-data` downloads. Only `doppio` wires providers together.
* The front ends compute nothing: every number of the CLI and of the Python package comes from the
  pipeline crate, and so does the scene of the TUI when it is given an experiment (its built-in demo
  scene comes from simple self-contained models).
* `doppio` uses `doppio-validate` in its data tests and `doppio-validate` uses `doppio` in its examples:
  both are dev-dependencies, so there is no cycle between the libraries.

## From a VEX file to tables

The path of `doppio delay`, `doppio sfxc` and of the experiment calls of the Python package:

1. **Parse.** `doppio_io::Experiment::parse` reads the VEX file into scans, stations, sources, modes
   (frequencies) and `$CLOCK` entries. `doppio::experiment_span` gives the UTC span.
2. **Configure.** `doppio::Config` (plain data, TOML in and out; `crates/doppio/config.example.toml` lists
   every key and is tested to equal `Config::default()`). The default is the current model. Spacecraft are
   `[[spacecraft]]` tables: an ESA mission name, SPK files, a Horizons table or a CCSDS OEM file.
3. **Load.** `Context::new(config, t0, t1)` resolves what the span needs through `doppio_data::Store`
   (`$DOPPIO_DATA`, else `~/.doppio`): leap seconds first, then planetary and spacecraft kernels, EOP, the
   station and source catalogs with ocean-loading coefficients, and troposphere and ionosphere tables per
   day. A missing file is an error that names the file, the store and the URL; with `DOPPIO_OFFLINE=1`
   nothing is fetched. `Context::builder` takes any provider from the caller instead (this is how the
   offline tests run on an analytic solar system). Building an observer for a station missing from the
   VMF3 or V3GR site product loads its grid and adds the files to the provenance. The context is `Sync`.
4. **Plan.** `doppio::Plan`: the time step, the stations, the frequency of the dispersive terms and which
   VEX sources are near-field targets (`("M36*", "mex")` or `("@target", "mex")` for all sources
   marked `source_type = target`). Every other source is a far-field source at its VEX coordinates.
5. **Compute.** `doppio::delays`, `doppler`, `pointings`, `uvw` (and `delays_against`, `uvw_against` for a
   reference station other than the geocenter) evaluate the observation-level call for every row of
   scans x stations x epochs in parallel (rayon) and return one Arrow `RecordBatch`: `mjd` (Int32), `sec`
   (Float64), scan, station, source, then one nullable Float64 column per contribution.
6. **Write.** `doppio::write_parquet` stores the table with its `Provenance` in the file metadata (the
   configuration and its SHA-256, every data file with role, hash and, for downloaded files, URL, the kinds
   of EOP rows used, the stations that ran without a model). What the table was computed for (product, experiment,
   plan, link, count) is its own schema metadata `doppio.product`. `doppio::write_del` writes one SFXC delay table
   per station; its delay column leaves the dispersive terms out unless `Dispersive::Group` or `Phase` asks for them,
   its u, v, w run from the station to the geocenter as SFXC's generator has them (minus the table's), and
   `doppio::del_doppler_phase` fills the phase column of the spacecraft scans on request.

The observation level is usable on its own: `Context::observer` / `Context::geocenter`, `Context::target`
(a spacecraft of the configuration, a solar-system body, then a radio source) and `Context::delay`,
`Context::doppler`, `Context::pointing`, `Context::uvw`. Each returns a struct with every contribution
separate (`Delay`, `StationTerms`, `Doppler`, `LegTerms`, `Pointing`). A term that is not modeled is
`None` (null in a table), never zero.

What `Context::delay` does for one row:

* the reference epoch is the UTC at which the wavefront reaches station 1, converted to TT and TDB;
* each station becomes a `Site` (catalog position and velocity, solid tide, pole tide, ocean loading) and,
  through the Earth orientation, a GCRS state;
* a natural source goes through the far-field model (IERS consensus formula plus three higher-order terms;
  `far_field = "consensus"` gives the bare formula), a target with a worldline through the light-time
  (near-field) model;
* per station: troposphere (VMF3 site product, with gradients if V3GR is chosen; the gridded product
  where the site product lacks the station, read when the station is first used; GPT3 behind both),
  ionosphere (CODE
  maps), optionally solar plasma, axis offset (at the vacuum elevation), thermal and gravitational antenna
  deformation, az/el;
* the total is the sum; `Delay::phase_delay` flips the dispersive terms; the station clock of the VEX file
  is reported and never added.

## The physics in one paragraph

Stations are `GroundSite`s (GCRS state at TT). `doppio-model` lifts them to BCRS worldlines with the
full relativistic GCRS to BCRS transformation (scale, Lorentz contraction, relativity of simultaneity)
and solves light-time equations in the BCRS with the gravitational delay *inside* the iteration. The
near-field delay is the difference of two down-leg solutions sharing one emission event, evaluated
differentially so that f64 round-off stays at the femtosecond level; the far-field delay is the IERS
consensus model. Doppler is the exact time derivative of the light-time equation (instantaneous) or its
quadrature over the count interval (what a closed-loop receiver measures). Station clocks realize TT.
Media, antenna and clock terms are separate, individually reportable contributions added by the pipeline.

## Time scales and the epoch type

`doppio_core::Epoch<S>` is an integer MJD day plus f64 seconds of that day, typed by scale: `Utc`, `Tai`,
`Tt`, `Tdb`, `Ut1`.

* Resolution is about 1.5e-11 s; a single f64 of seconds past J2000 has 6e-8 s, which is 500 Hz of X-band
  Doppler when differenced. The scale is part of the type, so UTC cannot be passed where TDB is expected.
* `Utc` is the only scale with leap seconds: `23:59:60.x` is a valid label on a leap-second day, and
  arithmetic on UTC goes through `shift`, which uses the leap-second table. The other scales are `Uniform`
  and support `+`, `-` with seconds.
* The leap-second table is process-global, read without a lock, and installed by the context from the
  store before anything else is loaded.
* Conversions: `Utc -> Tai -> Tt` by the table and the constant 32.184 s; `Tt -> Tdb` by the `Ephemeris`
  trait (`tdb_minus_tt`: the time-ephemeris segment of the kernel if one is loaded, else the Fairhead and
  Bretagnon series); `Utc -> Ut1` by the EOP series. Station clocks realize TT.
* Tables store an epoch as `mjd` and `sec`. `Epoch::parse` accepts ISO strings and VEX epochs
  (`2013y363d07h09m00s`).
* Delays and light times are plain `f64` seconds formed from *differences of light times*, never from
  differences of epochs collapsed to one f64. The reference epoch of an observation is the arrival of the
  wavefront at station 1.

## Conventions (binding)

* **Units**: SI only: meters, seconds, radians, hertz. Convert at the parser, never later.
* **Frames**: BCRS (ICRF axes, origin at the solar-system barycenter, TDB-compatible) for everything
  barycentric; GCRS and ITRS station coordinates are TT-compatible (ITRF scale). One planetary ephemeris
  per run: barycenters of different DE versions are about 100 km apart and must never be mixed.
* **Signs**: delay `tau = t2 - t1` (arrival at station 2 minus arrival at station 1); with the geocenter as
  station 1 this is the convention of SFXC. Per-station terms are arrival-time increments; a baseline term
  is station 2 minus station 1. Dispersive terms carry the group sign in a delay and the phase sign in
  Doppler.
* **Rotation**: `Rotation { m, dm }` maps ITRS to GCRS; `dm` is the exact time derivative (LOD,
  sub-daily UT1 and precession-nutation rates included).
* **Errors**: `doppio_core::Result`. Missing data is an error, never a silent zero.

## Where the legacy switches live

Where pypride deviated from the correct model, or used an input that has since been superseded, doppio
implements the current model by default and a switch that reproduces the defect, with a test that
measures its size. This is how the residuals of the 2012 and 2016 papers were re-derived term by term.

* **The registry** is one static table, `doppio::legacy::DEFECTS` in `crates/doppio/src/legacy.rs`: 33
  entries with id, title, location in the pypride source (`file:line`), which observables it affects, the
  measured size, and a function that sets what the defect stands for in a `Config`.
* **The switches themselves** are fields of the option structs of the crate that owns the physics:
  `doppio_model::ModelOptions` (`legacy_double_shapiro`, `legacy_shapiro_rate_bracket`,
  `legacy_point_mass_earth_clock`, `legacy_no_simultaneity`, `legacy_earth_shapiro`,
  `legacy_receiver_velocity`), `doppio_earth::EarthOptions`, the displacement options of `doppio-station`,
  the ionosphere options of `doppio-media`, the kernel options of `doppio-ephem`. Superseded inputs are
  ordinary configuration values (`[eop] series = "c04-08"`, `[ephemeris] planets = "de405"`,
  `[media] troposphere = "vmf1"`). Four defects of the product layer (`dec-sign`, `mode-frequency`,
  `ramp-first-match`, `del-negate-phase`) are handled in the pipeline crate.
* **In a configuration**: `[legacy] enable = ["double-shapiro", ...]`, or the `legacy_*` keys of each
  section. `Config::legacy()` enables everything; of the mutually exclusive choices it ends on 14 C04 and
  DE405. Ids are applied once, when a configuration is loaded or by `Config::enable_legacy`, in list order;
  a key set against an enabled id is refused (`Config::from_toml`, `Config::validate`), never overridden.
* **In the front ends**: `doppio --legacy ID,...|all`, `doppio museum` (the registry, or the measured
  change of an experiment per defect), `doppio.DEFECTS` and `doppio.config(legacy=True)` in Python.
* **Limits**: the registry describes pypride as it is in its public history (from 2015-09-07); it cannot
  cover the unrecorded code of 2011-2014. `Config::legacy()` is not a replay of a pypride run (it ends on
  an EOP series that did not exist when the papers were written).

## Data store and provenance

`doppio-data` keeps every external file under one root with a manifest (`manifest.json`: path, URL,
size, SHA-256, fetch time). Resources are typed (`doppio_data::Resource`); packs name groups of them
(`core`, `legacy-de`, `mex-gr035`, `vex-em081`, `vgosdb`). Files placed by hand are used as they are and
hashed for the provenance, and so is the inflated copy of a `.gz` or `.Z` download, of which the manifest
has no hash.
`doppio data fetch|update|ls|verify|refresh|prune` are the command-line view of it. The provenance of a product names
every file that entered it.

## Tests, oracles, verification

* **Oracles.** Models are tested against independent implementations (ERFA, SPICE, IERS reference cases,
  Calc via vgosDB, mpmath). The generators are Python scripts in `tools/oracle/`; their output is committed
  as JSON under `crates/*/tests/fixtures/`, real-data samples under `crates/*/tests/data/`, so
  `cargo test --workspace` is offline and needs no Python.
* **Data-dependent tests** need the store (`DOPPIO_DATA`); without it they print SKIP and pass.
* **Verification experiments** are the examples of `doppio-validate` (`gr035_offsets`, `em081c_offsets`,
  `gr035_doppler`, `calc_end_to_end`). Each aborts if one of its built-in checks fails and writes its
  numbers to `docs/verification/<name>.json`; the reports beside them were reconciled with two referees
  each. Summary: [VERIFICATION.md](VERIFICATION.md).
* **Python**: the pytest suite in `crates/doppio-py/tests` (the crate has no Rust tests: an extension
  module cannot link a test binary).

## Layout

```
crates/                 the fifteen crates
crates/*/data           bundled catalogs and tables (see REFERENCES.md)
crates/*/tests/data     real-data samples used by the tests
crates/*/tests/fixtures oracle output (JSON)
docs/                   this file, CLI.md, PYTHON.md, VERIFICATION.md, verification/
tools/oracle/           Python generators of the fixtures
data/                   the data store of a checkout (not in the repository)
```
