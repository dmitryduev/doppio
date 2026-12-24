# The grounds

What is left at the bottom of the cup. The [README](../README.md) says what doppio is and how to try
it; this page holds what you want to know before you rely on it: what changed since pypride, what is
missing, where the data comes from, how the code is laid out and how to build it yourself.

- [Why it exists](#why-it-exists)
- [Three ways in, at length](#three-ways-in-at-length)
- [Upgrading to 0.5.0](#upgrading-to-050)
- [Upgrading to 0.4.0](#upgrading-to-040)
- [Upgrading to 0.3.0](#upgrading-to-030)
- [Building from source](#building-from-source)
- [What ships, what is downloaded](#what-ships-what-is-downloaded)
- [Data and provenance](#data-and-provenance)
- [What is new relative to pypride](#what-is-new-relative-to-pypride)
- [Crates](#crates)
- [Status and known gaps](#status-and-known-gaps)
- [Where the README's timings come from](#where-the-readmes-timings-come-from)

Elsewhere: [what you can do with it](USE-CASES.md), [command line](CLI.md), [Python](PYTHON.md), [crema](../crates/doppio-tui/README.md),
[verification](VERIFICATION.md), [agents](AGENT.md), [architecture](ARCHITECTURE.md),
[what comes from where](../REFERENCES.md), [releasing](RELEASING.md),
[contributing](../CONTRIBUTING.md).

## Why it exists

The two papers written with pypride (Duev et al. 2012 and 2016) each report the spacecraft about 1 mas
off its a priori position, a one-euro coin seen from about 4800 km, and neither explains why. I rewrote
the whole thing to find out whether that was a bug.

- **Mars Express, 2016: not a bug of the delay model, as far as it can be reconstructed.** Two a
  priori inputs of the time, the DE405 ephemeris and the calibrator's catalog position, reproduce the
  offset to 0.2-0.5 mas.
- **Venus Express, 2012: 1.3 mas in declination, still not explained.** Rewriting it in Rust does not
  explain Venus. [The suspects](VERIFICATION.md).
- **Found on the way: 33 places** where pypride deviated from the current model or used an input that has
  since been superseded. Each is measured and kept behind a switch that brings it back, so that old
  results can be re-derived term by term.

```
$ doppio museum double-shapiro
double-shapiro
  Gravitational delay of all bodies but the Earth counted twice in the near-field (Moyer) delay
  affects   delay
  pypride   vintlib.py:16923 (also 16561, 16894-16910)
  measured  +-479 ps diurnal on a geocenter-station baseline at the GR035 (MEX) geometry, +-593 ps at EM081c (VEX)
  enable    --legacy double-shapiro   or   [legacy] enable = ["double-shapiro"] in the configuration
```

Line 16923. It was a long PhD.

## Three ways in, at length

**`doppio`, to compute.** It takes a schedule (a VEX file). Yours will do; the samples are in the
repository:

```
git clone https://github.com/dmitryduev/doppio && cd doppio
VEX=crates/doppio-io/tests/data                          # GR035.vix, em081c.vex, ramp.mex, ...
doppio data fetch $VEX/GR035.vix --spacecraft mex        # optional: ahead of time, what the run would fetch anyway
doppio delay $VEX/GR035.vix --scan No0122,No0123 --stations Hh,Ur --step 30 \
       --spacecraft mex --near-field 'M36*,MEXFLYBY'
```

```
                    utc  scan    station  source                delay[s]  tropo[ps]  iono[ps]  axis[ps]  thermal[ps]  el[deg]
2013-12-28T22:49:30.000  No0122  Ur       J1232-0224  -0.013791912954560     9376.1     247.6       6.1        -6.03   40.303
2013-12-28T22:50:00.000  No0122  Ur       J1232-0224  -0.013804029756465     9367.9     247.5       6.1        -6.03   40.346
...
GR035: 20 delays (10 near field) against the geocenter in 0.0 s; ephemeris de440s, EOP rows final 4 / rapid 0 / predicted 0
...
```

`--spacecraft mex` loads the orbit of the ESA mission; `--near-field` says which sources of the schedule
are the spacecraft. In GR035, `--near-field @target` also works because all sources marked
`source_type = target` are Mars Express. Leave both
out and Mars Express is promoted to a quasar, with a note only because this schedule marks its targets;
the silence for one that does not is on the list of known gaps. A station that neither the builtin
catalog nor the fetched one of SCHED has runs on its VEX coordinates, an antenna without a known
mount on the mount of the VEX file, and the run says so. Doppler, SFXC tables, Parquet with
provenance and `--json` on everything:
[docs/CLI.md](CLI.md), every command with its real output.

**`crema`, to look.** The picture at the top is this command:

```
crema $VEX/GR035.vix --spacecraft mex --near-field 'M36*,MEXFLYBY' --uplink $VEX/ramp.mex
```

It has nine screens, mission control and the museum among them. Without a file `crema` browses the
spacecraft and the stations, and its Plan tab is `doppio plan` in pictures. `?` explains a screen, `q` quits.

| ![crema, the orrery: the inner solar system on 2013-12-29](../crates/doppio-tui/docs/orrery.svg) | ![crema, the solar-system view about Mars: the orbit of Mars Express](../crates/doppio-tui/docs/explore-solar-orbit.svg) |
|---|---|
| The inner solar system on the day: Mars 11.6 light-minutes from Earth | The orbit of Mars Express about Mars, 7 hours a lap, to scale |
| ![crema, the sky around JUICE with calibrators and its track over four days](../crates/doppio-tui/docs/explore-juice-sky.svg) | ![crema, the uv-plane: coverage of GR035 and its dirty beam](../crates/doppio-tui/docs/uv.svg) |
| The sky around JUICE: calibrators of the RFC, 3C 279 under two degrees away | The uv coverage of GR035 on Mars Express and the beam it makes, 0.83 × 0.65 mas |

The rest of the gallery, every screen with its keys: [crates/doppio-tui/README.md](../crates/doppio-tui/README.md).

**`import doppio`, to script.** This runs from the plain install and fetches what it needs (for this
flyby about 100 MB, and 19 s the first time):

```python
import doppio

config = {"spacecraft": [{"name": "mex", "mission": "mex"}]}
ctx = doppio.Context(config, start="2013-12-28T17:40:00", stop="2013-12-29T18:30:00")

d = ctx.delay(doppio.GEOCENTER, "HARTRAO", "mex", "2013-12-29T02:00:00", frequency=8.42e9)
print(d.total, d.geometric, d.troposphere, d.ionosphere, d.axis_offset)   # seconds, each term separate

f = ctx.doppler("HARTRAO", "mex", "2013-12-29T02:00:00", uplink=7_166_445_042.992,
                turnaround=880 / 749, tx="NWNORCIA", count=10.0)
print(f.frequency, f.frequency - f.vacuum)                                # Hz
```

Whole experiments come back as Arrow tables, and every number is the Rust pipeline's:
[docs/PYTHON.md](PYTHON.md).

**Agents.** Use the [LLM guide](AGENT.md) to find the command for a job, to
[propose observations](AGENT-PLANNING.md) for review in `crema` or to
[work with recordings](AGENT.md#correlate-recordings). Keep the JSON report for analysis. Follow
progress in a terminal, an offline HTML snapshot or a [local MCP App](AFFOGATO.md).

The first `doppio plan` of the README fetches 65 MB: the planetary ephemeris, Earth orientation and
leap seconds (42 MB; `doppio data fetch core` gets them ahead of time), the orbit of JUICE and a table
of antenna sensitivities. Positions of stations, sources and calibrators ship inside.

Six ESA missions load by name (`--spacecraft mex`, `vex`, `juice`, `mpo`, `tgo`, `rosetta`); any other
orbit (SPICE kernels, a Horizons table, a CCSDS OEM file) is a `[[spacecraft]]` table in the
configuration. `doppio plan` knows 31 spacecraft and takes anything JPL Horizons has. An uplink antenna
the catalog lacks (DSS-53, -54 and -55 at Madrid, say) comes from a SPICE station kernel:
`[stations] kernels = ["earthstns"]`.

Parquet files and SFXC tables record every data file that went into them, with its SHA-256 and, for what
doppio downloaded, its URL. Ten years from now "which ephemeris was that" will have an answer. For the
2016 paper it had to be inferred.

Coming from pypride: VEX goes in; Parquet, JSON, SFXC `.del` tables and VEX come out. pypride's text
products are not written, and `--legacy all` switches all 33 defects back on (pypride as its public
history has it, not a replay of a particular run).

## Upgrading to 0.5.0

- Update parsers of `info --json` and `plan --json`. The keys `in_catalogue` and
  `setup.polarisation` became `in_catalog` and `setup.polarization`. Python `plan()` follows
  suit. The old input spellings still work. Recorded configurations retain `catalogue` for
  reproducible hashes. See [spellings](CLI.md#spellings).
- Check old configurations for repeated gravitating bodies, duplicate spacecraft names,
  nonfinite values or negative plasma density. These inputs now fail validation.
- Use [FITS-IDI or UVFITS](CLI.md#image) with their own phase conventions. The UVFITS
  reader and writer conjugate the visibility. Preserve the recorded baseline order.
  Investigate warnings about missing coordinates or reversed projections before interpreting
  the sign of an offset. Simultaneous pointings stay separate.
- For [phase referencing](CLI.md#phaseref), check the calibrated fraction, suspected
  phase jumps, ambiguous lobes and the check source. A formal fit error excludes orbit,
  reference position and structure errors. Inspect [X-Y measurements](XY_DIAGNOSTICS.md)
  before interpreting a line that disagrees with the continuum.
- [Imaging](DECONVOLUTION.md) defaults to a dirty map. Phase self-calibration loses
  absolute position. Fit the original referenced visibilities for astrometry.
  [Inverse referencing](INVERSE.md), [atmospheric fits](NUISANCE.md) and
  [MultiView](MULTIVIEW.md) ship in the Python package and need explicit physical bounds.

## Upgrading to 0.4.0

`doppio fringe` flags a fringe whose lag peak stands less than 7 deviations above its
background and leaves it out of the phase connection; where a scan has such an interval it looks for
a fringe rate and removes it. Its table has two more columns, `detection` and `rate`. `--detection 0
--rate-search never` gives the 0.3 behavior. Delay and Doppler tables follow VEX clock changes
within a scan, which moves the values after such a change. See the
[fringe guide](https://github.com/dmitryduev/doppio/blob/v0.4.0/docs/CLI.md#fringe).

## Upgrading to 0.3.0

The u, v and w columns in SFXC `.del` files now match the sign of
SFXC's own generator. Remove any sign reversal you applied to those files. Parquet and library
UVW values keep their previous convention. Doppler phase correction is opt-in. See the
[SFXC guide](https://github.com/dmitryduev/doppio/blob/v0.3.0/docs/CLI.md#4-the-delay-tables-for-sfxc).

## Building from source

From a clone doppio needs Rust 1.92 or newer ([rustup.rs](https://rustup.rs)); it is developed on macOS
(arm64), and CI builds and tests it on Linux:

```
git clone https://github.com/dmitryduev/doppio && cd doppio
cargo install --locked --path crates/doppio-cli          # the program doppio, into ~/.cargo/bin
cargo install --locked --path crates/doppio-tui          # the program crema

uv tool install maturin                                  # or: pip install maturin
tools/build_wheel.sh && pip install dist/*.whl           # the wheel: doppio, crema and `import doppio`
```

`crema` from a clone: `cargo build -p doppio-tui` gives `target/debug/crema`. With a VEX file its scene is
computed by the pipeline from the data store (GR035 loads in about a second); the built-in scene of
`crema --demo` is synthetic and not for comparison with data.

## What ships, what is downloaded

Static catalogs ship inside doppio (station and source positions, calibrators with flux densities,
antenna tables, ocean loading, the troposphere climatology). Downloaded on first use (the README shows how):
what depends on time (planetary and spacecraft ephemerides, Earth orientation, leap seconds, daily
atmosphere products) and two station catalogs that are GPL-3.0 and therefore not shipped: the
planner's (antenna sensitivities) and the locations catalog of SCHED (the stations outside
ITRF2020 and the RFC). Behind a proxy that inspects TLS, set `DOPPIO_NATIVE_TLS=1`: downloads then trust
the certificates of the system. [REFERENCES.md](../REFERENCES.md) says where every file and every ported
algorithm comes from.

## Data and provenance

- **The data store** (`$DOPPIO_DATA`, else `~/.doppio`) holds everything fetched: `doppio data fetch`,
  `update`, `ls`, `verify`, `refresh`, `prune`. `DOPPIO_OFFLINE=1` forbids the network; a run then stops at the first missing
  file and names it. The store is not part of the repository.
- **Provenance.** Every Parquet product carries, in its metadata, the configuration and its SHA-256,
  every data file with its role, its SHA-256 and (for files the store downloaded) its URL, the kinds of
  EOP rows used (final, rapid, predicted) and the stations that ran without a model (no ocean-loading
  coefficients, troposphere from the grid or from the climatology, no known mount). `doppio sfxc` writes the same as
  `<EXPERIMENT>.provenance.json`.
- **In the repository**: catalogs and tables under `crates/*/data` (ITRF2020, ICRF3, IVS antenna
  files, pypride's legacy catalogs), the GPT3 grid and the Radio Fundamental Catalogue under
  `crates/doppio-data/bundled`, samples of
  real data under `crates/*/tests/data`. Origin and terms of each are in [REFERENCES.md](../REFERENCES.md).

## What is new relative to pypride

| | pypride | doppio |
|---|---|---|
| language | Python 2.7 with a Fortran extension (f2py) | Rust (edition 2024); bindings for Python 3.11 and later |
| ephemerides | JPL binary files (DE403, 405, 421, 430) read by Fortran with the epoch in one double; spacecraft orbits from ESOC text files, interpolated component by component | NAIF SPK kernels read natively (DE440s by default), two-part epochs, one self-consistent ephemeris per run; orbits of ESA missions found through the ESA SPICE Service, or from SPK files, Horizons tables or CCSDS OEM files |
| Earth orientation | one IERS C04 file in the package (05, 08 or 14 C04 over the years); IERS 2010 sub-daily model; UT1-UTC interpolated without zonal-tide regularization | 20 C04, finals2000A beyond its end; IAU 2006/2000A; zonal tides removed and restored around the interpolation; Desai-Sibois 2016 sub-daily model; UT1 libration; exact rotation rate for Doppler |
| station catalog | `glo.sit` / `glo.vel`, solutions of 2005-2008 read at epoch 2000.0 | ITRF2020-u2024 with post-seismic deformation; Radio Fundamental Catalogue 2026c aligned to it for 61 stations outside ITRF2020; pypride rows as a third tier (17 stations); IVS antenna information; on request, stations from SPICE station kernels (DSN, ESTRACK) for what the builtin catalog lacks, then the locations catalog of SCHED |
| troposphere | VMF1 site product, or ray-traced slant delays | VMF3 site product, on request with TU Wien's horizontal gradients (V3GR); the gridded product, reduced to the station height, for stations the site product lacks; GPT3 as the climatology behind both; VMF1 as a legacy input. Ray-traced delays are not implemented |
| ionosphere | IGS maps, interpolated at fixed longitude, applied with the group sign to delays and to Doppler | CODE maps rotated with the Sun between epochs; group sign in delays, phase sign in Doppler; optional solar plasma |
| data handling | catalogs and downloaded products inside the package directory | a data store with a manifest (URL, SHA-256), an offline mode, packs; a missing file is an error that names the file and its URL |
| outputs | SFXC `.del` tables and text tables | Arrow tables with every contribution in its own column, Parquet with the provenance of every input, JSON Lines, SFXC `.del` (v1, v0, legacy header). pypride's text products are not written |
| tests | no test suite in the repository | 437 Rust and 25 Python tests (run on 2026-11-30), with oracles from independent implementations (ERFA, SPICE, IERS test cases, Calc); four verification experiments on real data, each checked by two automated referees (see [VERIFICATION.md](VERIFICATION.md)) |

Where pypride deviated from the correct model, doppio implements the current model and keeps a switch
that reproduces the defect, 33 in all (`doppio museum`, `--legacy`). That is how the old results can
be re-derived term by term.

## Crates

| crate | what |
|---|---|
| `doppio-core` | constants, vectors, the typed two-part epoch, shared traits |
| `doppio-earth` | Earth orientation: EOP series, IAU 2006/2000A, rotation and its rate |
| `doppio-ephem` | SPK reader, kernel pool, tabulated and Kepler orbits |
| `doppio-station` | station and source catalogs, tides, loading, antenna models |
| `doppio-media` | troposphere, ionosphere, solar plasma |
| `doppio-io` | VEX, SFXC `.del`, uplink tables, DSN ODF, ESA level-2 Doppler, PRIDE detections |
| `doppio-data` | the data store |
| `doppio-model` | light time, far- and near-field delay, Doppler, pointing, uvw |
| `doppio-validate` | vgosDB and NGS readers, least squares, the verification experiments |
| `doppio` | the pipeline: configuration, legacy registry, context, tables, provenance |
| `doppio-cli`, `doppio-py`, `doppio-tui` | the binary `doppio`, the Python package `doppio`, the binary `crema` |

How they fit together: [docs/ARCHITECTURE.md](ARCHITECTURE.md).

## Status and known gaps

First released in November 2026, developed and run on macOS (arm64) only. The command line and
the library produce the products the README lists for the two reference experiments (GR035 with 29
stations, EM081c with 11). What is missing or untested:

Model

- Not modeled: ocean pole tide loading (0.4-1.0 ps rms against Calc 11), atmospheric tidal and non-tidal
  loading, the second-order solar term of the consensus model (needed within about 2 deg of the Sun),
  light deflection in pointings, space-borne stations and GNSS targets.
- Troposphere: a station missing from the TU Wien site list (the GR035 uplink stations
  Cebreros and Malargüe) is read from the 1 x 1 degree grid and is named in the provenance. Against the site
  product that is 22 mm rms of slant delay at 10 deg elevation over the 29 stations of GR035, and
  up to 20 mm of zenith delay where the nodes of the grid lie hundreds of meters above or below
  the station (the height reduction assumes a standard atmosphere); such a station has the surface
  weather of the GPT3 climatology for its thermal term and refraction. Under the legacy VMF1
  product it runs on GPT3 altogether. Horizontal gradients are left out unless `[media]
  troposphere = "v3gr"` asks for the products that carry them ([CLI.md](CLI.md#config) has their
  size); ray-traced delays are not implemented.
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
  catalog coordinates taken from pypride, unverified. Agency values for New Norcia, DSS-63 and DSS-14
  were derived for the Doppler experiment and are applied there as configuration overrides, not in the
  catalog.
- Stations from SPICE kernels (`[stations] kernels`) fill in what the catalog lacks. They replace a
  catalog station only where `prefer_kernel` names it, because the public kernels are not better than
  the catalog (all distances in ITRF2020):
  - The ESTRACK kernel of the ESA SPICE Service (`ESTRACK_V07.BSP`: "draft position information",
    geodetic coordinates without velocities) has New Norcia 3.85 m from the catalog on 2013-12-29
    (3.24 m at 2000.0, 4.44 m at 2026.0: the catalog row moves with the plate) and 3.86 m from the
    JPL value adopted for the Doppler experiment; Cebreros 0.54 m and Malargue 22.67 m, of which
    22.2 m in height (the kernel has the site at 1550 m, to the meter). With the kernel's New Norcia
    the mean two-way Doppler residual of Mars Express at that station goes from -5.6 to -16.2 mHz
    (140 ten-second counts of 2013-12-29, sd 11.8 and 12.9 mHz).
  - NAIF's DSN kernel (`earthstns_itrf93_260814.bsp`: DSN 810-005 module 301 Rev. P, ITRF93 at
    2003.0 with a plate-motion velocity per complex) is 0.03-0.10 m from the catalog at 2003.0,
    0.03-0.15 m on 2013-12-29 and 0.08-0.20 m at 2026.0, on the antennas both have (eleven at
    2003.0, ten later) and on DSS-65: its velocities are 4-5 mm/yr from those of ITRF2020 (one
    antenna per complex). The module states 0.03 m per coordinate when measured and "as much as 0.1
    meter" since; its DSS-33 is an estimate "good to a few meters".
  - ITRF93 is brought to ITRF2020 with all 14 published parameters: the DSN module gives its
    coordinates as ITRF93 without qualification. The Doppler report found the table closer to
    ITRF2020 with the rotation alone (43 against 69 mm rms at 2003.0, on eight antennas); doppio
    does not act on that.
  - The alias EARTH_FIXED requires an explicit ITRF93 assumption (`earth_fixed_is_itrf93`). The
    ESTRACK kernel does not say which terrestrial frame its coordinates are in: the transformation
    moves its stations by 0.07-0.21 m at the end of 2013.
  - A kernel station has no mount, axis offset or ocean-loading coefficients; the provenance lists
    it. Only linear two-state PINPOINT segments are read (all that the DSN and ESTRACK
    kernels hold); frame kernels are not read, so a station outside NAIF's DSN numbers has the
    name of its SPK segment.
- The catalog's DSS65 is where that antenna stood before it was moved by 61 m in 2005 (the ITRF2020
  solution is open-ended). The later position is DSS65A in the catalog and DSS-65 in the DSN kernel,
  0.06-0.16 m apart between 2003 and 2026.
- Four builtin stations (Dwingeloo, Evpatoria, Hitachi 32 m, Pushchino) lack antenna parameters.
  SCHED supplies Dwingeloo's when available. Where a mount is still missing, experiment products
  take it and the axis offset from the VEX `$ANTENNA` block, with a note. A call for a station
  by name, and crema, omit the offset when the catalog has no mount.
  None has thermal parameters.
- The SCHED locations catalog is a tier only where the store has it (a run with the network fetches
  it; one without says that it is missing), so the coordinates of a station outside ITRF2020 and the RFC
  can differ between two stores. The provenance names the file and its SHA-256. SCHED replaces
  just one pypride row by default, Dwingeloo's map position, 32 m from the 2018 contribution.
  Names come from `DBNAME`, with `DBCODE` as an alias where free. Six other VEX names are mapped
  by hand (Cambridge, two at Jodrell Bank, VLA1, ASKAP, Kitt Peak). The station names in SCHED's
  separate equipment catalog are not all aliases here.
- An epoch outside every ITRF2020 solution interval of a station is an error (for example DSS-15 after
  2010-04-04, Mauna Kea before 2000-04-26, gaps at TIGO Concepcion).

Products and interfaces

- The SFXC tables were read back by two independent readers. See the [N24L2 calibrator test](CORRELATOR.md) for raw correlation with plain station delays. Their
  u, v, w have the sign of SFXC's own generator (station to geocenter), checked against a table it
  wrote; doppio 0.2.0 wrote the opposite. Their phase column is zero unless `doppio sfxc
  --doppler-phase` asks for the Doppler phase of the spacecraft scans; its sign rests on a reading
  of SFXC's source, and the Python package does not offer it. The delay column leaves ionosphere and
  solar plasma out unless `--ionosphere group|phase` asks for them: a correlator applies one delay
  to the sample shift and to the fringe phase, and a dispersive delay has opposite signs for the
  two. pypride wrote the group sign, which moves the GR035 phase-referenced position by (-0.39,
  +0.05) mas with 0.25 mas scatter.
- A scan with a row inside a leap second cannot be written as an SFXC table: 23:59:60 and 0 h of the
  next day would get the same time tag, so `doppio sfxc` and `write_del` refuse the scan. It is not
  known what SFXC expects there. A version-0 or legacy table at a step that passes over the leap
  second without a row in it (`--step 2` from 23:59:59) is written: its tags are UTC seconds of day,
  so the two rows on either side of it are tagged 1 s apart and are 2 s apart.
- pypride's text products are not written. There is no single-epoch mode on the command line.
- A spacecraft scan of a schedule is computed as a far-field source, without a warning, if `--spacecraft`
  and `--near-field` are both forgotten and the schedule does not mark the source `source_type = target`
  (where it does, a note names the sources).
- Python: the tests that need the data store were run on Python 3.13 on macOS only; CI runs those that
  need none on Linux with Python 3.12. The release workflow builds wheels for Linux (x86_64, aarch64) and
  macOS (arm64, x86_64) and checks only that each installs and starts.
- crema is the newest part: its tests are text snapshots of its screens and comparisons of the numbers on
  them with direct calls of the pipeline, on the demo scene, GR035 and a planned observation of Mars
  Express; nothing in the repository runs it on another experiment.

Verification and housekeeping

- No visibilities of either paper were reprocessed, and the conclusions about the papers depend on
  configurations that were never recorded (see the verification page).
- Against Calc: delay rates, S band and mounts other than azimuth-elevation were not compared.
- CI (`.github/workflows/ci.yml`) runs fmt, clippy, the Rust tests and the Python tests of
  `test_offline.py`, `test_plan.py` and `test_fringe.py` on Linux without a data store, so the data-dependent tests skip
  there (pytest lists the Python ones as skipped; cargo captures the SKIP lines of the Rust ones); they
  have only been run on macOS. CI is pinned to Rust 1.92.
- All timings are from the optimized dev profile on one laptop.
- Several bundled catalogs and two ported algorithms come from sources that state no license; they
  are redistributed with attribution ([REFERENCES.md](../REFERENCES.md)).

## Where the README's timings come from

- The JUICE plan and the Python block were run from the wheel on PyPI (0.1.0) with an empty data store
  and the network, on 2026-11-30: the plan took 17 s and left 65 MB in the store, the Python block 19 s
  and 103 MB more. Their output is the same as on the store of the repository.
- The `doppio delay` and `doppio museum` blocks are the output of the program on the store of the
  repository with `DOPPIO_OFFLINE=1`.
- The complete GR035 `sfxc` run (29 stations, 796 404 delays at 1 s, 301 911 of them near field) took
  5.3 s on a 16-core laptop.
- The two `data fetch` timings of [docs/CLI.md](CLI.md), 10 s for the core pack (its files are downloaded
  side by side) and 15 s for what GR035 needs, are from an empty store.
