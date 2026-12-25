# doppio from Python

The `doppio` package wraps the Rust pipeline and includes three NumPy workflows.
[Inverse phase referencing](INVERSE.md) transfers phases from a carrier to a weak continuum
source. [Atmosphere fitting](NUISANCE.md) estimates the position with wet delay and electron
content. [MultiView](MULTIVIEW.md) interpolates from surrounding calibrators. The native
extension releases the GIL during long calculations and returns frozen objects, NumPy
arrays or Arrow tables.

The examples include transcripts of real sessions on the repository's data store (Python 3.13.11,
numpy 2.5.5, pyarrow 26.0.1, polars 2.1.0, maturin 1.16.0, macOS, Apple M4 Max with 16 cores).
Timings were taken with the dev profile while other builds were loading the machine (load
average 20 to 35): read them as orders of magnitude. Absolute paths are shortened and long output
lines wrapped; nothing else is edited.

## Build and install

```
uv pip install --python .venv/bin/python maturin pytest pyarrow polars
cd crates/doppio-py
VIRTUAL_ENV=$PWD/../../.venv ../../.venv/bin/maturin develop --uv
```

The abi3 wheel supports CPython 3.11 and later. Check `doppio.__version__` and
`doppio.__file__` in the interpreter you use for analysis. The installed package includes
`__init__.py`, `__init__.pyi`, `py.typed`, the native `doppio` extension and
`astrometry.py`, `nuisance.py` and `multiview.py`. Building with `maturin develop`
installs the Python package. See [release packaging](RELEASING.md) for the CLI and TUI.

Data come from the store `$DOPPIO_DATA` (else `~/.doppio`) and are fetched on first use. The
sessions below ran with

```
export DOPPIO_DATA=/path/to/doppio/data DOPPIO_OFFLINE=1
```

## One observation at a time

```python
>>> import numpy as np, doppio
>>> config = {"spacecraft": [{"name": "mex", "mission": "mex"}]}
>>> ctx = doppio.Context(config, start="2013-12-28T17:40:00", stop="2013-12-29T18:30:00")
>>> ctx
Context(2013-12-28T17:40:00.000 UTC .. 2013-12-29T18:30:00.000 UTC, ephemeris de440s)
```

A `Context` loads leap seconds, ephemerides, Earth orientation, catalogs and daily media
tables for the time span. If a station is missing from the VMF3 or V3GR site product, its first
use loads the corresponding grid files and adds them to the provenance. The context is thread safe.
A station is a catalog name, alias or code (`doppio.GEOCENTER` is the geocenter); a target is a
spacecraft of the configuration, a solar-system body, an ICRF3 source, or `(ra, dec)` in radians.
The SCHED locations catalog fills gaps in the builtin catalog and replaces Dwingeloo's map
position. A context downloads it when online. For offline use, run `doppio data fetch sched-locations`
in advance. Set `config["stations"] = {"catalog": "sched"}` to prefer SCHED positions where the
catalogs use the same station name.
The names of 0.4.0 and before (`doppio.GEOCENTRE`, `doppio.BAND_CENTRE`, the key `"catalogue"`)
still work: see [spellings](CLI.md#spellings).

```python
>>> d = ctx.delay(doppio.GEOCENTER, "HARTRAO", "mex", "2013-12-29T02:00:00", frequency=8.42e9)
>>> d.total, d.geometric
(-0.0160315931449569, -0.01603158084090133)
>>> print(f"troposphere {d.troposphere*1e12:.1f} ps, ionosphere {d.ionosphere*1e12:.1f} ps, "
...       f"axis offset {d.axis_offset*1e12:.1f} ps, thermal {d.thermal*1e12:.2f} ps")
troposphere 9687.9 ps, ionosphere 323.4 ps, axis offset -22315.1 ps, thermal -0.19 ps
>>> d.station2
StationTerms(az=1.0554142808559568, el=0.8525914259917919, troposphere=9.687930606411012e-9,
  troposphere_hydrostatic=8.714382428291169e-9, troposphere_wet=9.73548178119842e-10,
  troposphere_gradient=0.0, troposphere_source="vmf3", ionosphere=3.2335457661139657e-10,
  stec=1.7050242834251347e17, solar_plasma=None, axis_offset=-2.23151477242626e-8,
  thermal=-1.9302906999354885e-13, antenna_gravity=None, clock=0.0)
>>> d.model
{'geometric': -0.016029885303816615, 'legacy_double_shapiro': 0.0, 'light_time': 695.5771742336894,
 'tdb_delay': -0.016029885714762247, 'time_scales': -1.6951261390847627e-06, 'total': -0.01603158084090133}
>>> d.gravitational["Sun"], d.gravitational["Earth"]
(-3.9424521368800164e-10, -1.6610153144865833e-11)
>>> d.u, d.v, d.w
(-3290829.722543334, -2591383.4633627343, 4806147.0259195175)
>>> d.total = 0.0
AttributeError: attribute 'total' of 'doppio.Delay' objects is not writable
```

Conventions are those of the Rust
crates: SI units, a delay is `t2 - t1` for the wavefront that reaches station 1 at the given UTC,
dispersive terms carry the group sign in a delay (`phase_delay` flips them) and the phase sign in
Doppler, `clock` is reported but never part of `total`. `None` means "not modeled", never zero.

Doppler: `frequency=` is a one-way link; `uplink=` with `turnaround=` is two-way, and three-way
when `tx=` names the transmitting station. `count=` averages over the count interval.

```python
>>> f = ctx.doppler("HARTRAO", "mex", "2013-12-29T02:00:00", uplink=7_166_445_042.992,
...                 turnaround=880 / 749, tx="NWNORCIA", count=10.0)
>>> f.frequency, f.frequency - f.vacuum
(8420891017.320104, -0.0037746429443359375)
>>> f.downlink
LegTerms(carrier=8420891017.323878, az=1.0554142825112127, el=0.8525914251555822,
  az_rate=-6.872882945710589e-5, el_rate=5.702291220784563e-5, troposphere=0.004025398606096673,
  ionosphere=-0.00033059516210957917, solar_plasma=None, axis_offset=-1.4513569707448604e-7,
  total=0.0036946583082900194, light_time=695.561143347797)
>>> f.utc_tx
(56655, 5808.734075597949)
>>> ctx.doppler("HARTRAO", "mex", "2013-12-29T02:00:00", frequency=8.42e9).frequency
8420525367.671983
>>> p = ctx.pointing("HARTRAO", "mex", "2013-12-29T02:00:00", refraction=True)
>>> print(f"az {np.degrees(p.az):.4f} deg, el {np.degrees(p.el):.4f} deg, "
...       f"refraction {np.degrees(p.refraction)*3600:.1f} arcsec, light time {p.light_time:.3f} s")
az 60.4708 deg, el 48.8499 deg, refraction 55.4 arcsec, light time 695.561 s
```

A natural source uses the consensus model; the result says which model it was:

```python
>>> far = ctx.delay("ONSALA60", "HARTRAO", "0923+392", "2013-12-29T02:00:00", frequency=8.42e9)
>>> far.near_field, far.total, far.model
(False, 0.011470476582844554, {'consensus': 0.011470483744843536, 'geometric': 0.011470483501492962,
 'higher_order': -1.2699059679354998e-14, 'total': 0.011470483744830836})
>>> ctx.delay("ONSALA60", "HARTRAO", (2.4825, 0.6813), "2013-12-29T02:00:00").total
0.01143734470543991
```

An uplink can also be a list of ramp segments `(start, stop, f0 [Hz], rate [Hz/s])` on the
transmitting station's UTC clock; `doppio.read_uplink` reads pypride's `ramp.<spacecraft>` tables
into exactly that form (see below).

The receiver may be the geocenter, which has no media of its own (the transmitter is a ground
station): `vacuum` is then the frequency at the phase center of a correlator, the one that `doppio
sfxc --doppler-phase` integrates.

```python
>>> g = ctx.doppler(doppio.GEOCENTER, "mex", "2013-12-29T02:00:00", uplink=7_166_445_042.992,
...                 turnaround=880 / 749, tx="NWNORCIA")
>>> g.vacuum, g.downlink.troposphere
(8420884290.376162, None)
```

### Epochs

One epoch is a `str` (ISO 8601 or VEX, parsed by doppio), `(mjd, sec)` (MJD day and seconds of
day), a `datetime` or a `numpy.datetime64`; all are UTC.

```python
>>> import datetime
>>> forms = ["2013-12-29T02:00:00.5", "2013y363d02h00m00.5s", (56655, 7200.5),
...          np.datetime64("2013-12-29T02:00:00.500"), datetime.datetime(2013, 12, 29, 2, 0, 0, 500000)]
>>> {ctx.delay(doppio.GEOCENTER, "HARTRAO", "mex", t).total for t in forms}
{-0.016031992945907902}
>>> ctx.delay(doppio.GEOCENTER, "HARTRAO", "mex", forms[0]).utc
(56655, 7200.5)
>>> ctx.delay(doppio.GEOCENTER, "HARTRAO", "mex", 56655.0833)
TypeError: an epoch is a str, a datetime, a numpy.datetime64 or (mjd, sec), not a bare number (dtype kind "f")
```

`datetime64` goes through nanoseconds, which is exact to 1 ns. `(mjd, sec)` is the two-part epoch
of the Rust core itself (about 1e-11 s) and the only form that can name a leap second
(`(57753, 86400.5)` is 2016-12-31T23:59:60.5). Results give epochs back as `(mjd, sec)`. Naive
datetimes are UTC; a timezone-aware one is converted to UTC by numpy, which warns about it.

## Arrays of epochs

`delays`, `uvws`, `dopplers` and `pointings` take a one-dimensional array of epochs (a
`datetime64` array, or a tuple `(mjd, sec)` of an integer and a float array), compute on all cores
with the GIL released, and return a dict of float64 arrays. The keys are the float attributes of
the scalar result, nested ones joined with `_`; `None` becomes NaN.

```python
>>> utc = np.datetime64("2013-12-29T00:00:00") + np.arange(36_000) * np.timedelta64(100, "ms")
>>> out = ctx.delays(doppio.GEOCENTER, "HARTRAO", "mex", utc, frequency=8.42e9)   # 0.52 s
>>> list(out)
['total', 'geometric', 'troposphere', 'atmosphere_coupling', 'ionosphere', 'solar_plasma', 'axis_offset',
 'thermal', 'antenna_gravity', 'clock', 'phase_delay', 'u', 'v', 'w', 'd_range', 'station1_az', 'station1_el',
 'station1_troposphere', 'station1_troposphere_hydrostatic', 'station1_troposphere_wet',
 'station1_troposphere_gradient', 'station1_ionosphere', 'station1_stec', 'station1_solar_plasma',
 'station1_axis_offset', 'station1_thermal', 'station1_antenna_gravity', 'station1_clock', 'station2_az',
 'station2_el', 'station2_troposphere', 'station2_troposphere_hydrostatic', 'station2_troposphere_wet',
 'station2_troposphere_gradient', 'station2_ionosphere', 'station2_stec', 'station2_solar_plasma',
 'station2_axis_offset', 'station2_thermal', 'station2_antenna_gravity', 'station2_clock']
>>> out["total"][:3], out["station2_troposphere"][:3]
(array([-0.00842857, -0.0084287 , -0.00842882]), array([1.82900016e-08, 1.82897318e-08, 1.82894621e-08]))
>>> out["station1_troposphere"][:3]          # the geocenter has no troposphere: not modeled
array([nan, nan, nan])
>>> dop = ctx.dopplers("HARTRAO", "mex", utc[::600], uplink=7_166_445_042.992, turnaround=880 / 749,
...                    tx="NWNORCIA", count=10.0)
>>> dop["frequency"][:3], dop["uplink_troposphere"][:3]
(array([8.42082580e+09, 8.42082676e+09, 8.42082775e+09]), array([-0.00180235, -0.00183177, -0.00186138]))
>>> sorted(ctx.pointings("HARTRAO", "mex", utc[::600], refraction=True))
['az', 'dec', 'dec_apparent', 'el', 'light_time', 'ra', 'ra_apparent', 'refraction']
```

What the arrays do not carry: epochs (`utc`, `utc_tx`), strings (`troposphere_source`) and the
per-model anatomy (`model`, `gravitational`, `gradient`). Ask the scalar call for those.

## A whole experiment: Arrow tables

```python
>>> import pathlib, pyarrow as pa, polars as pl
>>> exp = doppio.Experiment(pathlib.Path("crates/doppio-io/tests/data/GR035.vix"))
>>> exp
Experiment("GR035", 579 scans, 29 stations, 132 sources)
>>> exp.start, exp.stop, exp.stations[:3]
((56654, 63600.0), (56655, 66600.0), [('Cd', 'CEDUNA'), ('Hb', 'HOBART12'), ('Yg', 'YARRA12M')])
>>> near_field = {"M36*": "mex", "MEXFLYBY": "mex"}      # VEX source names that are the spacecraft
>>> delays = ctx.delay_table(exp, step=1.0, near_field=near_field)                # 6.1 s
>>> delays
Table(783648 rows: mjd, sec, scan, station, source, near_field, delay, geometric, troposphere,
  atmosphere_coupling, ionosphere, solar_plasma, axis_offset, thermal, antenna_gravity, clock, az, el,
  u, v, w, frequency, phase_delay)
```

`exp.start` and `exp.stop` are what `Context(start=, stop=)` needs for the experiment.
In GR035, `near_field={"@target": "mex"}` selects the same 128 pointings as the explicit patterns.
Use this shortcut only when every VEX source marked `source_type = target` refers to that spacecraft.
The experiment role alone says nothing about distance. Check `provenance["notes"]` for the selected names.
`delay_table`, `uvw_table`, `pointing_table` and `doppler_table` run over scans x stations in Rust
(rayon) and return a `doppio.Table`: an Arrow record batch plus the provenance of its numbers. The
table speaks the Arrow PyCapsule interface, so pyarrow and polars take it as it is, sharing the
buffers Rust filled:

```python
>>> frame = pl.DataFrame(delays)
>>> frame.select("mjd", "sec", "scan", "station", "source", "near_field", "delay", "troposphere",
...              "ionosphere", "el").filter(pl.col("station") == "Hh").head(4)
shape: (4, 10)
┌───────┬─────────┬────────┬─────────┬───┬───────────┬─────────────┬────────────┬──────────┐
│ mjd   ┆ sec     ┆ scan   ┆ station ┆ … ┆ delay     ┆ troposphere ┆ ionosphere ┆ el       │
│ ---   ┆ ---     ┆ ---    ┆ ---     ┆   ┆ ---       ┆ ---         ┆ ---        ┆ ---      │
│ i32   ┆ f64     ┆ str    ┆ str     ┆   ┆ f64       ┆ f64         ┆ f64        ┆ f64      │
╞═══════╪═════════╪════════╪═════════╪═══╪═══════════╪═════════════╪════════════╪══════════╡
│ 56654 ┆ 82170.0 ┆ No0122 ┆ Hh      ┆ … ┆ -0.00354  ┆ 4.2164e-8   ┆ 9.7418e-10 ┆ 0.167133 │
│ 56654 ┆ 82171.0 ┆ No0122 ┆ Hh      ┆ … ┆ -0.003541 ┆ 4.2149e-8   ┆ 9.7410e-10 ┆ 0.167199 │
│ 56654 ┆ 82172.0 ┆ No0122 ┆ Hh      ┆ … ┆ -0.003542 ┆ 4.2133e-8   ┆ 9.7403e-10 ┆ 0.167264 │
│ 56654 ┆ 82173.0 ┆ No0122 ┆ Hh      ┆ … ┆ -0.003544 ┆ 4.2118e-8   ┆ 9.7396e-10 ┆ 0.16733  │
└───────┴─────────┴────────┴─────────┴───┴───────────┴─────────────┴────────────┴──────────┘
>>> table = pa.table(delays)
>>> table.num_rows, table.schema.field("delay")
(783648, pyarrow.Field<delay: double>)
>>> table["delay"].chunk(0).buffers()[1].address == frame["delay"].to_arrow().buffers()[1].address
True
```

Use `pl.DataFrame(t)`, `pa.table(t)` or `pa.record_batch(t)`. (`pl.from_arrow(t)` returns a struct
Series, because it prefers the array capsule.) Rows are ordered by scan, source, station, time;
the epoch is `mjd` (int32) and `sec` (float64), so nothing is lost; null means "not modeled"
(below the horizon the media columns are null). Feeding a table's epochs back into the
vectorized call gives the same bits:

```python
>>> rows = pl.DataFrame(ctx.delay_table(exp, step=60.0, stations=["Hh"], frequency=8.42e9,
...                                     near_field=near_field)).filter("near_field")
>>> again = ctx.delays(doppio.GEOCENTER, "HART", "mex", (rows["mjd"].to_numpy(), rows["sec"].to_numpy()),
...                    frequency=8.42e9)
>>> rows.height, np.array_equal(again["total"], rows["delay"].to_numpy())
(283, True)
```

A table says what it was computed for in its schema metadata, key `doppio.product`: product,
experiment, the plan (step, padding, stations, frequency, near-field mapping) and, for Doppler,
count and link. Beside it, for a program to read: `doppio.step` and `doppio.padding` in seconds
and, on delay and uvw tables, `doppio.reference` (`geocentre`, in that spelling, or the VEX code of the
reference station). All of it travels into pyarrow (`pa.table(t).schema.metadata`) and into the Parquet
file; `table.provenance` says what it was computed with.

```python
>>> pa.table(delays).schema.metadata[b"doppio.product"].decode()
'delays against the geocenter; experiment GR035; Plan { step: 1.0, padding: 0.0, stations: [], frequency: None,
 near_field: [("M36*", "mex"), ("MEXFLYBY", "mex")] }'
```

Parquet (zstd, provenance in the file metadata) and SFXC delay tables:

```python
>>> delays.write_parquet("delays.parquet")                                   # 77 MB
>>> [p.name for p in delays.write_del("del", exp.name)][:4]                  # 29 files, 43 MB
['GR035_Cd.del', 'GR035_Hb.del', 'GR035_Yg.del', 'GR035_Ke.del']
>>> back = doppio.read_parquet("delays.parquet")
>>> back.provenance["ephemeris"], back.provenance["eop_kinds"], back.provenance["stations_on_gpt3"]
('de440s', {'final': 5, 'rapid': 0, 'predicted': 0}, [])
>>> [(f["role"], f["path"]) for f in back.provenance["files"]][:6]
[('leap seconds', 'time/leap-seconds.list'), ('planetary ephemeris', 'kernels/de440s.bsp'),
 ('spacecraft orbit', 'esa/MARS-EXPRESS/spk/ORMM_T19_131201000000_01033.BSP'),
 ('planet center (satellite ephemeris)', 'kernels/mar099s.bsp'), ('EOP', 'eop/eopc04.1962-now'),
 ('station positions (SCHED locations catalog)', 'catalogs/sched_locations.dat')]
```

`write_del(directory, experiment, *, format="v0", padding=0, ionosphere=None)`: u, v, w go into a
`.del` table as SFXC's own generator writes them, from the station to the geocenter: minus the `u`,
`v`, `w` columns of the delay table. The phase column is 0; the Doppler phase of the spacecraft
scans is an option of `doppio sfxc` (`--doppler-phase`, in Rust `doppio::del_doppler_phase`), not of
this method. The delay column of
a `.del` table is geometry, troposphere and antenna terms. The dispersive terms (ionosphere, solar
plasma) are left out unless `ionosphere=` asks for them: `"group"` writes the `delay` column,
`"phase"` the `phase_delay` column, `"off"` (the default) `delay` minus the two terms. A correlator
applies one delay to the sample shift and to the fringe phase, a dispersive delay has opposite signs
for the two, and calibration after correlation (TECOR) assumes a correlator model without it; the
group-sign choice moves the GR035 phase-referenced position by (-0.39, +0.05) mas with 0.25 mas
scatter (docs/verification/gr035_offsets.md). pypride wrote the group sign: a table computed with
the legacy defect `iono-group-sign-for-phase` (so with `doppio.config(legacy=True)`) defaults to
`"group"`. `write_del` raises `ValueError` for a table that is not what the file would claim (it
reads the three metadata keys above): delays against a reference station, or `format="v1"` on a
table that was not computed with `step=1.0` and `padding` equal to the `padding` of the call. A
Parquet file written before these keys existed reads back without them and is refused as well:
compute the table again. `write_del` also raises for a scan with a row inside a leap second, which
a time tag of a `.del` file cannot label, and for an `experiment` with a path separator in it.
Measured on the Hartebeesthoek table of GR035 (`del_delays` reads the delay column of a `.del`
file with `struct`, as in `tests/test_data.py`):

```python
>>> hh = pl.DataFrame(delays).filter(pl.col("station") == "Hh")
>>> for choice in ("off", "group", "phase"):
...     paths = delays.write_del("del", exp.name, ionosphere=choice)
...     written = del_delays(next(p for p in paths if p.name == "GR035_Hh.del"))
...     print(choice, f"largest |.del - delay column| {np.abs(written - hh['delay'].to_numpy()).max() * 1e12:.1f} ps")
off largest |.del - delay column| 2275.1 ps
group largest |.del - delay column| 0.0 ps
phase largest |.del - delay column| 4550.2 ps
```

`doppio.read_del(path)` reads a `.del` file back, whoever wrote it (version 1, version 0 or
pypride's layout): a `Table` with one row per time tag, `mjd`, `sec` (UTC), `scan` (empty in
pypride's layout), `station`, `source`, `u`, `v`, `w` [m], `delay` [s], `phase` [rad] and
`amplitude`. Its provenance is empty, since the file carries none. A table of the Python 3 pyPRIDE:

```python
>>> theirs = pl.DataFrame(doppio.read_del("crates/doppio-io/tests/data/EC094A_Ef.del"))
>>> theirs.shape, theirs["scan"].n_unique(), theirs["source"].n_unique()
((541, 11), 34, 18)
>>> theirs.row(0)
(60236, 50400.0, 'No0001', 'Ef', 'J1800+3848', 0.0, 0.0, 0.0, -0.019767380813595314, 0.0, 1.0)
```

`doppio info del` compares two such files, or a file with what doppio computes, scan by scan
([CLI.md](CLI.md#info-del)).

Three-way Doppler over the experiment from the real uplink history:

```python
>>> uplink = doppio.read_uplink(pathlib.Path("crates/doppio-io/tests/data/ramp.mex"))
>>> {station: len(segments) for station, segments in uplink.items()}
{'NWNORCIA': 59, 'MALARGUE': 21, 'DSS63': 26, 'DSS14': 21, 'CEBREROS': 60}
>>> uplink["DSS14"][0]
((56655, 39745.0), (56655, 39755.0), 7166543597.365525, -1000.0)
>>> doppler = pl.DataFrame(ctx.doppler_table(exp, step=10.0, near_field=near_field, uplink=uplink,
...                                          turnaround=880 / 749, count=10.0))
>>> doppler.group_by("tx_station").len().sort("len", descending=True)
shape: (3, 2)
┌────────────┬───────┐
│ tx_station ┆ len   │
│ ---        ┆ ---   │
│ str        ┆ u32   │
╞════════════╪═══════╡
│ NWNORCIA   ┆ 13546 │
│ DSS63      ┆ 10576 │
│ DSS14      ┆ 7644  │
└────────────┴───────┘
```

`delay_table(..., reference="On")` and `uvw_table(..., reference="On")` give baselines from a
station of the VEX file instead of the geocenter (not an input for `write_del`: SFXC tables are
geocentric). Experiment tables use the VEX `$CLOCK` entry valid at each row UTC, including
padded rows. The delay table reports the clock offset difference separately in `clock`. The
Doppler table applies the receiving station's rate. A distinct transmitter uses its supplied
ramp. For a two-way link, the same station's rate is evaluated again at the solved transmission
time and cancels only when unchanged. A counted row fails if a clock rate change or offset jump
falls strictly inside either applicable interval. Observation-level calls such as `ctx.doppler`
have no VEX clock model.

## Before an experiment exists: library, planner, proposals

The functions of this section are `doppio::library`, `doppio::plan` and `doppio::proposals` as
plain Python data: dicts and lists in, dicts and lists out, through the JSON form the Rust types
have. They are what an agent (or a notebook) plans with; `docs/AGENT-PLANNING.md` shows the whole loop and
`examples/agent_plan.py` is a program that runs it.

Two vocabularies meet here, and the names say which is which:

* a **request** is written in the units of the command line and of the proposals files (the
  fields of `doppio::proposals::RequestSpec`): `min_elevation_deg`, `min_sun_deg`,
  `max_separation_deg`, `min_flux_jy`, `cycle_s`, `duration_h`, `slew_s`; a name with a unit in
  it is in that unit;
* what **comes back** is what `doppio plan --json` prints: SI (radians, seconds, meters, hertz)
  and Jy, epochs as ISO strings with a `Z`.

### The library

```python
>>> lib = doppio.spacecraft()                 # the curated table; needs no data store
>>> len(lib), [s["slug"] for s in lib[:6]]
(31, ['mex', 'tgo', 'mpo', 'juice', 'solo', 'hera'])
>>> juice = next(s for s in lib if s["slug"] == "juice")
>>> {k: juice[k] for k in ("name", "naif_id", "status", "ephemeris", "bands", "downlink_hz")}
{'name': 'JUICE', 'naif_id': -28, 'status': 'active', 'ephemeris': ['esa:JUICE', 'horizons:-28'],
 'bands': ['X', 'Ka'], 'downlink_hz': {}}
>>> doppio.BAND_CENTER                        # no carrier on record: the planner takes the band center
{'S': 2295000000.0, 'X': 8425000000.0, 'Ka': 32050000000.0}
>>> len(doppio.spacecraft(horizons=True))     # plus everything JPL Horizons has a trajectory for
261
>>> stations = doppio.stations()              # the planner station catalog joined to doppio's
>>> len(stations)
83
>>> next(s for s in stations if s["station"] == "EFLSBERG")
{'code': 'Ef', 'country': 'Germany', 'decommissioned': False, 'diameter': 100.0,
 'elevation_limits': [0.15707963267948966, 1.5533430342749532], 'mount': 'AzEl', 'name': 'Effelsberg',
 'networks': ['EVN', 'HSA', 'GMVA'], 'position': [4033947.2616, 486990.7943, 4900431.0017],
 'sefd': {'Ka': None, 'S': 300.0, 'X': 20.0}, 'slew': [0.00727220521664304, 0.004363323129985824],
 'station': 'EFLSBERG'}
>>> sorted(s["station"] for s in stations if "EVN" in s["networks"] and s["country"] == "China" and s["sefd"]["X"])
['KUNMING', 'SESHAN25', 'TIANMA65', 'URUMQI']
```

`station` is the name a request takes. `sefd` is the catalog value at the center of each
deep-space band; `None` means no receiver is listed there (the planner then leaves the antenna
out of a `network`, and estimates from the dish diameter if it is named anyway, flagged
`sefd_estimated` in the plan).

`track` follows a spacecraft from the geocenter over a long range, before any array is chosen
(`doppio::plan::sky_track`); `calibrators` is the cone search of the Radio Fundamental Catalogue:

```python
>>> sky = doppio.track("juice", "2027-02-15T00:00:00", "2027-03-28T23:00:00", step=3600.0,
...                    orbit="horizons:-28")                                    # 0.19 s, table in the store
>>> len(sky["track"]), sky["orbit_source"], sky["orbit"]
(1008, 'horizons:-28', {'name': 'juice', 'id': -28, 'kernels': [], 'mission': None,
 'horizons': 'horizons/sc28/vec_20270213T0000_20270330T0000_4m.txt', 'oem': None})
>>> sky["notes"]
['EOP predictions without dX, dY: celestial pole offsets taken as zero (< 0.3 mas)',
 'Earth orientation: 46 of the daily values used are IERS predictions',
 'planning context: troposphere from the GPT3 climatology, no ionosphere']
>>> p = sky["track"][600]; p
{'utc': '2027-03-12T00:00:00.000Z', 'ra': 3.269430087731668, 'dec': -0.05520464427391866,
 'distance': 87816011586.43262, 'sun_separation': 2.8419525652069106, 'rate': 1.1072410884012598e-07,
 'stations_up': 0}
>>> near = doppio.calibrators(p["ra"], p["dec"], 2.0, min_flux_jy=0.05)          # 21 ms
>>> [(c["name"], round(math.degrees(c["separation"]), 2), c["flux_unresolved"], c["flux_total"]) for c in near]
[('J1228-0304', 0.19, 0.089, 0.122), ('J1232-0224', 1.02, 0.232, 0.712)]
>>> near[0]
{'dec': -0.053714019674434725, 'flux_total': 0.122, 'flux_unresolved': 0.089, 'icrf3': True,
 'ivs': '1226-028', 'name': 'J1228-0304', 'nobs': 2618, 'ra': 3.2664504032421897,
 'separation': 0.003327788097401326}
```

`orbit=` names the orbit source (default: the library's order of preference, which for JUICE
starts with the ESA kernels and their download); the first call fetched one Horizons table for
the six weeks (3.2 MB, a four-minute step). The `orbit` entry of the result is a `[[spacecraft]]`
entry: handed to later calls as `config={"spacecraft": [sky["orbit"]]}` it makes them use this
very orbit, and nothing more is fetched for it.

### The planner

`plan(request=None, *, vex=None, config=None, **fields)` is `doppio plan`: the request as a
mapping, as keyword arguments, or both (the keywords win). `from` is a Python keyword, so as a
keyword argument it is written `from_`; in a mapping it is `"from"`.

```python
>>> orbit = {"spacecraft": [sky["orbit"]]}
>>> plan = doppio.plan(spacecraft="juice", network="EVN", from_="2027-03-11T12:00:00",
...                    to="2027-03-12T12:00:00", min_stations=10, config=orbit)       # 1.1 s
>>> sorted(plan)
['calibrator', 'calibrators', 'fringe_finders', 'near_field', 'notes', 'orbit', 'orbit_source', 'precision',
 'request', 'scans', 'setup', 'slug', 'sources', 'spacecraft', 'stations', 'track', 'uv', 'window', 'windows']
>>> plan["window"], plan["calibrator"], len(plan["scans"]), len(plan["stations"])
({'start': '2027-03-11T19:26:00.000Z', 'stop': '2027-03-12T04:42:00.000Z'}, 'J1228-0304', 242, 20)
>>> c = plan["calibrators"][0]
>>> [round(math.degrees(x), 3) for x in c["separation"]], c["flux_unresolved"], c["snr"]["weakest"]
([0.295, 0.189, 0.084], 0.089, {'stations': ['Mh', 'D0'], 'snr': 45.4974871100958, 'estimated': False})
>>> c["in_beam"], c["detectable"], round(c["path_error"] * 1e3, 3)               # path error in mm
(False, True, 0.141)
>>> plan["setup"]["carrier"], plan["setup"]["carrier_documented"]
(8425000000.0, False)
>>> for note in plan["notes"]: print("note:", note)
note: EOP predictions without dX, dY: celestial pole offsets taken as zero (< 0.3 mas)
note: Earth orientation: 6 of the daily values used are IERS predictions
note: planning context: troposphere from the GPT3 climatology, no ionosphere
note: EVN antennas without a catalog SEFD at 8.4 GHz, left out: JODRELL2, ONSALA85, SARDINIA, JODRELL1, GMRT
note: no downlink carrier on record for JUICE at X band: planned for the center of the deep-space allocation, 8425.0 MHz
```

The dict is the `ObservingPlan` of `docs/CLI.md` ("plan") whole: per station the intervals in
which the target is up and its elevation on the grid of `track`, every candidate window, every
calibrator along the track with its separations, flux densities and SNRs, the fringe finders, the
scans, the predicted (u, v, w) and the rule-of-thumb precision. `notes` says what was assumed,
estimated or left out; read them.

`complete_request` states every field, the planner's defaults filled in: the form a decision file
records, and the form in which two requests compare field by field. `vex=` writes the schedule:

```python
>>> full = doppio.complete_request(spacecraft="juice", network="EVN", from_="2027-03-11T12:00:00",
...                                to="2027-03-12T12:00:00", min_stations=10); full
{'spacecraft': 'juice', 'network': 'EVN', 'from': '2027-03-11T12:00:00.000', 'to': '2027-03-12T12:00:00.000',
 'band': 'X', 'min_elevation_deg': 10.0, 'min_sun_deg': 10.0, 'max_separation_deg': 5.0, 'min_flux_jy': 0.05,
 'min_stations': 10, 'slew_s': 30.0}
>>> doppio.plan(full, vex="juice.vex", config=orbit)["calibrator"]
'J1228-0304'
>>> doppio.Experiment("juice.vex")
Experiment("JUIC27070", 242 scans, 20 stations, 118 sources)
>>> doppio.plan(full, min_elev=5)
ValueError: plan request: unknown field `min_elev`, expected one of `spacecraft`, `stations`, `network`,
`from`, `to`, `band`, `min_elevation_deg`, `min_sun_deg`, `max_separation_deg`, `min_flux_jy`, `cycle_s`,
`min_stations`, `duration_h`, `calibrator`, `slew_s`, `doppler_only` at line 1 column 265
>>> doppio.plan(full, max_separation_deg=0.01, vex="none.vex", config=orbit)
RuntimeError: no schedule to write: no schedule: no calibrator of at least 0.05 Jy within 0.0 deg of the
track; widen the search or plan Doppler only
>>> doppio.plan(full | {"spacecraft": "voyager 9"})
doppio.MissingError: missing spacecraft "voyager 9" in the library
```

The VEX file is the one of `doppio plan -o`: a TEMPLATE frequency setup, not validated against
any field system (`docs/CLI.md`). Each `plan` call builds its own planning context (ephemeris,
Earth orientation, the orbit: 0.16 s, measured as a `track` of three points) and reads the
catalogs, of the 0.7 to 1.2 s a one-day EVN plan takes; the GIL is released for all of it.

### Proposals and decisions

Two JSON files carry candidate plans to a person and the decision back
(`crates/doppio/src/proposals.rs`): the agent writes the proposals file, `crema --proposals FILE`
shows it, and when the scientist chooses it writes `<FILE stem>.decision.json` beside it. From
Python both go through the Rust types, so a key that is misspelled or missing is an error where the
file is written, not in the reader on the other side; `version` may be left out.

```python
>>> doppio.write_proposals("plans.json", {
...     "author": "an agent", "created": "2026-11-24T08:00:00",
...     "question": "JUICE against a quasar, March 2027",
...     "proposals": [{
...         "id": "a", "title": "EVN, 11/12 March", "rationale": "J1228-0304 within 0.3 deg all night",
...         "request": {"spacecraft": "juice", "network": "EVN", "from": "2027-03-11T12:00:00",
...                     "to": "2027-03-12T12:00:00", "min_stations": 10, "calibrator": plan["calibrator"]},
...         "claims": {"separation_deg": [0.295, 0.189, 0.084], "snr_weakest": 45.5}}]})
>>> doppio.read_proposals("plans.json")["proposals"][0]["request"]
{'spacecraft': 'juice', 'network': 'EVN', 'from': '2027-03-11T12:00:00', 'to': '2027-03-12T12:00:00',
 'min_stations': 10, 'calibrator': 'J1228-0304'}
>>> doppio.decision_path("plans.json")
PosixPath('plans.decision.json')
>>> doppio.read_decision("plans.decision.json")        # written by examples/decide.rs for proposal a
{'version': 1, 'chosen': 'a', 'edited': False, 'request': {'spacecraft': 'juice', 'network': 'EVN',
 'from': '2027-03-11T12:00:00.000', 'to': '2027-03-12T12:00:00.000', 'band': 'X', 'min_elevation_deg': 10.0,
 'min_sun_deg': 10.0, 'max_separation_deg': 5.0, 'min_flux_jy': 0.05, 'min_stations': 10,
 'calibrator': 'J1228-0304', 'slew_s': 30.0}, 'vex': None, 'decided': '2026-11-24T09:00:00'}
```

`claims` is free-form: the numbers the proposer computed, which whoever shows the proposal can
put beside its own recomputation. In a decision `chosen` is `None` when the scientist planned
something of their own, `edited` says the request differs from the chosen proposal's, `request`
has every field stated, `vex` is the file crema wrote (or `None`) and `note` is there only when
one was given. `write_decision` writes the same file (tests, and scripts that stand in for the
terminal); `crates/doppio-py/examples/decide.rs` is the Rust side in thirty lines: it reads a
proposals file with `Proposals::load`, checks every request, and writes the decision for an id.

## Correlating recordings

`doppio.fx` runs the `doppio correlate fx` program installed with the `vlbi` wheel.
It returns the complete [FX report](CORRELATOR.md) as a dictionary. This N24L2
example uses a schedule, two VDIF recordings and plain delay tables.

```python
import doppio

report = doppio.fx(
    "n24l2.vix", {"Cm": "cm.vdif", "De": "de.vdif"},
    scan="No0004", start="2024-05-23T12:41:47", seconds=2,
    channel="CH02", band="inner", del_dir="delays", zero_clock=True,
)
baseline = report["integrations"][0]["baselines"][0]
print(baseline["lag"], baseline["snr"])
```

The mapping order sets the baseline order. Use `"STATION:CHANNEL"` keys for
station-specific channels. For a spacecraft, set `near_field` to the configured
target and `config` to its TOML file path. The start is UTC at the geocenter.

Progress and diagnostics go to stderr. The live monitor defaults to on for a
terminal. Set `live=False` to disable it or `events="progress.jsonl"` to request
a separate event stream. A failed command raises `subprocess.CalledProcessError`.
For a source build or a development CLI, pass `binary="/path/to/doppio"`.

## Fringe fitting

`doppio.fringe(spectra_dir, experiment, st1, st2, source)` does what `doppio fringe` does (docs/CLI.md) and
returns a `FringeTable`: an Arrow table (`pyarrow.table(t)`, `polars.DataFrame(t)`) with `write_parquet`,
`provenance` and `frifit_text()`. `frifit=["all"]` switches frifit's defects back on; `flagging` is
`"robust"` (the default) or `"none"`; `detection` is the limit below which a lag peak is flagged as
noise (7 by default, 0 keeps all), and `undetected` counts those; `rate_search` (`"auto"`, `"always"`,
`"never"`) finds the fringe rate of a scan and removes it before averaging, and the `rate` column says
what was removed. A file written by `write_parquet` carries its provenance in the
file metadata under `doppio.fringe.provenance` (`pyarrow.parquet.read_metadata(path).metadata`); its
rows are read back with `pyarrow.parquet.read_table`. `doppio.read_parquet` reads the product tables
of a context and refuses it.

```python
exp = doppio.Experiment("crates/doppio-io/tests/data/GR035.vix")
t = doppio.fringe("crates/doppio-fringe/tests/data/gr035/noion/T6Zc.CAL5.sub5", exp, "T6", "Zc", "CAL5")
pyarrow.table(t).select(["scan", "delay", "phase_connected", "snr"])
```

## Imaging and positions

`doppio.image(...)` and `doppio.position(...)` do what [`doppio image`](CLI.md#image) and
[`doppio position`](CLI.md#position) do, on a calibrated UVFITS or FITS-IDI file or on arrays.
For a [restored image](DECONVOLUTION.md), use `deconvolve="clean"` with optional
`threshold` in Jy/beam and an `iterations` cap. This populates `im.model` and `im.residual`,
both of which are `None` for a dirty image. Use `deconvolve="rml"` with
`regularization` and `smoothness` for a nonnegative sky. For strong sources
`self_cal=True` solves one phase per antenna per scan before re-imaging at
the cost of losing the astrometric reference, and is skipped with a `UserWarning`
where the signal cannot carry it. Check `im.summary["warnings"]`. A [CUDA build](CUDA.md#imaging-and-positions) also accepts `backend="cuda"` for both functions.

```python
im = doppio.image("2200+420.u.2019_06_13.uvf", npix=1024, cell_mas=0.1)
im.image, im.beam                   # numpy, [iy, ix]: north up, east to the left, center at [512, 512]
im.peak, im.peak_offset_mas         # 1.4648 Jy/beam at (-0.0021, -0.0060) mas east, north
im.restoring_beam                   # (1.1655, 0.6794, -33.3): major, minor [mas], angle [deg]
im.write_fits("bllac.fits")         # or output=..., beam_output=... in the call

fit = doppio.position("2200+420.u.2019_06_13.uvf", bootstrap=200)
fit.offset_mas, fit.sigma_mas, fit.bootstrap_sigma_mas, fit.ellipse_mas, fit.flux, fit.chi2_reduced
fit.ambiguous, fit.lobes            # False; the fitted maxima of the likelihood, the best first
fit.warnings                        # []: sentences on competing lobes, few scans, a file without a phase center
fit.summary["reference"], fit.summary["epoch"]   # what the offset is from, and when

# arrays: u, v in wavelengths, vis in Jy; a source (l, m) east and north has the phase -2 pi (u l + v m)
fit = doppio.position(u=u, v=v, vis=vis, weight=weight, time=time, scan=scan)
```

`weighting`, `robust`, `method`, `precision`, `polarization`, `source`, `bands` and `scan_gap` are
the options of the command line; `model="gaussian"` fits a circular Gaussian and fills `fwhm_mas`.
`weight` is `1 / sigma^2` (all 1 without it). The bootstrap draws scans: with arrays give `scan`
(a number per visibility), or `antenna1` and `antenna2` (scans are then found as in a file), or
`scan_gap`. With `time` [s] alone they are found from the steps between all times, which takes
integrations for scans when baselines are stamped differently: the call then raises a
`UserWarning` and `warnings` says how many scans it found. `summary` is the
report of `--json`. The errors are statistical: see the command. `lobes=N` is `--lobes`: check
`ambiguous` and `warnings` before using an offset from a few stations or a few scans. A band
named twice, a source the file lacks and a `robust` that is no number are errors. An image made from arrays has no
phase center, so `write_fits` refuses it.

## Phase referencing

`doppio.phaseref(...)` does what [`doppio phaseref`](CLI.md#phaseref) does: station solutions on
the calibrator, transferred to the target and a check source of the same file.

```python
run = doppio.phaseref("nodding.fits", calibrator="CAL", target="TARGET", check="CHECK")
run                                  # PhaseRef(calibrator CAL, reference MK, 392 solutions (0 not found), 384 of 384 gaps bridged, ...)
run.summary["connection"]            # gaps, connected, not_unique, jumps
run.summary["sources"][1]["left_out"]   # what of the target was not calibrated, by reason
run.solutions["solutions"][5]        # status, phase_deg, delay_ns, rate_ps_per_s, their errors, detection

fit = run.position()                 # the target; run.position("check") for the check source
fit.offset_mas, fit.sigma_mas        # (0.8003, -0.4959), (0.0026, 0.0067)
fit.summary["relative_to"]           # the calibrator as assumed: name, ra_deg, dec_deg, frame
run.image("target", npix=256)        # an Image, as doppio.image gives

data = run.visibilities("target")    # u, v, w, vis, weight, time, scan, antenna1, antenna2, band (numpy), mjd0
doppio.position(u=data["u"], v=data["v"], vis=data["vis"], weight=data["weight"], time=data["time"], scan=data["scan"])
run.write("target.uvf"); run.write_solutions("solutions.json")
```

`write`, `write_solutions` and the `write_fits` of `run.image()` refuse (`ValueError`) a path that
is the input or the tone file, also through a link.

A calibrator too weak for one band in one hand ([`--combine`](CLI.md#phaseref)):

```python
run = doppio.phaseref("weak.fits", calibrator="CAL", target="TARGET", check="CHECK", combine="all")
run.alignment["source"], run.alignment["scans"]   # the bright source it was aligned on, and when
run.coherence                        # per station: figure (1 when bands and hands add up), offsets_deg
run.calibration_error("target")      # (east, north) [mas]: add in quadrature to fit.sigma_mas
```

`run.position()` raises `doppio.MissingError` for a source whose fitted flux is below 5 of its
errors (not detected, no position), and in a run of fewer than five calibrator scans for one whose
lobe is not certain: the cases where the command prints `position NONE`. Where the command prints
`NOT CHECKED` or `DO NOT TRUST` there is a `UserWarning`, the same text in `fit.warnings`, and the
fields of its JSON in `fit.summary`: `turns_not_checked` (the warning or `None`), `do_not_trust` and
`do_not_trust_because`. For the target the check source is fitted too. Where the file has it at the
wrong place, `check_position=("18:09:15.06918", "+50:07:28.2016")` (J2000, right ascension in hours)
says where it is, and its miss is counted from there, as with
[`--check-position`](CLI.md#phaseref); `run.position("check").summary` then has `offset_in_sigma` and
`offset_from_known_position`. `run.write` and
`run.write_solutions` record it in the files, as [`-o`](CLI.md#phaseref) does. `doppio.position` on
such a file has it in its `warnings`, as `doppio position` prints it. `run.summary["connection"]` has `miss_rms_deg` over all gaps
and `miss_is_random` (104 deg rms: the rates carry nothing between scans);
`run.alignment["on_calibrator"]` says when the coherence checks nothing. Gaps that two scans
leave open are decided from all scans of the station together ([how](CLI.md#phaseref)):
`run.summary["connection"]["whole_run"]` has `tried`, `bridged`, `jumps`, the stiffness found,
`rate_error_factor` (what the run takes the errors of the rates for: 1 as the fits state them)
and, where gaps stay open, `to_bridge_the_rest`. Its top-level settings are lower bounds.
For an observing plan, `to_bridge_the_rest["pair_target"]` gives the `cycle_s`, `scan_s`
or `bandwidth_factor` estimated to connect 80% of typical scan pairs under the fitted
Gaussian model. Each changes one setting alone. `None` marks an unavailable option.
The whole-run report itself is `None` when no pair needs reconsideration.
`connect_run=False` is `--no-connect-run`.

Linear feeds ([how](CLI.md#phaseref)): with `combine="hands"` or `"all"` and all four products in
the file, the products of linear stations are made into circular hands first. `run.feeds` says
which stations (`feeds={"AA": "linear"}` names them; else the file, else the cross hands), on
which source the phase between X and Y was measured and what it is per station, band and scan
(`xy`); it is `None` for circular feeds. `ValueError` where it cannot be done: no cross products,
a phase that nothing determines, a dead feed, cross hands above 0.25 after the conversion (a
bright source polarized by that much), and kinds that the four products do not tell: the message
gives the `feeds` to choose from, and nothing is chosen for you. The phase is followed in time
(`run.feeds["track"]`, `["steps"]`, `["left_out"]`): on the bright scans, on the calibrator's
scans (`xy_calibrator=False` leaves them out) and on a target that is a circularly polarized
tone, `target_circular="R"` or `"L"`, with `tone_file=` where the tone is in another file of the
run. Every source with the line of the target is the tone (a spacecraft under one name per
pointing), and a source with a line is never measured as an unpolarized one. The tone says how
the phase changes and the unpolarized scans what it is: what the tone has beyond them is solved
per station, taken out and reported (`run.feeds["tone"]["levels"]`), so the other hand, or a
tone that is not all in one hand, is a warning and no error. A step names the sources of the
scans on its two sides (`before`, `after`).

`combine="bands"`, `"hands"` or `"all"`, `align="3C84"`, `feed_rotation=False` (or `True` for one
hand), `mounts={"YS": "nasmyth-right"}` and `feeds={"AA": "linear"}` are `--combine`, `--align`,
`--no-feed-rotation` / `--feed-rotation`, `--mount` and `--feeds`; `target_circular`, `tone_file`
and `xy_calibrator=False` are `--target-circular`, `--tone-file` and `--no-xy-calibrator`.

`reference`, `solint`, `polarization`, `bands`, `scan_gap`, `target_channels=(first, end)`,
`detection`, `connect_sigma` and `max_jump_deg` are the options of the command; without
`polarization` one hand of a correlator's file is read, not the mean of two that are not aligned.
`run.summary["notes"]` and `["warnings"]` say what was chosen and what the run cannot vouch for
(one hand read, another reference station taken; hands averaged before the fit, phases that
miss their predictions between scans, baseline projections that were turned around or could not
be checked). `run.summary["solutions"]` counts the stations `solved`, `weak` (not detected),
`unsure` (detected and not to be trusted: `unsure_why`) and `absent`. A source is named
by its role (`"target"`, `"check"`, `"calibrator"`) or its name. A source or station the file
lacks raises `doppio.MissingError`; a file of one source, a channel range outside the band and
the calibrator named as its own target are `ValueError`. The position errors are statistical:
see [what the errors are worth](CLI.md#phaseref).

## Configuration

`config` is `None` (the defaults: the correct modern physics), a mapping, TOML text, or the path
of a TOML file (`pathlib.Path`, or a one-line `str` that names an existing file). Unknown keys are
errors. `doppio.config()` returns the complete TOML, every key with its value;
`crates/doppio/config.example.toml` documents them. The `[stations]` keys `kernels`,
`prefer_kernel` and `earth_fixed_is_itrf93` are included only when set. See
[CLI.md](CLI.md#info).

```python
>>> print("\n".join(doppio.config().splitlines()[:11]))
spacecraft = []

[data]
dir = ""
offline = false

[ephemeris]
planets = "de440s"
extra = []
allow_ssb_mixing = false
legacy_single_f64_jd = false
>>> doppio.config({"media": {"troposphere": "gpt3"}}) == doppio.config('[media]\ntroposphere = "gpt3"')
True
>>> doppio.config({"model": {"gama": 1.0}})
ValueError: parse error in configuration: unknown field `gama`, expected one of `gamma`, `light_time_tol`,
`bodies`, `clock`, `far_field`, `legacy_double_shapiro`, `legacy_shapiro_rate_bracket`,
`legacy_point_mass_earth_clock`, `legacy_no_simultaneity`, `legacy_earth_shapiro`, `legacy_receiver_velocity`
at line 1 column 17
```

`ctx.config` is the configuration in force; `ctx.provenance()` and `table.provenance` say where
every number comes from (configuration and its SHA-256, each data file with its hash and URL, EOP
kinds, stations that ran without a term). The recorded configuration and its hash leave `[data]`
out (where the store is does not change what is computed), so the same job has the same
`config_sha256` on every machine, online or offline.

A count interval, a frequency or a turnaround ratio that is not a positive, finite number is a
`ValueError` (`count=0` does not mean "instantaneous": leave `count` out for that).

## The legacy-defect registry

`doppio.DEFECTS` is the registry of pypride defects (and superseded inputs) that doppio can switch
back on, one by one, to re-derive the residuals of the 2012/2016 papers.

```python
>>> len(doppio.DEFECTS), doppio.DEFECTS[0]
(33, Defect(id="double-shapiro", title="Gravitational delay of all bodies but the Earth counted twice
  in the near-field (Moyer) delay", location="vintlib.py:16923 (also 16561, 16894-16910)", affects="delay",
  effect="+-479 ps diurnal on a geocenter-station baseline at the GR035 (MEX) geometry, +-593 ps at EM081c (VEX)"))
>>> [d.id for d in doppio.DEFECTS if d.affects == "doppler"]
['shapiro-rate-bracket', 'point-mass-earth-clock', 'receiver-velocity', 'frozen-eop-rate',
 'frozen-tide-rate', 'iono-group-sign-for-phase', 'ramp-first-match']
>>> legacy = doppio.Context(config | {"legacy": {"enable": ["double-shapiro"]}},
...                         start="2013-12-29T01:30:00", stop="2013-12-29T02:30:00")
>>> args = (doppio.GEOCENTER, "HARTRAO", "mex", "2013-12-29T02:00:00")
>>> print(f"{(legacy.delay(*args).total - ctx.delay(*args).total) * 1e12:+.1f} ps")
-394.3 ps
```

`doppio.config(cfg, legacy=True)` switches on all of them in table order (pypride's behavior; of
the exclusive choices it ends on 14 C04 and DE405, which must be in the data store).

An id sets its switches when the configuration is loaded. `legacy.enable` keeps
the ids in the order they were applied. A conflict between a key and an id in the
same mapping or file is an error naming both. The optional `legacy=True` argument
then applies the full registry to a valid configuration. To change one switch of
a legacy configuration, drop its id as well.

```python
>>> import tomllib
>>> cfg = tomllib.loads(doppio.config(legacy=True))        # every key spelled out, 33 ids
>>> cfg["model"]["legacy_double_shapiro"] = False
>>> doppio.config(cfg)
ValueError: parse error in configuration: [model] legacy_double_shapiro is set, but the legacy id
"double-shapiro" in [legacy] enable sets it to true: drop the key or the id
>>> cfg["legacy"]["enable"].remove("double-shapiro")
>>> "legacy_double_shapiro = false" in doppio.config(cfg)
True
```

## Errors

| Rust (`doppio_core::Error`) | Python |
|---|---|
| `Missing` | `doppio.MissingError` (a `LookupError`) |
| `Parse`, `OutOfRange` | `ValueError` |
| `Io` | `OSError` (`FileNotFoundError`, ...) |
| `Convergence` | `ArithmeticError` |
| `Other` | `RuntimeError` |

Wrong argument types or combinations are `TypeError`.

```python
>>> ctx.delay(doppio.GEOCENTER, "NOWHERE", "mex", "2013-12-29T02:00:00")
doppio.MissingError: missing station 'NOWHERE' in the catalog
>>> ctx.delay(doppio.GEOCENTER, "HARTRAO", "mex", "2014-06-01T00:00:00")
ValueError: ephemeris out of range: no loaded SPK segment covers Mars Express at 2014-06-01T00:01:07.184 TDB
>>> doppio.Context({"data": {"dir": "/tmp/empty-store", "offline": True}}, start="2013-12-29", stop="2013-12-30")
doppio.MissingError: missing leap seconds: time/leap-seconds.list in the data store /tmp/empty-store (missing
time/leap-seconds.list in /tmp/empty-store (offline: DOPPIO_OFFLINE is set; source
https://hpiers.obspm.fr/iers/bul/bulc/ntp/leap-seconds.list)). Download
https://hpiers.obspm.fr/iers/bul/bulc/ntp/leap-seconds.list to that path or run once online
>>> ctx.doppler("HARTRAO", "mex", "2013-12-29T02:00:00", uplink=7.166e9)
TypeError: give either frequency (one-way: the proper transmitted frequency), or uplink and turnaround
(two-way; three-way with tx, the transmitting station)
```

## Threads and speed

Every call that computes or reads files releases the GIL (`Context(...)`, the observation-level
calls, the tables, Parquet and `.del` I/O, and `track`, `calibrators`, `stations` and `plan`). Scalar calls from four Python threads on one context:

```python
>>> def scalars(station):
...     return [ctx.delay(doppio.GEOCENTER, station, "mex", (56655, 7200.0 + k), frequency=8.42e9).total
...             for k in range(3000)]
>>> stations = ["HARTRAO", "ONSALA60", "URUMQI", "HOBART12"]
>>> serial = [scalars(s) for s in stations]                 # 12000 scalar delays, one thread:   1.70 s
>>> with ThreadPoolExecutor(4) as pool:
...     threaded = list(pool.map(scalars, stations))        # 12000 scalar delays, four threads: 0.47 s
>>> serial == threaded
True
```

Measured in these sessions (dev profile, loaded machine):

| call | time |
|---|---|
| `ctx.delay` near field with media, one call | 0.15 ms |
| `ctx.delay` far field with media, `ctx.pointing`, one call | 0.05 ms |
| `ctx.doppler` three-way, 10 s count, one call | 1.7 ms |
| `ctx.delays`, 36 000 epochs | 0.52 s |
| `ctx.delays`, 150 000 epochs (in the test suite) | 2.3 s |
| `ctx.delay_table`, GR035 at 1 s: 783 648 rows, 23 columns | 6.1 s |

The vectorized and experiment-level calls already use every core, so running several of them from
Python threads gains nothing (four 100 000-epoch calls: 6.2 s one after the other, 6.3 s from four
threads) but does not block the interpreter either. A station is built on its first use in a
context (0.12 to 0.15 ms: catalog entry and ocean-loading model) and reused afterward.

## Tests

```
cd crates/doppio-py
../../.venv/bin/python -m pytest                                   # offline tests; the rest skip
                                                                   # (only while DOPPIO_DATA is not set:
                                                                   # with it, a missing file fails)
DOPPIO_DATA=/path/to/doppio/data DOPPIO_OFFLINE=1 ../../.venv/bin/python -m pytest
```

```
ssssssss................ssss                                             [100%]
16 passed, 12 skipped in 0.57s        (no DOPPIO_DATA)
............................                                             [100%]
28 passed in 20.06s                   (with the data store; 14 s of it is test_agent_example)
```

* `tests/test_offline.py` (always): the module surface, the legacy registry and `config(legacy=True)`,
  every form of configuration against the Rust crate's `config.example.toml`, VEX and uplink-table
  parsing, `read_del` on a real table against a decode that does not go through doppio
  (`tools/oracle/io_del.py`), the missing-data error, every epoch form (through the message of a refused time span,
  which quotes the epochs as doppio understood them), and the stub: every class, attribute and
  function of `doppio/__init__.pyi` must exist in the module and vice versa, with the same parameter names.
* `tests/test_data.py` (with `DOPPIO_DATA`):
  * `test_bit_for_bit_against_rust`: `examples/reference.rs` is a Rust program without any Python
    in it. It builds a context, computes a near-field delay, a far-field delay, a uvw, a
    three-way count-averaged Doppler and a pointing, and writes every f64 as its bit pattern into
    `tests/fixtures/reference.json` together with the configuration. The test builds the context
    from that recorded configuration and requires the same bits from the scalar call for four
    epoch forms and from the vectorized call for three (118 values per form). The set of names must
    match too, so a contribution added to the bindings fails the test until the reference has it.
  * scalar and vectorized calls agree bit for bit; a table row equals the vectorized call at its
    epoch; pyarrow and polars see the same buffer addresses (no copy); Parquet round trip with
    the `doppio.product` metadata; `.del` files under each `ionosphere=` choice against the
    columns of the table; one legacy defect switched on from Python moves the delay by the -394 ps the
    Rust registry test measures; the main thread keeps running while a 150 000-epoch call
    computes (1259 turns of a 1 ms loop in 2.3 s).

* `tests/test_plan.py`: without a store, the request vocabulary (mapping, keywords, `from_`,
  defaults through `complete_request`, a misspelled field), the proposals and decision files
  (the fixture of the Rust tests reads here, what Python writes reads back, a wrong version or
  key is refused, nothing is left beside the file), the curated library, and the two pieces of
  logic of `examples/agent_plan.py` that are not doppio's: the selection of the handful (`keep`)
  and the shared hours of two regions (`joint`), on synthetic input. With `DOPPIO_DATA`: `plan`
  gives the plan of `docs/CLI.md` (calibrator, window, 108 scans, longest baseline 12501 km) and
  a VEX file that `Experiment` reads back; a request with the defaults stated and the scheduled
  calibrator named is the same plan; a track point is the plan's track point; the cone search
  and the station metadata; the main thread ticks while a plan computes; and the example end to
  end on two days of Mars Express: every figure claimed in every proposal equals the figure of
  the plan of its request, a decision for a proposal as it stands is acted on (VEX written,
  "every figure claimed is reproduced"), and an edited one is reported with what changed.

* `tests/test_fringe.py` (always): `fringe` on the GR035 calibrator of the repository, with frifit's
  defects (ten fringes, one flagged, the first line of frifit's delay file) and without (none
  flagged, the same delays), and the Parquet file with its three inputs read back by pyarrow.

* `tests/test_image.py` (always): `image` and `position` on arrays made in the test (the peak
  pixel, the offset within three sigma, bootstrap against Fisher, lists and single precision; three
  stations for five minutes, flagged ambiguous with the source among the competing lobes) and
  on a UVFITS file the Rust tests wrote (`tests/fixtures/synth.uvf`), the FITS output, and the
  mistakes.

* `tests/test_phaseref.py` (always): `phaseref` on a simulated run the Rust tests wrote
  (`tests/fixtures/nodding.fits`: four stations, a calibrator, a target 0.8 mas east and 0.5 mas
  south, a check source, clocks tens of ns off): the solutions against the clocks put in, the
  target within three sigma and the check source at zero, the arrays through `position` with
  their scans (the same errors as from the object) and without (a warning), the files, the
  options and the mistakes. `combine=` on a second one (`tests/fixtures/weak.fits`: a calibrator
  too weak for one band in one hand): the alignment, the coherence, the gain, the target within
  its errors; and on a third whose target has no flux (`tests/fixtures/absent.fits`): no
  position.

Regenerate the reference when the physics or the data behind it change (the test then fails and
says so):

```
DOPPIO_DATA=/path/to/doppio/data DOPPIO_OFFLINE=1 cargo run -p doppio-py --example reference \
    > crates/doppio-py/tests/fixtures/reference.json
```

The stub was also checked once with `mypy --strict` (2.4.1) together with a usage script: no error
in the stub, and the two deliberate mistakes of the script (assigning to `d.total`, a target of
the wrong type) were the only ones reported. mypy is not part of the test suite.

## How the crate sits in the workspace

* `crates/doppio-py` is a workspace member (one line in the root `Cargo.toml`); `cargo build --workspace`
  and `cargo test --workspace` include it.
* The workspace enables pyo3's `extension-module` feature, which leaves the Python symbols
  unresolved until the interpreter imports the module. On macOS the linker refuses that by default,
  so `build.rs` passes `-undefined dynamic_lookup` for the cdylib (what maturin does itself); with
  it plain `cargo build` links.
* A Rust test binary of such a crate cannot link, so the lib has `test = false` and
  `doctest = false`: `cargo test --workspace` builds the cdylib and the `reference` example and
  runs no Rust test for this crate. Its tests are the pytest suite.
* The lib is named `doppio_py` (the pipeline crate owns `doppio`); the Python module name comes
  from `#[pyo3(name = "doppio")]` and `[tool.maturin] module-name`.
* maturin and plain cargo share `target/`. Switching between them rebuilds only this crate
  (measured: 1 to 2 s); the first `maturin develop` compiled pyo3, numpy, pyo3-arrow and the
  bindings in 40 s.

## What is not there

* No clock model at observation level (`Observer::with_clock`); experiment tables take the VEX
  `$CLOCK` entries.
* No injection of providers (`Context::builder`): a Python context always loads through the data
  store, so nothing computes without one. The offline Python tests therefore cover configuration,
  parsing, argument handling and errors only; the numbers are tested with `DOPPIO_DATA`.
* `near_field` and `uplink` of the table calls must be real `dict`s (their order matters).
* The vectorized calls stop at the first epoch that fails (for example an epoch outside the
  ephemeris) and raise; no partial result is returned.
* Only what the pipeline crate has: no RadioAstron or GNSS targets, no pypride text products.
* The planning functions return plain dicts (the JSON of the Rust types), not classes, and are
  not in the type stub field by field: the fields are those of `doppio plan --json`
  (`docs/CLI.md`, and the doc comments of `crates/doppio/src/plan.rs`).
* `plan` builds a planning context per call and does not hand it back: for delays or pointings
  on a planned schedule, write the VEX file and give it to a `Context` (or to `doppio delay`).
* `calibrators` reads the catalog on every call (21 ms): fine for the tens of calls a search
  along a track makes, not for a loop over thousands of pointings.

For the carrier as reference and a weak continuum source, see [inverse phase referencing](INVERSE.md).
