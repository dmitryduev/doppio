# The `doppio` command line

`doppio` turns a VEX experiment into delays, Doppler predictions, pointings, uvw and the delay
tables the SFXC correlator reads. It is the crate `crates/doppio-cli` on top of the pipeline crate
`doppio`; nothing here computes physics of its own.

```
cargo build -p doppio-cli          # target/debug/doppio (the dev profile is optimized)
```

Every block below is a real invocation with its real output, captured on 2026-11-21 from the
repository root with

```
export DOPPIO_DATA=data DOPPIO_OFFLINE=1      # a store filled beforehand (`doppio data fetch`), no network
VEX=crates/doppio-io/tests/data               # GR035.vix, n08c1.vix, ramp.mex, ...
OUT=target/doppio-out
```

Two blocks are marked *online*: they ran against an empty store with the network (the `data
update` block ran with the network too, on a copy of that store, and says when). Output cut for
length is marked `...`.

## How it behaves

* **Results on stdout, everything else on stderr.** The summary line, the `note:` lines and the
  progress go to stderr; `-q` silences them. Progress that moves (what is running, for how many
  seconds; for the downloads of `data fetch`, `data update` and `data refresh` a line per file in
  flight) exists only when stderr is a terminal: a pipe or a log file never sees it. There the
  packs and resources of `data fetch` and the files of `data update` leave one plain line per
  file as it finishes; the files of an experiment and of an orbit refresh leave none.
* **A table for people, `--json` or Parquet for machines.** Without options a product command
  prints the first 20 rows (`-n N`, `-n 0` = all) of a few columns in readable units. `--json`
  prints every row and every column in SI units as JSON Lines (one object per row); the other
  commands print one JSON document. `-o FILE` writes the complete table as Parquet (zstd) with its
  provenance in the file metadata.
* **Inputs are not written over.** An output that is the data, VEX, uplink-table or
  configuration file the command reads, also through a link, is refused (exit code 2).
* **Configuration**: the defaults, then `--config FILE`, then the command-line options. `doppio
  config show` prints the result.
* **Environment**: `DOPPIO_DATA` (the store, else `~/.doppio`), `DOPPIO_OFFLINE=1` (`0`, `false` or
  unset: online), `DOPPIO_CONFIG`. Each has an option (`--data-dir`, `--offline`, `--config`).
  `DOPPIO_ORBIT_REFRESH=daily|never|always` says when upstream is asked whether a spacecraft
  orbit of the store was revised (default `daily`; see [`data refresh`](#keeping-orbits-fresh)).
  `DOPPIO_NATIVE_TLS=1` makes downloads trust the operating system's certificate store instead of
  the bundled Mozilla roots; a network with a TLS-inspecting proxy needs it.
* **Exit codes**

  | code | meaning |
  |---|---|
  | 0 | success (also when the reader of a pipe leaves early, as in `doppio ... \| head`) |
  | 1 | failure: computation, I/O, download |
  | 2 | usage: bad arguments, configuration or input file |
  | 3 | not found: data missing from the store, unknown station, source or defect |
  | 4 | `doppio data verify` found missing or changed files |

  An error is one `error:` line, followed by a `hint:` line where doppio knows what to do next.

```
$ doppio -h
VLBI delays (far and near field), Doppler, pointings and uvw for spacecraft tracking

Usage: doppio [OPTIONS] <COMMAND>

Commands:
  data      The local data store: fetch, update, list, verify, refresh orbits, prune
  delay     Delays of every station of a VEX experiment, each contribution in its own column
  doppler   Doppler predictions (1-, 2-, 3-way) for the spacecraft scans of a VEX experiment
  pointing  Where every station points: RA/Dec, azimuth/elevation, refraction
  uvw       Baseline coordinates (u, v, w) of every station
  sfxc      The delay tables (.del) the SFXC correlator needs, one per station
  fringe    Fringe-fit correlated spectra: residual delays and phases per scan (frifit's successor)
  image     Dirty image and beam of calibrated visibilities (UVFITS, FITS-IDI)
  position  Position of a compact source from its visibilities, with statistical errors
  phaseref  Phase-reference a target to its calibrator: calibrated visibilities, solutions, position
  plan      Plan an observation of a spacecraft: windows, calibrators, a schedule, a VEX file
  info      Look things up: a station, a source, a solar-system body, a VEX experiment, a delay table
  museum    The legacy-defect registry: what pypride got wrong, and what each defect is worth
  config    The configuration: write a commented reference, show what is in force
  help      Print this message or the help of the given subcommand(s)

Options:
  -h, --help     Print help (see more with '--help')
  -V, --version  Print version

Global options:
  -c, --config <FILE>         Configuration file (TOML); without it the defaults apply (see `doppio
                              config init`) [env: DOPPIO_CONFIG]
      --data-dir <DIR>        Data store directory [default: ~/.doppio] [env: DOPPIO_DATA]
      --offline               Never touch the network: a file missing from the data store is an
                              error [env: DOPPIO_OFFLINE]
      --spacecraft <MISSION>  Near-field target from the ESA SPICE Service: mex, vex, juice, mpo,
                              tgo, rosetta (other spacecraft: a [[spacecraft]] table in the
                              configuration)
      --legacy <ID>           Switch pypride defects back on: ids of `doppio museum`, or `all`
      --json                  Machine output on stdout: JSON (product tables: JSON Lines, one object
                              per row, SI units)
  -q, --quiet                 No notes and no progress on stderr
...
```

## A first run

### 1. Fill the store

*Online, empty store* (run again on 2026-11-30: 10 s):

```
$ doppio data fetch core
what  file                    outcome
core  kernels/de440s.bsp      fetched, 32.7 MB
core  time/leap-seconds.list  fetched, 5.1 kB
core  eop/finals2000A.all     fetched, 3.8 MB
core  eop/eopc04.1962-now     fetched, 5.2 MB
core  vmf3/gpt3_5.grd         bundled: unpacked, 1.1 MB
```

The files of packs and resources come several at a time: four downloads at once, at most two from
one host (the sources are small academic and agency servers). On a terminal every download in
flight has a line (bytes so far of the size the server announced, mean rate, file, host) above a
count of the files done. That run after two seconds, as a pseudo-terminal received it:

```
      1.1 MB of 5.2 MB  594.7 kB/s  eop/eopc04.1962-now  hpiers.obspm.fr
    23.8 MB of 32.7 MB   13.0 MB/s  kernels/de440s.bsp  naif.jpl.nasa.gov
2 of 5 files ... 2 s
```

The lines are redrawn in place and erased before the table is printed. The numbers come first
because the width of the terminal is not known: a line that is too long is cut at the edge, and
what goes is the tail of a long file name. When stderr is not a terminal, or with `--json`,
nothing is drawn: stderr gets one line per file as it finishes (see [`data
update`](#bringing-the-store-up-to-date) below), and with `-q` nothing. A stderr that takes no
output or has gone (`2>&1 | head -1`) costs those lines, not the downloads or the table.

Static catalogs ship inside doppio and need no download: station and source positions, antenna
tables and ocean loading are compiled in; the GPT3 grid and the calibrator catalog (the Radio
Fundamental Catalogue) are unpacked into the store when first asked for (`bundled`), with or without
a network. One station catalog is fetched: the locations catalog of SCHED (78 kB; GPL-3.0 and
therefore not shipped), by the first run with a network or by `doppio data fetch sched-locations`.
It stands in for the stations that the builtin catalog lacks; a run without it says so.

A VEX file as argument fetches whatever *that experiment* needs with the options given: the orbit
of the spacecraft, EOP, troposphere and ionosphere products of its days. *Online, same store* (15 s):

```
$ doppio data fetch $VEX/GR035.vix --spacecraft mex
what   file                                                  outcome
GR035  time/leap-seconds.list                                ready (leap seconds)
GR035  kernels/de440s.bsp                                    ready (planetary ephemeris)
GR035  esa/MARS-EXPRESS/spk/ORMM_T19_131201000000_01033.BSP  ready (spacecraft orbit)
GR035  kernels/mar099s.bsp                                   ready (planet center (satellite ephemeris))
GR035  eop/eopc04.1962-now                                   ready (EOP)
GR035  catalogs/sched_locations.dat                          ready (station positions (SCHED locations catalog))
GR035  vmf3/gpt3_5.grd                                       ready (troposphere (GPT3))
GR035  vmf3/site/2013/2013362.vmf3_r                         ready (troposphere (site product))
GR035  vmf3/site/2013/2013363.vmf3_r                         ready (troposphere (site product))
GR035  vmf3/site/2013/2013364.vmf3_r                         ready (troposphere (site product))
GR035  ionex/2013/codg3620.13i                               ready (ionosphere (IONEX))
GR035  ionex/2013/codg3630.13i                               ready (ionosphere (IONEX))
```

All 29 GR035 receiving stations have site records. The catalog alias for Yamaguchi connects
the schedule's `YAMAGU32` to the site product's `YAMAGUCH`.

The files of an experiment are fetched by the pipeline as it loads them, one after the other, with
the plain progress line (`loading data for ...`): only packs and resources come side by side. The
troposphere grid is fetched when a station that needs it is first used: by `data fetch` for the
stations of the schedule, by a product command also for the uplink stations it is given.
Add `--legacy all` to fetch what pypride's inputs need as well (DE405, 14 C04, VMF1, IGS maps).
A product command fetches on demand too; `data fetch` is for doing it ahead of time, after which
`--offline` runs are reproducible. Without the data a run stops at the first file it misses:

```
$ doppio delay $VEX/n08c1.vix
error: missing troposphere site product: vmf3/site/2008/2008070.vmf3_r is not available in the data store data (missing vmf3/site/2008/2008070.vmf3_r in data (offline: DOPPIO_OFFLINE is set; source https://vmf.geo.tuwien.ac.at/trop_products/VLBI/VMF3/VMF3_OP/daily/2008/2008070.vmf3_r)). Download https://vmf.geo.tuwien.ac.at/trop_products/VLBI/VMF3/VMF3_OP/daily/2008/2008070.vmf3_r to that path, or run once online (no DOPPIO_OFFLINE, [data] offline = false) so that doppio fetches it
hint: `doppio data fetch <VEX>` with the same --config, --spacecraft and --legacy, and none of the command's own options, fetches what a run needs (over the network); `doppio data ls` shows what the store holds
[exit 3]
```

### 2. Look at the experiment

```
$ doppio info experiment $VEX/n08c1.vix
N08C1  Network Monitoring Expt
  span   2008-03-10T14:00:00.000 .. 2008-03-10T19:00:00.000 UTC (5.00 h)
  scans  37 (No0001 .. No0037)

station  site      coordinates from  scans  clock[us]
Ef       EFLSBERG  catalog              37     11.567
Wb       WSTRBORK  catalog              37   1055.605
Jb       JODRELL1  catalog              30     -1.315
On       ONSALA85  catalog              37    -19.081
Mc       MEDICINA  catalog              37    -47.141
Nt       NOTO      catalog              23     -2.745
Tr       TORUN     catalog              37      7.544
Ur       URUMQI    catalog              37      3.261
Sh       SHANGHAI  catalog              37     17.654
Hh       HART      catalog              37      6.997
Cm       CAMBG32M  catalog              30    950.193

source                  ra            dec  type  scans
3C84        03h19m48.1601s  41d30'42.104"     -      2
DA193       05h55m30.8056s  39d48'49.165"     -     14
J0916+3854  09h16m48.9046s  38d54'28.147"     -     10
4C39.25     09h27m03.0139s  39d02'20.852"     -     11

mode     channels  lowest[MHz]  highest[MHz]
NME.6CM        16      4974.49       4998.49
```

Cambridge under the schedule name `CAMBG32M` comes from the SCHED locations catalog of
the store, where it is `CAMB32`. Its delays agree with those of the VEX coordinates to 0.04 ps.
The RFC's `CAMBRIDG` has a different position and axis offset. Without the SCHED file the row
reads `VEX file (not in the catalog)`: a station that no
catalog has runs on the coordinates of the VEX file, and every run says so. A catalog station
whose mount the antenna tables do not know (Evpatoria, Hitachi, Pushchino; Dwingeloo without the
SCHED catalog) takes mount and axis offset of the VEX `$ANTENNA` block, with a note. `--scans` lists the scans, which is where the names for `--scan` come from:

```
$ doppio info experiment $VEX/GR035.vix --scans | grep -E '^(scan|No012[2-5])'
scan                      start  seconds  sources     stations
No0122  2013-12-28T22:49:30.000      120  J1232-0224  Cd,Hb,Yg,Ke,Ww,Ym,T6,Km,Ku,Bd,Ur,Zc,Hh
No0123  2013-12-28T22:52:00.000      120  M362-2250   Cd,Hb,Yg,Ke,Ww,Ym,T6,Km,Ku,Bd,Ur,Zc,Hh
No0124  2013-12-28T22:54:30.000      120  J1232-0224  Cd,Hb,Yg,Ke,Ww,Ym,T6,Km,Ku,Bd,Ur,Zc,Hh
No0125  2013-12-28T22:57:00.000      120  M362-2300   Cd,Hb,Yg,Ke,Ww,Ym,T6,Km,Ku,Bd,Ur,Zc,Hh
```

### 3. Say which sources are the spacecraft

A VEX schedule names spacecraft pointings as it likes (`M362-2250`, `MEXFLYBY`, `V0853`). Two
options tell doppio what they are:

* `--spacecraft mex` loads the orbit of an ESA mission (`mex`, `vex`, `juice`, `mpo`, `tgo`,
  `rosetta`) for the time span. Any other spacecraft is a `[[spacecraft]]` table in the
  configuration (SPICE kernels, a Horizons table or a CCSDS OEM file).
* `--near-field 'M36*,MEXFLYBY'` maps VEX sources to it. A trailing `*` matches any ending. With
  more than one spacecraft write `PATTERN=TARGET`; a target may also be a planet (`moon`, `mars`)
  or a NAIF id. A source that is itself named like the spacecraft needs no mapping. A pattern
  that matches no source of the file is an error that lists the sources (exit code 3), whichever
  scans are selected.

Every other source is a far-field source at its VEX coordinates, which must be J2000: a source
of the selected scans with another `ref_coord_frame` (B1950) is refused, not converted (exit
code 2).

Use `--near-field @target` when **all** sources marked `source_type = target` refer to the same
spacecraft. GR035 marks its 128 spacecraft pointings that way. The VEX role can also describe a
quasar, so this shortcut is opt-in. With multiple bodies, use explicit name patterns. The first
matching pattern wins. The example below gives the same rows as the named patterns above.

```
$ doppio delay $VEX/GR035.vix --scan No0122,No0123 --stations Hh --step 60 --spacecraft mex --near-field @target
                    utc  scan    station  source                delay[s]  tropo[ps]  iono[ps]  axis[ps]  thermal[ps]  el[deg]
2013-12-28T22:49:30.000  No0122  Hh       J1232-0224  -0.003539591500108    42163.8     974.2  -22309.5         0.97    9.576
...
2013-12-28T22:52:00.000  No0123  Hh       M362-2250   -0.002991793643916    49198.0     974.0  -22315.5         1.03    8.082
...
GR035: 6 delays (3 near field) against the geocenter in 0.0 s; ephemeris de440s, EOP rows final 4 / rapid 0 / predicted 0
note: VEX sources of source_type target computed in the near field of mex: M362-2250
```

Without a mapping, marked sources that have no matching spacecraft name stay in the far field.
A note lists those sources. A schedule without `source_type` (EM081c) cannot say
which sources are the spacecraft, and forgetting the mapping does not go unnoticed there either:

```
$ doppio delay $VEX/em081c.vex --step 60 --spacecraft vex -n 1
                    utc  scan    station  source                delay[s]  tropo[ps]  iono[ps]  axis[ps]  thermal[ps]  el[deg]
2011-03-28T08:45:00.000  No0001  On       J2225-0457  -0.009815968976601    16777.4     624.5      17.8        -0.24   27.374
...
EM081C: 2131 delays (0 near field) against the geocenter in 0.1 s; ephemeris de440s, EOP rows final 4 / rapid 0 / predicted 0
note: no scan source was taken as vex: every row is a far-field delay at the VEX coordinates. Map the spacecraft pointings with --near-field 'PATTERN'; the sources are J2211-1328, J2225-0457, V0853, V0857, V0901, V0905, V0909, V0913, V0917, V0921, V0925, V0929, V0933, V0937, V0941, V0945, V0949, V0953, V0957, V1001, V1005, V1009
```

### 4. The delay tables for SFXC

This is what pypride was mostly run for. The complete GR035 experiment (29 stations, 579 scans,
24.8 h at 1 s) on a 16-core laptop:

```
$ doppio sfxc $VEX/GR035.vix -d $OUT/del --spacecraft mex --near-field 'M36*,MEXFLYBY'
station  file                                scans   rows
Cd       target/doppio-out/del/GR035_Cd.del    160  19860
Hb       target/doppio-out/del/GR035_Hb.del    160  19860
Yg       target/doppio-out/del/GR035_Yg.del    160  19860
Ke       target/doppio-out/del/GR035_Ke.del    160  19860
...
GR035: 29 SFXC delay tables (796404 delays, 301911 near field) in 5.3 s; provenance in target/doppio-out/del/GR035.provenance.json; ephemeris de440s, EOP rows final 5 / rapid 0 / predicted 0
```

One `<EXPERIMENT>_<St>.del` per station: geocentric delay and (u, v, w) every second, phase 0
(unless `--doppler-phase` fills it, below), amplitude 1, no station clock (SFXC applies the VEX
`$CLOCK` itself). The table carries minus the `u`, `v`, `w` columns of `doppio delay`. For a
distant source these are the projections of the vector from the station to the geocenter on
east, north and the source direction, as in SFXC's own generator. Here `w` approximates `c` times
the geometric delay to the size of aberration. For a nearby source, `u` and `v` are the angular
derivatives of the geometric delay times `c` and `w` is that delay times `c`. The evidence is in
[VERIFICATION.md](VERIFICATION.md) (doppio 0.2.0 wrote the other sign). `--format v1` (default)
is the current SFXC layout with `--padding 1` second of rows before and after each scan; `v0` has
no padding, `legacy` is pypride's header without scan names. A `.del` file cannot carry metadata,
so `<EXPERIMENT>.provenance.json` beside the tables records the configuration, every data file
with its SHA-256, the EOP row kinds, the stations that ran without a model and, as its last
note, what the tables were computed for (format, dispersive terms, plan with the near-field
mapping).

A run into a directory that holds `<EXPERIMENT>_<St>.del` files this run did not write (an
earlier run with more stations) names them on stderr and in the notes of the record, `not from
this run: GR035_Hh.del`; nothing is deleted. Two things are refused, with exit code 2: an
experiment name or station code with a path separator in it (the files would land outside `-d`),
and a scan with a row inside a leap second, which a time tag of a `.del` file cannot label
(`--scan` leaves the scan out).

**The delay column and the ionosphere.** The delay is geometry, troposphere and antenna terms.
The dispersive terms (ionosphere, solar plasma) are a choice, `--ionosphere off|group|phase`:

| | delay column | |
|---|---|---|
| `off` (default) | `delay` without `ionosphere` and `solar_plasma` | no ionosphere map is read |
| `group` | the `delay` column of `doppio delay` | right for the sample shift; what pypride wrote |
| `phase` | the `phase_delay` column | right for the fringe phase |

A correlator applies one delay to the sample shift and to the fringe phase. A dispersive delay has
opposite signs for the two, so neither sign is right for both, and calibration after correlation
(AIPS TECOR) assumes a correlator model without it. The group-sign choice moves the GR035
phase-referenced position by (-0.39, +0.05) mas with 0.25 mas scatter
(docs/verification/gr035_offsets.md). With `--legacy iono-group-sign-for-phase` (so with `--legacy
all`) the default is `group`, as pypride did; an explicit `--ionosphere` wins.

```
$ doppio sfxc $VEX/GR035.vix -d $OUT/del-group --stations Hh --scan No0123 --spacecraft mex --near-field 'M36*,MEXFLYBY' --ionosphere group --quiet
station  file                                      scans  rows
Hh       target/doppio-out/del-group/GR035_Hh.del      1   123
```

**The phase column and the Doppler shift.** After delay compensation and fringe rotation the
signal of every station is the one an observer at the geocenter would have received, and there the
carrier of a spacecraft drifts with the Doppler shift: by 0.7 kHz in the 120 s of the scan below.
`--doppler-phase HZ` writes into the phase column of the spacecraft scans

    phase(t) = 2 pi * integral from the scan start to t of (HZ - f(t')) dt'   [rad]

where `f` is the frequency of the link as the geocenter receives it (the exact light-time
derivative, no media) and HZ the frequency at which the carrier is to stand. The link is given as
for `doppio doppler`: `--downlink HZ`, or `--uplink` with `--tx` or a table, and `--turnaround`.
SFXC adds the column to the fringe-stopping phase `2 pi f delay` of the station, in both sidebands
since its revision of 2014-04-14. For a scan with multiple phase centers, SFXC's fringe
rotation uses the phase of the first one. With `--doppler-phase` the spacecraft must be first.
The command rejects a spacecraft at any later center before writing the files.
This is the Doppler phase correction of Duev et al. 2012 and 2016, with the sign of the Python 3
pyPRIDE and of pypride's `bindel` route; how the sign was settled is in
[VERIFICATION.md](VERIFICATION.md). Blocks captured on 2026-12-15:

```
$ doppio sfxc $VEX/GR035.vix -d $OUT/del-phase --stations Hh --scan No0122,No0123 --spacecraft mex --near-field 'M36*,MEXFLYBY' --doppler-phase 8420769000 --uplink $VEX/ramp.mex --quiet
station  file                                      scans  rows
Hh       target/doppio-out/del-phase/GR035_Hh.del      2   246
$ doppio info del $OUT/del-phase/GR035_Hh.del
target/doppio-out/del-phase/GR035_Hh.del  station Hh, version 1 (scan names, 1 s of padding rows around every scan)
  blocks  2 (2 scans, 2 sources), 246 rows
  span    2013-12-28T22:49:29.000 .. 2013-12-28T22:54:01.000 UTC, a row every 1 s

  column                    smallest                largest
  u[m]             5657214.931491713      5687751.804178404
  v[m]             2721866.516879029     2735838.7343027685
  w[m]            -1111036.585516538     -896511.4309708608
  delay[s]    -0.0037060484433852326  -0.002990413339036456
  phase[rad]       -68258.1199372684      7992377.996940299
  amplitude                        1                      1
```

The phase is 0 at the start of each scan, also where padding rows come before it (-68 258 rad one
second before 22:52:00, +7 992 378 rad at the last row), it is the same in the table of every
station, and the calibrator scan No0122 keeps 0. At 22:52:00 the geocenter receives the three-way
signal from New Norcia 10 860.8 Hz below the 8 420 769 000 Hz asked for here, and 11.6 kHz below
what Hartebeesthoek receives (the `doppio doppler` block below), which sees the spacecraft set. The
rate of the column equals `2 pi (HZ - f)` to 5e-6 Hz against the instantaneous prediction at the
geocenter. If the link misses any part of a spacecraft scan, including padding and the last
row at the last selected station to stop, every station keeps phase 0 for that source. The run
reports this on stderr and in the record beside the tables (in the complete GR035 run that
is one scan, No0013; two such runs took 9.4 and 10.4 s where the same runs without the phase took
6.0 and 6.5 s). The option changes nothing but the phase column. With `--legacy del-negate-phase`
(so with `--legacy all`) the column is written with the opposite sign, as every phase was by
pypride's `bindel.dump`: that is the sign pypride's `vispy -dpc` wrote, which SFXC took in the
upper sideband before 2014-04-14.

The `note:` lines are the honest part of a run: a station without ocean-loading coefficients, on
the troposphere climatology, without a known mount, or missing from the catalog is named.

## Products

`delay`, `doppler`, `pointing` and `uvw` take the same selection:

| option | meaning |
|---|---|
| `-s, --stations Hh,Ur` | VEX codes or site names, any case; default all |
| `--scan No0122,No0123` | scan names; default all. Data are loaded for the span of the selected scans only |
| `--step 30` | seconds between rows, default 1 |
| `--near-field PATTERN[=TARGET]` | see above |
| `--frequency 8.4e9` | frequency [Hz] of ionosphere and solar plasma; default the center of the station's channels in the scan's mode |
| `-o FILE` | the complete table as Parquet |
| `-n N` | rows of the text table (default 20, 0 = all) |

### delay

```
$ doppio delay $VEX/GR035.vix --scan No0122,No0123 --stations Hh,Ur --step 30 --spacecraft mex --near-field 'M36*,MEXFLYBY'
                    utc  scan    station  source                delay[s]  tropo[ps]  iono[ps]  axis[ps]  thermal[ps]  el[deg]
2013-12-28T22:49:30.000  No0122  Ur       J1232-0224  -0.013791912954560     9376.1     247.6       6.1        -6.03   40.303
2013-12-28T22:50:00.000  No0122  Ur       J1232-0224  -0.013804029756465     9367.9     247.5       6.1        -6.03   40.346
2013-12-28T22:50:30.000  No0122  Ur       J1232-0224  -0.013816077480195     9359.8     247.3       6.1        -6.03   40.388
2013-12-28T22:51:00.000  No0122  Ur       J1232-0224  -0.013828056068093     9351.7     247.1       6.1        -6.02   40.431
2013-12-28T22:51:30.000  No0122  Ur       J1232-0224  -0.013839965462832     9343.7     246.9       6.1        -6.02   40.473
2013-12-28T22:49:30.000  No0122  Hh       J1232-0224  -0.003539591500108    42163.8     974.2  -22309.5         0.97    9.576
2013-12-28T22:50:00.000  No0122  Hh       J1232-0224  -0.003580884886029    41712.5     972.0  -22309.5         0.97    9.689
2013-12-28T22:50:30.000  No0122  Hh       J1232-0224  -0.003622163037224    41270.5     969.8  -22309.5         0.97    9.801
2013-12-28T22:51:00.000  No0122  Hh       J1232-0224  -0.003663425756431    40837.7     967.7  -22309.5         0.96    9.914
2013-12-28T22:51:30.000  No0122  Hh       J1232-0224  -0.003704672846450    40413.7     965.5  -22309.5         0.96   10.027
2013-12-28T22:52:00.000  No0123  Ur       M362-2250   -0.013744824752144     9407.7     247.0       6.1        -6.05   40.139
2013-12-28T22:52:30.000  No0123  Ur       M362-2250   -0.013757721288847     9399.0     246.8       6.1        -6.04   40.184
2013-12-28T22:53:00.000  No0123  Ur       M362-2250   -0.013770549578544     9390.3     246.6       6.1        -6.04   40.229
2013-12-28T22:53:30.000  No0123  Ur       M362-2250   -0.013783309559859     9381.6     246.4       6.1        -6.04   40.274
2013-12-28T22:54:00.000  No0123  Ur       M362-2250   -0.013796001171743     9373.0     246.3       6.1        -6.03   40.319
2013-12-28T22:52:00.000  No0123  Hh       M362-2250   -0.002991793643916    49198.0     974.0  -22315.5         1.03    8.082
2013-12-28T22:52:30.000  No0123  Hh       M362-2250   -0.003033225432872    48589.3     971.9  -22315.5         1.02    8.195
2013-12-28T22:53:00.000  No0123  Hh       M362-2250   -0.003074644352413    47995.2     969.8  -22315.5         1.02    8.308
2013-12-28T22:53:30.000  No0123  Hh       M362-2250   -0.003116050205306    47415.0     967.7  -22315.5         1.01    8.420
2013-12-28T22:54:00.000  No0123  Hh       M362-2250   -0.003157442794362    46848.3     965.5  -22315.5         1.01    8.533
GR035: 20 delays (10 near field) against the geocenter in 0.0 s; ephemeris de440s, EOP rows final 4 / rapid 0 / predicted 0
```

The row epoch is the UTC arrival of the wavefront at the reference, `delay = t_station -
t_reference` is the total group delay without station clocks (SFXC's convention when the
reference is the geocenter). `--json` gives every column in SI units:

```
$ doppio delay $VEX/GR035.vix --scan No0123 --stations Hh --step 60 --spacecraft mex --near-field 'M36*,MEXFLYBY' --json --quiet
{"mjd":56654,"sec":82320.0,"scan":"No0123","station":"Hh","source":"M362-2250","near_field":true,"delay":-0.002991793643916263,"geometric":-0.002991821501422956,"troposphere":4.9197959072788425e-8,"atmosphere_coupling":0.0,"ionosphere":9.740195722269276e-10,"solar_plasma":null,"axis_offset":-2.2315497795744425e-8,"thermal":1.025843417604738e-12,"antenna_gravity":null,"clock":7.647498879999999e-6,"az":1.5429456832934902,"el":0.1410634208829321,"u":-5687693.837982509,"v":-2735823.5604920257,"w":896925.5218088385,"frequency":8396000000.0,"phase_delay":-0.0029917955919554077}
...
```

`null` means "not modeled" (solar plasma is off by default; Hartebeesthoek has no surveyed
gravitational deformation), never zero. Epochs are `mjd` (UTC day) and `sec` (seconds of that
day), so no precision is lost. `clock` is reported and never added to `delay`.

`--reference STATION` makes a station of the VEX file station 1 instead of the geocenter: the
epoch is then the arrival at that station, the per-station columns are station minus reference,
and the rows are the other stations in the scans the reference takes part in:

```
$ doppio delay $VEX/GR035.vix --scan No0123 --step 60 --spacecraft mex --near-field 'M36*,MEXFLYBY' --reference Hh -n 4
                    utc  scan    station  source               delay[s]  tropo[ps]  iono[ps]  axis[ps]  thermal[ps]  el[deg]
2013-12-28T22:52:00.000  No0123  Cd       M362-2250  -0.013915813019299   -39522.3    -364.3   22358.7        -1.03   52.568
2013-12-28T22:53:00.000  No0123  Cd       M362-2250  -0.013800583299561   -38301.0    -357.4   22358.8        -1.02   52.425
2013-12-28T22:54:00.000  No0123  Cd       M362-2250  -0.013685091363963   -37135.4    -350.6   22359.0        -1.01   52.281
2013-12-28T22:52:00.000  No0123  Hb       M362-2250  -0.009891686061212   -36270.9    -268.0   22309.9        -1.19   37.213
4 of 36 rows; -n 0 prints all, -o FILE.parquet or --json give every column
GR035: 36 delays (36 near field) against Hh in 0.0 s; ephemeris de440s, EOP rows final 4 / rapid 0 / predicted 0
```

The whole experiment as Parquet (77 MB):

```
$ doppio delay $VEX/GR035.vix --spacecraft mex --near-field 'M36*,MEXFLYBY' -o $OUT/delays.parquet
target/doppio-out/delays.parquet: 783648 rows, 23 columns
GR035: 783648 delays (297077 near field) against the geocenter in 5.3 s; ephemeris de440s, EOP rows final 5 / rapid 0 / predicted 0
```

The file metadata carry `doppio.provenance` (JSON: the configuration as TOML and its SHA-256, every
data file with its URL and its SHA-256, which for a `.gz` or `.Z` product is that of the inflated
copy a run reads, not of the download; EOP row kinds, stations without a model), `doppio.version`,
`doppio.config.sha256` and `doppio.product` (what the table was computed for: product,
experiment, the plan with step, stations, frequency and near-field mapping, the reference
station, and for Doppler the count interval and the link). `doppio.step` and `doppio.padding`
(seconds) and, for delays and uvw, `doppio.reference` (`geocentre`, in that spelling, or the VEX code
of the reference station) repeat three of these for a program to read. Only stations that have rows are
listed in the provenance. Any Parquet reader will do; `tools/oracle/cli_outputs_check.py` reads
this file with pyarrow and a `.del` table with `struct`, neither through doppio, and compares
(the `.del` delay against `delay` without the dispersive terms, as `sfxc` wrote it, and its u
against minus `u`):

```
$ python -I tools/oracle/cli_outputs_check.py $OUT/delays.parquet $OUT/del/GR035_Hh.del
target/doppio-out/delays.parquet: 783648 rows, 23 columns; doppio 0.1.0, ephemeris de440s, 11 data files, config sha256 9961edfc11d9
target/doppio-out/del/GR035_Hh.del: version 1, padding 1 s, station Hh, 249 scans, 31377 rows
  time [s]   30879 rows, largest difference 0
  u [m]      30879 rows, largest difference 0
  delay [s], dispersive terms off 30879 rows, largest difference 0
```

Columns of the delay table (Parquet and JSON; the text table shows a subset in ps and degrees):

| column | unit | |
|---|---|---|
| `mjd`, `sec` | day, s | UTC epoch of the row |
| `scan`, `station`, `source` | | VEX names; `station` is the two-letter code |
| `near_field` | | light-time model (true) or IERS consensus model (false) |
| `delay` | s | total group delay, no clock |
| `geometric` | s | relativistic model, gravitational terms inside |
| `troposphere`, `atmosphere_coupling`, `ionosphere`, `solar_plasma`, `axis_offset`, `thermal`, `antenna_gravity` | s | the terms that add up, with `geometric`, to `delay`; dispersive terms at the group sign |
| `clock` | s | VEX `$CLOCK` offset (station minus reference); not in `delay` |
| `az`, `el` | rad | direction at the station, vacuum |
| `u`, `v`, `w` | m | baseline from the reference to the station on east, north and the source direction; SFXC tables carry minus these |
| `frequency` | Hz | what the dispersive terms were computed for |
| `phase_delay` | s | `delay` with the dispersive terms at the phase sign |

Below the horizon troposphere and ionosphere are null and count as zero: filter on `el`.

### doppler

For delay and Doppler rows, Doppio selects the VEX `$CLOCK` entry valid at the row UTC,
including during a scan and in padded intervals. At a change the new entry applies. A count may
start or end at a clock change. It fails if the rate changes or the offset jumps inside the
count at reception or, for a two-way link, at transmission. Shorten the count or use
instantaneous predictions.

Doppler rows exist for the scans on near-field targets, at the UTC of reception (mid-count). The link is
one of:

* `--uplink TABLE`: two-/three-way from an uplink history, one line per ramp (start and stop in
  station UTC, f0 [Hz], rate [Hz/s], station; pypride's `ramp.<sc>` layout). The station whose
  ramp covers the transmission epoch transmits; an epoch no uplink reaches has no row.
* `--uplink HZ --tx STATION`: a constant uplink from one station. Where that station is the
  receiver, Doppio uses the same station's VEX clock at the solved transmission and reception
  epochs. Its rate cancels only if it is unchanged between them. For a distinct transmitter the
  ramp defines its frequency and only the receiver's VEX rate shifts the prediction by −y f
  (3.9 mHz for Hartebeesthoek in GR035).
* `--downlink HZ`: one-way, the proper frequency the spacecraft transmits.

`--turnaround` is the transponder ratio (default `880/749`, X/X); `--count T` gives the mean
frequency over T seconds centered on the row epoch (what a receiver counts), default instantaneous.
`--count`, `--step`, `--frequency`, `--downlink` and the ratio must be positive, finite numbers
(exit code 2 otherwise; leave `--count` out for an instantaneous prediction).

```
$ doppio doppler $VEX/GR035.vix --scan No0123 --stations Hh,Ur --step 30 --spacecraft mex --near-field 'M36*,MEXFLYBY' --uplink $VEX/ramp.mex --count 10 -n 6
                    utc  scan    station  source     tx_station    frequency[Hz]       vacuum[Hz]  tropo[mHz]  iono[mHz]  el[deg]  light_time[s]
2013-12-28T22:52:00.000  No0123  Ur       M362-2250  NWNORCIA    8420761768.8347  8420761768.8319       2.472     -0.049   40.139     696.250490
2013-12-28T22:52:30.000  No0123  Ur       M362-2250  NWNORCIA    8420761921.2574  8420761921.2546       2.454     -0.049   40.184     696.248839
2013-12-28T22:53:00.000  No0123  Ur       M362-2250  NWNORCIA    8420762074.9245  8420762074.9217       2.437     -0.048   40.229     696.247188
2013-12-28T22:53:30.000  No0123  Ur       M362-2250  NWNORCIA    8420762229.8440  8420762229.8412       2.419     -0.048   40.274     696.245536
2013-12-28T22:54:00.000  No0123  Ur       M362-2250  NWNORCIA    8420762386.0240  8420762386.0213       2.402     -0.047   40.319     696.243884
2013-12-28T22:52:00.000  No0123  Hh       M362-2250  NWNORCIA    8420769770.6221  8420769770.4494     172.912     -0.584    8.082     696.261243
6 of 10 rows; -n 0 prints all, -o FILE.parquet or --json give every column
GR035: 10 Doppler predictions (10 s counts) in 0.0 s; ephemeris de440s, EOP rows final 4 / rapid 0 / predicted 0
note: stations on the gridded VMF3 (not in the troposphere site product): CEBREROS, MALARGUE
```

```
$ doppio doppler $VEX/GR035.vix --scan No0123 --stations Hh --step 60 --spacecraft mex --near-field 'M36*,MEXFLYBY' --uplink 7166430851.9995 --tx NWNORCIA
                    utc  scan    station  source     tx_station    frequency[Hz]       vacuum[Hz]  tropo[mHz]  iono[mHz]  el[deg]  light_time[s]
2013-12-28T22:52:00.000  No0123  Hh       M362-2250  NWNORCIA    8420769770.6166  8420769770.4438     172.912     -0.584    8.082     696.261243
2013-12-28T22:53:00.000  No0123  Hh       M362-2250  NWNORCIA    8420770107.7941  8420770107.6295     164.796     -0.595    8.308     696.257883
2013-12-28T22:54:00.000  No0123  Hh       M362-2250  NWNORCIA    8420770449.8287  8420770449.6717     157.216     -0.605    8.533     696.254522
GR035: 3 Doppler predictions (instantaneous) in 0.0 s; ephemeris de440s, EOP rows final 4 / rapid 0 / predicted 0

$ doppio doppler $VEX/GR035.vix --scan No0123 --stations Hh --step 60 --spacecraft mex --near-field 'M36*,MEXFLYBY' --downlink 8.42e9
                    utc  scan    station  source     tx_station    frequency[Hz]       vacuum[Hz]  tropo[mHz]  iono[mHz]  el[deg]  light_time[s]
2013-12-28T22:52:00.000  No0123  Hh       M362-2250           -  8420471463.3218  8420471463.1495     172.906     -0.584    8.082     696.261243
2013-12-28T22:53:00.000  No0123  Hh       M362-2250           -  8420471652.7285  8420471652.5643     164.790     -0.595    8.308     696.257883
2013-12-28T22:54:00.000  No0123  Hh       M362-2250           -  8420471844.4513  8420471844.2947     157.211     -0.605    8.533     696.254522
GR035: 3 Doppler predictions (instantaneous) in 0.0 s; ephemeris de440s, EOP rows final 4 / rapid 0 / predicted 0
```

`frequency` is what the station receives, media of both legs included (dispersive terms at the
phase sign); `vacuum` is without media. The full table has `ratio`, the media shift of each leg
(`troposphere_down`, `ionosphere_down`, `solar_plasma_down`, `..._up`) in Hz, `az`, `el`,
`light_time_down`, `light_time_up` and `uplink_frequency`.

### pointing and uvw

```
$ doppio pointing $VEX/GR035.vix --scan No0123 --stations Hh,Ur --step 60 --spacecraft mex --near-field 'M36*,MEXFLYBY'
                    utc  scan    station  source        ra[deg]   dec[deg]   az[deg]  el[deg]  refraction[arcsec]
2013-12-28T22:52:00.000  No0123  Ur       M362-2250  190.101564  -2.021386  149.9304  40.1389                57.7
2013-12-28T22:53:00.000  No0123  Ur       M362-2250  190.101847  -2.021516  150.2357  40.2294                57.5
2013-12-28T22:54:00.000  No0123  Ur       M362-2250  190.102129  -2.021647  150.5419  40.3191                57.3
2013-12-28T22:52:00.000  No0123  Hh       M362-2250  190.102639  -2.019394   88.4043   8.0823               420.2
2013-12-28T22:53:00.000  No0123  Hh       M362-2250  190.102925  -2.019524   88.2941   8.3076               410.0
2013-12-28T22:54:00.000  No0123  Hh       M362-2250  190.103211  -2.019655   88.1839   8.5328               400.2
GR035: 6 pointings in 0.0 s; ephemeris de440s, EOP rows final 4 / rapid 0 / predicted 0
```

The row epoch is UTC at the station. `ra`, `dec` are astrometric (ICRS), `az`, `el` the vacuum
direction; point at `el + refraction` (`--no-refraction` leaves that column empty). The full table
adds `ra_apparent`, `dec_apparent` and `light_time`.

```
$ doppio uvw $VEX/GR035.vix --scan No0123 --stations Hh,Ur --step 60 --spacecraft mex --near-field 'M36*,MEXFLYBY' --reference Ur
                    utc  scan    station  source             u[m]          v[m]          w[m]
2013-12-28T22:52:00.000  No0123  Hh       M362-2250  -3911573.332  -7256861.055  -3223668.254
2013-12-28T22:53:00.000  No0123  Hh       M362-2250  -3926774.929  -7256237.942  -3206542.680
2013-12-28T22:54:00.000  No0123  Hh       M362-2250  -3941901.575  -7255612.354  -3189350.844
GR035: 3 baselines from Ur in 0.0 s; ephemeris de440s, EOP rows final 4 / rapid 0 / predicted 0
```

`uvw` has no media terms and therefore asks the store for no troposphere or ionosphere product
(its provenance says `troposphere = "off"`, `ionosphere = "off"`): it also runs for a schedule
whose days have no such products yet.

## plan

`doppio plan` works before any VEX file exists: for a spacecraft of the library (`mex`, `juice`,
any name or id JPL Horizons knows), an array and a time range it finds when the array sees the
target, which calibrators lie along its track, and writes a scan-by-scan schedule. It is the
function `doppio::plan::plan_observation`; `--json` prints its result (`ObservingPlan`) whole.

The blocks of this section were captured on 2026-11-22 with the store of the repository plus the
planner station catalog (`catalogs/planobs_stations_catalog.inp` of `doppio data fetch plan`).
Without that file the command still runs: SEFDs are then estimates from the dish diameters
(marked `~`), every gap is the fixed allowance, only `--min-elevation` limits the elevation and
`--network` is not available; the notes say so.

```
$ doppio plan mex --stations Hh,On,Ur,Hb,Ys,T6 --from 2013-12-28T22:00 --to 2013-12-29T06:00 --duration 4 -n 6 -o $OUT/mex.vex
Mars Express (mex), X band, carrier 8420.432 MHz (on record), orbit from esa:MEX
target 2013-12-28 22:00 .. 2013-12-29 06:00: 1.396 au, Sun 87.1 deg, 1.14 arcsec/min on the sky (geocentric)

code  station   dish[m]  SEFD[Jy]  el>[deg]  slew[deg/min]    target up (UTC)
Hh    HARTRAO        26       630        10          30/30  12-28 23:00-06:00
O6    ONSALA60       20       785        10         180/57  12-29 00:52-06:00
Ur    URUMQI         25       350        10          60/30  12-28 22:00-05:17
Hb    HOBART12       12      4800        10         300/75  12-28 22:00-01:34
Ys    YEBES40M       40       200        10          60/60  12-29 01:23-06:00
T6    TIANMA65       65        48        10          30/15  12-28 22:00-03:13
(~ estimated from the dish diameter; * no limit of its own on record)

windows, by baseline-hours:
#              from                to  hours  stations  baseline-h  longest[km]  Sun[deg]
1  2013-12-29 00:50  2013-12-29 04:50    4.0       4-6        34.3        12255      87.2

phase calibrators along the track (11 found; < scheduled), SNR of one 120 s scan:
#  source        sep start mid end[deg]  unres[Jy]  total[Jy]  SNR weakest stn/median/best  path[mm]
1  J1243-0218 <          0.88 0.84 0.80      0.078      0.104                 20 / 20 / 98      0.41
2  J1232-0224            2.16 2.20 2.23      0.232      0.712                59 / 61 / 291      0.77
3  J1251-0202            2.69 2.65 2.62      0.116      0.118                30 / 30 / 145      0.95
4  J1250-0247            2.63 2.60 2.56      0.062      0.069                 16 / 16 / 78      0.97
5  J1228-0304            3.15 3.18 3.21      0.089      0.122                23 / 23 / 111      1.14
6  J1257-0150            4.18 4.14 4.11      0.051      0.069                 13 / 13 / 64      1.51

fringe finders:
source      unres[Jy]  compact  up start mid end[%]  from target[deg]  SNR weakest stn/median/best
J1256-0547       7.49     0.56          100 100 100               5.4          2343 / 2396 / 11481
J1229+0203       2.40     0.10          100 100 100               5.0             753 / 769 / 3687
J1222+0413       0.58     0.92          100 100 100               7.8              181 / 185 / 885
J1246-0730       0.52     0.66          100 100 100               5.6              162 / 166 / 796
J1159+2914       1.25     0.78           75 100 100              32.8             392 / 401 / 1922

schedule 2013-12-29 00:50 .. 2013-12-29 04:46: 108 scans (3 fringe finder, 54 calibrator, 51 target), 1.7 h on the target
scan            start (UTC)  sec  source       stations        lowest el[deg]
No0001  2013-12-29 00:50:00  180  J1256-0547   Hh Ur Hb T6                 23
No0002  2013-12-29 00:53:12  120  J1243-0218   Hh Ur Hb T6                 18
No0003  2013-12-29 00:55:22  120  MEX363-0055  Hh O6 Ur Hb T6              10
No0004  2013-12-29 00:57:32  120  J1243-0218   Hh Ur Hb T6                 17
No0005  2013-12-29 00:59:42  120  MEX363-0059  Hh O6 Ur Hb T6              11
No0006  2013-12-29 01:01:52  120  J1243-0218   Hh O6 Ur Hb T6              11
... (102 more; -n 0 shows all, -o FILE writes the VEX file)

RULE OF THUMB (Reid & Honma 2014, eqs. 8 and 13), position of the target relative to J1243-0218:
  beam 0.59 mas (longest baseline 12501 km); systematic 5 uas (separation x 2 cm / baseline); thermal 0.34 uas (calibrator alone, SNR 877; the spacecraft's own SNR is not known here)
wrote target/doppio-out/mex.vex (108 scans, TEMPLATE frequency setup, not validated against field systems); the spacecraft scans are --near-field 'MEX*=mex'
note: planning context: troposphere from the GPT3 climatology, no ionosphere
```

How to read it:

* **Visibility.** Each station's own pointing is sampled every two minutes over the range and
  every rise and set refined to a second. A station is up above the larger of `--min-elevation`
  and its own lower limit, below its upper limit, above its horizon mask and, for an equatorial
  mount (Hartebeesthoek, Westerbork), inside its hour-angle and declination travel, where the
  planner station catalog has those. Elevations are vacuum elevations.
* **Windows** are the stretches with at least `--min-stations` stations up and the Sun at least
  `--min-sun` away; with `--duration` the best placement of that length in each stretch, and a
  stretch that is shorter as it is: the duration is an upper limit, and a note says so when the
  window chosen is shorter than asked. They are ranked by **baseline-hours**, the time integral
  of the number of simultaneous baselines: the thermal noise of a position falls with its square
  root, and more simultaneous baselines are also the better instantaneous (u, v) coverage. The
  longest projected baseline (the resolution) is printed next to it and only breaks ties. The
  rest of the plan is for window 1.
* **Phase calibrators** are searched in the Radio Fundamental Catalogue within `--max-separation`
  of the track of the target during the window (it moves: the three separations are start,
  middle, end). The rank is one number, `path`, that puts separation and flux density on one
  scale: separation times 2 cm (Reid & Honma 2014, eq. 8) in quadrature with the path equivalent
  of the phase noise of one calibrator solution, lambda / (2 pi SNR). The SNR is that of one scan
  on one baseline, `0.7 S sqrt(2 B t) / sqrt(SEFD1 SEFD2)` with the unresolved flux density S,
  the 128 MHz of the setup and the scan length (VLBA Observational Status Summary, baseline
  sensitivity, with the system efficiency of the EVN tools); the three numbers are the least
  sensitive station against the most sensitive one (the baseline that has to detect, since
  fringe fitting solves per antenna), the median baseline and the best one, of the stations that
  are up at some time in the window. `~` marks an SNR with an estimated SEFD, `weak` a calibrator
  below SNR 7 on the first of the three, `in-beam` one that comes within half of lambda / D of
  the largest dish. `--calibrator NAME` schedules another.
* **Fringe finders** have at least 0.5 Jy unresolved and are ranked by the share of the stations
  on the target that also reach them, then by flux density; each fringe-finder scan takes the one
  most stations reach at that moment.
* **Schedule.** A fringe finder at the start and about every 90 minutes; in between the
  calibrator and the target in turn, ending on the calibrator. The cycle is 300 s at X band (the
  cycle of GR035: 120 s + 120 s and two gaps of 30 s), scaled with the wavelength and kept
  within 120 to 600 s for other bands, or `--cycle`. It is a ceiling: it sets the scan length
  (120 s here) and the gaps are what the slews take, so with slew rates on record for every
  station the schedules of this section repeat every 260 s (two gaps of 10 s), not 300 s; the
  catalog has no settling times, which a real schedule adds. A station is in a scan only if it reaches the
  source at the start and at the end of the scan, so stations join and leave as sources rise and
  set. The gap before a scan is the longest slew of its stations, 10 s at least: from the slew
  rates where the catalog has them, else `--slew` (doubled around a fringe finder). No two
  scans overlap. `--doppler-only` schedules the target alone, in scans short enough that it does
  not drift more than a tenth of lambda / D of the largest dish from the scheduled position.
* **RULE OF THUMB**: the precision of the target position relative to the calibrator after Reid
  & Honma (2014, ARA&A 52, 339): thermal 0.5 beam / SNR (eq. 13), systematic separation times a
  2 cm delay error over the baseline (eq. 8). It is not an error budget: below 10 GHz the
  ionosphere dominates the delay error, and the SNR of the spacecraft signal is not known here.

The VEX file has `$GLOBAL`, `$EXPER`, `$MODE`, `$STATION`, `$SITE` (position, velocity and epoch
of the station catalog), `$ANTENNA` (mount, axis offset, slew rates and dish diameter where
known), `$DAS`, `$SOURCE`, `$FREQ`, `$IF`, `$BBC` and `$SCHED`. The spacecraft is one source per
scan, named with a common prefix (`MEX363-0055`: day of year and time of the scan), at the
geocentric astrometric position of mid-scan, as PRIDE schedules do it; the products take it
from there:

```
$ doppio delay $OUT/mex.vex --spacecraft mex --near-field 'MEX*' --scan No0003 --stations Hh,T6 --step 60
                    utc  scan    station  source                 delay[s]  tropo[ps]  iono[ps]  axis[ps]  thermal[ps]  el[deg]
2013-12-29T00:55:22.000  No0003  Hh       MEX363-0055  -0.012351741296705    12542.3     414.9  -22315.2         0.08   35.462
2013-12-29T00:56:22.000  No0003  Hh       MEX363-0055  -0.012416798757931    12477.2     412.6  -22315.2         0.07   35.678
2013-12-29T00:57:22.000  No0003  Hh       MEX363-0055  -0.012481625514378    12413.1     410.4  -22315.2         0.07   35.893
2013-12-29T00:55:22.000  No0003  T6       MEX363-0055  -0.013072348020329    12780.3     631.1     -18.7        -5.19   37.861
2013-12-29T00:56:22.000  No0003  T6       MEX363-0055  -0.013018576472251    12832.7     634.0     -18.7        -5.25   37.678
2013-12-29T00:57:22.000  No0003  T6       MEX363-0055  -0.012964548584669    12885.8     636.9     -18.8        -5.30   37.495
MEX13363: 6 delays (6 near field) against the geocenter in 0.0 s; ephemeris de440s, EOP rows final 5 / rapid 0 / predicted 0
```

**What the file is not.** The frequency setup is a TEMPLATE: the continuum mode of GR035 (eight
16 MHz upper-sideband channels, RCP, 2-bit) moved so that the carrier sits in the middle of the
fifth channel, with one LO, one IF and BBC numbers that no station was asked about, and one
placeholder `$DAS`. There is no `$TRACKS` / `$BITSTREAMS`, `$PROCEDURES`, `$CLOCK` or `$EOP`. The
file was read back by doppio's own VEX reader and run through `doppio delay`; it was **not
validated against any station field system, SCHED or a correlator**. Its header says the same.

**Against the real experiment.** GR035 observed Mars Express on 2013-12-28/29 with 29 stations
and phase-referenced to J1232-0224. The planner, given the same stations and range
(`.notes/planner/gr035_check.py`), ranks J1232-0224 second of twelve, behind J1243-0218 (0.08 Jy
at 0.8 deg; the real schedule was made from the catalog of 2012). Of the two fringe finders of
the real schedule J1222+0413 is among the planner's five; M87 (0.34 Jy unresolved at X band) is
under its 0.5 Jy. With the stations' own limits alone (`--min-elevation 0`) 59 of the 64 station
blocks on Mars Express of the real schedule lie inside the planner's intervals, the first scans
1 to 8 minutes after the planner's rise; the other five start or end up to 4 deg below the limit
the catalog of 2026 lists (Warkworth, Kunming twice, Wettzell twice). With the default 10 deg it is 34 of 64: SCHED had
stations on source down to 1 to 5 deg. Rise and set at Onsala and Hartebeesthoek agree with
astropy (given the JPL Horizons orbit) to 1.5 s, calibrator separations to 0.04 arcsec. The
pointing positions of the real schedule differ from the planner's geocentric ones by 10 arcsec
(median; 13.5 at most): the real schedule pointed at the center of Mars (its positions are the
geocentric astrometric ones of Mars to 0.05 arcsec, median, with the same kernels), the planner
points at the spacecraft, and the difference is where Mars Express was on its orbit.

Any date works. Earth orientation is IERS data and predictions where they reach (about a year
ahead) and a planning-grade stand-in beyond (UT1 = UTC, no polar motion: arcseconds of pointing);
the notes on stderr and the header of the VEX file say which. The orbit comes from the kernels of
the ESA SPICE Service where the mission has them (as here), else from a JPL Horizons table for the
range, which `.orbit.horizons` then names:

```
$ doppio plan juice --network EVN --from 2027-03-01T00:00 --to 2027-03-01T23:58 --min-stations 10 --json | jq -c '(.windows[] | {start, stop, fewest, most}), .calibrator, .near_field, .orbit'
{"start":"2027-03-01T00:00:00.000Z","stop":"2027-03-01T05:34:00.000Z","fewest":10,"most":17}
{"start":"2027-03-01T20:38:00.000Z","stop":"2027-03-01T23:58:00.000Z","fewest":10,"most":20}
"J1248-0632"
["JUIC*","juice"]
{"name":"juice","id":-28,"kernels":[],"mission":"juice","horizons":null,"oem":null}
```

To compute products from such a plan, give `doppio delay` the spacecraft (`--spacecraft juice`, or
for a Horizons table a configuration with `[[spacecraft]] name = "...", horizons = "..."`) and, for a
date in the IERS predictions, `[eop] series = "finals"`, `allow_missing_pole_offsets = true`, `[media]
troposphere = "gpt3"`, `ionosphere = "off"`: predictions carry no celestial pole offsets, and the
daily troposphere and ionosphere products of a future day do not exist yet. Beyond the predictions
only the planner's own context (`doppio::library::planning_context`) computes anything.

## info

```
$ doppio info station Hh --epoch 2013-12-29
HARTRAO  code Hh  DOMES 30302S001  CDP 7232
  aliases      HART
  coordinates  ITRF2020-u2024 (30302S001, solution 1); antenna: IVS antenna-info 2025-10-26
  epoch        2013-12-29T00:00:00.000 UTC
  position     5085442.7637 2668263.8123 -2768696.7326 m (ITRS)
  velocity     -1.10 19.47 16.30 mm/yr
  geodetic     lon 27.685396 deg, lat -25.889749 deg, height 1415.71 m (GRS80)
  solutions    position solutions 1, post-seismic models 0
  mount        Equatorial, axis offset 6.6945 m
  models       ocean loading yes, thermal deformation yes, gravitational deformation no

$ doppio info station ONSAL
error: missing station "ONSAL" in the catalog; similar names: ONSALA60, ONSALA85
hint: `doppio info station` lists the catalog; in the configuration, map another name with [stations.aliases], add coordinates with [[stations.override]] or read a station kernel with [stations] kernels
[exit 3]
```

The station is shown as a run with the same options would use it: `--config` applies the
catalog choice, aliases, station kernels and coordinate overrides of a configuration. Without a name the whole
catalog is listed (238 builtin stations, 378 with the SCHED locations catalog of 2026-05-07 in
the store, most of the 140 more being pads of the VLA, the ATCA and Westerbork), `--epoch` defaults
to now.

The order of the station catalogs: ITRF2020-u2024, the RFC for what ITRF2020 lacks, 17 rows of
pypride for what both lack, then any configured station kernels, then the SCHED locations catalog (the entry whose `BEGIN` and `END`
hold the epoch), then the coordinates of the VEX file. One pypride row yields to SCHED. Dwingeloo's
position was read off a map and is 32 m from SCHED's 2018 entry, 27 m of it in height.
`[stations] catalog = "sched"` puts the SCHED coordinates first wherever that catalog has the
station under the same name, for a like-for-like run against software that reads it: the 29
stations of GR035 then move by 1.1 cm (median) and at most 21 cm (Urumqi) on 2013-12-29.

Stations from SPICE kernels. `[stations] kernels` names SPK files that hold ground stations
in the two-state linear PINPOINT format (type 8, degree 1) about the center of the Earth in
ITRF93. For a kernel labeled EARTH_FIXED, confirm its frame kernel binds that alias to ITRF93
before setting `[stations] earth_fixed_is_itrf93 = true`. Other bindings are unsupported. `"earthstns"` is NAIF's kernel of the DSN antennas
(`earthstns_itrf93_260814.bsp`, 27 kB), fetched into the store on first use (`doppio data fetch
earthstns` before an offline run); anything else is a path, absolute or relative to the store. The
positions are brought from ITRF93 to ITRF2020. The builtin catalog comes first: a kernel adds the
stations the catalog lacks (from the DSN kernel DSS23, DSS24, DSS25, DSS33, DSS53, DSS54 and
DSS55) and leaves the others as they are, unless `prefer_kernel = ["DSS14"]` names them. A DSN
antenna is `DSSnn` with alias `DSS-nn`. The exception is `DSS-65`, which moved in 2005. Choose
`DSS65` for the old pad or `DSS65A` for the new one, or set a site alias explicitly.
Other stations have the name of their segment
(`KOUROU`, `NEW_NORCIA2`). Such a station has no mount, no axis offset and no ocean-loading
coefficients, which the run says; how far the kernels are from the catalog is in
[GROUNDS.md](GROUNDS.md#status-and-known-gaps).

```
$ cat dsn.toml
[stations]
kernels = ["earthstns"]

$ doppio info station DSS55 --epoch 2013-12-29 --config dsn.toml
DSS55
  aliases      DSS-55
  coordinates  SPK kernel earthstns_itrf93_260814.bsp (SHA-256 007eb0aad5dd022c6d61bdbfb2395680bd1eb31c49a8637d0b0a1cfbea737c6b): DSS-55, NAIF id 399055, ITRF93, brought to ITRF2020
  epoch        2013-12-29T00:00:00.000 UTC
  position     4849525.2693 -360605.9085 4114495.2036 m (ITRS)
  velocity     -4.11 20.60 12.75 mm/yr
  geodetic     lon -4.252631 deg, lat 40.424297 deg, height 819.14 m (GRS80)
  solutions    position solutions 1, post-seismic models 0
  mount        not known: no axis-offset and no thermal term for this station
  models       ocean loading no, thermal deformation no, gravitational deformation no

$ doppio doppler $VEX/GR035.vix --scan No0249 --stations Hh --step 60 --spacecraft mex --near-field 'M36*,MEXFLYBY' --uplink 7166430851.9995 --tx DSS55 --config dsn.toml
                    utc  scan    station  source     tx_station    frequency[Hz]       vacuum[Hz]  tropo[mHz]  iono[mHz]  el[deg]  light_time[s]
2013-12-29T04:16:30.000  No0249  Hh       M363-0420  DSS55       8420745927.2079  8420745927.2012       0.047      0.313   66.233     695.106261
2013-12-29T04:17:30.000  No0249  Hh       M363-0420  DSS55       8420745869.2663  8420745869.2598       0.026      0.316   66.239     695.103050
2013-12-29T04:18:30.000  No0249  Hh       M363-0420  DSS55       8420745815.2835  8420745815.2771       0.005      0.318   66.243     695.099840
GR035: 3 Doppler predictions (instantaneous) in 0.0 s; ephemeris de440s, EOP rows final 5 / rapid 0 / predicted 0
note: stations without ocean loading (no coefficients): DSS55
note: stations without axis offset and thermal deformation (mount unknown): DSS55
```

With `--tx DSS63`, the antenna that did transmit then, 864 m from DSS-55, the three frequencies are
1.22 Hz lower.

```
$ doppio info source 3C273B
J122906.6+020308  IERS 1226+023  ICRF3 S/X
  ra   12h29m06.6997419s   (3.268616243339 rad)
  dec  02d03'08.598116"   (0.035820934508 rad)

$ doppio info body mex --spacecraft mex --epoch 2013-12-29T07:16:00
mex at 2013-12-29T07:16:00.000 UTC, ephemeris de440s
  BCRS position    -223917387769.658 96472511502.414 50294526458.728 m
  BCRS velocity    -9215.396871 -16769.154857 -9783.950346 m/s
  from geocenter   ra 12h40m59.5150s, dec -02d04'50.129" (astrometric, ICRS)
  distance         208224779285 m = 1.391896678 au (geometric), light time 694.533996 s

$ doppio info body mars --epoch 2013-12-29T07:16:00
Mars barycenter at 2013-12-29T07:16:00.000 UTC, ephemeris de440s
  (de440s has no center of mars: this is its system barycenter)
  BCRS position    -223909663275.074 96476225498.251 50292788191.318 m
  BCRS velocity    -9669.482606 -18022.911542 -8005.618052 m/s
  from geocenter   ra 12h40m59.3137s, dec -02d04'53.353" (astrometric, ICRS)
  distance         208216585794 m = 1.391841908 au (geometric), light time 694.505654 s
```

`info body` takes `sun`, `moon`, a planet, `phobos`, `deimos`, a NAIF id or a configured
spacecraft. It needs the ephemeris, leap seconds and EOP for the epoch in the store (the default
epoch, now, needs `eop/finals2000A.all`, which is in the `core` pack). For comparison, the GR035
schedule points its flyby scan of 07:16 at 12h40m59.6s, -02d04'55.0".

### info del

What an SFXC delay table holds, whoever wrote it (version 1, version 0 and pypride's layout are
read). This one was written by the Python 3 pyPRIDE (blocks captured on 2026-12-15):

```
$ doppio info del $VEX/EC094A_Ef.del
crates/doppio-io/tests/data/EC094A_Ef.del  station Ef, version 0 (scan names, no padding rows)
  blocks  34 (34 scans, 18 sources), 541 rows
  span    2023-10-19T14:00:00.000 .. 2023-10-19T16:01:00.000 UTC, a row every 10 s (median; 9.916667 to 10 s)

  column                   smallest               largest
  u[m]                            0                     0
  v[m]                            0                     0
  w[m]                            0                     0
  delay[s]    -0.020023526175394588  -0.00559962252025346
  phase[rad]                      0                     0
  amplitude                       1                     1
```

A block is one phase center of one scan. `--scans` lists every block with its start, length and
rows; `--json` gives all of it as one document (`blocks`, `columns`, `step_s` as smallest, median
and largest step). For pypride's layout, `scans` is null because there are no scan names.
Truncated rows, non-finite values and time tags that fail to increase within a block give exit code 2.

With a second table, or with `--vex`, the command compares. The rows of every scan and source are
paired by time tag (to 1 us), and FILE minus the other table is summarized per block: rms and
largest difference of delay, u, v, w and phase, the number of rows that share a tag, and the
number of tags only the first or only the second table has. Blocks are paired by source and
overlapping time span, so a table without scan names (pypride's layout) or with padding rows
compares with one that has them. Scan names must agree when both files supply them. Matching
scan starts (after padding) take precedence when neighboring blocks overlap. If more than one
match remains possible the command reports the ambiguity and exits with code 2. A block
only one table has is a row without statistics.

```
$ doppio sfxc $VEX/GR035.vix -d $OUT/del --stations Hh --spacecraft mex --near-field 'M36*,MEXFLYBY' -q
station  file                                scans   rows
Hh       target/doppio-out/del/GR035_Hh.del    249  31377
$ doppio info del $OUT/del/GR035_Hh.del --vex $VEX/GR035.vix --spacecraft mex --near-field 'M36*,MEXFLYBY' --ionosphere group
scan    source      rows  delay rms[ps]   max[ps]  u rms[m]  max[m]  v rms[m]  max[m]  w rms[m]  max[m]  phase rms[rad]  max[rad]  only first  only second
No0122  J1232-0224   123        969.844   974.248     0.000   0.000     0.000   0.000     0.000   0.000        0.000000  0.000000           0            0
No0123  M362-2250    123        969.784   974.089     0.000   0.000     0.000   0.000     0.000   0.000        0.000000  0.000000           0            0
...
No0369  J1232-0224   123       2266.918  2275.241     0.000   0.000     0.000   0.000     0.000   0.000        0.000000  0.000000           0            0
No0370  M363-0940    123       2235.013  2244.290     0.000   0.000     0.000   0.000     0.000   0.000        0.000000  0.000000           0            0
GR035: 31377 delays of Hh (11736 near field) computed; ephemeris de440s, EOP rows final 5 / rapid 0 / predicted 0
target/doppio-out/del/GR035_Hh.del minus doppio's table for crates/doppio-io/tests/data/GR035.vix: 31377 rows of 249 scan blocks share a time tag, 0 tags only in the first, 0 only in the second; largest differences: delay 2275.241 ps, u 0.000 m, v 0.000 m, w 0.000 m, phase 0.000000 rad
```

`--vex` computes the other table as `doppio sfxc` writes it, for the station of FILE, the scans it
names (every scan of the station where the layout has no scan names), its header flavor and its
step (the median one, to the microsecond; 1 s with the padding of the header for version 1), with
`--near-field` and `--ionosphere` as for `sfxc` and the configuration of the global options. The
file above has no ionosphere in its delays, so against a table computed with `--ionosphere group`
the difference is the ionospheric group delay at Hartebeesthoek, 0.97 to 2.28 ns; without the
option every difference is 0. Two files compare the same way: `doppio info del theirs.del
mine.del`. This is the tool for setting doppio's tables beside those of another program; the exit
code is 0 whatever the differences are. `--vex` computes no Doppler phase: for a table that has one,
write doppio's with `sfxc --doppler-phase` on the same grid (`--format v0 --step 10` for a table
of the Python 3 pyPRIDE, with `--ionosphere group` if its ionosphere was on) and compare the two
files.

## museum

The registry of what pypride got wrong or used that has since been superseded: 33 defects, each
with a switch.

```
$ doppio museum | head -6
id                         affects         what pypride did
double-shapiro             delay           Gravitational delay of all bodies but the Earth counted twice in the near-field (Moyer) delay
shapiro-rate-bracket       Doppler         2GM/c^2 added to range rates instead of distances in the Doppler relativistic term
point-mass-earth-clock     Doppler         Station clocks as proper time in a point-mass Earth potential (no J2) instead of TT
no-simultaneity            delay           Station 2 taken at the GCRS epoch of station 1 (no relativity of simultaneity)
earth-shapiro              delay           The Earth's own gravitational delay dropped or unregularized

$ doppio museum double-shapiro
double-shapiro
  Gravitational delay of all bodies but the Earth counted twice in the near-field (Moyer) delay
  affects   delay
  pypride   vintlib.py:16923 (also 16561, 16894-16910)
  measured  +-479 ps diurnal on a geocenter-station baseline at the GR035 (MEX) geometry, +-593 ps at EM081c (VEX)
  enable    --legacy double-shapiro   or   [legacy] enable = ["double-shapiro"] in the configuration
```

`--legacy ID,...` switches defects on in any command (`--legacy all` is pypride's configuration):

```
$ doppio delay $VEX/GR035.vix --scan No0123 --stations Hh --step 60 --spacecraft mex --near-field 'M36*' --legacy double-shapiro,earth-shapiro -n 2
                    utc  scan    station  source               delay[s]  tropo[ps]  iono[ps]  axis[ps]  thermal[ps]  el[deg]
2013-12-28T22:52:00.000  No0123  Hh       M362-2250  -0.002991793526155    49198.0     974.0  -22315.5         1.03    8.082
2013-12-28T22:53:00.000  No0123  Hh       M362-2250  -0.003074644236209    47995.2     969.8  -22315.5         1.02    8.308
...
```

With `--experiment VEX` every defect is switched on alone and the products are compared with the
default configuration: mean and largest absolute change of the geocentric delays [ps], near- and
far-field rows apart, and of the Doppler predictions [mHz] when a link is given. It takes the
selection and link options of the product commands; the default step is 60 s. GR035, Hartebeesthoek
and Urumqi, every 120 s, three-way Doppler from the real uplink history (7.8 s in one run, 17.5 s
in another while other jobs loaded the machine):

```
$ doppio museum --experiment $VEX/GR035.vix --spacecraft mex --near-field 'M36*,MEXFLYBY' --stations Hh,Ur --step 120 --uplink $VEX/ramp.mex --count 10
defect                     near mean[ps]  near max[ps]  far mean[ps]  far max[ps]  Doppler mean[mHz]  Doppler max[mHz]
double-shapiro                   -259.29        400.19             0            0                  0                 0
shapiro-rate-bracket                   0             0             0            0             +1.800             1.813
point-mass-earth-clock                 0             0             0            0             -1.038             2.691
no-simultaneity                    -0.06          1.48             0            0                  0                 0
earth-shapiro                    +328.04        328.10        +12.93        19.27                  0                 0
receiver-velocity                      0             0             0            0             -0.001             0.115
ut1-utc-interpolation              +0.11          1.05         +0.13         1.06             -0.000             0.005
frozen-eop-rate                        0             0         -0.00         0.00             -0.016             0.340
nutation-iau2000a                  +0.67          3.15         +0.55         3.23             -0.000             0.003
no-ut1-libration                   +0.33          2.85         +0.47         2.98             -0.000             0.008
ocean-tides-iers2010               -1.07          4.33         -1.14         4.44             -0.000             0.010
eop-c04-05                             -             -             -            -                  -                 -
eop-c04-08                         -0.41          9.34         -0.22         9.31             -0.003             0.010
eop-c04-14                         +0.21         20.42         +0.15        20.37             +0.010             0.020
single-f64-jd                      +0.00          0.03         -0.00         0.00             +0.002             1.541
planet-centre-barycentre           +0.00          0.02             0            0             -0.118             1.918
lagrange-tables                        0             0             0            0                  0                 0
ephemeris-de421                    +3.21         31.22         +0.00         0.00             -0.277             2.153
ephemeris-de405                    -7.50         85.99         -0.00         0.01             -0.124             3.154
site-epoch-2000                   +40.07        352.64        +34.18       370.77             +0.158             0.379
frozen-tide-rate                   -0.00          0.00         -0.00         0.00             -0.427             0.703
pole-tide                          -4.44          6.63         -4.45         8.20             +0.002             0.010
otl-en-swap                        +0.16          3.85         +0.26         3.96             -0.003             0.030
thermal-sign                       +7.22         18.86         +6.87        18.69                  0                 0
iono-pierce-point                 +32.58        280.64        +39.13       251.80             -0.085             1.954
iono-group-sign-for-phase              0             0             0            0             -1.221             5.039
iono-no-map-rotation              +11.27        120.55        +14.11       118.63             +0.022             0.558
ionex-igs                         +38.78        104.68        +38.76       112.47             +0.015             0.217
tropo-vmf1                        -23.49        123.09        -23.92       133.64             -0.013             0.494
dec-sign                               0             0             0            0                  0                 0
mode-frequency                     +9.27         34.61         +9.46        35.09                  0                 0
ramp-first-match                       0             0             0            0                  0                 0
del-negate-phase                       0             0             0            0                  0                 0
all at once                      +179.41        720.87       +132.40       488.43             -0.810             6.226

Change of the geocentric delays and of the Doppler predictions when the defect is switched on; `-` = no such rows.
note: eop-c04-05: missing EOP at 2013-12-28T11:40:00.000 UTC (EOP epoch out of range: 2013-12-28T11:40:00.000 UTC is outside the table (MJD 41317..55929)); choose another [eop] series or file
```

How to read it: `0` is an exact zero (the defect does not touch that product), `+0.00` a change
below the last digit. A defect whose inputs are missing or do not cover the experiment is `-` and
the reason follows on stderr (05 C04 ends in 2012). Rows whose change is not finite (a legacy model
without a solution gives NaN) are left out of mean and maximum and counted in a `note:`; this run
had none. Zero rows here have reasons: `lagrange-tables`
acts on tabulated orbits only (this run uses SPICE kernels), `dec-sign` needs a source within one
degree south of the equator, `ramp-first-match` an ambiguous uplink table, `del-negate-phase`
changes `.del` files, not these tables. These are the numbers of this selection (two stations, the
whole experiment); they are not a statement about other geometries.

## correlate

The [experimental correlator guide](CORRELATOR.md) covers raw VDIF and Mark 5B inspection,
FX correlation, spacecraft carrier tracking, and comparison with SFXC. The commands write JSON.
See the [EVN verification data](evn/README.md) for the public Mars Express tests.

## fringe

Fringe fitting of correlated spectra, the successor of frifit (the PRIDE fringe fitter of 2015, never
published): per averaging interval the residual group delay, the fringe phase and the SNR, then
outlier flagging and the phase connected across scans. Input is a correlator's
[FITS-IDI file](#from-a-fits-idi-file), or one directory per baseline, source
and sub-band, holding `time.npy` (UTC MJD), `weight.npy` and `data.npy` (complex, time x channels);
`tools/frifit_npy.py` writes them from frifit's pickled files. The spectra are split into the scans of
the VEX schedule in which both stations record. The block below was captured on 2026-12-20 on a
calibrator of GR035 that is in the repository.

```
$ doppio fringe crates/doppio-fringe/tests/data/gr035/noion/T6Zc.CAL5.sub5 --vex $VEX/GR035.vix -n 3
                    utc  scan    delay[ns]  phase[rad]  connected[rad]   snr  detection  rate[Hz]  interval[s]
2013-12-28T22:42:12.999  No0119    -22.494      2.4696          2.4696  22.3       30.0   0.00000         20.0
2013-12-28T22:42:32.999  No0119    -24.179      2.7043          2.7043  15.2       20.7   0.00000         20.0
2013-12-28T22:42:52.999  No0119    -20.969      2.6596          2.6596  22.8       26.6   0.00000         20.0
T6Zc.CAL5.sub5: T6-Zc CAL5, 2 scans, 10 fringes (0 flagged, 0 of them not detected), 0 scans skipped, 0 spectra outside scans, 0.00 s
```

What the numbers are, and how far they hold:

* **The phase** is that of channel 0, the band edge the spectra start at: the band-center phase
  carried there with the fitted delay, so an error of the delay enters it at 1.57 rad per lag (a lag
  is 31.25 ns at 16 MHz). On the GR035 calibrator J1232-0224 that makes the scatter about a line
  through each scan 0.083 rad where the band-center phase would have 0.052 rad; for Mars Express it
  makes no difference.
* **`--peak poly9`** (frifit's `line`) is for a spacecraft tone, whose lag peak is wide. On a flat
  spectrum it is off by up to 0.10 lag (3.1 ns at 16 MHz; noise-free, delays within a lag of zero),
  where the default parabola is within 0.0013 lag. It has not been compared with frifit: the oracle
  ran `continuum` only. In the first interval of the Mars Express scan No0115 of GR035 the two
  differ by 3.7 ns at an SNR of 260 (-26.646 ns with `poly9`, -22.932 ns with the parabola), and
  nothing here says which is right.
* **Detection.** The fit takes the highest lag for the fringe, and noise has a highest lag too.
  `detection` is the height of that peak above the median lag amplitude, in robust standard
  deviations of the lag amplitudes away from it; a fringe below `--detection` (7) is flagged as not
  detected, and takes no part in the flagging and the phase connection. Noise alone gives about
  3.5 and stays below 7; `snr`, frifit's measure of how sharp the peak is, passes 7 in one noise
  interval in twelve. Both measure a peak among the lags, not the strength of the signal: a
  line in a few channels is level over the lags, and one product of it can read 10 where the
  other three read 100 at the same amplitude. Compare `amplitude` for a carrier.
* **Fringe rate.** Averaging loses a fringe that turns within the averaging time: at 0.04 Hz
  nothing is left after 26 s. Where a scan has an interval that is not detected, the fit first
  looks for the fringe rate of the scan (the lag transform of every spectrum, Fourier transformed
  along time), turns the spectra back by it about the mean epoch of the scan and fits them again;
  the rate is kept if its peak is significant and more intervals are detected with it. `rate` is
  what was removed, 0 where nothing was, and `phase` is what is left after it. Scans whose fringes
  are all detected are not touched, so nothing changes for them. `--rate-search always` searches
  every scan, `never` none. The search covers half a turn per spectrum either way and returns a
  faster fringe aliased; a delay outside the lag window stays out of reach. What a rate means is
  for the reader: a clock rate shows on every source, an error of the delay model on one.
* **Flagging** drops points more than 5 robust standard deviations off a smooth curve. The curve is
  a least-squares fit, so in a run of fewer than about 20 points an outlier at an end of the series
  or next to a scan gap can survive, whatever its size (`crates/doppio-fringe/src/flag.rs`).
* **Phase connection** puts each phase on the turn nearest to the one before: it holds while the
  phase moves by less than about a quarter of a turn from one kept point to the next, scan gaps
  included, and gives a wrong turn without a warning beyond
  (`crates/doppio-fringe/src/connect.rs`).

`-o DIR` writes `<name>.parquet` with the three spectra files and their SHA-256 in the metadata
(`doppio.fringe.provenance`; the VEX file is not recorded); `--txt DIR` writes frifit's `.delay.txt`
and `.phase.txt`. Both name their files after the directory, so two directories of the same name
(frifit's `noion/` and `yesion/`) are refused in one call. The defaults differ from frifit in two
places that change numbers: the detection limit and the rate search (frifit took every lag peak for
a fringe and averaged the spectra as they came), the
flagging (frifit dropped the lowest tenth of a one-class SVM's decision values, outliers or not),
and the connected phase, which is the measured one plus whole turns (frifit reported the Kalman
filter's state). `--frifit all` or `--frifit ID,...` switches
frifit's defects back on; `--frifit-list` lists the seven. Four of them (`no-detection-limit`,
`flag-tenth`, `kalman-state-phase`, `peak-wrap`) act in this command; the other three belong to the astrometric
solve and change nothing here. With `--frifit all` the delay file of `T6Zc.CAL5.sub5` is, line for
line, the one frifit wrote on 2015-06-08 (`crates/doppio/tests/fringe.rs`).

### From a FITS-IDI file

A correlator's FITS-IDI output goes in as it is: every baseline, source and band of the file, with
bandwidth, stations and sources taken from it. No schedule is needed.

```
$ doppio fringe exp.FITS -o fringes/
$ doppio fringe exp.FITS --baseline Hh-Ur --source J1232-0224 --band 0,1 --json
$ doppio fringe exp.FITS --spacecraft mex --near-field 'MEX*' --model doppio --vex exp.vex
```

* **Scans** are grouped by source ID, so simultaneous phase centers keep their own scans.
  A gap longer than 5 s or 2.5 integrations, whichever is longer, starts another scan.
  Scans are numbered `No0001`... or carry the names of the schedule with `--vex`.
  When a scheduled scan splits, only its first part takes the scheduled name.
  Multiple `UV_DATA` tables must agree on their dimensions, polarization codes,
  reference frequency and reference pixel.
* **Rows** start with `baseline`, `source` and `band`; `-o` and `--txt` name their files
  `<file>.<st1><st2>.<source>.sub<band>`. `--baseline`, `--source` and `--band` choose,
  `--polarization` takes another product than the first, autocorrelations are skipped.
* **Signs.** `delay` is what the model left of station 2 minus station 1, in the order of the file,
  and `phase` is `2 pi nu` times it: the fit gets the conjugates of the visibilities, whose own
  phase falls as that delay grows.
* **One spacecraft, many sources.** A correlator gives every scan on a spacecraft its own phase
  center and source name. `--near-field 'PATTERN[=TARGET]'` fits them as one source.
* **`--model doppio`** re-references the visibilities to doppio's delay model before the fit:
  `vis * exp(2 pi i nu r)` with `r` the delay of doppio minus that of the correlator, station 2
  minus station 1, clocks left out on both sides. The correlator's delay is its polynomial
  (`INTERFEROMETER_MODEL`, `GDELAY_1`) with the clock of `MODEL_COMPS` put back, as DiFX writes
  them; a file of another correlator is refused. doppio's is the total without ionosphere and
  solar plasma. Far-field sources are taken at the coordinates of the file, near-field targets
  from the configuration, stations from the schedule (`--vex`), else from the catalog by name
  if it has one within a kilometer of the file's position, else at that position. stderr says
  which. `model_shift` is `r` at each fringe.
* **What it cannot undo.** Only the phase is turned. A model that was off by more than a lag also
  shifted the samples in the correlator, and that coherence is gone. One frequency setup per file.

The tests of this reader use no FITS-IDI file from the repository: they write their own
(`doppio_io::idi::write`), with delays, a turning fringe and a correlator model that are known
(`crates/doppio/tests/idi.rs`, `fits_idi_rereferenced_to_doppios_model` in
`crates/doppio/tests/offline.rs`). The simulated FITS-IDI files in `crates/doppio-py/tests/fixtures/`
are inputs for the phase-referencing tests.

Not there yet: reading SFXC `.cor` output directly, and the astrometric solve on the command line
(it is in `doppio_fringe::solve`, checked on synthetic epochs: there is no multi-baseline data set
to run it on).

## image

The dirty image and beam of calibrated visibilities: a UVFITS file of one source (what AIPS, Difmap
and CASA write, and what surveys publish) or a FITS-IDI file. The block was captured on 2026-12-21
with a release build on BL Lac at 15 GHz, the calibrated visibilities of the
[MOJAVE](https://www.cv.nrao.edu/MOJAVE/) survey (VLBA, 2019-06-13; the file is not in the
repository).

```
$ doppio image 2200+420.u.2019_06_13.uvf --npix 1024 --cell 0.1 -o bllac.fits
source        2200+420  22h02m43.2913709s 42d16'39.979870"
data          UVFITS, I, 9 antennas, 15.2399 to 15.4639 GHz, 2019-06-13T12:18:44.993 to 2019-06-14T11:08:34.997
visibilities  44344 (64 flagged in the file), 9 scans, longest baseline 386.1 Mlambda
image         1024 x 1024 pixels of 0.1000 mas, natural weighting, nufft
beam          1.1655 x 0.6794 mas at -33.3 deg
peak          1.4648 Jy/beam at east -0.0021, north -0.0060 mas
rms           61.367 mJy/beam over the dirty image (sidelobes included); thermal 0.131 mJy/beam from the weights
wrote bllac.fits
2200+420.u.2019_06_13.uvf: imaged in 0.05 s
```

* **By default the image is dirty**. It is the Fourier transform of the weighted visibilities, normalized so that
  a point source of S Jy peaks at S, with the sidelobes of the array in it. North is up and east to the left; `-o` and `--beam-output` write FITS images
  (32-bit, `RA---SIN`/`DEC--SIN` about the phase center, `BMAJ`/`BMIN`/`BPA`, the input's SHA-256
  in `HISTORY`). `RADESYS` and `EQUINOX` are those the data state (`FK5` 2000, `FK4` 1950) and
  are left out when the file states none; coordinates are never converted.
* The [optional CUDA build](CUDA.md#imaging-and-positions) adds `--backend cuda` for gridding and transforms.
* Use [`--deconvolve clean`](DECONVOLUTION.md) for a restored map. Control the stopping level
  in Jy/beam with `--threshold` and the update cap with `--iterations`. Save the unconvolved
  model and the remaining signal with `--model-output` and `--residual-output`.
  To fit a nonnegative sky with sparsity and smoothness penalties use
  [`--deconvolve rml`](DECONVOLUTION.md#regularized-maximum-likelihood).
  [`--self-cal`](DECONVOLUTION.md#phase-only-self-calibration) can improve either map on a
  strong source but loses the astrometric reference.
* **Beam**: the elliptical Gaussian fitted to the main lobe of the dirty beam down to half its
  maximum (FWHM; angle from north through east). Where the lobe has shoulders that is wider than
  a fit to its top: the survey's beam for this file (Difmap) has a minor axis of 0.645 mas against
  0.679 here, and a fit to the pixels above 0.9 gives 0.647.
* **Weighting**: `--weighting natural` (the default: the weights of the file, lowest noise),
  `uniform` (each sampled uv cell counts the same: narrower beam, more noise) or `robust` with
  `--robust R` (Briggs: -2 is close to uniform, 2 to natural; default 0; a value that is no number
  is refused). `position` accepts it too, but searches and fits with the weights of the file, so
  the fitted offset does not depend on it.
  **Polarization**: `I` is the mean of the two
  parallel hands where both are valid, else the one that is; or one product (`RR`, `LL`, ...).
* **How**: every visibility at every pixel for small sets (`--method direct`), else a non-uniform
  FFT with the kernel of FINUFFT (`nufft`: tolerance 1e-9 in `f64`, 1e-5 with `--precision f32`).
  `--cell` defaults to a sixth of the fringe spacing of the longest baseline; a cell too coarse
  for the baselines is refused. No w-term: fields are a few arcseconds at most.
* **Input.** UVFITS: every channel of every IF is one visibility at its own frequency. FITS-IDI:
  the channels of a band are averaged, and the file needs `UU`/`VV`/`WW` columns; a file
  straight from a correlator is not calibrated, and its image shows that. `--source` picks one of
  several sources (a name the file does not have is exit code 3), `--band 0,1` some of the bands
  (one named twice is refused). Scans (for the bootstrap of `position`) end where the data stop
  for three integrations, 5 s or more (`--scan-gap S`): the integration is the longer of the
  file's `INTTIM` and the median step in time along a baseline.
* **UVFITS details.** `BSCALE`/`BZERO` scale the data. The IF frequencies are those of the
  `AIPS FQ` row that the `FREQSEL` of the groups names; a file of two setups, or one that names
  a row the table lacks, is refused. Where the groups carry a `SOURCE` number the phase center
  and frame are those of that source in `AIPS SU`, not of the header; a header that reads RA 0,
  Dec 0 with no table to go by gives a warning (`warnings` in `--json`).
* **Signs.** A source `(l, m)` east and north of the phase center has the visibility phase
  `-2 pi (u l + v m)` with `(u, v)` of station 1 minus station 2, as in `doppio_fringe::solve`.
  A FITS-IDI file is that as written. A UVFITS file as AIPS writes it has the same baseline and
  the opposite phase (AIPS Memo 114, section 2.1), and is conjugated on reading; with the wrong
  sign the jet of this source would point north. The projections of a FITS-IDI file are checked
  against its own station coordinates: a file that counts its baselines the other way is turned
  around, with a warning, and one without coordinates is taken as the format has it, with a
  warning that it could not be checked.
* `--json`: one document with `input`, `image`, `beam`, `peak`, `rms_jy_per_beam`,
  `noise_jy_per_beam` (thermal), `provenance`.

The survey's own CLEAN image of this file has a beam of 1.163 x 0.645 mas at -33.8 deg, a peak of
1.441 Jy/beam at the phase center and a noise of 0.131 mJy/beam.

Speed of the two inner steps (spreading the visibilities on the grid and reading them back), on
an Apple M5 Pro with 18 threads, `cargo run --release -p doppio-image --example bench`:

| visibilities | image | grid + degrid, f64 (1e-9) | f32 (1e-5) | preparing the points (f64, once) | one FFT, f64 |
|---|---|---|---|---|---|
| 1e5 | 1024 x 1024 | 0.003 s | 0.002 s | 0.001 s | 0.005 s |
| 1e6 | 2048 x 2048 | 0.023 s | 0.008 s | 0.016 s | 0.021 s |
| 1e7 | 4096 x 4096 | 0.196 s | 0.062 s | 0.212 s | 0.081 s |

## position

The position of a compact source, fitted to the visibilities themselves and not read off an image:
a point source (offset east, offset north, flux density) or a circular Gaussian (`--model
gaussian`), in double precision, started at the peak of the dirty image.

```
$ doppio position 2200+420.u.2019_06_13.uvf
source        2200+420  22h02m43.2913709s 42d16'39.979870"
data          UVFITS, I, 9 antennas, 15.2399 to 15.4639 GHz, 2019-06-13T12:18:44.993 to 2019-06-14T11:08:34.997
visibilities  44344 (64 flagged in the file), 9 scans, longest baseline 386.1 Mlambda
image         512 x 512 pixels of 0.0890 mas, natural weighting, nufft
beam          1.1613 x 0.6756 mas at -33.3 deg
model         point source
offset east   -0.00044 mas  +- 0.00021 (Fisher), 0.00251 (bootstrap)
offset north  -0.00525 mas  +- 0.00026 (Fisher), 0.00371 (bootstrap)
error ellipse 0.00029 x 0.00016 mas at -33.8 deg (Fisher), 0.0039 x 0.0023 mas at 20.6 deg (bootstrap)
position      22h02m43.29137084s 42d16'39.9798647"  (the reference plus the offset)
reference     the phase center of the data, 22h02m43.2913709s 42d16'39.979870" (J2000): the catalog coordinates of a natural source;
              for a spacecraft the trajectory given to the correlator, which the coordinates only label
epoch         2019-06-13T19:52:54.880: the mean time of the visibilities by their weights, in the time system of the file
lobes         1121 maxima of the likelihood in the field of 45.59 mas, 5 fitted; the best stands alone
              the next, east -0.6219, north -0.5871 mas: delta chi2 2.3e6
flux          1.4648 Jy  +- 0.0009 (Fisher), 0.0207 (bootstrap)
chi2          reduced 42.605 with the weights of the file; the Fisher errors are scaled to 1
bootstrap     200 replicates over 9 scans
one-sigma statistical errors; not in them: delay error times the separation from the calibrator, ionosphere, calibrator position and structure
2200+420.u.2019_06_13.uvf: fitted in 0.17 s
```

* **What the position is.** The offsets are `d RA cos Dec` and `d Dec` in the tangent plane at
  the `reference`, the phase center of the data, in the frame the file states. For a natural
  source that is its catalog position. For a spacecraft it is the trajectory the correlator was
  given, and the coordinates of the file only label it: the offset is then from that trajectory
  at the `epoch`, the weighted mean time of the visibilities. `position` is the reference plus
  the offset. To compare with somebody else's number, compare reference, frame and epoch first.
* **Which lobe.** With few stations the likelihood has many maxima over the sky (three stations
  give two independent phases, and their fringes repeat). For a point source the dirty image
  with natural weights is the likelihood map. The fit starts from its maxima in the field of
  the image (`--npix` times `--cell`): the `--lobes N` highest (5) and every other one that
  could compete are fitted and compared. `delta chi2` is against the best, with the weights
  scaled so that the best has a reduced chi^2 of 1; a lobe competes when it is more than 1 % as
  likely as the best (`delta chi2` below 9.21) or wins more than 5 % of the scan resamplings.
  Then the result is marked `AMBIGUOUS`, stderr warns, and `--json` has `"ambiguous": true`;
  the exit code stays 0. A lobe outside the field is not seen. Three stations for five minutes
  (a file the tests write):

  ```
  offset east   +0.6139 mas  +- 0.0076 (Fisher)
  offset north  -0.341 mas  +- 0.054 (Fisher)
  lobes         13 maxima of the likelihood in the field of 9.14 mas, 13 fitted; AMBIGUOUS: 12 other lobes fit nearly as well
                east +2.3059, north -0.8040 mas: delta chi2 0.00, 1.00 as likely as the best
                east -1.0781, north +0.1210 mas: delta chi2 0.09, 0.96 as likely as the best
  ...
  warning: the position is ambiguous: the data do not single out one lobe (12 other fit nearly as well); a wider field shows more of them, more stations, time or bandwidth remove them
  ```

  A maximum that could compete and where the fit fails also marks the result (`unfitted`); a fit
  that fails at the highest maximum is an error, not a reason to report the next lobe.
* **Two errors.** Fisher: the covariance of the fit with the weights scaled to a reduced chi^2 of
  1, which is right for a point source in white noise. Bootstrap: the spread of the fit over
  `--bootstrap N` resamplings of whole scans (`--seed`), which also sees what a scan has in
  common. On white noise the two agree (tested to a factor 1.5). Here they differ twelvefold and
  chi^2 is 43, because BL Lac has a jet and the model has none: believe the larger one. With
  fewer than 5 scans the bootstrap comes out low (by about `sqrt((n - 1) / n)` for n scans, and
  it scatters): the `bootstrap` line says `FEW SCANS` and there is a warning. Replicates that do
  not converge are counted (`bootstrap_dropped`); with more than a tenth of them gone no
  bootstrap error is given.
* **`--model gaussian`** adds a width. A source that is not resolved ends at zero width
  (`not resolved`), which noise decides for half of all point sources; the position is then that
  of the point fit.
* **Statistical only.** For a phase-referenced target the larger part of the error is the
  reference: delay-model error times the separation from the calibrator, the ionosphere, the
  calibrator's position and structure. None of it is in these numbers, and nothing here
  self-calibrates. (This file was self-calibrated by the survey, which puts the source at the
  phase center by construction: the offset above is a check, not a measurement.)
* The options of [`image`](#image) apply to the starting image. `--json` has `reference`,
  `epoch`, `offset`, `position`, `fisher`, `bootstrap` (each with `east_mas`, `north_mas`,
  `correlation`, `ellipse`), `ambiguous`, `lobes` (`field_mas`, `maxima`, `competing`, and per
  fitted lobe `east_mas`, `north_mas`, `flux_jy`, `delta_chi2`, `likelihood_ratio`,
  `bootstrap_share`), `flux_jy`, `fwhm_mas`, `chi2_reduced`, `bootstrap_replicates`,
  `bootstrap_dropped`, `warnings` (a list of sentences, empty when there is nothing), `systematics`.

## phaseref

To compare X-Y measurements before leveling a carrier, see [Diagnosing X-Y disagreements](XY_DIAGNOSTICS.md).

From a multi-source file of a phase-referenced observation to the target's position relative to
its calibrator: station solutions on the calibrator, their transfer to the target and to a check
source, calibrated visibilities, and the fit of [`position`](#position) on them.

```
$ doppio phaseref nodding.fits --calibrator CAL --target TARGET --check CHECK -o calibrated
data          FITS-IDI, RR, 5 stations, 2 bands of 16 channels, 8.4000 to 8.4660 GHz
calibrator    CAL  10h00m00.0000000s 30d00'00.000000" (J2000), taken for a point at these coordinates
solutions     reference MK; 49 intervals (one per scan) x 2 bands: 392 station solutions, 0 not detected, 0 without data
              median errors: phase 0.92 deg, delay 0.556 ns, rate 0.0178 ps/s
connection    384 of 384 gaps between solutions bridged with the rates
              the phases miss the predictions by 8.5 deg rms, 1.0 times the errors of the fits (384 gaps, bridged or not)

target        TARGET  10h00m00.0000000s 32d00'00.000000" (J2000)
visibilities  5760 calibrated in 24 scans, 0 left out
offset east   +0.8003 mas  +- 0.0026 (Fisher), 0.0025 (bootstrap), 0.0003 (calibration)
offset north  -0.4959 mas  +- 0.0067 (Fisher), 0.0057 (bootstrap), 0.0007 (calibration)
position      10h00m00.00006291s 31d59'59.9995041"  (the phase center plus the offset)
fit           0.1977 +- 0.0016 Jy, reduced chi2 1.002, 24 scans

check         CHECK  10h04m00.0000000s 28d30'00.000000" (J2000)
visibilities  5760 calibrated in 24 scans, 0 left out
offset east   -0.0029 mas  +- 0.0026 (Fisher), 0.0022 (bootstrap), 0.0003 (calibration)
offset north  +0.0112 mas  +- 0.0066 (Fisher), 0.0064 (bootstrap), 0.0007 (calibration)
position      10h03m59.99999978s 28d30'00.0000112"  (the phase center plus the offset)
fit           0.1998 +- 0.0017 Jy, reduced chi2 1.018, 24 scans
verdict       from its phase center: -1.1 sigma east, +1.7 sigma north; the errors cover it

relative to   the calibrator CAL as assumed above: an error of its coordinates moves every position
              by as much. One-sigma statistical errors, the noise of the source (Fisher, bootstrap)
              and that of the calibrator's solutions (calibration), which add in quadrature. What
              differs between the calibrator and a source (troposphere, ionosphere) is not in them;
              the check source shows its size.
wrote calibrated/CAL.uvf
wrote calibrated/TARGET.uvf
wrote calibrated/CHECK.uvf
wrote calibrated/solutions.json
nodding.fits: calibrated in 0.08 s
```

(A simulated run, written by `cargo run --release -p doppio --example nodding -- nodding.fits`:
five stations nod for three hours between a 2 Jy calibrator, a 0.2 Jy target 2 deg north of it
that is 0.8 mas east and 0.5 mas south of its phase center, and a check source; station clocks
are up to 42 ns off and run by up to 0.9 ps/s. Release build, 2026-12-23.)

* **Input.** A FITS-IDI file with its channels, as DiFX and SFXC write it and as
  [`fringe`](#from-a-fits-idi-file) reads it, or a multi-source UVFITS file (with an `AIPS SU`
  table). Weights in a `WEIGHT` column or as the third component of the data (the JIVE
  correlator), a channel without weight is left out. `--band` picks bands.
* **Polarization.** Without `--polarization`: Stokes I where the file has it, else its first
  parallel hand alone (`RR` of a file with `RR` and `LL`), with a note. The two hands of a
  correlator's file have their own phase and delay at every station until they are aligned, and
  their mean before the fit is then no visibility of a point: in a test with hands turned by up
  to 4 rad a 0.2 Jy target comes out at 0.095 Jy. `--polarization I` averages them all the same,
  with a warning; `--polarization LL` takes the other hand.
* **Solutions.** In every scan of the calibrator, or every `--solint` seconds of it, the phase,
  delay and rate of each station against the `--reference` station are fitted to the
  visibilities of all baselines at once, by weighted least squares started from the baseline
  search of `fringe`. Each band is solved on its own. A station whose detection is below
  `--detection` (7) has no solution in that interval, not a guessed one (`not detected`); so has
  one without data. An interval without the reference station fails as a whole. The calibrator is
  taken for a point at its phase center.
* **What is not a solution.** A detection is not yet one. The fit starts each station along
  the baselines that determine the most over the scan, not the strongest: a big dish that is on
  source for the last seconds of a scan is detected on every baseline and determines no rate.
  Then every station is tried at every other rate against the rest of the array. One that has a
  second rate nearly as good as its best has no solution (`detected and NOT SOLVED`): the second
  is within a chi-square of 25 of the best, or the baselines that can tell the two rates apart
  keep 80 % of their coherence at it, whatever the noise (a baseline with a few integrations
  cannot, and has no say). Fringes in two bursts do that, and so does a dish that sweeps across
  the source. Where bands or hands are fitted together, each band and hand that has the signal
  to answer is asked by itself as well: one that is noise at a station adds nothing but noise
  to the sum, and must not hide two bursts in the one that has the fringes. So
  has a station that most of its own detected baselines contradict; a single baseline that does
  not close with the others (interference) is left out and counted. A station that fails takes
  no other with it, except those that are detected with it alone (`on baselines that do not
  lead to the reference`).
* **Bands and hands together** (`--combine bands|hands|all`). On small dishes a calibrator is
  often below detection in one band and one hand over a scan, and the default then calibrates
  nothing. `--combine all` fits one phase (at the middle of the bands), one delay across all of
  them and one rate per station from every band and both hands at once; `bands` does that in one
  hand, `hands` joins RR and LL of each band. The signal to noise rises by the square root of
  what is joined (4 bands and 2 hands: 2.8), and the rates say more about the gaps. The fit is
  the one above, on one wide band with the hands averaged, with all of its safeguards. Per band
  stays the default: it assumes nothing about the electronics and needs no bright source; where
  it fails (`not detected`, `NOT BRIDGED`) and the file has more to join, the output says that
  `--combine` exists. Four things are done first:
  * **Feed rotation.** A feed turns against the sky by the angle of its mount, which shifts the
    phase of a station by minus that angle in RR and plus in LL: the hands of a baseline part by
    twice the difference of the two stations' angles, differently on every source. It is taken
    out per station by the mount the file states (`MNTSTA`: 0 alt-azimuth, the parallactic
    angle; 1 equatorial, none; 3 X-Y; 4 and 5 Nasmyth, the parallactic angle plus and minus the
    elevation). A station with another code (2, orbiting; 6 and up) or without coordinates
    stops the run with a message: `--mount STATION=TYPE` names the mount (`altaz`, `equatorial`,
    `xy-east`, `xy-north`, `nasmyth-right`, `nasmyth-left`), also where the file has one wrong;
    `--no-feed-rotation` leaves it in. `--feed-rotation` takes it out of a single hand too
    (the default there leaves it in, and warns when a baseline's feeds turn by more than 2 deg
    rms between the calibrator and a source: that goes into the position).
  * **Alignment** (`--align SOURCE`). Every station adds a phase and a delay of its own to every
    band and hand. On each scan of a bright source every band and hand is fitted by itself, and
    what is not common to them, per station, is the alignment: taken out of every source before
    anything is joined. Without `--align` the source of the file (other than the target and the
    check source) whose alignment has the smallest errors is taken: every band and hand of every
    station counts by its error (a half at 6 deg, nothing without a solution), so that a source
    that gives one more station a single band does not win over one that gives the others all
    of theirs well; the calibrator itself only where it is a tenth ahead. A note names the source
    and its scans. The target is refused: what is fitted to it would be taken out of it.
    **Assumed:** these phases and delays are the same on every source and change linearly in
    time between two scans of the bright source (constant before the first and after the last).
    Two scans are compared with what each took out as common made the same in both, the
    delay between them from the delays of the bands (wrapping the phases first turns the outer
    bands of a wide setup by a turn too many). Two scans that disagree are interpolated, and a
    warning names every band and hand that moved by more than 3 of its errors. A scan that lacks
    bands or hands of a station is used for it with those it has, and a warning names what it
    lacks: there the alignment is what the other scans give. A station with a dead band or hand
    is aligned, and fitted, in the others (a note lists them); one that the bright source does
    not detect is left out with a warning.
  * **Circular and linear feeds** (`--feeds STATION=linear|circular`). RR and LL are one signal
    in two copies for circular feeds alone, and a file can label the hands of linear feeds RR
    and LL. Where the file has the cross hands, their amplitude against the parallel hands is
    measured on the source of the alignment, on every baseline that detects both parallel hands
    at 25 in a band: a few percent for circular feeds. A note gives the ratios, or says that the
    file has no cross hands and its labels are taken.

    A linear feed X at the feed angle `chi` (the angle of the mount above, north through east)
    and Y a quarter turn further see `X = E_n cos chi + E_e sin chi` and
    `Y = -E_n sin chi + E_e cos chi`, so that `(X + i Y) / sqrt 2 = exp(-i chi) (E_n + i E_e) / sqrt 2`
    is R with the feed angle in its phase as for a circular feed (minus `chi` in R, plus in L),
    and `(X - i Y) / sqrt 2` is L. A product is the conjugate of the first station times the
    second. With `a = chi_1 - chi_2`, a source that is not polarized gives two linear stations
    `XX = YY = cos a`, `XY = sin a`, `YX = -sin a` of its flux, and a linear first station
    against a circular second one `XR = exp(i a) / sqrt 2`, `XL = exp(-i a) / sqrt 2`,
    `YR = i XR`, `YL = -i XL`. One product of linear feeds holds the source by the cosine of
    the angle between the feeds, with its sign, and the rest is in the cross products.

    With `--combine hands` or `all` and all four products in the file, the products of every
    baseline of a linear station are made into circular hands before anything else:
    `R = (X + i exp(-i d) Y) / sqrt 2`, `L = (X - i exp(-i d) Y) / sqrt 2`, where `d` is the
    phase by which the electronics of the station's Y feed are ahead of its X feed, a phase at
    the middle of each band and a delay. Feed rotation, alignment and the joint fit then go on
    as above, and the mean of RR and LL is the total intensity at the noise of all four
    products. `d` is measured on the bright source in each of its scans (the `feeds` line; the
    alignment is then taken from the same source): in a product the Y feed of the second
    station adds `+d_2` and that of the first `-d_1`, so two products of a baseline that differ
    in the feed of one station differ in phase by its `d` and by the signs above. Products with
    less than 0.25 of the flux are not used. A baseline with feeds 14.5 to 75.5 deg apart, or
    one to a circular station, gives the `d` of a station by itself; parallel feeds give the
    difference of two, crossed feeds their sum; all baselines of a scan in a band are solved
    together.

    `d` is no constant of a run: it drifts, and it steps where a sampler or a delay is set anew.
    Two bright scans an hour apart do not say what it is between them, so it is followed in
    time, per station and band, on whatever shows it:

    - the scans of the bright sources, as above; they also give the delay between X and Y;
    - the calibrator's own scans, of which no product is detected by itself. The four products
      of a baseline in all bands are searched together for the delay and rate they share; with
      those taken out, the product with the Y feed of a station times the conjugate of the one
      with its X feed holds `exp(i d)` whatever the fringe is, and these are added over the
      baselines of the station. The error is taken from what the sum has above its noise
      (`--no-xy-calibrator` leaves this search out; scans that are detected product by
      product are used all the same);
    - a target that is a circularly polarized tone, a spacecraft carrier (`--target-circular R`
      or `L`; R where no hand is given). Linear feeds have it in all four products at one
      strength: `XY = -i exp(i d_2) XX`, `YX = i exp(-i d_1) XX`, `YY = exp(i (d_2 - d_1)) XX`
      for the hand R, whatever the feed angles; the two `i` change sign for L. Every few
      integrations (4, or as many as it takes for 0.1 rad) give `d` of every linear station at
      the frequency of the tone. The tone is looked for in the target's channels
      (`--target-channels`, else the channel with the most power and its neighbors, where it
      stands 4 times above the band), or in another file of the run that has it, a zoom band
      (`--tone-file`), and belongs to the band that holds its frequency. A correlator can give
      a spacecraft one name per pointing. Other line sources at the same frequency (within
      two channels) are treated as the same tone, apart from sources named for other roles.
      When choosing sources automatically, the feed fit masks a peak at least 10 times the
      median power of its band and tests the remaining continuum. This keeps a bright
      reference with a channel of interference. A note identifies line sources without a
      detected continuum. The named calibrator and an explicit `--align` are your choice.

      The tone says how `d` changes in time, and the scans of sources that are not polarized
      say what it is. A scan contributes to the level only if a nearby tone measurement is
      on the same side of every step seen on either track. The spread of the scans sets a
      floor on the errors used for weighting so a few bright scans cannot dominate the mean.
      The offset and any measured rate are taken out of the tone per station and reported
      (`feeds.tone.levels` in `--json`); its error stays in every phase the tone gives. Zero
      at every station is the hand as given. Half a turn at every station is the other hand:
      a warning says so and nothing else changes. Anything else is a tone that is not all in
      one hand (an ellipse, which changes as the feeds turn) or one that a station sees off
      the axis of a beam whose X and Y differ there, and a warning gives it per station. A
      station that no such scan measures next to the tone takes the tone as the hand gives
      it, and a warning says so.

    What is made of the measurements:

    - A **step** is where the measurements before and after a time differ by more than 0.5 rad
      and by more than 4 errors of the difference, with a drift common to both sides taken out
      (4.5 errors where a side has nothing better than 0.1 rad next to the step; one or two
      such measurements are no side), and the measurements next to it differ by half of it
      themselves: what bends without a break is no step. The most significant step of any band
      cuts every band of the station. A step is not smoothed over: the visibilities between
      the last measurement before it and the first after it are left out, and it is located no
      better than that (one measurement of the tone, or a scan). A measurement that has the
      step in its own data, with twice the error of its neighbors, is taken out and the step
      lies between its neighbors. A step is reported with the sources of the scans on its
      two sides. Between the scans of two sources it says no more than that what is measured
      on the one is not what is measured on the other: electronics set anew between them do
      that (a backend in another mode for the scans of a fringe finder), and so does a source
      that shows the feeds another way than is taken. Each side gets its own X–Y solution.
      The alignment of bands and hands still relies on X remaining stable (see [Limits](#limits)).
    - **Across bands**, the times of the steps are carried and their sizes never: a delay that
      is set anew steps every band by another amount, so after a step each band starts again
      from what is measured in that band, and a band that nothing measures before the next
      step has no `d` there. A drift is another matter (the path before the bands are parted,
      and they are a percent of the sky frequency apart): between two steps a band follows the
      changes in time of the station's band with 4 times its measurements to 0.1 rad (the band
      of a tone), at its own level, unless its own measurements say otherwise (chi-square above
      4 each, or 9 above what they have about their own mean).
    - The phases are unwrapped in time order, so scans between two bright references can
      follow a drift of more than half a turn. Between steps `d` is the mean of the nearest
      measurements, as many as it takes to know it to 0.05 rad, or their line. A line says that `d` drifted and did not
      step: it takes a slope at 4 of its errors (with any one poor measurement left out too)
      and a line that fits better than two levels with a break, by a chi-square of 9. Where
      the measurements show a change and do not say which it is, the error has what the two
      differ by at that time, and what is then known no better than 0.35 rad is left out.
    - Where a band has only one or two precise scans in a stretch, a check across bands
      compares the weak scans with those precise ones. A discrepancy in one scan or over
      the stretch can reveal a missed or misplaced step. A warning identifies the
      station and interval. Only times measured directly to 0.1 rad or better are
      used there. An isolated weak measurement nearly half a turn off is dropped.
      When two bands show this, the scan is left out.
      A band that follows a drift measured in another is checked scan by scan
      against that path and its own level. Where all bands follow a common drift,
      this replaces the comparison with the line between precise scans. If two
      bands each differ by more than 0.5 rad and 4.5/√2 times their error, the
      affected scan is left out. The other scans can still use the drift.
    - The delay between X and Y is the mean of the scans between two steps that show one.
      Where none does, a tone away from the middle of its band and the scans at the middle
      give it: they are apart by the delay times their distance in frequency (to a turn of
      that; the delay nearest to the one before is taken). Where that cannot be done either
      the delay of another time is kept, and a warning says so and what each ns of a change
      would do.
    - A visibility whose `d` is known no better than 0.35 rad, or not at all, is left out. The
      `feeds` line and the warnings count what was left out and why.

    Which stations are linear: as `--feeds` says; as the file says (products XX, YY, XY, YX, or
    X and Y in `POLTYA` of its antenna table); else by the four products. The products are not
    taken as labeled where, in any scan of the bright source, the cross hands of a station are
    above 0.25 of the parallel hands on half or more of its baselines (a baseline whose cross
    hands are detected at 25 and whose parallel hands are not counts: crossed linear feeds are
    that). Then every station that is not named is tried as circular, as linear and as linear
    with its feeds a quarter turn on (which feed is called X is the station's own matter), on
    the fringes with two products detected to 0.05 rad, and the set that leaves the least in the
    cross hands and in the pattern of the amplitudes over the feed angles is taken, whatever the
    labels. A note says what was found and how; a warning where a quarter turn is not told
    (feeds near 45 deg apart in every scan that counts).

    The four products do not always tell, and then **the kinds are not chosen**. On one scan a
    linear and a circular station change places exactly; linear feeds that are parallel look
    circular; linear feeds 45 deg apart look like one linear and one circular station. Where a
    set of other kinds leaves within 1.5 times as much (plus 0.01 of the parallel hands), the
    run is refused and prints the sets as `--feeds` to choose from, unless the phases between X
    and Y stay put from scan to scan for one of them alone (taken, with a warning). Where the
    cross hands pass for circular and a station is not named, linear feeds on the mounts of the
    file are considered: if they would be parallel enough on the bright source to pass too, the
    run is refused where RR and LL, read as XX and YY, would hold less than 0.97 of a source
    anywhere in the run, and goes on with a warning where it is the same result either way.
    `--feeds` with every station named settles all of it; so does a bright source at more feed
    angles.

    **Refused**, with the reason: linear feeds in a file without cross products; a tone taken
    for the wrong hand, a tone without `--combine hands` or `all`, a tone file that is not
    there; a run in which no visibility of the calibrator has a `d` at both of its
    stations (two bright scans that disagree and nothing between them: that is a step, and a
    line from one to the other is not a calibration); a station whose
    `d` nothing determines to 0.35 rad in any band (no baseline in a scan that gives one by
    itself: sums and differences alone leave every `d` half a turn uncertain; or baselines that
    contradict each other, as a wrong `--feeds` or `--mount` makes them); a feed with no product
    detected where the other feed of its station has four or more (a dead feed; the station is
    named); cross hands still above 0.25 of the parallel hands at a linear station in any scan
    after the conversion, with the `d` in use in that scan. That is the tolerance for the
    polarization of the bright source: a fraction `m` leaves `m` there. It does not move `d` on
    a baseline of two linear stations as long as it turns no sign, which below 0.25 it cannot.
    Against a circular station it moves `d` by up to `2 atan m` in each of that station's hands,
    by opposite amounts, and the two are taken as one measurement in which nothing of it is
    left. An error `e` in `d` leaves `cos(e / 2)` of the amplitude: 1.5 % less at 0.35 rad. A
    scan of the bright source that measures no `d` for a station (its feeds parallel or crossed
    to the others, or a product missing) is a warning: the `d` of the measurements around it in
    time is used there, and the cross hands it leaves are held to the same 0.25.
    Where the products as labeled are refused for their cross hands, the message ends with why
    they were not taken for linear feeds. The cross hands are given as measured: one that is
    not detected is `not detected (under ...)`, not zero, the bound being the highest peak of
    its own search over the parallel hands. The two figures of the `feeds` line are over the
    same fringes (two products or more detected, and a `d` at their time), which it counts.

    **Not modeled:** leakage, unequal gains of X and Y, and a feed at a fixed angle in its dish
    that is not a quarter turn. What leaks has the phase of the other feed: a leakage `D` in
    each feed moves a product that holds the share `a` of the flux by up to about `asin(2 D /
    a)`, and `d` with it; for a tenth that is 16 deg where the feeds are 45 deg apart and 53 deg
    at the limit `a = 0.25`. In twelve simulated runs with a tenth per feed (`tests/linear.rs`)
    the worst `d` is 10 deg off in the median and 17 deg at the most, and the amplitudes are
    held to 10 %; an array with products near the limit loses more. A
    warning names the stations left with a tenth or more of the parallel hands in the cross
    hands after the conversion, which leakage, polarization and unequal gains all leave. A Y
    feed with 0.8 of the gain of X costs about 10 % of the amplitude, and one with 0.5 is
    refused by the limit above. A feed at another fixed angle adds a phase between R and L,
    which the alignment takes out, but can turn the sign of a product and with it `d` by half a
    turn: the coherence line then falls (`--feeds` and a mount do not describe such a feed).
    `--combine bands` and `none` read one product as it is, and say so for a station that the
    file or its antenna table calls linear; nothing is turned as a circular hand would be.
  * **The delay across bands** has ambiguities of one over the band spacing wherever the bands
    leave gaps. They are settled by the delay each band shows by itself: the fit is also tried
    at every other delay, and a station with a second delay within a chi-square of 25 of its
    best has no solution (`delay_ambiguous`), not a guessed one.
  * **Coherence.** The `coherence` line gives, per station, the amplitude of all bands and hands
    together over the sum of their amplitudes one by one, over the run: 1.00 when they add up.
    One of N that is off by an angle `e` lowers it to `|N - 1 + exp(i e)| / N` (0.94 for 60 deg
    of 8); below 0.90 a warning names the station and the band and hand furthest off. It is a
    check only when the alignment comes from another source: aligned on the calibrator itself
    it is 1 by construction, and the line and a note say so.
  * **Neglected:** the dispersive delay of the ionosphere across the span. Its mean over the
    bands goes into the delay and phase of each scan like any other; what one phase and one
    delay cannot follow is its curvature, 0.002 deg per TECU over 128 MHz at 8.4 GHz and
    0.011 deg at 5 GHz, and the Faraday rotation between the hands, 0.02 and 0.05 deg per TECU.
* **Reference station.** Without `--reference`: the station in most visibilities of the
  calibrator, unless it is the one that fails (not there, not detected while the others are, or
  with a rate of its own that is not unique, each of which leaves nothing solved against it in
  that scan) and the others have more solutions against a station that is solid; a note then
  names both.
* **Signs.** A station whose signal is late has a positive delay, and the phase of the baseline
  from station 1 to station 2 is that of station 2 minus that of station 1: a delay `tau` at
  station 2 turns the visibility by `-2 pi nu tau`. ([`fringe`](#fringe) reports the slope of the
  phase over the band, which is `-tau`.)
* **Connection.** Between two solutions the phase is carried with the mean of their two rates.
  What the next solution measures against that prediction decides the gap: `connected`; `not
  unique` when the prediction is uncertain enough that another number of turns is possible
  (`|miss| + --connect-sigma x sigma` reaches half a turn; 3 sigma); `jump` when it misses by
  more than `--max-jump` (90 deg), which is a slip. A gap that is not bridged is not bridged by
  guessing either: the visibilities in it are left out and counted, per source and by reason.
  Shorten the cycle, or lengthen the calibrator scans, when `connection` says `NOT BRIDGED`.
  The errors of the fits hold the noise of the scans, not what the atmosphere does between
  them. The second line says how far the phases miss their predictions over all gaps, bridged
  or not, in degrees and in units of those errors: 1.0 with clocks alone, 15 under a zenith
  delay that wanders by 20 ps in an hour. Where the misses are beyond the errors (1.5 times
  them or more) and reach 60 deg rms (`--connect-sigma` of them half a turn), the run warns
  that the turns of the gaps that two scans bridged are not certain. Misses that the errors
  predict are no warning, however large: two scans then decide little, and the whole run is
  asked. Phases with no relation to the predictions miss by 104 deg rms: from 8 gaps on,
  misses that large and beyond the errors get `THAT IS WHAT RANDOM PHASES GIVE` and a warning.
  The rates then carry nothing from one scan to the next, and no `--connect-sigma` makes them.
* **Connection over the whole run.** A rate error that is half a turn over the cycle leaves two
  scans undecided, and ten such scans still say how the phase ran. Where gaps are left open,
  the scans of a station and band (five or more) are fitted together: the phase follows a rate
  that wanders as a random walk, plus a scatter per scan beyond its error; the phases and the
  rates of all scans are the data (not the delays, which the ionosphere moves the other way),
  and the gaps that two scans bridged, and the jumps they found, stay as they are (with one
  exception, below). Every
  number of turns per open gap that the prediction allows (and a jump, where the phase misses
  by 2 sigma or more) is followed through the run; the
  search is complete or says that it is not. The stiffness is not known, so it is not assumed:
  a grid of both figures (rate wander of 0.5 to 128 deg of phase per cycle, scatter of 0 to
  128 deg) is tried, and those within a likelihood ratio of e^3 of the best are allowed
  (e^4.5 in a run of 16 scans or fewer, narrowing to e^3 at 24). Short runs can use
  the ordinary e^3 range when at least eight scans are spaced within 1% of the median
  cycle, every turn is fitted and the rate errors need no inflation. A gap
  is bridged when every allowed stiffness gives it the same turns and the next best turns are
  worse by a chi-square of `4 x --connect-sigma^2` (36: the two differ by 6 sigma) under each
  of them. Otherwise it stays open, and the output says the least that could close it: a turn
  told to 60 deg can decide a gap at that level, and the cycle, the scan length or the
  bandwidth that brings that in a long run are given. That is a floor, not a promise: short of
  it the run bridges none or next to none, and with it not all (a phase that misses what is
  predicted, a short run and the looser phases that the run allows ask for more). Or it says
  that none of the three does, or that the errors are not what leaves the gap open (a run too
  short, stiffnesses that disagree, a possible jump).

  For planning, use the separate **80% pair target** (`to_bridge_the_rest.pair_target`
  in the whole-run JSON). It estimates a cycle, scan length or bandwidth multiplier
  for typical pairs, changing one setting at a time. The model reserves 1.282 extra
  standard deviations for the central 80% of Gaussian prediction residuals and also
  respects `--max-jump`. It includes the fitted rate errors, phase scatter and wander
  where measured. A scan's rate error scales with its duration to the power −1.5,
  its phase error with the inverse square root. Both scale with the inverse square
  root of bandwidth. Allow time for slews and target scans. Jumps, changing weather
  and unequal sensitivities can lower the observed fraction. A bridged gap whose
  phase misses by more than `--max-jump`, seen from the side of the run that predicts it
  better, is a jump, and one that misses by `--connect-sigma` of the errors of that prediction
  stays open.
  The errors of the rates are not taken at their word. With equal cycles, turns that are one
  off in every gap fit the phases as well as the right ones, and only the rates tell them
  apart: rates with twice their stated errors put whole runs a turn per cycle off. So the run
  also finds by how much the rates miss (1, 1.5, 2, 3, 4.5 or 7 times their errors, whichever
  is most likely) and takes their errors that much larger; a gap that two scans bridged with
  the stated errors and would not have with those is opened and decided by the run. Tested
  where the rates say least (errors of 140 deg over the cycle as stated, 12 and 24 scans):
  with true errors of 2 and 2.5 times the stated, no wrong turn in 12 000 runs each, where
  there were 176 and 891 (12 scans) and 46 (24 scans, twice). In a separate eight-scan
  test with the stated errors the regular-grid rule connects 5033 of 8400 gaps, up from
  3661, with the same 36 chi-square margin.
  Before fitting any turns, a run of at least five scans checks successive rate differences
  against their errors in quadrature. At 1.5 times those errors rms or more, pairs that
  would fail at the larger errors go to the run, even if every pair passed originally.
  Real rate drift can also cause this, so the run still fits its own error factor.
  When half of the stations and bands or more find 1.5 times or more, the run warns and prints
  `THE RATES MISS BY ... TIMES THEIR ERRORS`. When either the scatter or the fitted factor
  reaches 3 in even one station and band, a separate warning identifies the worst case.
  Check the transfer on an independent source before using the position.
  The model is a rate that wanders, a scatter and rate errors of one size;
  [what it does not hold](VERIFICATION.md#connection-over-the-whole-run) is listed. Inside a
  gap that the run bridged, the phase uncertainty includes what the run found the phase
  to do between scans. Excess rate variance can signal a phase random walk during the
  scan and sets a floor on that uncertainty. The fitted position counts the excursion
  once per station, fit group and gap, shared by every affected visibility. With fewer
  than eight scans and evidence for wander or scatter, the estimate also covers the
  average interpolation variance over the stiffnesses allowed by the data. Very short
  runs can still underestimate the error. Phases
  with no relation from scan to scan are found as a scatter of 64 deg or more: nothing is
  bridged, and the misses stay `WHAT RANDOM PHASES GIVE`. The `connection` line counts what
  the run bridged apart from what two scans did; `"connection"."whole_run"` in `--json` and
  `whole_run` per gap in `solutions.json` have the figures. `--no-connect-run` decides every
  gap from its two scans alone.
* **Fewer than five calibrator scans.** Nothing in so few scans shows a wrong number of turns,
  and the errors of the rates hold only the noise of the scans. An atmosphere that moves the
  phase also tilts every scan, which the fit takes for a rate. So two scans bridge a gap of such a
  run only if the turns stay certain with a phase that walks by 30 ps in the square root of an
  hour at each station (a rate that wanders by 1e-13 from one minute to the next, as under a wet
  troposphere), or by more where the rates of the scans show more. That adds
  `2 pi nu gap sqrt(0.6 D / scan)` to the error of the prediction, with `D` = 5e-25 s^2/s for the two
  stations (`wander_allowed_deg` per gap in `solutions.json`). At 8.4 GHz with scans of a minute,
  gaps up to about 220 s can be bridged. The usual ways to bridge more are a shorter cycle,
  longer calibrator scans or a fifth scan. `--connect-sigma` sets how sure it has to be.
  A position from such a run has a `NOT CHECKED` line, a warning, and `position.turns_not_checked`
  and `connection.unchecked` in the JSON: its turns rest on the few scans and were not checked.
  The error inside every bridged gap (`calibration`) holds a walk pinned at the two scans. Its
  size comes from how much the rates of all stations change from scan to scan and how far the
  phases miss their predictions, and is near the 30 ps where they do not say. One or two scans of a target also have lobes that differ by
  little: 300 such walks, with noise, are tried on the visibilities, and if more than 0.5 % of them put the
  source in another lobe there is no position (`position NONE: the lobe is not certain`, exit
  code 1). A gap that two scans bridge in a run of five scans or more has the errors of the fits
  alone, as `calibration` counts them.
* **Transfer.** Each visibility of the target and of the check source is corrected with the
  station solutions at its own time (phase and delay on the line between the two solutions
  around it) and at the frequency of each channel: the phase at the middle of the band, turned by
  `2 pi delay (nu - nu_mid)`. 1 ns over 100 MHz is 36 degrees. Then the channels of a band are
  averaged. `--target-channels A:B` keeps the channels of a spacecraft carrier (from 0, `B` not
  included), which does not sit at the middle of its band. Amplitudes are not touched. The
  target is never calibrated on itself.
* **What the position is.** The offset of each source from its own phase center, as
  [`position`](#position) defines it, relative to the coordinates the calibrator was correlated
  at: move the calibrator by 0.3 mas and every position moves by 0.3 mas the other way (tested).
  The UVFITS files carry the calibrator (`PHSREF`, `PHSREFRA`, `PHSREFDE`), and `doppio position`
  on them prints a `relative to` line and has `relative_to` in its JSON.
* **Not detected.** The fit gives a flux and a place for any data, noise included. Where the
  flux is below 5 of its errors (the larger of Fisher and bootstrap) the source has `position
  NOT DETECTED` and no offsets, in the JSON `position.not_detected` with the flux and its error
  and no `offset`; for the target the run then ends with exit code 1.
* **The noise of the calibration** is the third error of each offset (`calibration`): what the
  errors of the station solutions and of the alignment, carried through the interpolation to
  every visibility, do to a point fitted to them. It adds in quadrature to the others. With a
  strong calibrator it is a tenth of the Fisher error (above); with one found only by joining
  bands and hands it is as large or larger, and without it the errors of the positions would be
  a half to a third of their scatter.
* **What the errors are worth.** What the calibrator and the target have in common is removed:
  clocks exactly. What differs between them is not, and the errors of the fit know nothing of it:
  the troposphere and ionosphere through the difference in elevation and direction, the
  calibrator's structure. `--check` names a second calibrator that is treated as a target: where
  its coordinates are good its offset is zero, and the `verdict` line gives it in units of its
  error (the larger of Fisher and bootstrap, with the calibration's part), with `MORE THAN 3 SIGMA` when the errors do not
  cover it (or its coordinates are off by that much: compare with its catalog position). It shows
  that such an error is there and how large it is at the check source's place on the sky, not
  the target's own bias. Where the file has the check source at the wrong place,
  `--check-position RA DEC` says where it is (J2000, right ascension in hours:
  `18:09:15.06918 +50:07:28.2016` or `18h09m15.06918s`): the verdict, the trust in the target and
  `offset_in_sigma` are then counted from there, and a `known at` line says that the position was
  given. The offsets themselves stay those from the phase center. A position more than
  60 arcsec from the file's, or a file that is not J2000, is refused. The position has to be
  relative to the calibrator's coordinates as the file has them. The same run with 200 ps (6 cm) of zenith delay left in the model of
  one station:

  ```
  target        DO NOT TRUST  this position: the check source CHECK is 4.6 sigma from where it should be ...
                offset east   +0.7885 mas  formal errors, too small: 0.0026 (Fisher), 0.0074 (bootstrap)
                offset north  -0.4923 mas  formal errors, too small: 0.0068 (Fisher), 0.0099 (bootstrap)
  check         offset east   +0.0735 mas  +- 0.0030 (Fisher), 0.0182 (bootstrap)
                offset north  +0.0852 mas  +- 0.0076 (Fisher), 0.0186 (bootstrap)
  verdict       from its phase center: +4.0 sigma east, +4.6 sigma north; MORE THAN 3 SIGMA: ...
  ```

  [What geometry predicts for it](VERIFICATION.md#phase-referencing) agrees with these numbers.
  Fitting such station errors as parameters is the next stage; nothing here does.
* **When not to trust it.** If the check source is more than 3 sigma from its place, or the
  reduced chi-square of the target is above 3 (in a file calibrated in Jy, whose weights are
  variances), the target has a `DO NOT TRUST` line with the reason above its offsets and again at
  the end. Its place is its phase center, or `--check-position` where that was given: use it when the
  coordinates in the file are known to be off, so that the line is about what is left. Its errors are then called formal and are not written as `+-`. The JSON has
  `position.do_not_trust` and `do_not_trust_because`, and a warning. The offsets are still given and
  the exit code stays 0: the calibration did run, and the files are good for finding out why.
* **The files say it too.** Where the position was withheld, is not to be trusted or was not checked,
  the UVFITS file of the source has `PHSREFST` (`WITHHELD`, `DISTRUST` or `UNCHECKED`, the gravest)
  and the reason in `PHSREF01`, `PHSREF02`, ..., lines to be joined by spaces. `solutions.json` has
  `positions` with `status` and `reason` per source (`null` where nothing speaks against it). With
  `--no-position` the positions are fitted for the files alone. [`position`](#position) on such a
  file prints a `WARNING` line above the offsets, has `phase_referencing` (`status`, `reason`) and
  the warning in its JSON, and ends with exit code 0; `crema --image` counts it among the caveats.
  `doppio image` prints the same warning. A source without calibrated visibilities has no file.
* **Output.** `-o DIR` writes one UVFITS file per source (`NAME.uvf`: the calibrator, the target,
  the check source) for `image`, `position` and other packages, and `solutions.json`;
  `--solutions FILE` writes the table alone: per interval, band and station `status` (`solved`,
  `weak`, `absent`, `reference`, or why a detected station is not solved: `ambiguous`,
  `contradicted`, `unsettled`, `undetermined`, `reference_ambiguous`, `untied`, `delay_ambiguous`), `phase_deg`, `delay_ns`,
  `rate_ps_per_s` with their errors and `detection`, and per gap `link`, `turns`,
  `remainder_deg`, `prediction_sigma_deg`. `--json` prints the report: `calibrator`,
  `reference_station`, `solutions` (`solved`, `weak`, `unsure` with `unsure_why`, `absent`,
  `failed_fits`, `baselines_left_out`), `connection` (with
  `miss_rms_deg`, `miss_over_sigma_rms`, `miss_gaps`, `miss_is_random` and
  `miss_is_beyond_the_errors`), `notes`, `warnings`, and per source `visibilities`,
  `left_out` (by reason), `calibration_position_sigma_mas` and `position` (the report of
  `position --json` with `errors_with_calibration_mas`, for the check source with
  `offset_in_sigma`, and with `--check-position` `offset_from_known_position` there and
  `known_position` in the source); with `--combine` also `combined`, `feed_rotation` (the mounts used),
  `alignment` (source, scans, the offsets of every station, hand and band, `on_calibrator`,
  what a scan `missed`), `feeds` (null without linear feeds: per station `feeds`, `known_from`
  and `quarter_turn`; `track`, every measurement of the phase between X and Y with its
  `source`, time and error; `steps`; `carried` (bands that follow another); `delays` (from a
  tone and the scans of its band); `tone`; `left_out` per station by reason; the `source`
  of the delays and `xy`, the phase and delay between X and Y per station, band and bright
  scan), `cross_hands` (per station the `ratio` to the parallel hands) and
  `coherence` (per station `figure`, `below_limit`, `offsets_deg`). In the table a joint fit has `band` null
  and its `bands` listed. `--no-position` calibrates only. A file that is not calibrated in
  amplitude has its fit in the units of the file, and a reduced chi-square of its weights.
* **Exit codes.** 0 also when gaps were refused, as long as the target has calibrated
  visibilities and a position, also one marked `DO NOT TRUST` or `NOT CHECKED`; 1 when it has
  none or is not detected (the report is printed first); 3 for a source
  or station the file does not have; 2 for a file that is not multi-source.

## data

```
$ doppio data ls
file                                                                              size     fetched  from
catalogs/planobs_stations_catalog.inp                                          42.3 kB  2026-11-23  raw.githubusercontent.com
catalogs/rfc_2026c_cat.txt                                                      5.3 MB  2026-11-23  astrogeo.org
...
vmf3/site/2026/2026315.vmf3_r                                                  86.6 kB  2026-11-21  vmf.geo.tuwien.ac.at

198 files, 334.7 MB downloaded into data (files placed by hand are not listed)

pack       present
core           5/5
legacy-de      2/3
mex-gr035    18/40
vex-em081     8/18
vgosdb         0/7
plan           4/4

$ doppio data verify
198 files match the manifest, 0 missing, 0 changed

$ doppio data prune legacy-de -n
would delete 0 files, 0 B of legacy-de
```

* `data fetch PACK|RESOURCE|VEX...`: packs `core`, `legacy-de`, `mex-gr035`, `vex-em081`, `vgosdb`, `plan`;
  single resources `de440s` ... `de405`, `leap-seconds`, `finals`, `c04`, `c04-14`, `c04-08`,
  `c04-05`, `gpt3`, `mar099s`, `earthstns`, `sched-locations`; or VEX files (see above). A file that cannot be fetched is reported
  in its row and the others are still fetched; the exit code is then 1, or 3 when the store is
  offline. Packs and resources are downloaded four files at a time, at most two from one host.
* `data update` brings what the store already holds up to date, files that go stale and
  spacecraft orbits, and fetches nothing else: next section.
* `data ls` lists what doppio downloaded (the manifest) and how much of each pack is present.
  Files placed in the store by hand are used as they are, never refreshed, never deleted and not
  listed; that is why `prune legacy-de` above would delete nothing although two of its three
  kernels are there.
* `data verify` re-hashes every downloaded file against the manifest; exit code 4 and a list if
  one is missing or changed. Where the store keeps an inflated copy beside a `.gz` or `.Z` download
  (the copy is what a run reads), the copy is compared with what the download inflates to and
  listed as changed if it differs; once it is deleted, the next run inflates it again.
* `data prune PACK...` deletes the downloaded files of packs; `-n` only says what it would delete.
* `data refresh [SPACECRAFT...]` asks upstream whether spacecraft orbits of the store were revised
  and fetches again what was: the section after next.

### Bringing the store up to date

One command for everything in the store that upstream renews. On a copy of the store of the
repository, whose Earth-orientation files were six days old:

```
$ doppio data update                                         # run on 2026-11-30, 12 s
max age  file                                   outcome
30 days  time/leap-seconds.list                 in the store, 5.1 kB
  1 day  eop/finals2000A.all                    fetched, 3.8 MB
  1 day  eop/eopc04.1962-now                    fetched, 5.2 MB
30 days  horizons/major_bodies.txt              in the store, 67.4 kB
30 days  catalogs/planobs_stations_catalog.inp  in the store, 42.3 kB

spacecraft      source             upstream revision    fetched again  moved at 2026-11-30T21:02  note
mex             esa:MEX            v325_20261127_001                -                          -  nothing to fetch again
mex             horizons:-41       2026-11-03/baf3fb7d              -                          -  nothing to fetch again
tgo             horizons:-143      2026-01-13/c12c2b04              -                          -  nothing to fetch again
mpo             horizons:-121      2026-11-23/0ea41c43              -                          -  1 superseded files deleted
juice           esa:JUICE          v473_20261125_001                -                          -  nothing to fetch again
juice           horizons:-28       2026-11-03/39f03b43              -                          -  nothing to fetch again
...
escapade-gold   horizons:-10       2026-11-20/1b6eacdd              -                          -  nothing to fetch again
```

(33 orbit rows for the 30 spacecraft that store holds an orbit of. No trajectory had been revised
since the store last asked; the files deleted are two-body tables of the planner that were more
than a day old.) The same command on a second copy with stdout and stderr sent to files took 9 s
and left this on stderr, one line per file as it finished:

```
eop/eopc04.1962-now: fetched, 5.2 MB
eop/finals2000A.all: fetched, 3.8 MB
```

* **Files that go stale** are the ones with a maximum age: Earth orientation (`finals2000A.all`
  and 20 C04, a day), leap seconds, the planner station catalog and the Horizons list of
  spacecraft (30 days). One that is past its age is fetched again, side by side with the others
  and with the progress lines of `data fetch`; one that is young enough stays (`in the store`).
  Without this command such a file is fetched again by the next run that needs it.
* **Orbits**: what `data refresh` does without arguments (next section), one spacecraft after
  the other.
* **Only what is there.** A file of that list that the store does not have is not fetched (that
  is `data fetch`), and the list of spacecraft is read as the store has it. A file of that list
  placed by hand is shown (`in the store (placed by hand)`) and left alone. An empty store has
  nothing to update, and the command says so. The orbit half asks about every spacecraft the
  store has orbit files of, whoever put them there. Files doppio did not fetch itself are never
  replaced: where the data sheet or the kernel listing of a spacecraft is one, its row says
  `FAILED` (`... was not downloaded by doppio: not overwriting it`) and the exit code is 1;
  where the store lacks it, it is fetched.
* **A failure** leaves what the store had: a download replaces a file only after it arrived
  whole. The row says `FAILED` with the reason, the rest is still done, and the exit code is 1.
  Offline (`--offline`, `DOPPIO_OFFLINE=1`) the command is refused (exit code 2).
* `--json` prints one document: `files` (`max_age`, `path`, `outcome`) and, as `data refresh
  --json` does, `at` and `orbits`.

### Keeping orbits fresh

An orbit in the store is one answer of one day. JPL Horizons and the ESA SPICE Service revise
spacecraft trajectories: a new navigation solution replaces the last, a prediction gives way to
the arc reconstructed from tracking data. So an orbit file that reached into predicted time when it
was fetched goes stale, and doppio looks after that.

```
$ doppio data refresh mpo juice mro                          # run on 2026-11-24
spacecraft  source         upstream revision    fetched again  moved at 2026-11-24T22:21  note
mpo         horizons:-121  2026-11-23/0ea41c43        1 files  169.959 km, 0.1693 arcsec  fetched under a revision not known
juice       esa:JUICE      v473_20261119_001                -                          -  nothing to fetch again
juice       horizons:-28   2026-11-03/39f03b43              -                          -  nothing to fetch again
mro         horizons:-74   2026-11-20/510b290d              -                          -  nothing to fetch again
```

(The table of MPO in that store was from 2026-11-23 03:02 UTC; the data sheet of MPO was revised
on 2026-11-23, eight days before its Mercury orbit insertion. The new table has it 170 km from
where the old one did at the time of the run, 0.17 arcsec as seen from the geocenter.)

* **The question costs one small request per spacecraft.** For JPL Horizons it is the data sheet
  of the object without an ephemeris (2 to 6 kB): the revision is its `Revised:` date and a digest
  of the sheet, which names the trajectory files and says up to when they are fitted to tracking
  data (`2026-11-03/39f03b43`). For the ESA SPICE Service it is the mission's meta-kernel, which
  names every orbit kernel with its version (the revision shown is its dataset version).
* **What is fetched again**: the files in use, that is the Horizons tables that overlap the two
  days before the clock and the ten after (`--at UTC` moves the clock, `--all` takes every table),
  if they reached into predicted time under a revision upstream no longer has. A table that ended
  before the prediction began is an arc fitted to data and stays; `--force` fetches the tables
  in use again whatever upstream says. For an ESA mission every orbit kernel of the store that
  the new meta-kernel no longer names gets its successor, and is then deleted.
* **Nothing gets worse.** A new file is downloaded beside the old one and replaces it only when
  it is what was asked for (a table with every row of its span, not an error message; a kernel
  that covers the span). If anything fails the old file stays, the row says `FAILED` with the
  reason and the exit code is 1.
* **The last column** is how far the files fetched again move the spacecraft at the clock time:
  the distance, and the angle as seen from the geocenter (read with the pipeline's own readers
  before and after; `-` when the files do not hold that moment).
* **Without the command** an orbit is kept fresh in passing, whenever `doppio plan` (or the
  library, or crema) uses it: upstream is asked at most once a day per spacecraft, and only about
  a spacecraft that is in use. `DOPPIO_ORBIT_REFRESH=never` leaves it to this command, `always`
  asks on every use. Offline (`--offline`, `DOPPIO_OFFLINE=1`) nothing is asked, and `data
  refresh` itself is refused (exit code 2).
* **What is recorded**: beside the orbit files, `horizons/sc<id>/orbits.json` and
  `esa/<MISSION>/orbits.json` say when upstream was last asked, what revision it had, and for
  each table under which revision and when it was fetched and whether it reached into predicted
  time. The revision goes into the notes of a plan (and so into the header of its VEX file) and
  into the provenance of the product tables: `orbit of juice: horizons/sc28/vec_..., JPL
  Horizons revision 2026-11-03/39f03b43, fetched ..., upstream last asked ...`.
* **What it cannot see**: a trajectory replaced upstream without an edit of the data sheet or
  the meta-kernel; a change of the planetary ephemeris Horizons reduces its geocentric tables
  with (the header of a table names it); an arc that was fitted to data and that a later
  solution fits again (`--force --all` fetches everything again); a data sheet that does not
  say where its prediction begins in words doppio reads (every table of that spacecraft is then
  treated as a prediction). Horizons itself may lag the mission: on 2026-11-24 its JUICE
  trajectory was `juice_orbc_000117` while the ESA meta-kernel named `juice_orbc_000120`.

## config

```
$ doppio config init $OUT/job.toml
wrote target/doppio-out/job.toml (the defaults; edit, then pass it with --config)

$ doppio config init $OUT/job.toml
error: target/doppio-out/job.toml exists; --force overwrites it
[exit 2]

$ doppio config show --legacy double-shapiro --spacecraft mex | grep -n -E 'legacy_double_shapiro|enable|spacecraft|mission|^name'
55:legacy_double_shapiro = true
63:enable = ["double-shapiro"]
69:[[spacecraft]]
70:name = "mex"
72:mission = "mex"
configuration: the defaults plus command-line options; sha256 f715b11c90df589ae06ee296ee6a5bf331744df5281a5a7fdaa58e392e5c9f9d
```

`config init` writes the commented reference (every key with its default; `-` prints it).
`config show` prints the configuration a run with the same options would use, as TOML or with
`--json`; its SHA-256 is the `config_sha256` of the provenance of that run. The hash and the
recorded configuration leave `[data]` out: where the store is (`--data-dir`, `--offline`) does not
change what is computed, so the same job has the same hash on every machine. A file may give any
subset of the keys; an unknown key is an error that names the valid ones.

Check a job file offline with `doppio config show --config job.toml --offline --json`.
Invalid settings give exit code 2 and a diagnostic on stderr. Station positions and
velocities, PPN `gamma`, `light_time_tol` and `plasma_density_1au` must be finite.
The tolerance must be positive. Plasma density must be zero or greater.
List each NAIF id in `[model] bodies` only once to avoid counting its gravity twice.
Spacecraft names must be unique even when compared without regard to case.

Legacy ids and keys. An id of `[legacy] enable` sets the switches it stands for when the
configuration is loaded, and the list keeps the ids in the order they were applied (of mutually
exclusive ids, such as `ephemeris-de421` and `ephemeris-de405`, the last one wins; `--legacy` ids
come after those of the file). A conflict between an explicit key and an id in the same
file is an error. Explicit `--legacy` options on the command line override the loaded
settings. To change one switch of a legacy dump, drop its id as well.

```
$ doppio config show --legacy all --quiet | sed 's/legacy_double_shapiro = true/legacy_double_shapiro = false/' > $OUT/edited.toml; doppio config show --config $OUT/edited.toml
error: parse error in configuration: [model] legacy_double_shapiro is set, but the legacy id "double-shapiro" in [legacy] enable sets it to true: drop the key or the id
hint: `doppio config init -` prints the reference configuration with every key
[exit 2]
```

<a id="spellings"></a>
Spellings. Up to 0.4.0 doppio was written in British English, and what a command line, a file or
a script of that time says is still read: `[stations] catalogue` (now `catalog`), `--polarisation`
(`--polarization`), `--reference geocentre` (`geocenter`), and in Python `GEOCENTRE` and
`BAND_CENTRE` (`GEOCENTER`, `BAND_CENTER`). Three recorded values keep their spelling, because
files and hashes carry them: the key `catalogue` of a recorded configuration (`config show`, the
provenance), so that the hash of a configuration is the one earlier products have; the legacy id
`planet-centre-barycentre`, which `planet-center-barycenter` also names; and the value `geocentre`
of `doppio.reference` in a table.
What a program reads from doppio's output did change in two keys, which have no second name:
`in_catalogue` of `doppio info --json` is now `in_catalog`, and `setup.polarisation` of
`doppio plan --json` and of Python's `plan()` is now `setup.polarization`. Descriptive text in the
output is respelled too (the roles and notes in `doppio.provenance`, `mass_kind` and the other
texts of Python's `doppio.spacecraft()`, the museum's titles), so compare such text by meaning
and not letter by letter.

Troposphere with gradients. `[media] troposphere = "vmf3"`, the default, reads TU Wien's site-wise
VMF3 product, which has no horizontal gradients. `"v3gr"` reads the site-wise V3GR product: the
same coefficients and zenith delays, and the north and east gradients of the GRAD model (Landskron
and Böhm 2018, J. Geod. 92, 1387), which doppio maps as Chen and Herring (1997) do. It is a choice
and not the default because it moves every delay. Measured on GR035 (29 stations, the whole
schedule at one row a minute, 19309 rows), V3GR minus VMF3 in the troposphere term of a station:

| elevation | rows | rms | largest |
|---|---|---|---|
| below 10 deg | 810 | 74.4 ps | 367.1 ps (Westerbork at 1.4 deg) |
| 10 to 20 deg | 2902 | 14.5 ps | 73.3 ps |
| 20 to 40 deg | 7941 | 5.0 ps | 18.4 ps |
| above 40 deg | 7656 | 1.4 ps | 5.1 ps |
| all | 19309 | 16.6 ps | 367.1 ps |

Per station the rms is 0.7 ps (Ceduna, Katherine) to 47.6 ps (Westerbork), the median station 6.6 ps
(`cargo test -p doppio --test data gr035_gradients -- --nocapture` prints the table per station).

A station the site product lacks. When TU Wien's site files lack both the station name and its
aliases, as for the ESTRACK stations Cebreros and Malargüe, doppio reads the 1 x 1 degree grid
of the same product. It reduces the four surrounding nodes to the station height (Kouba 2008),
interpolates bilinearly and then interpolates in time as for the site product.
With `"v3gr"` it is the grid with gradients, so that every station of a run carries that term. The
epochs of the days of the run (3.4 MB each, four a day; 5.5 MB with gradients) and the heights of
the grid (0.6 MB) are fetched when such a station is first used, and the run names it (`stations
on the gridded VMF3`). Over the 29 stations of GR035 the grid differs from the site product by
22.1 mm rms of slant delay at 10 deg elevation, compared with 178.7 mm for GPT3
([VERIFICATION.md](VERIFICATION.md#what-doppios-own-model-was-checked-against) has the table per
station). The climatology stays behind the grid for an epoch its files do not cover (after 18 UT
of the last day, when the files of the day after are not out yet: a note says so), and under the
legacy `tropo-vmf1` it is all such a station has, as before (VMF1 has no grid here; that run says
`stations on the GPT3 climatology`).

Products without media (`uvw`, `info body`) switch troposphere and ionosphere off and drop the ids
that only choose their files (`tropo-vmf1`, `ionex-igs`), so `--legacy all` does not make them
read VMF1 or IGS files; `sfxc` without dispersive terms does the same for the ionosphere.

## What is checked

`cargo test -p doppio-cli` drives the built binary (47 tests):

* always: the help of every command, exit codes of mistakes (also `--count 0`, `--frequency=inf`,
  `--turnaround 0`, `sfxc --doppler-phase` without a link and a link without it), `config init` /
  `show` against `Config::default()` and `Config::legacy()`, a legacy dump edited against one of
  its ids (refused), the configuration hash with and without `--data-dir` / `--offline`, the museum
  against the registry, `info experiment` against the parsed VEX file, `info del` on a real table
  against the reader and on a second table that differs from it in known ways (1 ns in one block,
  2 m in one row, a row less, a block a day off, a block missing, no scan names), `fringe` on the
  GR035 calibrator against frifit's text file, `image` and `position` on a UVFITS file written
  by the test (a source 0.2 mas east and 0.1 mas south: the peak pixel, the FITS images read back,
  the offset within three sigma, bootstrap against Fisher, the reference, the epoch and the
  lobes) and on a three-station snapshot (marked ambiguous, the source among the lobes that
  compete), `phaseref` on a FITS-IDI file written by the test (five stations nodding between a
  calibrator, a target 0.8 mas east and 0.5 mas south and a check source, with clocks tens of ns
  off: the solutions, the offsets, the files read back by `position` and `image` with their
  calibrator, the table, a run in which no gap may be bridged, and the exit codes of mistakes),
  `info station` / `source` against published
  coordinates (Hartebeesthoek, 3C 273B), an empty store, `data verify` on a store with a changed
  and a missing file, `data update` on an empty store, offline (refused), on a store with a fresh
  file and one placed by hand (both listed, nothing fetched) and with a stale file whose download
  fails (through a proxy that is not there: the row says so, exit code 1, the old file stays),
  `data fetch` with a file that is no VEX file (refused before anything is fetched), with a file
  named twice (brought in once) and with a stderr whose reader has gone (the table and the exit
  code are as with one), the lines of the download progress as text, and that stderr carries no
  progress line when it is not a terminal;
* with `DOPPIO_DATA` pointing at a store that holds the GR035 inputs: the Parquet and JSON delay
  tables equal the library's table bit for bit, `--reference` equals `doppio::delays_against`,
  `uvw --legacy all` reads no media file and records a configuration that loads again, the
  `.del` tables read back equal the 1-s delay table under each `--ionosphere` choice (off: `delay`
  minus `ionosphere`; group, also through the legacy id: `delay`; phase: `phase_delay`) and their
  provenance names the choice, their u is minus the `u` column, `info del --vex` on such a table
  finds no difference and with `--ionosphere group` the ionosphere, the phase column of `sfxc
  --doppler-phase` is 0 at the scan start, the same for two stations, 0 in the calibrator scan,
  and its rate is that of the reference minus the three-way frequency the library predicts at the
  geocenter (to 1e-4 Hz), three-way Doppler from the uplink table equals
  the library's and a constant uplink at the table's frequency agrees to 1 mHz, the museum measures
  `double-shapiro` (near field only), `earth-shapiro` and `shapiro-rate-bracket`, and `info body
  mex` lands within 20 arcsec of the schedule's flyby pointing, and `plan mex` for the night of
  GR035 places a three-hour window, has J1232-0224 (the calibrator the real experiment used) among
  its first three, and writes a VEX file that `doppio delay` runs with the near-field mapping the
  plan names. Without `DOPPIO_DATA` these tests print SKIP and pass; with it set, a store that
  lacks a file fails them.

Not tested automatically: progress on a terminal (the elapsed-time line was checked by hand under
`script`; the download lines by running `data fetch core` and `data update` on a pseudo-terminal
and reading what it received, and `data fetch finals c04` on one that took no output for 30 s:
both files were in the store after 9 s), and downloads by the binary (the online blocks above
were run by hand once). Downloads side by side, their bounds, the manifest and the progress
reports are tested in `doppio-data` against servers on 127.0.0.1 (`tests/store.rs`), two orbit
listings of one host refreshed at once in `tests/orbits.rs`.

## Limits

* Input is a VEX file. There is no single-epoch mode (`one delay for this station, this source,
  now`): use the library (`Context::delay`).
* Products are the tables above and SFXC `.del` files. pypride's text products (`vdm.*.txt`,
  `azel.*`, `pointing.*`, GBT tables) are not written.
* The `.del` phase column is 0 unless `--doppler-phase` asks for the Doppler phase of the
  spacecraft scans; pypride's ionospheric phase correction (`-ipc`) is not offered. The delay
  column has no dispersive terms unless `--ionosphere group|phase` asks for them (pypride wrote the
  group sign). The tables were checked by reading them back (doppio's reader and an independent
  Python reader) and, for u, v, w, against a table of SFXC's own generator, not by running SFXC on
  them: what the phase column does in the correlator is read from its source.
* The provenance does not identify the VEX file or the uplink table (no hash of either): it
  records the experiment name, the plan and the link.
* One-way Doppler takes a constant on-board frequency; two-/three-way picks the transmitter from
  the round-trip light time at the scan start.
* `--scan` takes names, not a time window; `--near-field` patterns match a prefix only.
* JSON Lines of a whole experiment is large (GR035: 783 648 rows); use Parquet.
* `plan`: the pointing positions and calibrator separations are geocentric (fine for a planetary
  probe, not for the Moon or an Earth orbiter); the VEX file is a plan with a template setup
  (see above); the gap before a scan waits for the slowest antenna instead of letting it arrive
  late; azimuth slews take the shorter way around (no cable wrap); the calibrator is one for the
  whole window.
* `image` and `position`: one source and one pointing per run; no
  w-term, no primary beam. Signs were found on real files: a UVFITS file of MOJAVE fits its
  survey's model one way and not the other, and a FITS-IDI file of the EVN (EG069F) has its
  projections as station 1 minus station 2 by its station coordinates and gives two sources at
  their published offsets. An image cannot tell a conjugated visibility from a baseline counted
  the other way; that a UVFITS file has the first is from AIPS Memo 114.
* Known limits of the X–Y tracking of linear feeds: in the scan-edge simulation, in 8 of 2,400
  cases at least one integration survived on the wrong side of a step. A real X–Y excursion
  confined to one imprecise calibrator scan is dropped as isolated even when all bands agree. The
  result is honest with bootstrap errors; with `--bootstrap 0` it can be several sigma off.
* `phaseref`: phases only (no amplitude or bandpass calibration, no flag table); one calibrator,
  taken for a point; each band solved on its own unless `--combine` joins them, which takes the
  electronics of a band and hand for the same on every source and linear in time, and leaves the
  cross hands and the leakage between hands alone; phase and delay between
  two solutions on a straight line; station errors that differ between the calibrator and the
  target (troposphere, ionosphere) are neither fitted nor in the errors; no near-field handling
  of a spacecraft beyond what the correlator did; a calibrator and a target observed at the same
  time have scans of their own, and are otherwise handled as if they were observed in turn (the
  solutions are interpolated in time, not taken at the same instant); a visit to another source
  shorter than the gap that ends a scan is not seen as one; the errors of a phase between scans
  leave out its covariance with the rate, and one variance per scan stands for all baselines;
  the errors of a station at the detection limit are 3 to 6 % too small. Checked on simulated
  files and on one public EVN observation
  ([EG069F](VERIFICATION.md#a-public-observation-eg069f)), a FITS-IDI file of the JIVE
  correlator; no DiFX file and no UVFITS file written by AIPS was run through it: the sign of
  station delays from a UVFITS file rests on AIPS Memo 114, not on a file with known delays.
* With linear feeds, a step in the phase difference alone cannot identify which feed
  changed. Band and hand alignment uses X as its reference across the step. An X change
  can therefore reduce coherence even when the X–Y correction is accurate. Check the
  amplitude and coherence of the check source on each side. A scan average cannot
  resolve a step within that scan. The half of a bordering weak scan nearest the
  gap is left out. This applies also to calibrator scans between measurements of
  a spacecraft tone. Some integrations can still be assigned to the wrong side,
  especially when a bright scan spans the step.
* Timings are from the dev profile on one laptop; no `--release` build was measured, except for
  `image` and `position`.
