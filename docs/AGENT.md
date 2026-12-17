# doppio for agents

For raw data, jump to [Correlate recordings](#correlate-recordings). For scheduling, start here.

How an agent (an LLM with a shell, or a script) should use doppio to plan an observation, with
the scientist in control of what is chosen. The agent searches and computes; the scientist sees
the candidates in the terminal, edits them, and decides. Nothing the agent says is a number of
its own: every figure comes from the planner (`doppio::plan`), and the scientist's terminal
recomputes each one from the same request and shows the two side by side.

`examples/agent_plan.py` is a program that runs the whole loop. The blocks below are its real
output, captured on 2026-11-24 with the data store of this repository (`.notes/agent-plan/`
holds the complete runs and `rerun.sh`, which made them). Output cut for length is marked `...`.

## Three ways in

**The command line, with `--json`.** `doppio plan` prints the whole plan (`ObservingPlan`) as one
JSON document on stdout; notes and errors go to stderr, and the notes are in the document too
(`.notes`). Exit codes: 0, 1 failure, 2 usage, 3 something is missing (`docs/CLI.md`).

```
$ doppio --config juice.toml plan juice --network EVN --from 2027-03-22T18:04 --to 2027-03-22T22:09 \
      --min-stations 3 --calibrator J1207-0106 --json -q \
  | jq -c '{window, calibrator, scans: (.scans | length), baseline_hours: .windows[0].baseline_hours,
            weakest: .calibrators[0].snr.weakest, carrier_documented: .setup.carrier_documented}'
{"window":{"start":"2027-03-22T18:04:00.000Z","stop":"2027-03-22T22:09:00.000Z"},"calibrator":"J1207-0106",
 "scans":110,"baseline_hours":615.5210027100271,"weakest":{"stations":["Mh","D0"],"snr":94.57342826255869,
 "estimated":false},"carrier_documented":false}
$ doppio --config juice.toml plan juice --network NOPE --from 2027-03-22T18:04 --to 2027-03-22T22:09 --json -q; echo "exit $?"
error: missing antennas of the network "NOPE": the planner station catalogue has no such network
exit 3
```

(`juice.toml` is the `[[spacecraft]]` entry of the orbit the search used, so that the command
runs on the same Horizons table: `name = "juice"`, `id = -28`, `horizons =
"horizons/sc28/vec_20270213T0000_20270330T0000_4m.txt"`.)

**The Python package** (`docs/PYTHON.md`, "Before an experiment exists"): `doppio.spacecraft()`,
`doppio.stations()`, `doppio.calibrators(ra, dec, radius_deg)`, `doppio.track(spacecraft, start,
stop)`, `doppio.plan(request)` returning the same document as a dict, `doppio.complete_request`,
and the proposals and decision files. This is the one to search with: a plan is a function call
(0.7 to 1.2 s for a day of the EVN) and the GIL is released while it runs.

**The proposals and decision files** (`crates/doppio/src/proposals.rs`), the only channel
between the agent and the scientist:

```
agent                                      scientist
  doppio.write_proposals("plans.json")  ->   crema --proposals plans.json
                                               looks, compares, edits, chooses
  doppio.read_decision(                 <-   plans.decision.json (and the VEX file)
      doppio.decision_path("plans.json"))
```

A request has one vocabulary everywhere: the options of `doppio plan`, the keys of a request in
Python and in the two files.

| `doppio plan` | request key | unit |
|---|---|---|
| `SPACECRAFT` | `spacecraft` | library name: slug, name, Horizons alias or id |
| `--stations`, `--network` | `stations`, `network` | names or codes; `EVN`, `VLBA`, ... |
| `--from`, `--to` | `from`, `to` (`from_=` as a Python keyword) | UTC, `2027-03-01T18:00:00` |
| `--band` | `band` | `S`, `X`, `Ka` |
| `--min-elevation`, `--min-sun`, `--max-separation` | `min_elevation_deg`, `min_sun_deg`, `max_separation_deg` | degrees |
| `--min-flux` | `min_flux_jy` | Jy, unresolved |
| `--cycle`, `--slew` | `cycle_s`, `slew_s` | seconds |
| `--min-stations` | `min_stations` | count |
| `--duration` | `duration_h` | hours, an upper limit |
| `--calibrator`, `--doppler-only` | `calibrator`, `doppler_only` | name; true / false |

An absent key is the planner's default; a misspelt key is an error. What comes back is SI
(radians, seconds, metres, hertz) and Jy.

## The loop

The goal was: *position JUICE against a quasar with European and Chinese antennas some time in
the six weeks from 2027-02-15.*

```
$ examples/agent_plan.py juice --from 2027-02-15 --days 42 --orbit horizons:-28 \
      --region "Europe=Germany,Italy,Spain,Sweden,Finland,Poland,Latvia,The Netherlands" --region China=China \
      --question "position JUICE against a quasar with European and Chinese antennas, six weeks from 2027-02-15" \
      --out juice/plans.json --wait 120
```

### (a) Geometry first

The target moves half a degree a day, so which calibrator is near changes from day to day while
the array and its visibility hardly do. The search therefore starts without any array:
`doppio.track` for the whole range (one Horizons table, fetched once: 3.2 MB), a cone search
each time the target has moved half the search radius, and for every calibrator found its
closest approach, refined minute by minute where an hour is too coarse.

```
(a) JUICE from the geocentre, 2027-02-15T00:00:00 .. 2027-03-28T23:00:00, orbit from horizons:-28
    note: EOP predictions without dX, dY: celestial pole offsets taken as zero (< 0.3 mas)
    note: Earth orientation: 46 of the daily values used are IERS predictions
    note: planning context: troposphere from the GPT3 climatology, no ionosphere
    it moves 0.48 deg/day on the sky; Sun angle 126 to 180 deg
    25 calibrators of at least 0.05 Jy unresolved at X band come within 3.0 deg (in beam of the largest EVN dish: within 0.61 arcmin)
    calibrator   closest[deg]  when (UTC)        unres[Jy]  total[Jy]  compact  ICRF3  nobs
    J1228-0304          0.011  2027-03-12 08:20      0.089      0.122     0.73    yes  2618
    J1256-0547          0.201  2027-02-26 03:00      7.486     13.438     0.56    yes  30636
    J1207-0106          0.254  2027-03-22 22:00      0.185      0.298     0.62    yes  3776
    J1221-0241          0.352  2027-03-15 16:00      0.137      0.254     0.54    yes   991
    J1201+0028          0.573  2027-03-27 08:00      0.089      0.139     0.64    yes  2933
    ...
    day by day, the nearest calibrator at its closest that day:
      2027-02-15  J1318-0607     2.24 deg  0.272 Jy
      ...
      2027-02-25  J1256-0547     0.22 deg  7.486 Jy
      2027-02-26  J1256-0547     0.20 deg  7.486 Jy
      ...
      2027-03-11  J1228-0304     0.21 deg  0.089 Jy
      2027-03-12  J1228-0304     0.01 deg  0.089 Jy
      2027-03-13  J1228-0304     0.36 deg  0.089 Jy
      ...
```

Three approaches stand out: J1228-0304 passes 0.011 deg (0.66 arcmin) from JUICE on 12 March,
just outside the half beam of the largest dish; J1256-0547, 7.5 Jy unresolved, comes within
0.20 deg on 26 February; J1207-0106 within 0.25 deg on 22 March. The days of the three closest
approaches are planned (`--plan-days`).

### (b) Arrays and windows

The first plan asks the planner what it takes of the network (in service, a receiver in the
band, a position at the date). The subsets are made from that list and from `doppio.stations()`:
the antennas of the regions the goal names (by country), the more sensitive half of each region,
the two most sensitive of each.

```
(b) planning 2027-03-12 (J1228-0304 at 0.01 deg), 2027-02-26 (J1256-0547 at 0.20 deg), 2027-03-22 (J1207-0106 at 0.25 deg)
    array network   the whole EVN: 20 antennas (BADARY, DSS63, DSS65, EFLSBERG, HARTRAO, IRBENE32, KUNMING, MEDICINA, METSAHOV, NOTO, ONSALA60, SESHAN25, SVETLOE, TIANMA65, TORUN, URUMQI, WETTZELL, WSTRBORK, YEBES40M, ZELENCHK)
    array regions   Europe + China: 16 antennas (DSS63, DSS65, EFLSBERG, IRBENE32, KUNMING, MEDICINA, METSAHOV, NOTO, ONSALA60, SESHAN25, TIANMA65, TORUN, URUMQI, WETTZELL, WSTRBORK, YEBES40M)
    array sensitive the more sensitive half of each region: 8 antennas (DSS63, DSS65, EFLSBERG, KUNMING, MEDICINA, TIANMA65, TORUN, YEBES40M)
    array lean      the two most sensitive of each region: 4 antennas (DSS63, EFLSBERG, KUNMING, TIANMA65)
```

For each array and each approach a plan over the two days around it lists the passes (the
planner's `windows`); the two passes nearest the approach are then planned on their own, three
ways: the **whole pass** (as long as three antennas are up), its **densest hours** (the planner's
best placement of `--core-hours`), and the **shared hours** (the stretch in which two antennas of
every region are up together, from the `up` intervals of the stations in the plan).

### (c) Compare on what the planner computed

Every candidate is a plan. A plan without a window or a schedule, with a calibrator that the
weakest baseline does not detect, with a target too close to the Earth for the planner's
geocentric positions, with fewer than three antennas or shorter than `--min-hours` is not a
candidate, and the table says why. The others are compared on:

| criterion | figure of the plan |
|---|---|
| calibrator | `path_error` of the scheduled calibrator [mm]: the planner's own rank, separation times 2 cm in quadrature with the phase noise of one calibrator scan on the weakest baseline |
| shared hours (with regions) | hours of the window in which two antennas of every region are up |
| coverage | baseline-hours of the window |
| beam | lambda over the longest projected baseline of the target scans |
| ask | antenna-hours of the schedule |

Values within 5 % of the best count as equal, and the smaller rule-of-thumb position error
(`precision.total`) decides among them. One candidate is kept per criterion; one that wins twice
is kept once and credited twice; if all fell on one approach, the best plan of another is added,
because dates slip. The separation through the window, the SNR on the weakest baseline, the
number of antennas up, the hours on the target, the north-south reach of the baselines and the
Sun angle are stated for each and not ranked on.

```
(c) 54 plans in 40 s; 41 candidates, 0 rejected
    array      window  from (UTC)        hours  ant  calibrator   sep[deg]    SNR  path[mm]  bl-h  beam[mas]  ant-h  uas  joint[h]  kept
    network    pass    2027-03-11 13:38   16.7   20  J1228-0304       0.24     45      0.15  1198       0.72    170    2       3.7
    network    core    2027-03-11 20:18    4.0   20  J1228-0304       0.23     45      0.15   621       0.72     66    2       2.9
    network    joint   2027-03-11 19:25    3.7   20  J1228-0304       0.25     45      0.15   560       0.72     60    2       3.7
    ...
    sensitive  pass    2027-03-11 19:28   10.8    8  J1228-0304       0.17    129      0.07   162       0.80     58    1       2.6  a: calibrator
    ...
    network    core    2027-02-25 21:46    4.0   20  J1256-0547       0.21   3827      0.07   591       0.73     64    2       2.6  d: beam
    ...
    lean       pass    2027-02-26 22:02    2.3    4  J1256-0547       0.44  21648      0.15    10       0.80      6    3       1.2  e: ask
    network    pass    2027-03-22 12:30   16.9   20  J1207-0106       0.29     95      0.12  1264       0.72    168    2       4.1  c: coverage
    network    core    2027-03-22 19:20    4.0   20  J1207-0106       0.26     95      0.11   640       0.73     63    2       2.8
    network    joint   2027-03-22 18:04    4.1   20  J1207-0106       0.26     95      0.11   616       0.72     66    2       4.1  b: joint
    ...
    J1228-0304: its closest approach (0.011 deg at 2027-03-12 08:20) falls outside every pass planned; the plans have it at 0.05 deg at best
```

The last line is the kind of thing an agent has to say unasked: the 0.66 arcmin approach
happens two hours after the last of these antennas has lost the target, so no plan of this
network has the calibrator in beam.

### (d) Proposals, in words

```
(d) 5 proposals in juice/plans.json (all 54 plans: juice/plans.search.json)

  a  2027-03-11 19:28-06:18 next day UTC, the more sensitive half of each region (8 antennas), whole pass, J1228-0304
     Why: of the 41 candidate plans this one has the smallest calibrator path error, separation and phase noise
     together (0.07 mm at 0.17 deg and SNR 129, within 5 % of the best). J1228-0304 (0.089 Jy unresolved) is 0.29
     to 0.05 deg from the target; one 120 s scan gives SNR 129 on the weakest baseline Ds-Tr. 10.8 h from
     2027-03-11 19:28 UTC with 3 to 8 of 8 antennas up, 4.7 h on the target, beam 0.80 mas (baselines reach 0.27
     as far north-south as east-west), Sun 163 deg away; rule-of-thumb position error 1 uas. Gives up: 58
     antenna-hours where proposal e has 6 antenna-hours; 162 baseline-hours where proposal c has 1264
     baseline-hours. Mind: TEMPLATE frequency set-up (8 x 16 MHz at 8425.000 MHz): the stations' real set-up is
     yours to give; no downlink carrier on record for JUICE: planned at the band centre; EOP predictions without
     dX, dY: celestial pole offsets taken as zero (< 0.3 mas); Earth orientation: 6 of the daily values used are
     IERS predictions.

  b  2027-03-22 18:04-22:09 UTC, the whole EVN (20 antennas), shared hours, J1207-0106
     Why: of the 41 candidate plans this one has the longest common visibility of Europe and China (4.1 h shared
     by Europe and China). J1207-0106 (0.185 Jy unresolved) is 0.27 to 0.25 deg from the target; one 120 s scan
     gives SNR 95 on the weakest baseline Mh-D0. 4.1 h from 2027-03-22 18:04 UTC with 10 to 20 of 20 antennas up,
     1.7 h on the target, beam 0.72 mas (baselines reach 0.90 as far north-south as east-west), Sun 179 deg away;
     rule-of-thumb position error 2 uas. Gives up: 66 antenna-hours where proposal e has 6 antenna-hours; 616
     baseline-hours where proposal c has 1264 baseline-hours. Mind: ...

  c  2027-03-22 12:30-05:22 next day UTC, the whole EVN (20 antennas), whole pass, J1207-0106
     Why: of the 41 candidate plans this one has the most baseline-hours (1264 baseline-hours). ...

  d  2027-02-25 21:46-01:46 next day UTC, the whole EVN (20 antennas), densest hours, J1256-0547
     Why: of the 41 candidate plans this one has the finest beam (0.73 mas, within 5 % of the best). J1256-0547
     (7.486 Jy unresolved) is 0.23 to 0.20 deg from the target; one 120 s scan gives SNR 3827 on the weakest
     baseline Mh-D0. ...

  e  2027-02-26 22:02-00:18 next day UTC, the two most sensitive of each region (4 antennas), whole pass, J1256-0547
     Why: of the 41 candidate plans this one has the smallest ask of antenna time (6 antenna-hours). ... Gives up:
     10 baseline-hours where proposal c has 1264 baseline-hours; 1.2 h shared by Europe and China where proposal b
     has 4.1 h shared by Europe and China. Mind: ...

Not explored: days other than 2027-03-12, 2027-02-26, 2027-03-22; other networks than EVN and other subsets than
the 4 above; passes other than the two nearest each closest approach; cycle times, elevation limits and the
calibrator flux limit (planner defaults); a second calibrator per plan (the planner's first-ranked one is
scheduled); station availability, which doppio does not know.

Open them:  crema --proposals juice/plans.json
```

Proposal b in the file, as the terminal reads it (keys reordered here, some left out):

```json
{
 "id": "b",
 "title": "2027-03-22 18:04-22:09 UTC, the whole EVN (20 antennas), shared hours, J1207-0106",
 "rationale": "Why: of the 41 candidate plans this one has the longest common visibility of ...",
 "request": {
  "spacecraft": "juice", "network": "EVN", "from": "2027-03-22T18:04:00", "to": "2027-03-22T22:09:00",
  "min_stations": 3, "calibrator": "J1207-0106"
 },
 "claims": {
  "window_start": "2027-03-22T18:04:00", "window_h": 4.083333333333333, "stations": 20,
  "baseline_hours": 615.5210027100271, "max_baseline_km": 10161.127581957875, "min_sun_deg": 179.22561071439725,
  "calibrator": "J1207-0106", "separation_deg": 0.2563813966188369, "flux_jy": 0.185,
  "calibrator_snr": 79.92913528036361, "scans": 110, "on_target_h": 1.7333333333333334,
  "beam_mas": 0.72232830542243, "snr_weakest": 94.57342826255869, "snr_baseline": "Mh-D0",
  "path_error_mm": 0.10832023638892344, "joint_h": 4.083333333333333, "antenna_hours": 65.63333333333334,
  "precision_uas": 1.8324211611508257, "wins": ["joint"], "notes": ["..."], "...": "..."
 }
}
```

The request is exactly what was planned, plus the name of the calibrator the planner ranked first
(so that an edit elsewhere keeps it; the test suite checks that naming it changes nothing). The
claims are the figures of that plan; the first thirteen are spelt as crema spells the numbers it
recomputes and checks (`numbers` in `crates/doppio-tui/src/explore/plan.rs`, as it stood when
this was written). The command line
of the first section is this request: its baseline-hours, scans and SNR are the claims to the
last digit. `plans.search.json` beside the proposals keeps every candidate with its request and
figures, the rejected ones with the reason, and the orbit entry.

What the scientist sees (one frame of crema as built on 2026-11-24, `crema --proposals
juice/plans.json --snapshot plan --size 200x62`; the right-hand panel, cut):

```
 question     position JUICE against a quasar with European and Chinese antennas, six weeks from 2027-02-15
 from         examples/agent_plan.py (doppio 0.1.0) · 2026-11-24 08:17:55 UTC

 ▸ a        2027-03-11 19:28-06:18 next day UTC, the more sensitive half of each region (8 antennas), whole pass, J1228-0304                ✓ 13 of 29 claims hold
   b        2027-03-22 18:04-22:09 UTC, the whole EVN (20 antennas), shared hours, J1207-0106                                               ✓ 13 of 29 claims hold
   c        2027-03-22 12:30-05:22 next day UTC, the whole EVN (20 antennas), whole pass, J1207-0106                                        ✓ 13 of 29 claims hold
   d        2027-02-25 21:46-01:46 next day UTC, the whole EVN (20 antennas), densest hours, J1256-0547                                     ✓ 13 of 29 claims hold
   e        2027-02-26 22:02-00:18 next day UTC, the two most sensitive of each region (4 antennas), whole pass, J1256-0547                 ✓ 13 of 29 claims hold
 ...
                    the proposer claims                                             crema's planner, same request
 window_start       2027-03-11T19:28:00                                             2027-03-11 19:28                                               ✓
 window_h           10.833333333333334                                              10.83 h                                                        ✓
 stations           8                                                               8                                                              ✓
 baseline_hours     162.3                                                           162.3                                                          ✓
 max_baseline_km    9220.904650807592                                               9221 km                                                        ✓
 min_sun_deg        162.53967757844626                                              162.5°                                                         ✓
 calibrator         J1228-0304                                                      J1228-0304 (1226-028)                                          ✓
 separation_deg     0.1709132001139323                                              0.17° in mid-window                                            ✓
 flux_jy            0.089                                                           0.089 Jy                                                       ✓
 calibrator_snr     128.6863266499851                                               129 on the median baseline                                     ✓
 scans              294                                                             294                                                            ✓
 on_target_h        4.666666666666667                                               4.67 h                                                         ✓
 beam_mas           0.7959834563036234                                              0.80 mas                                                       ✓
 antenna_hours      57.75                                                           no number of that name
 ...
```

The thirteen claims crema has a number for hold in every proposal; the other sixteen (the
example's own figures, its notes and what the proposal wins) are shown and not checked.

### (e) The decision

`crema --proposals juice/plans.json` shows the proposals; the scientist takes one as it stands,
edits it, or plans something else, and writing the VEX file writes `juice/plans.decision.json`.
The agent waits for that file (`--wait`), or is run again later with `--act`. In the run above
the decision was written by the Rust side of the contract without the terminal
(`crates/doppio-py/examples/decide.rs`: `Proposals::load`, then `Decision::save` for proposal b):

```
waiting for juice/plans.decision.json ...
(e) decision of 2026-11-24T09:00:00: proposal b (2027-03-22 18:04-22:09 UTC, the whole EVN (20 antennas), shared hours, J1207-0106)
    2027-03-22 18:04-22:09 UTC, EVN (20 antennas), as decided, J1207-0106
    4.1 h, 20 antennas, J1207-0106 at 0.26 deg, SNR 95 on Mh-D0, beam 0.72 mas, 2 uas (rule of thumb)
    VEX: juice/plans.b.vex  (110 scans; near field 'JUIC*=juice')
    mind: TEMPLATE frequency set-up (8 x 16 MHz at 8425.000 MHz): the stations' real set-up is yours to give
    mind: no downlink carrier on record for JUICE: planned at the band centre
    mind: EOP predictions without dX, dY: celestial pole offsets taken as zero (< 0.3 mas)
    mind: Earth orientation: 5 of the daily values used are IERS predictions
    the plan is the one proposed: every figure claimed is reproduced
```

The agent plans the request of the decision (every field stated), writes the VEX file if crema
did not, and repeats what is still open. Search and decision together took 43 s.

When the scientist **edits**, the agent does not argue and does not silently fix: it plans the
request as decided, says what changed and what it costs in the same figures, and plans again
only what followed from the old request (the calibrator ranking; for another array, the
placement of the window). The second run of this guide, Mars Express in December 2013, shows it.
The scientist took proposal e (25 December, J1232-0224) and moved it four days, to the night of
the Phobos fly-by, leaving the calibrator as proposed:

```
$ examples/agent_plan.py --act mex/plans.json
(e) decision of 2026-11-24T08:40:00: proposal e (2013-12-25 01:30-05:30 UTC, the whole EVN (20 antennas), densest hours, J1232-0224), edited
    note: the night of the Phobos fly-by
    2013-12-29 01:10-05:10 UTC, EVN (20 antennas), as decided, J1232-0224
    4.0 h, 20 antennas, J1232-0224 at 2.20 deg, SNR 119 on Mh-D0, beam 0.72 mas, 16 uas (rule of thumb)
    VEX: mex/plans.e.vex  (108 scans; near field 'MEX*=mex')
    mind: TEMPLATE frequency set-up (8 x 16 MHz at 8420.432 MHz): the stations' real set-up is yours to give
    mind: calibrator J1232-0224 on thin evidence: only 0.33 of its flux is unresolved on long baselines (catalogue flux densities are medians, not today's)
    changed against proposal e: from, to
      calibrator: 0.40 mm at 1.13 deg and SNR 119 -> 0.77 mm at 2.20 deg and SNR 119
      coverage: 637 baseline-hours -> 632 baseline-hours
      beam: 0.73 mas -> 0.72 mas
      ask: 67 antenna-hours -> 66 antenna-hours
    with the rest planned again around the change: 2013-12-29 01:10-05:10 UTC, EVN (20 antennas), re-planned, J1243-0218
      Why: of the 2 candidate plans this one has the smallest calibrator path error, separation and phase noise together (0.32 mm at 0.83 deg and SNR 40). ...
    the plan as decided stands unless you choose otherwise:  crema --proposals mex/plans.round2.json
```

The VEX file is that of the plan as decided. The alternative goes back as a second proposals
file, with the plan as decided as its first entry: the scientist chooses again, or does nothing.

## Against a real experiment

GR035 observed Mars Express on 2013-12-28/29 with 29 stations, phase-referenced to J1232-0224
(`docs/CLI.md`). Given 2013-12-20 to 2013-12-30 and the EVN, offline, the search (35 plans in
27 s) does **not** land on that night:

```
$ examples/agent_plan.py mex --from 2013-12-20 --days 11 --out mex/plans.json
    ...
    calibrator   closest[deg]  when (UTC)        unres[Jy]  total[Jy]  compact  ICRF3  nobs
    J1243-0218          0.049  2013-12-30 23:00      0.078      0.104     0.75     no   822 (at the edge of the range: still approaching)
    J1232-0224          1.129  2013-12-25 00:00      0.232      0.712     0.33    yes  2249
    J1217-0029          1.702  2013-12-20 00:00      0.235      0.304     0.77    yes  2644 (at the edge of the range: still approaching)
    ...
      2013-12-27  J1243-0218     1.37 deg  0.078 Jy
      2013-12-28  J1243-0218     0.91 deg  0.078 Jy
      2013-12-29  J1243-0218     0.46 deg  0.078 Jy
      2013-12-30  J1243-0218     0.05 deg  0.078 Jy
    ...
  a  2013-12-30 18:36-23:00 UTC, the more sensitive half (4 antennas), whole pass, J1243-0218
  b  2013-12-29 18:30-11:18 next day UTC, the whole EVN (20 antennas), whole pass, J1243-0218
  c  2013-12-30 01:10-05:10 UTC, the whole EVN (20 antennas), densest hours, J1243-0218
  d  2013-12-30 01:28-04:04 UTC, the four most sensitive (4 antennas), whole pass, J1243-0218
  e  2013-12-25 01:30-05:30 UTC, the whole EVN (20 antennas), densest hours, J1232-0224
```

Geometry alone prefers the night of 29/30 December and the evening of the 30th, when J1243-0218
(0.078 Jy) is 0.54 to 0.05 deg from the spacecraft, and for the calibrator of the real experiment
its closest approach on 25 December (1.13 deg), which is proposal e. The date of the real
experiment was set by the fly-by, which the search was not told. The range stops on 30 December
because a range that touches the 31st asks for the orbit kernel of January, which is not in the
store; J1243-0218 is still approaching there, and the output says so. Restricted to the two days
of the experiment
(`--from 2013-12-28 --days 2`: 19 plans in 16 s) the search proposes the pass 2013-12-28 18:32
to 2013-12-29 11:20 with the whole EVN, which is the night of GR035, against J1243-0218 at
0.84 deg, where the real schedule used J1232-0224: the planner ranks J1232-0224 second there
(`docs/CLI.md`), and moving proposal e to that night, as above, gives the real configuration
with the agent's remark on what the other calibrator would gain.

## What the agent must not decide alone

doppio says each of these in the plan; the agent's job is to carry it to the scientist in
words, with the proposal it belongs to, and not to settle it.

| what | where doppio says it | what the agent does |
|---|---|---|
| The frequency set-up is a TEMPLATE | always: `setup`, and the header of the VEX file (eight 16 MHz channels, RCP, 2-bit, placeholders for LO, IF, BBC) | never calls the VEX file a schedule to observe with; asks for the mode the stations will record |
| No downlink carrier on record | `setup.carrier_documented` is false; note "no downlink carrier on record ... planned for the centre of the deep-space allocation" | asks for the carrier; says the plan stands at the band centre |
| SEFD estimated from the dish | `stations[].sefd_estimated`, `snr.*.estimated`; note "SEFD estimated from the dish diameter (50 K, 50 % efficiency)" | names the stations; does not use an SNR that rests on them as evidence that a calibrator is detected |
| Target too close to the Earth | note starting `TOO CLOSE FOR THIS PLAN` (the stations do not share the geocentric direction: the Moon, Earth orbiters) | does not propose the plan (the example rejects it); says that visibility holds and pointings and calibrator choices do not |
| Earth orientation is a stand-in | notes starting `PLANNING GRADE`, or "... of the daily values used are IERS predictions" | says the plan is fit for visibility and pointing, not for correlation |
| Calibrator on thin evidence | `calibrators[].detectable` false or `snr.weakest.snr` near 7; `icrf3` false; `flux_unresolved` well below `flux_total`; `nobs` of the cone search small; `in_beam` | says which of these holds; keeps the second-ranked calibrator in view (the plan lists them all); remembers that catalogue flux densities are medians |
| Scans lost, target drifting | notes "... scans dropped", "the target moves ... shorten the cycle" | passes them on with the proposal |
| What doppio does not know | station availability and network policy; the SNR of the spacecraft signal (the rule-of-thumb precision is the calibrator's alone); the weather | says so; does not rank on them |

The rule-of-thumb precision is not an error budget (`docs/CLI.md`); use it to break ties, not to
promise an accuracy.

## Instructions for an agent

To be given as they are.

```
You plan spacecraft VLBI observations with doppio for a scientist who decides. You search and
compute; you do not choose.

Tools. In a shell: `doppio plan SPACECRAFT --network N | --stations A,B --from UTC --to UTC
[--duration H] [--min-stations N] [--calibrator NAME] --json` prints one JSON plan; exit code 3
means something is missing, and the error says what. In Python (package `doppio`):
doppio.spacecraft(), doppio.stations(), doppio.track(spacecraft, start, stop, step=3600),
doppio.calibrators(ra, dec, radius_deg, min_flux_jy=...), doppio.plan(request),
doppio.complete_request(request), doppio.write_proposals(path, {...}),
doppio.read_decision(doppio.decision_path(path)). Requests use the keys spacecraft, stations,
network, from, to, band, min_elevation_deg, min_sun_deg, max_separation_deg, min_flux_jy,
cycle_s, min_stations, duration_h, calibrator, slew_s, doppler_only. Results are SI (radians,
seconds, metres, hertz) and Jy. examples/agent_plan.py does the whole search; read it, run it,
or do the same by hand.

Method.
1. Geometry first. Track the spacecraft over the whole range and find when a calibrator passes
   close to it (closest approach, unresolved flux, compactness). The target moves; this is what
   differs between days. Say when an approach lies at the edge of the range or outside every
   pass of the array.
2. For the best days plan several arrays (the whole network, sensible subsets) and several
   windows (the whole pass, its densest hours, the hours the named regions share). Take the
   station lists from doppio.stations() and from a plan, not from memory.
3. Compare candidates on figures of their plans: calibrator path error and separation through
   the window, SNR on the weakest baseline, hours and stations up, baseline-hours, beam, Sun
   angle, antenna-hours. Keep three to five that are best in different ways. Do not invent a
   combined score.
4. Write them to a proposals file. Each rationale says why this one, what it gives up against
   the others, and what to mind. Each request is exactly the request you planned; each claim is
   a number of that plan. Tell the scientist: crema --proposals FILE.
5. Wait for FILE's decision file. If a proposal was taken as it stands: plan its request, write
   the VEX file if there is none, report. If it was edited: plan the request as decided, say
   what changed and what it costs in the same figures, and offer an alternative only for what
   followed from the old request; the decision stands unless the scientist chooses again.

Rules.
- Every number you state comes from a doppio result of this session. No number from memory, no
  rounding into a nicer one, no score of your own.
- Read `notes` of every plan and pass on what matters: TEMPLATE frequency set-up (always), no
  carrier on record, SEFDs estimated from dish diameters, TOO CLOSE FOR THIS PLAN, PLANNING
  GRADE, Earth-orientation predictions, scans dropped. Never propose a plan that says TOO CLOSE.
- Say what a calibrator choice rests on: its SNR on the weakest baseline against the limit of
  7, whether its position is ICRF3, how much of its flux is unresolved. Catalogue flux densities
  are medians.
- Do not decide for the scientist: the frequency set-up, the carrier, which stations are
  available, the date, the calibrator. Propose, with reasons.
- A VEX file from the planner is a plan, not a schedule to observe with. Say so each time you
  hand one over.
- Say what you did not explore.
- Data come through doppio's data store from public scientific sources. Before a run that
  fetches, say what will be fetched (orbit kernels of the ESA SPICE service are tens to hundreds
  of MB; a JPL Horizons table for six weeks is 3 MB); with DOPPIO_OFFLINE=1 nothing is fetched
  and a missing file is an error that names it.
```

## What the example leaves out

* The days: only those of the closest approaches (three by default), ranked by closeness among
  calibrators above the flux limit. A bright calibrator a little further away can be the better
  choice; the planner weighs that within a day, the example does not weigh it between days.
* The arrays: one network, and the subsets above. Sensitivity and country are all it knows of an
  antenna; it does not know which antennas observe together in practice.
* One calibrator per plan: the planner's first-ranked. The others are in the plan
  (`calibrators`) and on the calibrator view of crema.
* The request beyond array and time: cycle, elevation and Sun limits, flux limit and search
  radius of the planner stay at their defaults.
* `--min-hours` (2) and `--min-antennas` (3) are choices of the example, not physics: the planner
  does not know the SNR of the spacecraft signal, so nothing it computes says how short an
  observation may be.
* The second round covers two cases (the calibrator, and the window for another array). Any
  other consequence of an edit is reported in figures and left to the scientist.

## Count on-target exposure and inspect evidence

In the plan JSON, `windows[0].baseline_hours` measures visibility over the window. Compute
spacecraft exposure from the scheduled target scans, excluding calibrators, fringe finders and
slews. Each scan with N stations has N × (N − 1) / 2 baselines. For a plan loaded as `p` in Python:

```python
from math import comb

target = [s for s in p["scans"] if s["kind"] == "target"]
minutes = sum(s["length"] for s in target) / 60
baseline_hours = sum(s["length"] * comb(len(s["stations"]), 2) for s in target) / 3600
```

Also compare the number of scans with the full array. Baseline-hours give every station pair
the same weight. Report the calibrator SNR separately and flag `setup.carrier_documented=false`.
A proposed frequency or hand requires confirmation from the actual link and station logs.

## Correlate recordings

Start with one public control before working on a new scan. Run Bash from this checkout with Rust, curl and Python 3.11+. Let Doppio fetch missing model data on the first run. Keep the temporary directory path, versions, checksums, UTC interval, station order, clock policy, orbit, delay tables, commands, exit codes and stderr with the reports. Use a fresh directory for each run.

### A two-second quasar scan

The [JIVE excerpts](CORRELATOR.md#0-check-the-recordings) take about 346 MB. This example uses the CPU and native delay model. The zero clocks reproduce the workshop setup. Use the actual clock model for other observations.

```bash
set -eu
cargo build --locked -p doppio-cli
export PATH="${CARGO_TARGET_DIR:-target}/debug:$PATH"
run=$(mktemp -d)
printf 'Run directory %s\n' "$run"
python3 tools/n24l2.py "$run/raw"
doppio data fetch sched-locations
doppio correlate inspect "$run/raw/n24l2_cm_no0004.vdif" --rate 128000000
for hand in CH01 CH02; do
  for band in inner outer; do
    doppio fx "$run/raw/n24l2.vix" --scan No0004 --start 2024-05-23T12:41:47 \
      --input "Cm=$run/raw/n24l2_cm_no0004.vdif" --input "De=$run/raw/n24l2_de_no0004.vdif" \
      --zero-clock --channel "$hand" --band "$band" --channels 1024 --seconds 2 \
      --live --events "$run/$hand-$band.jsonl" -o "$run/$hand-$band.json"
  done
  doppio correlate clock --reference Cm "$run/$hand-inner.json" "$run/$hand-outer.json"
done
doppio correlate clock --reference Cm "$run"/CH0[12]-{inner,outer}.json
python3 tools/affogato.py "$run/CH02-outer.jsonl" --html "$run/monitor.html"
```

Use [`doppio.fx`](PYTHON.md#correlating-recordings) for the same reports in Python. It returns a dictionary. For a pipeline, check the process exit status and read the saved FX JSON. Inspect `integrations[].baselines[]`, sample counts, sideband, lag, spectrum, fit errors and the model provenance. A final progress event can precede a failure writing the report.

- **Clock search.** CH01 is RR and CH02 is LL. For De relative to Cm, expect about −33.2 ns and −18.0 ns respectively. The [combined search](CORRELATOR.md#search-for-residual-clock-delays) flags `disagreement`. A null `stations[].residual_s` means withhold the correction. Never substitute zero or average the hands. A positive candidate would add seconds to the applied station clock. Check the sign by reversing the reference, verify on another calibrator and get station confirmation before editing a schedule.
- **Verification.** Run the [four-product check](CORRELATION-CHECKS.md#start-with-the-public-continuum-test) with NumPy. Native delays can miss the workshop LL SNRs and change a real-lag peak by one sample. Keep those failures. For a [channel-by-channel replay](N24L2-REFERENCE.md), run SFXC and CPU FX with the same station tables (`--del-dir`), `--sfxc-delay-correction` on FX and `doppio correlate reference --per-channel`. Compare weights, complex bins and integer lags before fitting any offsets.
- **Monitoring.** Open `$run/monitor.html` locally or connect the [read-only MCP server](AFFOGATO.md#in-a-local-mcp-client) to one selected JSONL file. Call `correlation_status` again for progress in a text-only client. The display shows the latest baseline. Check the host's data policy before sharing spectra or observation labels.

### A lunar downlink

In the same shell with NumPy and Astropy, download about 170 MB from the [public archive](DSLWP.md) and replay the packet.

```bash
python3 tools/fetch_dslwp.py "$run/lunar"
python3 tools/dslwp.py "$run/lunar" "$run/lunar/run"
cat "$run/lunar/run/summary.json"
```

Report the near-field peak alongside the fixed-direction and one-second-shifted controls. For the public packet the peak ratio is 19.1× over the stronger control. The Dwingeloo minus Shahe Doppler estimates differ by 1.46 mHz between the near-field FX path and a blind search of the original IQ. This checks agreement on the same data. Absolute accuracy still depends on the orbit, station clocks and propagation. Quote the 15 s coherent result separately from the display's one-second broadband SNR.

For a new target, distinguish station detections, archived visibilities and independent correlations of raw recordings. Save failed and inconclusive [checks](CORRELATION-CHECKS.md) alongside detections. Two stations give no closure triangle. The [EVN archive example](evn/README.md) shows why the source of a UV row matters even when a FITS header appears to name a calibrator.
