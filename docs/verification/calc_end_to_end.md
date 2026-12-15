# calc_end_to_end: doppio's far-field chain against Calc/Solve

Numbers: `docs/verification/calc_end_to_end.json`. Code: `crates/doppio-validate/examples/calc_end_to_end.rs`.
Independent Python checks: `tools/oracle/validate_calc_end_to_end.py`.

```
DOPPIO_DATA=/path/to/data cargo run -p doppio-validate --example calc_end_to_end      # 40 s
.venv/bin/python -I tools/oracle/validate_calc_end_to_end.py [--finals finals2000A.all]
```

The run fails if one of its 93 checks does not hold (listed under `checks` in the JSON). All pass.

This report was written by the author of the experiment and then checked by two referees, one
re-deriving every term without doppio and one checking the provenance in the databases and in the
public Calc source. Their findings changed it in three places:

* **Axis offset.** The first version found doppio's axis-offset delay 289-338 ppm smaller than Calc's
  and concluded that Calc scales the offset path by the refractive index of air. That is refuted:
  Calc 10 and 11 store `-AO cos(E)/c` at the unrefracted elevation to 1 ppm. The deficit was doppio's
  own (it passed the refracted elevation to a term counted at vacuum speed). It is fixed in
  `crates/doppio/src/observe.rs`, which now passes the vacuum elevation; the JSON was regenerated and
  the axis-offset row, the totals and the fits below were re-read from it.
* **The two items "not explained"** (solid tide against Calc 11, sub-daily EOP with the same model) are
  closed, both as properties of Calc.
* **Ny-Alesund.** The 181 ps quoted as VMF3 against NMF is mostly a branch of the NMF code.

The verdicts and the referees' own numbers are in "Referee review" at the end.

## What was done

Five IVS sessions (vgosDB, X band) carry Calc's theoretical delay, the terms it is made of and the
terms an analyst adds (`Cal-*`), and the a priori Calc used.

| session | date | kind | Calc | observations |
|---|---|---|---|---|
| I11084 | 2011-03-25 | Kokee-Wettzell Intensive | 10.02 | 19 |
| I13363 | 2013-12-29 | Kokee-Wettzell Intensive | 11.00 | 31 |
| R1618 | 2013-12-30/31 | 24 h, 7 stations | 10.03 | 3161 |
| R11285 | 2026-11-09/10 | 24 h, 7 stations | 11.02 | 3091 |
| I26324 | 2026-11-20 | Ishioka-Wettzell Intensive | 11.02 | 42 |

* **Stage B** runs the doppio pipeline (`Context::delay`) on Calc's a-priori coordinates and its daily
  EOP table. A ladder of runs replaces Calc's stored inputs one at a time, and every term is obtained
  by switching it on and off in the pipeline and compared with Calc's stored contribution.
* **Stage C** runs doppio with nothing from Calc (ITRF2020, ICRF3, 20 C04, DE440, VMF3) and fits
  clocks and zenith wet delays to observed minus computed, next to the same fit with Calc's
  theoreticals. Run for the three sessions of 2011 and 2013. Not run for the two of 2026: the store's
  20 C04 ends on 2026-10-21 and `eop/finals2000A.all` is not in the store, R11285 has no dual-band
  ionosphere calibration in any wrapper, and VMF3 for 2026-11-20 was not yet published. (I26324 could
  have been fitted with finals2000A and GPT3; that was not done.)
* **Near field**: every source placed at a finite distance and sent through the light-time model.

Statistics are rms about zero and largest absolute value, in ps, of "doppio minus Calc" unless
stated otherwise. 1 ps is 0.3 mm.

## Stage B

### Ephemeris

Calc's stored Earth, Sun and Moon vectors were compared with doppio's reading of DE405, DE421 and
DE440 at the geocentric TDB of the scan tags.

| session | file tag | matches | Earth | Earth velocity | Moon (geocentric) | DE440 minus Calc: Earth, Sun (geoc.), Moon (geoc.) |
|---|---|---|---|---|---|---|
| I11084 | DE405JPL | DE405 | 0.69 m | 1.4e-7 m/s | 0.024 m | 117.1 km, 802 m, 12.1 m |
| I13363 | DE405JPL | **DE421** | 0.59 m | 1.2e-7 m/s | 0.021 m | 116.8 km, 85 m, 1.7 m |
| R1618 | DE405JPL | DE405 | 0.74 m | 1.5e-7 m/s | 0.027 m | 116.8 km, 1265 m, 13.3 m |
| R11285 | DE421JPL | DE421 | 0.60 m | 1.2e-7 m/s | 0.020 m | 115.6 km, 139 m, 3.6 m |
| I26324 | DE421JPL | DE421 | 0.60 m | 1.2e-7 m/s | 0.021 m | 115.6 km, 108 m, 3.6 m |

The 2013 Intensive is labelled DE405 (file name and `PepMessage`) but its vectors are DE421: they are
1192 m and 2.1e-4 m/s from DE405 (the Calc 11 source switched to DE421 in 2012 while the message string
it wrote in 2014 still named DE405). The remaining 0.6-0.7 m is, for the three Calc 11 sessions, the
round-off of a Julian date held in one double (one unit in the last place is 40 us, +-0.6 m at 30 km/s):
evaluating DE421 at the TDB Julian date rounded to one f64 reproduces Calc's Earth vectors to 0.000-0.009 m.
It is a per-scan offset of either sign (rms 0.33-0.40 m), not a constant 20-25 us as the first version
said. The same test does not close the two Calc 10 sessions (1.2 m at most). It does not matter for the
delay: replacing the matched ephemeris by DE440 changes the delay by at most 0.025 ps (rms at most
0.010 ps), although the barycentre moves by 117 km; the delay sees the Earth's velocity, not its position.

### Earth orientation

* **X, Y, s.** doppio minus Calc is at most 0.82 uas (rms 0.20-0.63). For Calc 11 this is the
  difference between two realisations of IAU 2006/2000A: Calc stores the series form (ERFA `xy06`,
  `s06`: equal to 1e-6 uas, Python check), doppio uses the matrix form (`xys06a`: 0.48-0.82 uas from
  Calc in the same check). For the Calc 10 sessions (IAU 2000A) the difference is 0.44-0.57 uas; doppio's
  values there equal the ERFA matrix form `xys00a` (referee check), so this too is a sub-microarcsecond
  difference between two realisations.
* **Calc reads its EOP table with TT as the time argument.** The table (`Solve/CalcERP`) holds USNO
  finals at 0h UTC: six of the first eight rows of R11285 and seven of I26324 match the original run's
  finals2000A snapshot to 0.1 us (median difference 0.00 us; it would be -0.7 to -0.9 us for a table
  at 0h TT; Python check with `--finals`). Calc's per-scan a priori is a cubic spline of that table evaluated
  TT - UTC (66-69 s) late: to 0.012 us and 0.04 uas in all five sessions (best-fit lags 66.24, 67.13, 67.21,
  68.99, 69.17 s against TT - UTC of 66.184, 67.184, 67.184, 69.184, 69.184 s; a TAI argument is excluded).
  The Calc source sets the time of the table to TT unless the EOP file declares UTC. That the table holds
  0h UTC values can be verified against that snapshot only for the two 2026 sessions; for 2011 and 2013
  it rests on the same file name and code default. At the UTC epoch itself the
  table gives UT1 0.6-2.0 us larger. This is a property of Calc/Solve's a priori, not of doppio;
  stage B looks the table up the way Calc does. Its size in the delay is 0.41-1.72 ps rms, 2.87 ps at
  most.
* **Interpolation.** doppio (4-point Lagrange, zonal tides removed and restored) against Calc's
  splines (a plain cubic spline of TAI-UT1, without removing the zonal tides) on the same table and time tag: UT1 differs by 0.06-0.58 us in the mean (0.68 us at most),
  xp by up to 27 uas (I11084, whose table is a rapid series with day-to-day noise of that order),
  yp by up to 5.5 uas.

### Ladder

Calc theoretical minus (pipeline eq. 11.9 + Calc's own eq. 11.10 term, tides and axis offsets),
rms / max in ps. Rung 0 injects Calc's rotation matrices and uses the matched ephemeris.

| | I11084 | I13363 | R1618 | R11285 | I26324 |
|---|---|---|---|---|---|
| stage A (formula on stored quantities) | 0.041 / 0.118 | 0.027 / 0.058 | 0.035 / 0.189 | 0.021 / 0.105 | 0.019 / 0.040 |
| 0: pipeline, Calc's matrices | 0.044 / 0.086 | 0.051 / 0.103 | 0.055 / 0.149 | 0.035 / 0.132 | 0.060 / 0.099 |
| increment: doppio's rotation matrix | 0.062 / 0.080 | 0.063 / 0.078 | 0.019 / 0.081 | 0.032 / 0.106 | 0.108 / 0.149 |
| increment: doppio's EOP interpolation | 3.44 / 4.37 | 1.19 / 1.49 | 0.53 / 1.98 | 0.29 / 1.23 | 0.72 / 1.19 |
| increment: DE440 | 0.010 / 0.018 | 0.001 / 0.002 | 0.007 / 0.025 | 0.001 / 0.003 | 0.002 / 0.002 |
| 3: all of the above | 3.35 / 4.25 | 1.15 / 1.48 | 0.55 / 2.04 | 0.31 / 1.23 | 0.76 / 1.19 |

The pipeline fed with Calc's matrices reproduces Calc to 0.15 ps. doppio's own matrix built from
Calc's EOP values adds at most 0.15 ps (the X, Y, s realisation). The only visible rung is the
interpolator. A referee's bare implementation of eq. 11.9 (numpy and SPICE, no doppio) agrees with Calc
to 0.015-0.029 ps rms and 0.090 ps at most, so most of rung 0 is the three higher-order terms that
doppio's far-field model adds to the consensus formula (0.017-0.061 ps rms), not a reproduction error.
The stage-A residual drops to 0.017, 0.026, 0.029, 0.015, 0.017 ps rms once Calc's stored gravitational
term is divided by the denominator of eq. 11.9, as Calc's theoretical has it.

### Term by term

doppio minus Calc, rms / max in ps; in brackets the rms of Calc's term.

| term | I11084 (10.02) | I13363 (11.00) | R1618 (10.03) | R11285 (11.02) | I26324 (11.02) |
|---|---|---|---|---|---|
| gravitational delay (DE440) | 1.6e-5 / 5.8e-5 (736) | 2.1e-5 / 3.0e-5 (164) | 2.0e-5 / 3.1e-4 (413) | 1.0e-5 / 9.9e-5 (458) | 8e-6 / 1.2e-5 (155) |
| solid tide | 0.27 / 0.33 (151) | 0.32 / 0.44 (619) | 0.16 / 0.43 (416) | 0.19 / 0.64 (287) | 0.58 / 0.74 (257) |
| pole tide | 2.23 / 2.92 (4.6) | 5.56 / 6.90 (7.9) | 2.30 / 5.82 (6.1) | 8.56 / 21.63 (5.4) | 11.90 / 16.15 (12.2) |
| axis offset, Calc's offsets | 0.0007 / 0.0016 (1466) | 0.0007 / 0.0017 (1480) | 0.0007 / 0.0032 (854) | 0.0034 / 0.0076 (2988) | no offsets |
| eq. 11.10 atmosphere term | 3e-4 / 8e-4 | 2e-4 / 9e-4 | 6e-4 / 4e-3 | 6e-4 / 4e-3 | 3e-5 / 1e-4 |
| ocean loading, Calc's coefficients | 2.01 / 3.08 (13.9) | 0.005 / 0.007 (36.7) | 4.22 / 22.38 (44.2) | 0.003 / 0.017 (42.4) | 0.001 / 0.002 (23.7) |
| ocean loading, bundled TPXO7.2 | 2.43 / 3.53 | 0.005 / 0.007 | 4.77 / 20.95 | station missing | station missing |
| sub-daily EOP, IERS 2010 | 0.24 / 0.37 (28.8) | 0.26 / 0.46 (10.7) | 0.29 / 1.50 (45.9) | 0.28 / 1.07 (32.9) | 0.45 / 0.60 (50.3) |
| sub-daily EOP, Desai-Sibois (default) | 6.51 / 7.98 | 2.30 / 4.03 | 3.83 / 14.80 | 3.48 / 12.06 | 1.60 / 2.98 |
| libration | 0.84 / 1.50 (3.2) | 2.5e-5 / 5.5e-5 (2.1) | 1.88 / 7.63 (2.1) | 1.5e-5 / 8.2e-5 (1.8) | 3.3e-5 / 1.3e-4 (2.6) |
| ocean pole tide loading | - | Calc 0.59 / 0.76 | - | Calc 0.43 / 1.18 | Calc 1.03 / 1.32 |

What each difference is:

| term | verdict | evidence |
|---|---|---|
| gravitational delay | agrees | 0.0003 ps at most on terms up to 4193 ps |
| eq. 11.10 | agrees | 0.004 ps at most, with VMF3/GPT3 on one side and NMF on the other |
| libration | agrees with Calc 11 | 0.0001 ps. Calc 10 has no UT1 libration; with polar motion only on both sides 0.012 / 0.022 ps |
| ocean loading | agrees with Calc 11 | 0.017 ps at most on Calc's coefficients, station vertical to 0.0000 mm. Calc 11's coefficients for these stations are the TPXO7.2 set doppio bundles |
| ocean loading, Calc 10 | explained: model generation | Calc 10 uses the 11-term formula of the 1996 Conventions (ARG2, no nodal modulation): that formula reproduces Calc's stored vertical displacement to 0.0001-0.0004 mm at all 9 stations (Python check). doppio's HARDISP (342 constituents) on the same coefficients differs by 0.09-3.4 mm rms vertically. Calc 11's own two forms of the term differ by 1.0-3.1 ps rms, 13.6 ps at most |
| pole tide | explained: reference pole | doppio uses the IERS 2018 secular pole. With the IERS 2010 mean pole doppio's formula gives Calc 11's term to 0.017-0.022 / 0.044 ps; with the IERS 2003 mean pole and the 2003 radial coefficient (32 instead of 33 mm/arcsec) Calc 10's term to 0.013 / 0.035 ps. In 2026 the linear 2010 mean pole is (128, -71) mas from the secular pole, hence 21.6 ps |
| sub-daily EOP | model generation, plus a numerical defect of Calc (closed by a referee) | Desai-Sibois 2016 against the IERS 2003/2010 model: 1.6-6.5 ps rms. With the same model (IERS 2010 orthoweights) 0.24-0.45 ps rms remain; read TT - UTC late, 0.10-0.36 ps. The remainder is Calc's: its copy of the orthoweight routine holds the 71 amplitudes, phases, frequencies and the weights in single precision and is read at TT. A port with constants rounded to single precision, read at TT, reproduces Calc's stored term to 1e-13 ps in the three Calc 11 sessions and to 5e-6 ps in the two Calc 10 sessions (read at TDB), on all 6344 observations. doppio's double-precision port is the correct one |
| axis offset | agrees, after a correction of doppio | doppio / Calc - 1 = -0.6 to +0.0 ppm in the mean at the six station-sessions with an offset (sd 0.4-2.4 ppm), 0.0076 ps at most. Before the correction it was -289 to -338 ppm (0.25-1.55 ps in the mean, 2.0 ps at most at Noto, 1.83 m): doppio passed the refracted elevation to the term and counted the path at vacuum speed, and `cos(E + dE)/cos(E) - 1` is minus the refractivity. Calc does not scale the offset by the refractive index: its stored term equals `AO cos(E)/c` at its unrefracted elevation to 0.0-0.6 ppm (both referees). For a plane-parallel atmosphere `n cos(E_apparent) = cos(E_vacuum)`, so bending and index cancel; doppio now passes the vacuum elevation. Only azimuth-elevation mounts were present |
| solid tide, Calc 10 | explained to 0.05 ps: table size | Calc 10 and Calc 11 have the 11 diurnal step-2 terms of the Conventions' table, the IERS routine (and doppio) 29 non-zero ones. Without the other 18 doppio agrees to 0.007 / 0.017 ps (I11084) and 0.031 / 0.112 ps (R1618). Those small figures contain a partial cancellation (the routine's precession term below, its K1 out-of-phase value of -0.80 against the table's -0.78, and the aberrated source direction of the pipeline); formed Calc's way the 11 rows of the routine differ from Calc 10 by 0.048 and 0.067 ps rms |
| solid tide, Calc 11 | closed by the referees: two causes, no free parameter | 0.19 / 0.64 ps in R11285, -0.31 and +0.56 ps in the mean on the two Intensive baselines. (1) Calc 11 uses the Earth rotation angle in place of Greenwich sidereal time in the diurnal step-2 argument (its routine for the equation of the origins is handed the CIO-based matrix and returns about zero): the phase error is the equation of the origins, -655 arcsec in 2013.99 and -1246 arcsec in 2026.87, worth 0.083, 0.118, 0.223 ps rms (0.40 ps at most) in the three Calc 11 sessions. Calc 10 does not have it. (2) The IERS routine STEP2DIU, and doppio's port of it, add the precession to the lunar argument, which the formula of the Conventions does not: 0.089, 0.122, 0.253 ps rms in the same sessions. With Calc's formula and the Earth rotation angle a referee reproduces Calc 11's stored term to 0.0005, 0.0060, 0.0013 ps rms (0.021 ps at most); the other referee, with the 11-term table and the same argument, to 0.010-0.028 ps rms |
| ocean pole tide loading | **not in doppio** | Calc 11 stores it: 0.43-1.03 ps rms, 1.3 ps at most |

Per station (JSON `stage_b.stations`): azimuth and elevation agree with Calc's to 0.0023 arcsec, so
Calc's stored directions are, like doppio's, aberrated and unrefracted (a referee's own directions agree
with Calc's to the same 0.0023 arcsec). VMF3 against Calc's NMF at Calc's elevations, times the zenith
delay: hydrostatic 0.2-28.5 ps rms per station, up to 181 ps at 5.7 deg (Ny-Alesund) and 175 ps at 5.1 deg
(Westford); wet up to 48 ps. The Ny-Alesund figure is mainly not a difference between VMF3 and NMF:
Calc's NMF there equals Niell's formula without the seasonal term (the branch of the NMF code for
latitudes of 75 deg and above), and against NMF with the seasonal term the mapping at 5.7 deg is 0.022
larger, which is 172 of the 181 ps. The mapping differences themselves were bracketed by a referee to
about 35 % only (no independent VMF3 coefficients). Calc's a-priori zenith
hydrostatic delay is a standard atmosphere: VMF3 minus Calc is -9 to +35 mm. For I26324 the
comparison is GPT3 against NMF (no VMF3 file yet).

### Total

Calc theoretical minus doppio on Calc's coordinates and EOP table (eq. 11.9 + eq. 11.10 + solid and
pole tides + axis offsets), in ps:

| | I11084 | I13363 | R1618 | R11285 | I26324 |
|---|---|---|---|---|---|
| mean | -1.34 | -6.14 | +0.07 | -4.27 | -11.33 |
| rms | 1.40 | 6.36 | 2.37 | 8.51 | 11.94 |
| max | 1.88 | 7.82 | 6.57 | 22.05 | 16.45 |

This total equals rung 3 minus the term differences to 2e-5 ps (closure check). It is the pole-tide
reference pole (2.2-11.9 ps rms), the EOP interpolator (0.3-3.4) and the solid tide (0.2-0.6); the
axis offset no longer contributes (0.008 ps at most). The numbers are those of the regenerated JSON;
before the axis-offset correction the rms were 1.03, 5.95, 2.50, 8.43, 11.94 ps, and those are the
totals the referees saw. The pipeline author's earlier comparison on I13363 (Calc minus doppio
+14.7 ps mean, 29.7 ps max, "not explained") used 20 C04 instead of Calc's EOP table and the default
sub-daily model; with Calc's own EOP the mean is -6.1 ps, of which -5.3 is the pole-tide reference
pole, -1.1 the EOP interpolator and +0.3 the solid tide.

## Stage C

Observed delay = X-band group delay - dual-band ionosphere calibration + (cable 2 - cable 1).
The sign of the cable calibration was decided by R1618 (hourly parameterisation, doppio model):
WRMS 50.30 ps without it, 43.09 ps added, 68.13 ps subtracted. Observations flagged by the analyst
are left out. Weights: formal errors plus one noise term added in quadrature until the reduced
chi-square is 1 (Solve's reweighting, one term for all baselines).

Four computed delays:

1. **doppio**: independent, every default.
2. **doppio on Calc's a priori**: the same physics on Calc's coordinates, sources and EOP table.
3. **Calc**: theoretical + ocean loading + sub-daily EOP + libration (+ ocean pole tide loading in
   Calc 11) + Calc's NMF hydrostatic delay; wet partial NMF.
4. **Calc + doppio's troposphere**: as 3 with doppio's a-priori troposphere and wet partial.

Calc's a priori in these databases is crude. ITRF2020 minus Calc's stored coordinates: Kokee 1.01 m
and Wettzell 0.36 m in I11084; 0.23-0.92 m and 2.83 m (TIGO Concepcion, after the 2010 earthquake)
in R1618, consistent with catalogue positions at epoch 1997 without velocities; 67 and 27 mm in
I13363. Solve replaces them at analysis time. Model 2 against models 3 and 4 is therefore the
comparison of the two models; model 1 shows what doppio's own a priori is worth.

WRMS of the post-fit residuals [ps] (added noise in brackets):

| session, parameters | 1 doppio | 2 doppio on Calc's a priori | 3 Calc | 4 Calc + doppio troposphere |
|---|---|---|---|---|
| I11084, quadratic clock + 2 ZWD (18 obs) | 82.0 (91) | 1177 | 1175 | 1175 |
| I11084, + UT1 | 48.1 (49) | 106.2 (126) | 105.8 (125) | 105.6 (125) |
| I13363, quadratic clock + 2 ZWD (28 obs) | 68.8 (73) | 86.6 (93) | 86.1 (93) | 85.6 (92) |
| I13363, + UT1 | 68.7 (75) | 68.6 (74) | 70.5 (77) | 68.7 (75) |
| R1618, quadratic clocks + 7 ZWD (2896 obs, 25 par.) | 128.4 (128) | 1602 | 1604 | 1602 |
| R1618, hourly clocks and ZWD, gradients (339 par.) | 43.1 (43) | 1196 | 1196 | 1196 |
| R1618, + station positions (357 par.) | 41.8 (42) | 42.8 (43) | 42.9 (43) | 42.8 (43) |

UT1 adjustments of the Intensives [us]:

| | 1 doppio (to 20 C04) | 2 doppio on Calc's a priori | 3 Calc | 4 Calc + doppio troposphere |
|---|---|---|---|---|
| I11084 | -44.9 +- 10.0 | -847.4 +- 22.2 | -845.8 +- 22.1 | -845.9 +- 22.1 |
| I13363 | -4.4 +- 17.9 | -62.4 +- 17.7 | -58.6 +- 18.3 | -60.4 +- 17.9 |

What it means:

* With the same a priori and the same troposphere (2 against 4) the two models are indistinguishable
  in a fit: WRMS within 0.6 ps in all three sessions (0.006 ps in R1618 with positions), UT1 within
  1.5 us (I11084) and 2.0 us (I13363), baseline lengths from Ny-Alesund within 2.0 mm (rms 1.5 mm).
  The UT1 formal errors are 18-22 us, so this is a statement about the two models, not about accuracy;
  the 1.5-2 us and 2 mm are real differences of model generation (sub-daily EOP, UT1 libration, pole
  tide, loading).
* The troposphere a priori (3 against 4) is worth 0.1-1.8 ps of WRMS, 1.7 us of UT1 in I13363 and
  0.6-10.9 mm of baseline length in R1618 (NMF with a standard-atmosphere zenith delay against VMF3).
* doppio's own a priori (1) needs no position or UT1 adjustment to get close: 43.1 ps in R1618
  without positions, 41.8 ps with them; the position adjustments are 7-24 mm. Calc's stored
  theoreticals reach that level only once positions (or, on a single baseline, UT1) absorb the
  coordinate errors: the -846 us of I11084 stands for about 0.6 m of baseline (20 C04 minus Calc's
  a-priori UT1 is only +35 us there). The 1.1 ps by which the independent run beats Calc with positions
  in R1618 comes from the ICRF3 source positions (ICRF3 alone: 42.1 ps), not from the delay model. A
  doppio-free stand-in by a referee (Calc's model moved onto ITRF2020, ICRF3 and 20 C04) gives 43.45 and
  42.04 ps for R1618, 48.3 ps for I11084 and 70.7 ps for I13363.
* The UT1 estimate of the independent fit of I11084, -44.9 +- 10.0 us against 20 C04, is 4.5 formal sigma
  from 20 C04 and -9.6 us from the rapid value stored in the database. With 18 observations it says
  little about doppio and must not be quoted as agreement with C04.
* Zenith wet delay adjustments on top of VMF3 are -10 to +17 mm; on top of Calc's hydrostatic a
  priori they reach 200 mm (Fortaleza).
* The first R1618 row (quadratic clocks only) shows why the hourly parameterisation is the usual
  one; it is listed because the task asked for it.

Limits of this comparison: one noise term instead of baseline-dependent reweighting, no baseline
clocks (Solve used five in R1618), no EOP or nutation parameters in the 24-hour session, no
elevation cut-off, no outlier editing beyond the analyst's flags, and the two clock breaks at Westford
that the R1618 database lists are not modelled. Rows without a noise value in brackets are at the upper
bound of the noise search (1024 ps), so their reduced chi-square is not 1 (with unbounded noise the
hourly Calc fit gives 1261 ps instead of 1196 ps). These apply to all four models alike. The Calc
columns were refitted by a referee with independent least squares: 105.8 ps and -845.8 +- 22.0 us
(I11084), 70.4 ps and -58.6 +- 18.1 us (I13363), 42.92 ps (R1618 with positions).

## Near field

Every source of a session at distance D on its catalogue direction, through
`Target::body` (light-time model), minus the far-field delay of the same context. Stage-B geometry
with tides, all five sessions. The gravitating bodies are frozen outside the session (see open
issues). rms / max in ps:

| D [au] | I11084 | I13363 | R1618 | R11285 | I26324 |
|---|---|---|---|---|---|
| 1e6 | 17894 / 24765 | 8699 / 15420 | 11348 / 39342 | 7856 / 26299 | 7939 / 15031 |
| 1e8 | 178.9 / 247.7 | 87.0 / 154.2 | 113.5 / 393.4 | 78.6 / 263.0 | 79.4 / 150.3 |
| 1e10 | 1.789 / 2.477 | 0.870 / 1.542 | 1.135 / 3.934 | 0.786 / 2.630 | 0.794 / 1.503 |
| 1e12 | 0.0178 / 0.0249 | 0.0088 / 0.0156 | 0.0114 / 0.0394 | 0.0079 / 0.0263 | 0.0079 / 0.0151 |
| 1e14 | 0.0002 / 0.0004 | 0.0002 / 0.0004 | 0.0004 / 0.0096 | 0.0003 / 0.0045 | 0.0001 / 0.0003 |

The difference falls as 1/D (a factor 100.00 +- 0.015 per two decades): it is the parallax of the
source. Against the far-field delay in the direction in which the geocentre sees the source at
distance D, the light-time model agrees to 0.15-0.24 ps rms already at 1e6 au (wavefront curvature)
and to 0.002 ps at 1e8 au. At 1e14 au the rms is 0.0001-0.0004 ps. The largest single differences
are -0.0096 ps for a source 7.6 deg from the Sun (solar delay 3758 ps) and -0.0045 ps at 15.2 deg
(1997 ps), i.e. 2.3-2.5e-6 of the solar gravitational delay. A partial cause was named by a referee:
eq. 11.4 moves station 2 during the delay with the Earth's orbital velocity only, the light-time model
also with the station's geocentric velocity; that term has the right sign and gives 71 % of the R11285
value but only 19 % of the R1618 one. The rest is open. Against the bare consensus formula (eq. 11.9)
0.017-0.061 ps rms remain at any distance: the higher-order terms that `doppio-model` adds to it (a
referee's own evaluation of those three terms gives the same 0.017-0.061 ps). The parallax and
wavefront-curvature terms were reproduced analytically, without a light-time solver, to 4-5 digits.
All of this is doppio's light-time model against doppio's own far field: a self-consistency test.

## Where doppio is worse than Calc

1. No ocean pole tide loading: 0.4-1.0 ps rms, 1.3 ps at most (Calc 11 stores it).
2. The light-time model cannot be used on a source farther than the planetary ephemeris reaches
   back in light time (160-180 light years with DE440s; the failure starts near 1e7 au): it asks for
   the gravitating bodies at the emission epoch and fails with "ephemeris out of range". The
   near-field runs above wrap the ephemeris to freeze the bodies outside the session.

The axis offset was the first item of this list in the first version. It was doppio's own defect
(refracted elevation at vacuum speed, 0.25-1.55 ps per station here, 6.7 ps at the horizon for a 6.7 m
offset), it had nothing to do with Calc scaling by a refractive index, and it is corrected.

One property doppio shares with the IERS software, not with Calc: its solid tide follows the IERS routine
STEP2DIU, which adds the precession to the lunar argument of the diurnal step-2 terms; the formula printed
in the Conventions (and Calc 10) does not. The difference is 0.044 ps rms in 2011, 0.07-0.09 in 2013 and
0.12-0.25 in 2026 (0.41 ps at most, about 0.08 mm radially in 2026) and grows with time since 2000. Whether
to follow the routine or the equation is undecided.

Nothing in the fits: with the same a priori the residuals are equal to 0.6 ps of WRMS.

## Where they differ and doppio follows the newer convention

Pole tide reference pole (IERS 2018 against the 2010 mean pole that Calc 11.02 still uses in 2026:
8.6-11.9 ps rms, 21.6 ps at most), sub-daily EOP (Desai-Sibois 2016: 1.6-6.5 ps rms, 14.8 ps at
most), UT1 libration against Calc 10 (0.8-1.9 ps rms, 7.6 ps), HARDISP against Calc 10's 11-term
ocean loading (2.0-4.2 ps rms, 22.4 ps), and VMF3 against NMF (tens of ps below 6 deg elevation; the
181 ps at Ny-Alesund is mostly the NMF branch without the seasonal term).

Three small defects of Calc 11 that doppio does not have, found in this comparison: the EOP table read
TT - UTC late (0.4-1.7 ps rms, 2.9 ps at most), single-precision constants in the sub-daily EOP routine
(0.1-0.4 ps rms), and the Earth rotation angle for sidereal time in the diurnal solid tide (0.1-0.2 ps
rms). A comparison with Calc 11 theoreticals tighter than about 0.5 ps has to emulate them.

## Open

* Ocean pole tide loading is not modelled by doppio (0.4-1.0 ps rms against Calc 11).
* Solid tide: whether doppio should follow the IERS routine or the equation of the Conventions in the
  diurnal step-2 argument (0.04-0.25 ps rms, growing).
* The Earth-vector offset of the two Calc 10 sessions (up to 1.2 m) is not reproduced by the rounding that
  explains Calc 11; Calc 10 forms its time argument differently. No effect on the delay.
* The 2.3-2.5e-6 of the solar gravitational delay between the light-time and the consensus model is
  explained only in part (71 % and 19 % of the two largest cases).
* Stage C was not run on the 2026 sessions (no finals2000A in the store; 20 C04 ends 2026-10-21).
* One 24-hour session and two Intensives are a small sample for the fit statistics.
* The X-band typed view only: S band, phase delays and rates were not compared. Delay rates
  (`RateTheoretical`) were not compared at all.
* Mount types: all 14 stations are azimuth-elevation; equatorial and X-Y axis offsets were not
  exercised. For those mounts Calc orients the axis vector with the refracted direction, and the
  cancellation of bending and refractive index is not exact.
* The cable-calibration sign rests on one session (R1618), confirmed there by an independent fit
  (42.92 ps added, 48.70 ps left out, 64.18 ps subtracted).
* Not recomputed by a referee: the Desai-Sibois numbers, the HARDISP numbers (supported in size by
  Calc 11's own two forms of the term, which differ by 1.0-3.1 ps rms), the polar-motion libration, the
  doppio-side fits of models 2 and 4, the numerical floor at 1e14 au, and the totals and fits as
  regenerated after the axis-offset correction (the referees saw the earlier ones).

Closed since the first version: the solid tide against Calc 11, the sub-daily EOP remainder, the
0.6-0.7 m of the Calc 11 Earth vectors, the axis offset.

## Referee review

Two referees checked the 26 claims of the experiment on 2026-11-21, before the axis-offset correction.
Referee P ("provenance") re-ran the example (the JSON came back byte-identical), read the five databases
and the public Calc 11 and Calc 9 Fortran, and ported Calc's own routines where a term had to be
reproduced. Referee I ("independent physics") re-derived the terms with numpy, SPICE and ERFA only: the
consensus model, the gravitational delay, the EOP interpolation, the pole tide, the solid tide (own port
of the IERS routine), the sub-daily EOP and libration routines, the fits (own least squares) and the
near-field terms. Where the verdicts differ, the weaker one is the one this report follows.

| claim | verdict P / I | independent number or reason |
|---|---|---|
| B-rung0: the pipeline with Calc's matrices reproduces Calc's theoretical to 0.035-0.060 ps rms, 0.149 ps at most | confirmed / confirmed | re-run identical. Bare eq. 11.9 without doppio: 0.017, 0.026, 0.029, 0.015, 0.017 ps rms, 0.090 ps at most; with doppio's three higher-order terms coded independently 0.040, 0.041, 0.051, 0.027, 0.064 ps rms |
| B-gravity: gravitational delay with DE440 equals Calc's to 3.1e-4 ps on terms up to 4193 ps; DE440 for DE405/DE421 changes the delay by at most 0.025 ps | confirmed / confirmed | own eqs. 11.1-11.7 with SPICE: rms 1.0e-5 to 2.1e-5 ps, 3.07e-4 ps at most; DE440 increment 0.0247 ps at most; Earth moves by 115.56-117.06 km |
| B-ephemeris-tag: Calc's Earth vectors equal DE405 or DE421 to 0.59-0.74 m; the 2013 Intensive is tagged DE405 but holds DE421 | confirmed / confirmed | 0.695 / 0.696 m (I11084), 0.587 / 0.585 m (I13363, DE421), 0.741, 0.605, 0.602 m; I13363 against DE405: 1191.87 m, 2.11e-4 m/s |
| B-eop-time-tag: Calc reads its daily EOP table TT - UTC late; worth 0.41-1.72 ps rms | confirmed / confirmed | best-fit lag 66.24-69.17 s; UT1 residual at the TT lag 0.0122 us at most; delay effect through Calc's partials 0.92 / 1.53, 1.31 / 2.44, 0.76 / 2.27, 0.41 / 1.13, 1.72 / 2.86 ps; the Calc source sets the table time to TT |
| B-eop-interpolation: doppio's interpolation differs from Calc's a priori by 0.06-0.58 us in mean UT1, 0.29-3.44 ps rms | confirmed / confirmed | own Lagrange with zonal tides: +0.061, -0.198, -0.287, -0.431, -0.580 us, 0.681 us at most; 3.44 / 4.37, 1.19 / 1.49, 0.53 / 1.98, 0.29 / 1.23, 0.72 / 1.19 ps |
| B-cip: X, Y, s differ from Calc's by at most 0.82 uas | confirmed / confirmed | ERFA series form against Calc 11: 1.0e-6 uas; matrix form 0.475, 0.562, 0.822 uas; Calc 10 against `xys00a` 0.574 and 0.436 uas |
| B-pole-tide: 2.2-11.9 ps rms against Calc; 0.044 ps at most with Calc's reference pole | confirmed / confirmed | own eq. 7.26: 2.230 / 2.919 ... 11.903 / 16.147 ps; 2010 mean pole against Calc 11: 0.017-0.022 rms, 0.044 at most; 2003 pole with 32 mm/arcsec against Calc 10: 0.013 / 0.021 and 0.012 / 0.035 |
| B-ocean-loading: HARDISP on Calc 11's coefficients equals Calc to 0.017 ps; Calc 10 is the 11-term formula | confirmed / confirmed | 11-term formula against Calc 10's vertical displacement: 0.0000-0.0004 mm at 9 station-sessions; Calc 11's two stored forms differ by 2.04, 3.14, 0.99 ps rms, 13.64 ps at most. HARDISP not recomputed |
| B-solid-tide: 0.16-0.58 ps rms against Calc; table size explains Calc 10, 0.15-0.42 ps left in Calc 11 | weakened / confirmed | own ports of the IERS routine give the same rows (0.265 / 0.334 ... 0.579 / 0.742 ps). The split is overstated: both Calc versions carry the same 11-term table; the causes are the precession term of the IERS routine and the rotation angle of Calc 11 |
| B-subdaily: 0.24-0.45 ps rms with the same model; 1.6-6.5 ps rms for Desai-Sibois | confirmed / confirmed | ports of the IERS routine and of Calc's own copy: 0.236 / 0.375 ... 0.446 / 0.604 ps at UTC; 0.260, 0.205, 0.148, 0.100, 0.356 ps rms at TT. Desai-Sibois not recomputed |
| B-libration: equal to Calc 11 to 1.3e-4 ps; Calc 10 has no UT1 libration | confirmed / confirmed | own UTLIBR port: 0.836 / 1.488 and 1.883 / 7.612 ps where Calc 10 has none; 0.0003 ps rms against Calc 11. The databases show it: Calc 10 stores the polar-motion part only |
| B-axis-offset: doppio's axis-offset delay was 289-338 ppm smaller than Calc's | confirmed / confirmed | Calc's stored term over `AO cos(E)/c` at its unrefracted elevation, minus 1: -0.0, +0.1, +0.2, +0.2, +0.6, +0.2 ppm. After the correction doppio is at -0.6 to +0.0 ppm (regenerated JSON) |
| B-axis-offset-cause: the deficit is the refractive index of air, which Calc applies and doppio does not | refuted / weakened | Calc applies no net refractivity factor (0.0 to +0.6 ppm, no elevation dependence). The deficit was created in doppio by the refracted elevation; fixed |
| B-directions-mapping: directions agree to 0.0023 arcsec; VMF3 minus NMF reaches 181 ps at 5.7 deg | confirmed / weakened | directions reproduced exactly; mapping bracketed to 35 %; 172 of the 181 ps at Ny-Alesund is the NMF branch without the seasonal term |
| B-total-closure: totals of 1.03-11.94 ps rms, closure 2.3e-5 ps | confirmed / confirmed | two differences computed without doppio (pole tide, interpolation) reproduce sign, mean and rms of the totals to 0.1-0.8 ps. The totals are now 1.40, 6.36, 2.37, 8.51, 11.94 ps rms |
| B-optl: ocean pole tide loading is 0.43-1.03 ps rms in Calc 11 and not in doppio | confirmed / confirmed | read from the databases: 0.593 / 0.756, 0.429 / 1.180, 1.033 / 1.316 ps |
| C-same-apriori: same a priori and troposphere: WRMS within 0.6 ps, UT1 within 2.0 us, baselines within 2.0 mm | confirmed / confirmed | arithmetic checked; Calc side refitted independently (105.8 ps, 70.4 ps, 42.92 ps); perturbing it with model differences moves WRMS by 0.0-0.26 ps and baselines by up to 1.45 mm |
| C-independent: independent doppio fits R1618 at 43.09 ps without positions, 41.76 ps with | confirmed / confirmed | doppio-free stand-in: 43.45 and 42.04 ps; I11084 48.3 ps; I13363 70.7 ps. The 1.1 ps over Calc is the ICRF3 catalogue |
| C-calc-apriori: Calc 10 databases store coordinates 0.23-2.83 m from ITRF2020 | confirmed / confirmed | 1014.7 and 361.0 mm (I11084); 228.1 to 917.9 mm and 2827.0 mm (R1618); rows at 1024 ps of added noise are at the bound of the search |
| C-calc-apriori-epoch: those coordinates are catalogue positions at epoch 1997 without velocities | confirmed / confirmed | closest approach of the ITRF2020 trajectory at 1996.6-1997.2, misses 3-52 mm; the Calc 11 Intensive sits at 2013.0 |
| C-ut1: independent UT1 adjustments of -44.9 +- 10.0 and -4.4 +- 17.9 us | confirmed / confirmed | stand-in: -42.1 +- 10.0 and +3.3 +- 18.2 us. The I11084 value is 4.5 sigma from 20 C04 and -9.6 us from the database a priori |
| C-cable: the cable calibration is added (43.09 ps; 50.30 without; 68.13 subtracted) | confirmed / confirmed | own fit with Calc's model: 42.92, 48.70, 64.18 ps |
| NF-convergence: light-time minus far field falls as 1/D (factor 100.00 +- 0.015 per two decades) | confirmed / confirmed | analytic parallax term at 1e6 au: 17893.8 / 24763.0 ... ps; curvature 0.154-0.244 ps rms at 1e6 au |
| NF-floor: largest differences at 1e14 au are 2.3-2.5e-6 of the solar gravitational delay | confirmed / confirmed | ratios 2.54e-6 and 2.27e-6; a partial cause named (71 % and 19 %) |
| NF-limit: the light-time model fails for a source at 1e8 au without freezing the ephemeris | confirmed / confirmed | not re-run; follows from the source: 1e8 au is 1581 light-years, DE440s starts in 1849 |
| OPEN-causes: the remainders come from implementation variants in Calc, such as a tabulated sub-daily model | weakened / weakened | the example is wrong (Calc calls the orthoweight routine itself). The causes are named: single-precision constants read at TT (sub-daily EOP), the Earth rotation angle in Calc 11 and the precession term of the IERS routine (solid tide) |

Scripts of the referees are in the gitignored notes (`.notes/referee/v_calc-provenance/`,
`.notes/referee/v_calc-physics/`), not in the repository.
