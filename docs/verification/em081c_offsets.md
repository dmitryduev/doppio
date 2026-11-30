# em081c_offsets: the north-south offset of Venus Express in Duev et al. 2012

Experiment EM081c, 2011-03-28 08:45-11:30 UTC, EVN, Venus Express (VEX) phase-referenced to J2211-1328.
Fig. 10 of Duev et al. 2012 (A&A 541, A43) shows the measured position of VEX displaced from the ESOC a priori
by about X = +0.05 km, Y = +1.2 km on the sky (+0.06, +1.34 mas at 1.2367 au); the paper suspects phase errors
at low elevation and leaves it there. This experiment asks which model errors can have produced it.

Reproduce (25 s, offline): `DOPPIO_DATA=<store> DOPPIO_OFFLINE=1 cargo run -p doppio-validate --example em081c_offsets`.
Numbers: `docs/verification/em081c_offsets.json`. Code: `crates/doppio-validate/examples/em081c_offsets.rs`.

This report was written by the author of the experiment and then checked by two referees, one
re-deriving the physics without doppio and one checking the provenance in the pypride history and
in the paper. Every statement a referee weakened is corrected in place; the verdicts and the
referees' own numbers are in "Referee review" at the end. Every number of the tables was compared
with the JSON as regenerated on 2026-11-21; none changed. The column "in the 2012 processing?" of
the JSON still carries the first wording; where it differs from the table below, the table holds.

## Short answer

No a priori error that can be computed reproduces the published offset: every candidate is either too
small or points the other way. What caused the offset is not established.

| | dRA cos Dec [mas] | dDec [mas] |
|---|---|---|
| published (Fig. 10, read by eye; measured minus a priori) | +0.06 | +1.34 |
| spacecraft on DE405 (ESOC barycentric state), Earth on DE421 | +0.15 | -0.82 |
| DE405 throughout | -0.58 | -0.25 |
| DE421 throughout | +0.18 | -0.21 |
| Earth's gravitational delay kept for the spacecraft, dropped for the calibrator | +0.10 | +0.37 |
| calibrator at rfc_2011d instead of ICRF3 | +0.09 | -0.03 |
| EOP series 05 C04 / 08 C04 (final versions) instead of 20 C04, in both chains | +0.01 / +0.00 | -0.00 / -0.00 |
| first ESOC orbit delivery after the pass instead of the final one | -0.07 | +0.18 |
| zenith troposphere under-modelled by 1 cm at every station | +0.12 | +0.63 |

- The mixed ephemeris (spacecraft placed with DE405, Earth with DE421) is confirmed as a pure position shift
  of the a priori by (-0.146, +0.817) mas, 61 % of the published size and 10 degrees from north-south. But an
  a priori that lies north of the truth makes the measurement come out **south**: the predicted offset is
  (+0.15, -0.82) mas, opposite to the published one. It explains Fig. 10 only if the figure shows a priori
  minus measured, which contradicts what the paper says. Whether such a mix was ever in the 2011 processing
  is not established either: the code route that could produce it is dead code in every surviving commit
  (see "The mixed-ephemeris hypothesis").
- All three ephemeris variants have dDec < 0. Removing the ephemeris term therefore makes the unexplained
  north offset larger: +1.55 to +2.16 mas. (DE440 is the truth here; with DE430 the three terms would be
  about -0.12, -0.16 and -0.73 mas, still negative, and only the mixed one is well above the 0.1-0.2 mas
  uncertainty of the truth.)
- The only deterministic term with the right sign and direction is the Earth-term asymmetry, +0.37 mas,
  27 % of the offset, and only if the 2012 code special-cased the geocentre the way pypride later did.
  That is an assumption.
- The EOP rows use the final version of each series, not the files that existed in 2011. The conclusion for
  a common model survives (a 140 us error of UT1 costs 0.02 mas when it is in both chains); the rows with
  EOP in one chain only do not represent what was distributed at the time.
- A differential troposphere error is plausible in sign and size, not proven: the differential slant delay
  between spacecraft and calibrator is worth 139 mas in declination, so a 1 % error is the whole offset.
  That is the paper's own suspicion. Neither the phases nor the ray-traced delays of 2011 are available,
  and a constant common deficit does not reproduce the time pattern of the figures.

## What the paper measured, and the sign

- Fig. 10 caption: offsets "with respect to the a priori trajectory", X and Y approximately RA and Dec,
  30 s per point. Read by eye (checked again on the rendered PDF page): Y about +1.2 km
  over 8.87-11.37 h, between +0.3 and +2.2 km, with a drop from about +1.3 to +0.4 km near 10.85 h;
  X about +0.05 km, within 0.5 km. The digitisation is good to about 0.1 km.
- Fig. 9 shows the same displacement in five 20-minute dirty images whose vertical axis is labelled as the
  deviation from the nominal declination: the peak sits at about +1.8, +1.4, +1.1, +1.5, +0.6 mas (by eye).
  So the paper presents the offset as measured minus nominal, north positive, in two figures, in the
  captions, in eqs. 31-33 (corrections to the a priori position) and in the sentence that Fig. 10 shows the
  estimated deviations of the a priori lateral position. That is the reading used here. The two figures come
  from the same phases and the same formalism (the paper reports 25 microarcsecond agreement between the two
  methods), so they are one piece of evidence for the sign, not two. The referees measured both figures from
  pixels: Fig. 9 peaks at +1.81, +1.34, +0.99, +1.50, +0.60 mas; Fig. 10 has a mean Y of +1.15 km and X of
  +0.06 km, and Y is not constant: +1.62 km over 8.87-9.45 h, +1.14 km over 9.45-10.65 h, +0.83 km over
  10.65-11.37 h. A sign error inside the 2012 processing cannot be excluded from the paper alone: eq. 26
  writes tau_ij = tau_i - tau_j while sec. 2.3 defines phi_ij = phi_j - phi_i, and eqs. 27/29 and eq. 30
  carry opposite signs of the phase. The tables give the reversed reading as well.
- Positions came from carrier phases referenced to the calibrator, with eq. 33 (unweighted least squares
  with the near-field Jacobian) per 30 s. Hh and Sc were not used.

## The reconstruction

- Schedule: `crates/doppio-io/tests/data/em081c.vex`. The 38 spacecraft scans (pointings V0853 .. V1121,
  120 s each) give 152 epochs, four per scan. The schedule pointings lie within 6.7 arcsec of Venus and up
  to 66.3 arcsec from VEX (Fig. 4 of the paper: VEX 58-66 arcsec south of Venus).
- Array: On, Wz, Ma, Mc, Ys, Mh, Sv, Zc. Who was in at a given time follows Fig. 9: Ys from the 15th scan,
  Sv out before the 09:55 image, Mh before the 10:20 image, Zc before the 10:45 image. The images are
  20-minute averages centred 25 minutes apart, which brackets each departure to about 5 minutes. The JSON
  also carries every row for the array as scheduled; that is not the array as run (the VEX file keeps Sv,
  Mh and Zc down to 7-10 deg until 11:24 and schedules Ys from the start), so only the Fig. 9 array is
  meaningful.
- Reference model: doppio defaults. DE440s, ESOC orbit `ORVV_T19_110301000000_00357.BSP` about Venus,
  ITRF2020-u2024 coordinates for all eight stations, 20 C04, VMF3 site product for all eight stations,
  CODE ionosphere maps, calibrator at its ICRF3 S/X position, 8419 MHz. Observable: phase delay, geocentre to
  station, for the spacecraft (light-time model) and for the calibrator (consensus model).
- Geometry at 10:08 UTC: VEX at RA 22.23331 h, Dec -11.7255 deg, 1.2367 au (1 mas = 896.9 m), calibrator
  1.855 deg away and lower in the sky at every station.

| station | elevation VEX, first / last [deg] | calibrator, first / last [deg] | in the array [UTC h] |
|---|---|---|---|
| On (ONSALA60) | 20.9 / 15.4 | 19.2 / 13.5 | 8.87 - 11.37 |
| Wz (WETTZELL) | 29.1 / 21.8 | 27.4 / 19.9 | 8.87 - 11.37 |
| Ma (MATERA) | 37.6 / 26.5 | 35.9 / 24.6 | 8.87 - 11.37 |
| Mc (MEDICINA) | 33.7 / 26.0 | 32.0 / 24.1 | 8.87 - 11.37 |
| Ys (YEBES40M) | 36.6 / 34.9 | 35.0 / 33.0 | 9.27 - 11.37 |
| Mh (METSAHOV) | 17.7 / 14.5 | 15.9 / 12.7 | 8.87 - 10.17 |
| Sv (SVETLOE) | 16.8 / 14.5 | 15.0 / 12.6 | 8.87 - 9.75 |
| Zc (ZELENCHK) | 29.5 / 17.3 | 27.7 / 15.5 | 8.87 - 10.57 |

- Method. For a candidate model, D = (tau_sc,candidate - tau_sc,reference) - (tau_cal,candidate -
  tau_cal,reference) per station and epoch. D is fitted per epoch over the stations in the array with the
  near-field Jacobian of the reference model (mean over the stations removed from delays and partials, which
  equals the unweighted fit of all baselines). The fit s is where the candidate puts the spacecraft relative
  to the reference. An analysis made with the candidate model reports o = measured - a priori = -s if the
  reference is the truth. The tables give the mean of o over the epochs.
- Checks that run with the example (it panics if one fails). A spacecraft displaced by 1 mas east and by
  1 mas north comes back as o = (-1.0001, 0.0000) and (0.0000, -1.0001) mas with 0.00 ps left. The raw ESOC
  file of the final orbit, read through a separate route, equals the SPK to 0.000 mas. Twelve geometric
  defects enabled together give the sum of their separate effects to 0.0001 mas. The mixed-ephemeris row
  equals the Venus-centre number of doppio-ephem (+0.1455, -0.8171) to 0.001 mas (the assert allows 0.005).

## Which model the paper describes, and which later defects it can have had

The paper's near-field model (eqs. 13-20) is Moyer's light-time solution: one emission epoch T0 found from
the down-leg to station 1, the reception epoch T2 at station 2 found from the same T0, the relativistic term
RLT inside both iterations (the Sun with the 2GM/c^2 regularisation, ten more bodies without),
and T2 - T1 converted from TDB to TT by eq. 20. The far-field model (eqs. 10-12) is the IERS consensus
model. Both are stated to include the Earth among the gravitating bodies. From that:

- `double-shapiro` (the gravitational delay added a second time, pypride `vintlib.py:16923`): not in the
  equations, and the paper reports picosecond agreement with Sekido-Fukushima, which the defect destroys
  (85 ps rms between stations here). Its offset would be (+5.8, +8.7) mas. Not present in 2012. The
  history agrees: in the first commit the line that adds the term sits directly under a commented-out copy
  without it. The offset is not the light deflection (4.1 mas toward the Sun in the near field); it is
  dominated by the gradient of the term along the line of sight, which is why 10 ps remain after the fit
  and why the number depends on the array.
- `no-simultaneity`: present by construction, eqs. 4-6 and 20 contain no simultaneity shift of station 2.
  Worth -0.01 mas.
- `earth-shapiro`: eq. 12 and eq. 14 are both singular when one end is the geocentre, which is the phase
  centre the paper uses. Some special case existed and is not described. pypride's choice (verified in
  `vintlib.py:15808-15810` and `16732`, `16776`) drops the Earth entirely in the far field and keeps it for
  the station leg in the near field. With that choice only the calibrator delays change between stations,
  by 5.0-13.5 ps, growing with elevation, and the spacecraft appears (+0.10, +0.37) mas north. Possible in
  2012, not established: the same special case is already in pypride's first commit, in code that uses
  astropy, so the lineage does not show what the Matlab code of 2012 did.
- Planetary ephemeris: the DE version is not given anywhere in the paper or its references. See the next
  section.
- EOP: 14 C04 did not exist. 05 C04 and 08 C04 did, but not in the versions tested here: the rows use the
  final files of each series. The 08 C04 catalogue in pypride's commits of 2015-09-07 (rows to August 2015) has
  UT1-UTC +94.0 us from 20 C04 on 2011-03-28, the final 08 C04 -21.9 us. In a common model either changes
  the differential by at most 0.02 mas (the 14 C04 row shows it for a 140 us error); in one chain only the
  vintage file would give of order +0.8 mas in RA, not the -0.20 of the table.
- Station catalogue, tides, antenna terms, ionosphere mapping: not described. Applied to both sources they
  cancel to -0.21 .. +0.13 mas each, except pypride's pierce-point defect, which acts on Yebes only (west
  longitude, +387 ps) and gives (+0.48, +0.72) mas, growing from +0.05 to +1.45 mas in dDec over the session.
  That row describes pypride, not the 2012 processing: the Yebes effect needs a longitude kept in
  [0, 2 pi) and an interpolator that returns the edge value beyond the map (scipy `interp2d` in the 2015
  Python port). Matlab's `interp2` returns NaN outside the grid, which could not have gone unnoticed for a
  station used in the solution. The catalogue glo.sit, read at its header epoch 2000.0, is a more likely
  2011 input than the first version of this report allowed: its change log has an entry of 2011-10-27 and
  the rows of the eight stations have not changed since the first commit. Its differential effect is small
  and south (-0.06, -0.21 mas).
- Troposphere: the paper used ray tracing through ECMWF fields for this experiment. That is not reproduced
  here, so the `tropo-vmf1` row is a sensitivity, not a reconstruction.
- Ionosphere: IGS maps are named. Whether the correction was applied to carrier phases with the phase sign
  is not stated (eq. 24 gives a positive delay only).

## Cause -> offset

o is the offset an analysis with that cause would report (measured minus a priori). "Spacecraft chain only"
is the same when the calibrator was modelled without the cause. The last column is the scatter of the
differential delay change between stations before and after the position fit: a small second number means
the cause looks like a position shift.

| cause | in the 2012 processing? | o: dRA\*, dDec [mas] | X, Y [km] | dDec, scan min .. max [mas] | spacecraft chain only [mas] | rms before / after the fit [ps] |
|---|---|---|---|---|---|---|
| **ephemeris** | | | | | | |
| DE405 for planets, Earth and spacecraft | possible: DE version not stated | -0.58, -0.25 | -0.52, -0.23 | -0.25 .. -0.25 | -0.58, -0.25 | 7.5 / 0.0 |
| DE421 for planets, Earth and spacecraft | possible: DE version not stated | +0.18, -0.21 | +0.16, -0.19 | -0.21 .. -0.21 | +0.18, -0.21 | 2.9 / 0.0 |
| spacecraft on DE405 (ESOC), Earth on DE421 | not established: the route that could mix is dead code in every surviving commit | +0.15, -0.82 | +0.13, -0.73 | -0.82 .. -0.82 | +0.15, -0.82 | 5.8 / 0.0 |
| spacecraft on DE421, Earth on DE405 | no: no such code path | -0.54, +0.35 | -0.49, +0.32 | +0.35 .. +0.35 | -0.54, +0.35 | 7.8 / 0.0 |
| **legacy defect** | | | | | | |
| double-shapiro | no: eqs. 13-20 add no gravitational term to T2-T1, and the size excludes it | +5.78, +8.68 | +5.18, +7.78 | +7.95 .. +9.36 | +5.78, +8.68 | 85.1 / 10.6 |
| no-simultaneity | yes: eqs. 4-6 and 20 have no simultaneity shift of station 2 | -0.01, +0.00 | -0.01, +0.00 | -0.01 .. +0.00 | -0.01, +0.00 | 0.2 / 0.1 |
| earth-shapiro | possible: eqs. 12 and 14 are singular for a geocentric station, the special case is not described | +0.10, +0.37 | +0.09, +0.33 | +0.32 .. +0.41 | +0.00, +0.00 | 2.5 / 0.6 |
| ut1-utc-interpolation | possible: not described | +0.00, +0.00 | +0.00, +0.00 | -0.00 .. -0.00 | -0.01, +0.00 | 0.0 / 0.0 |
| nutation-iau2000a | possible: not described | +0.00, +0.00 | +0.00, +0.00 | -0.00 .. -0.00 | -0.01, +0.01 | 0.0 / 0.0 |
| no-ut1-libration | possible: not described | +0.00, +0.00 | +0.00, +0.00 | -0.00 .. +0.00 | +0.00, +0.00 | 0.0 / 0.0 |
| ocean-tides-iers2010 | yes if sub-daily EOP were applied: IERS 2010 was the model of the time | +0.00, +0.00 | +0.00, +0.00 | +0.00 .. +0.00 | +0.04, +0.03 | 0.0 / 0.0 |
| eop-c04-05 | series existed in 2011; the final file is tested, not the 2011 vintage | +0.01, +0.00 | +0.01, +0.00 | -0.00 .. +0.00 | +0.05, +0.03 | 0.1 / 0.0 |
| eop-c04-08 | series existed in 2011; the final file is tested, not the 2011 vintage | +0.00, +0.00 | +0.00, +0.00 | -0.00 .. -0.00 | -0.20, +0.04 | 0.0 / 0.0 |
| eop-c04-14 | no: released in 2017; the final IERS file, not the copy pypride shipped | +0.02, +0.02 | +0.02, +0.02 | +0.02 .. +0.03 | +1.38, +0.03 | 0.3 / 0.0 |
| single-f64-jd | unknown: a detail of the ephemeris reader | +0.00, +0.00 | +0.00, +0.00 | -0.00 .. +0.00 | +0.00, +0.00 | 0.0 / 0.0 |
| planet-centre-barycentre | yes, and exact for Venus | +0.00, +0.00 | +0.00, +0.00 | -0.00 .. -0.00 | +0.00, +0.00 | 0.0 / 0.0 |
| site-epoch-2000 | possible: the catalogue has a change-log entry of 2011 under the header epoch 2000.0 | -0.06, -0.21 | -0.05, -0.19 | -0.31 .. -0.07 | -2.20, -2.17 | 2.0 / 1.5 |
| pole-tide | possible: not described | -0.01, +0.00 | -0.01, +0.00 | -0.00 .. +0.00 | -0.06, -0.16 | 0.1 / 0.0 |
| otl-en-swap | possible: not described | +0.00, +0.00 | +0.00, +0.00 | -0.00 .. -0.00 | +0.15, +0.20 | 0.0 / 0.0 |
| thermal-sign | possible: not described | +0.00, -0.01 | +0.00, -0.01 | -0.02 .. -0.01 | -0.02, +0.15 | 0.1 / 0.1 |
| iono-pierce-point | not supported: the Yebes effect is behaviour of the 2015 Python port | +0.48, +0.72 | +0.43, +0.65 | +0.04 .. +1.45 | -9.43, -12.29 | 7.0 / 3.4 |
| iono-no-map-rotation | possible: not described | +0.00, +0.13 | +0.00, +0.12 | +0.01 .. +0.26 | +0.62, +1.39 | 1.1 / 0.4 |
| ionex-igs | yes: the paper names IGS maps | -0.04, -0.16 | -0.04, -0.15 | -0.28 .. -0.02 | +0.21, -2.21 | 1.4 / 0.7 |
| tropo-vmf1 | no for EM081c (ECMWF ray tracing was used); VMF1 is the paper's other option | +0.03, +0.44 | +0.02, +0.39 | +0.29 .. +0.71 | +0.32, -3.78 | 4.1 / 2.5 |
| mode-frequency | possible: not described | +0.00, +0.00 | +0.00, +0.00 | +0.00 .. +0.00 | -0.02, -0.01 | 0.0 / 0.0 |
| **stations** | | | | | | |
| pypride glo.sit coordinates (2005-2008 solutions) at their own epochs | possible: the catalogue is not named | -0.02, -0.18 | -0.02, -0.16 | -0.34 .. -0.03 | -0.11, -3.17 | 2.7 / 2.4 |
| **media** | | | | | | |
| ionosphere applied to carrier phases with the group sign | possible: not stated | -1.52, -2.33 | -1.37, -2.09 | -2.84 .. -1.93 | +19.44, +8.54 | 23.7 / 6.9 |
| no ionosphere applied | possible: not stated | -0.76, -1.17 | -0.68, -1.05 | -1.42 .. -0.96 | +9.72, +4.27 | 11.8 / 3.5 |
| troposphere from the GPT3 climatology instead of VMF3 | sensitivity | -0.04, -3.91 | -0.04, -3.50 | -5.00 .. -2.53 | +0.14, +39.13 | 29.6 / 13.8 |
| slant troposphere 1 % too small at every station | sensitivity | +0.25, +1.39 | +0.22, +1.25 | +0.94 .. +1.89 | -1.52, -7.79 | 9.7 / 3.8 |
| zenith delay 1 cm too small at every station (1/sin el) | sensitivity | +0.12, +0.63 | +0.11, +0.56 | +0.41 .. +0.86 | -0.71, -3.31 | 4.5 / 1.8 |
| zenith delay 1 cm too small where VEX is below 21 deg | sensitivity | +0.07, +0.79 | +0.06, +0.71 | +0.49 .. +0.97 | -0.55, -6.82 | 6.0 / 3.0 |
| **calibrator** | | | | | | |
| calibrator at rfc_2011d (the paper) | yes: stated | +0.09, -0.03 | +0.08, -0.03 | -0.03 .. -0.03 | +0.00, +0.00 | 1.2 / 0.0 |
| calibrator at the VEX-file position | possible: what a correlator model takes | +0.28, -0.07 | +0.25, -0.06 | -0.07 .. -0.07 | +0.00, +0.00 | 3.8 / 0.0 |
| calibrator at ICRF3 K | no: catalogue scatter | +0.00, +0.11 | +0.00, +0.10 | +0.11 .. +0.11 | +0.00, +0.00 | 0.7 / 0.0 |
| calibrator at ICRF3 X/Ka | no: catalogue scatter | -0.24, -0.12 | -0.21, -0.11 | -0.12 .. -0.12 | +0.00, +0.00 | 3.1 / 0.0 |
| **orbit** | | | | | | |
| ESOC orbit _00353: prediction of 2011-03-22 | possible: the latest delivery on the observing day | +1.39, -2.57 | +1.25, -2.31 | -3.45 .. -1.77 | +1.39, -2.57 | 27.2 / 0.0 |
| ESOC orbit _00355: delivery of 2011-03-29 | possible: the first delivery after the experiment | -0.07, +0.18 | -0.06, +0.16 | +0.13 .. +0.25 | -0.07, +0.18 | 1.6 / 0.0 |
| ESOC orbit _00357: final, raw file (must equal the SPK) | possible | +0.00, +0.00 | +0.00, +0.00 | -0.00 .. +0.00 | +0.00, +0.00 | 0.0 / 0.0 |
| **two chains** | | | | | | |
| calibrator on the VEX-file station coordinates, spacecraft on ITRF2020 | speculative | +0.42, +0.62 | +0.37, +0.56 | +0.25 .. +1.17 | +0.00, +0.00 | 16.1 / 12.7 |
| calibrator on the VEX-file coordinates, spacecraft on glo.sit | speculative | +0.30, -2.55 | +0.27, -2.29 | -4.61 .. -1.15 | -0.11, -3.17 | 38.4 / 32.7 |
| the same with site-epoch-2000 in the spacecraft chain | speculative | -1.78, -1.55 | -1.60, -1.39 | -3.33 .. -0.45 | -2.20, -2.17 | 32.6 / 21.9 |
| eop-c04-08 in the calibrator chain only | speculative | +0.20, -0.05 | +0.18, -0.04 | -0.05 .. -0.05 | +0.00, +0.00 | 2.8 / 0.0 |
| eop-c04-05 in the calibrator chain only | speculative | -0.04, -0.03 | -0.03, -0.02 | -0.05 .. -0.00 | +0.00, +0.00 | 0.5 / 0.0 |
| ionex-igs in the calibrator chain only | speculative | -0.25, +2.04 | -0.23, +1.83 | +0.68 .. +3.57 | +0.00, +0.00 | 18.0 / 6.9 |
| tropo-vmf1 in the calibrator chain only | speculative | -0.30, +4.21 | -0.27, +3.78 | +2.73 .. +6.29 | +0.00, +0.00 | 53.2 / 39.8 |
| spacecraft delays longer by L_G = 6.97e-10 (TCG against TT) | speculative | +0.07, +0.25 | +0.06, +0.23 | +0.23 .. +0.28 | +0.07, +0.25 | 1.7 / 0.4 |
| **scenario** | | | | | | |
| G405: 12 relativity/EOP/station defects, DE405 throughout | speculative | -0.55, -0.11 | -0.49, -0.10 | -0.20 .. +0.05 | -2.91, -2.15 | 7.3 / 1.4 |
| Gmix: the same, spacecraft on DE405, Earth on DE421 | speculative | +0.17, -0.68 | +0.15, -0.61 | -0.77 .. -0.52 | -2.19, -2.71 | 5.2 / 1.4 |
| G421: the same, DE421 throughout | speculative | +0.21, -0.07 | +0.18, -0.07 | -0.16 .. +0.09 | -2.15, -2.11 | 3.2 / 1.4 |
| A405: G405 + pypride media (IGS maps, pierce point, no map rotation, VMF1) | speculative; +0.72 of it is the pierce-point term (2015 behaviour) | -0.14, +0.83 | -0.13, +0.74 | +0.42 .. +1.69 | -11.83, -19.85 | 7.0 / 3.2 |
| pypride as shipped: Config::legacy(), 33 defects, DE405, 14 C04 | no (2015 code) | +5.65, +9.54 | +5.07, +8.55 | +8.70 .. +11.09 | -4.51, -11.22 | 85.5 / 10.0 |

Not run: `lagrange-tables` (tabulated orbits only; 4.5e-5 m on this day's ESOC nodes), `dec-sign` (no source
with -1 deg < Dec < 0), `del-negate-phase` (the phase column is zero). The Doppler-only defects of the
registry are out of scope.

Reading the table:

- Rows marked "sensitivity" and "speculative" are not claims about 2012.
- The "two chains" rows show what happens if the calibrator was correlated with a different delay model than
  the one used for the spacecraft (for example a correlator model on the VEX-file station coordinates). Then
  nothing cancels and station coordinates alone give 0.7 to 2.6 mas, most of which is not position-like
  (12.7 of 16.1 ps and 32.7 of 38.4 ps remain after the fit). pypride's `glo.sit` (2005-2008 solutions) is
  1.5 to 8.9 cm from ITRF2020 at these stations in 2011 with every row at epoch 1997.0, the convention
  doppio-station uses and the one that reproduces these offsets (the 10 cm of the first version was Svetloe
  taken at 2000.0). The paper does not say how the calibrator was modelled. The computed combinations do not
  reproduce the published offset either.
- `eop-c04-14` is the final IERS 14 C04 file, which has UT1-UTC 140 us from 20 C04 on this day (+178, +140,
  +33 us on 03-27, 28, 29). In a common model that costs 0.02 mas. In one chain only it is (+1.38, +0.03) mas.
  It is not what pypride shipped: pypride's copy of 14 C04 (ends 2018-06-28) is -9.6 us from 20 C04 on this
  day. The first version of this report and the registry entry attributed the 140 us to pypride; the registry
  text in `crates/doppio/src/legacy.rs` has been corrected.
- The orbit prediction available on the observing day (`_00353`, made 2011-03-22) is (1.25, 2.31) km from the
  final orbit on the sky and drifts by 1.7 mas over the session. The published X near zero excludes that it
  was the a priori. The first delivery after the pass differs from the final one by (-0.07, +0.18) mas.

## The mixed-ephemeris hypothesis

Tested through the full delay model, array and estimator: with the spacecraft's barycentric position built
on DE405 and the Earth taken from DE421, the a priori is displaced by (-0.146, +0.817) mas relative to DE440,
drifting by 0.0035 mas over the session and with 0.00 ps left after the fit. Both referees reproduced it
without doppio ((-0.1455, +0.8173) and (-0.1455, +0.8171) mas).

Was such a mix in the 2011 processing? Not established.

- The paper says that ESOC provides the ephemerides of an ESA spacecraft (footnote to eq. 14). It does not
  say that ESOC supplied barycentric states.
- pypride's first commit (d6189a1, 2015-09-07) contains `esa_sc_eph_down`, which requests the state of VEX
  relative to the solar-system barycentre in TDB from an ESOC web service. Its file reader carries the comment
  "do what the matlab function load does", so it was ported from the Matlab code. ESOC built such states on
  DE405 (the ESA meta-kernel `VEX_OPS.TM` loads `DE405.BSP`).
- But in that commit, and in every later one before May 2016, the function is dead code: its only call
  sites are commented out. The live route adds Venus from the configured DE file to the Venus-centred ESOC
  file, which is self-consistent and cannot mix ephemerides. A docstring of 2016 says that the DE405 mismatch
  was handled "when ESOC used to provide raw orbits". So the history shows that the barycentric route was
  abandoned at an unknown date before September 2015; that it was the route of EM081c in 2011 is an inference
  from a commented-out relic.
- The Earth and the stations came from a local JPL file. In the commits of 2015-09-07 `ipy/inp.py` defaults
  to DE421 and `inp.cfg` (a later commit of the same day) to DE405. Which one VINT used in 2011 is not known.

Does it explain the offset? Not as published. The predicted measured-minus-a-priori offset is (+0.15, -0.82)
mas, south. With the reversed sign reading it would explain 61 % of dDec and leave (-0.20, -0.52) mas.

A side result on X, where the array resolves three times better: the published X (+0.06 mas) is matched to
0.09-0.12 mas by any a priori whose Earth came from DE421 (+0.15 mixed, +0.18 all DE421) and missed by
0.63 mas by an all-DE405 a priori (-0.58). This is weaker than the first version of this report said. The
argument assumes that the unexplained propagation term has no X component, and the experiment's own
sensitivity is +0.12 mas of X per cm of zenith delay: the 2.1 cm invoked for the declination offset adds
+0.26 mas, after which DE421, the mix and DE405 miss the published X by 0.38, 0.35 and 0.38 mas. X is read
by eye to about 0.1 mas, the truth is uncertain at 0.16 mas in RA (DE430 against DE440), an unapplied
ionosphere would move X by -0.76 mas, and the shipped `inp.cfg` default was DE405. The X argument does not
decide which ephemeris VINT used.

## The troposphere: plausible, not proven

With the sign as the paper presents it, the whole offset remains unexplained by a priori errors: +1.3 mas
north as published, and +1.4 to +2.0 mas north once the ephemeris and the other geometric terms of a
candidate 2012 model are removed (next section).

The paper's own suspicion is a differential propagation error between the spacecraft and the calibrator
1.86 deg below it. What supports it:

- Direction and sign. The north-south resolution of the array is three times worse than east-west and the
  northern stations look lowest, so an under-modelled troposphere moves the spacecraft north and little
  in X: (+0.12, +0.63) mas per cm of zenith delay at every station, (+0.07, +0.79) mas per cm at the stations
  below 21 deg. Both referees reproduced these two sensitivities with their own geometry.
- Size. The published offset needs 2.1 cm of zenith delay at every station, or 1.7 cm at the low stations.
- Time behaviour of the alternatives. Fig. 10 declines from +1.6 to +0.8 km and steps when stations leave.
  Ephemeris, orbit, calibrator and EOP terms are constant to 0.01-0.12 mas over the session and cannot do that.

What does not support it, or is missing:

- The 2.1 cm is what the offset requires, not something measured. It has to be a deficit of the same sign at
  all stations; errors of random sign give either sign of the offset.
- A constant common deficit does not reproduce the time pattern either: for the five windows of Fig. 9 it
  predicts +0.66, +0.65, +0.63, +0.47, +0.58 mas per cm against peaks of +1.81, +1.34, +0.99, +1.50,
  +0.60 mas (implied deficit 2.8, 2.1, 1.6, 3.2, 1.0 cm; correlation 0.07). The time behaviour is evidence
  against constant terms, not for this model.
- The two operational products of TU Wien for that day, VMF1_OP and VMF3_OP, differ by up to 1.8 cm in
  zenith wet delay at the eight stations, and swapping one for the other moves the position by (+0.03, +0.44)
  mas. But the differences have mixed signs, the 1.8 cm is Matera (26-38 deg elevation, little leverage),
  and at the low stations that carry the effect (On, Mh, Sv) the wet difference is 0.0-0.4 cm. Two
  present-day products differing says nothing direct about the error of the 2011 ECMWF ray tracing. A
  climatology (GPT3) moves the position by 3.9 mas, because the pressure at Metsahovi and Svetloe was about
  20 hPa below the climatology that day.
- "Not an a priori error" cannot exclude the error of the a priori orbit itself: the paper quotes 3 sigma of
  0.2-0.3 km across and 0.5-0.6 km along track, and the last two ESOC deliveries differ by 0.16 km in Y. That
  could carry a few tenths of a mas of the mean, not the hour-scale change. One further a priori candidate
  was tested by a referee and excluded: an orbit evaluated 0.95 s late reproduces Y and its decline (+1.49,
  +1.21, +0.95 km in the three segments) but predicts X = -0.8 km.
- An unmodelled ionosphere acts the other way, (-0.76, -1.17) mas, and the ionosphere with the group sign on
  phases gives (-1.52, -2.33) mas. Wrong 2-pi integers on the low stations (one cycle is 119 ps, the offset is
  40-60 ps on the north-south baselines) and errors of the ionosphere maps were not simulated, so
  "tropospheric" is not separated from other station-based phase errors.
- Everything depends on the sign of Fig. 10 inside the processing. With the sign reversed, the mixed
  ephemeris (-0.82) and an unapplied ionosphere (-1.17) would have the right sign.

So: a station-based propagation error is the candidate with enough leverage and the right sign. It is an
attribution by elimination and by sensitivity, and the elimination is incomplete. It is not checkable
without the 2011 phases, the ray-traced delays, or independent zenith delays for that day.

## What a re-analysis with doppio would predict

If the 2011 phases were reduced again against doppio's a priori, the offset would be the published one minus
the contribution o of whatever the 2012 model had wrong. G405, Gmix, G421 are the twelve relativity, EOP and
station defects that the paper does not exclude (`no-simultaneity`, `earth-shapiro`, `ut1-utc-interpolation`,
`nutation-iau2000a`, `no-ut1-libration`, `ocean-tides-iers2010`, `eop-c04-08`, `planet-centre-barycentre`,
`site-epoch-2000`, `pole-tide`, `otl-en-swap`, `thermal-sign`) with the three ephemeris variants. A405 adds
pypride's ionosphere handling and VMF1, which is not what the paper used for the troposphere.

| if the 2012 model was | its contribution o [mas] | re-analysis: published - o [mas] | [km] | with the sign of Fig. 10 reversed [mas] |
|---|---|---|---|---|
| the doppio model | +0.00, +0.00 | +0.06, +1.34 | +0.05, +1.20 | -0.06, -1.34 |
| DE405 throughout, nothing else | -0.58, -0.25 | +0.63, +1.59 | +0.57, +1.43 | +0.52, -1.09 |
| DE421 throughout, nothing else | +0.18, -0.21 | -0.12, +1.55 | -0.11, +1.39 | -0.24, -1.13 |
| spacecraft DE405, Earth DE421, nothing else | +0.15, -0.82 | -0.09, +2.16 | -0.08, +1.93 | -0.20, -0.52 |
| G405 | -0.55, -0.11 | +0.61, +1.45 | +0.54, +1.30 | +0.50, -1.22 |
| Gmix | +0.17, -0.68 | -0.12, +2.02 | -0.10, +1.81 | -0.23, -0.66 |
| G421 | +0.21, -0.07 | -0.15, +1.41 | -0.13, +1.27 | -0.26, -1.26 |
| A405 | -0.14, +0.83 | +0.20, +0.51 | +0.18, +0.46 | +0.09, -2.17 |
| pypride as shipped in 2015 (33 defects) | +5.65, +9.54 | -5.60, -8.20 | -5.02, -7.35 | -5.71, -10.88 |

What the table says: the geometric terms do not make the declination offset go away. Published minus o
stays between +1.4 and +2.0 mas (+1.3 to +1.8 km) for the geometric scenarios, and X moves to +0.6 mas only if
the 2012 a priori was all DE405. This is conditional arithmetic, not a forecast of what a re-analysis would
return. It assumes the scenario members (the Earth-term special case is unverified for 2012; `eop-c04-08` is
the final series; `site-epoch-2000` is in all G scenarios), DE440 as truth (0.1-0.2 mas), the sign of
Fig. 10 as presented, the by-eye +1.2 km, and that a re-analysis would see the same propagation error as the
2012 ray-traced model. The last is the weakest: doppio's own two site products differ by 0.44 mas in dDec
for this array and a climatology by 3.9 mas, so a re-analysis decides nothing below about 0.5 mas unless the
differential zenith delays are known to better than 1 cm. A405 is listed to show how far the media choices
alone can move the answer (+0.94 mas in dDec between G405 and A405); +0.72 of that is the pierce-point
term, which is behaviour of the 2015 Python code, so A405 is not a candidate for 2012.

Reprocessing with pypride as shipped would have moved the result by 5.6 and 8.2 mas: the double-counted
gravitational delay dominates and could not have gone unnoticed in Fig. 10.

## EM081a (2010-08-23) and EM081b (2010-09-20)

The data do not allow the same reconstruction: there is no VEX schedule for either run in the workspace, the
paper reports no position offsets for them (run a: Doppler only, run b: no results), and the ESOC kernels
for those months were not fetched. Only the ephemeris term can be given (Venus centre, geometric, relative
to DE440, same sign convention as above; the hour of run b is not stated in the paper and 12:00 is assumed):

| epoch (TDB) | Venus [au] | all DE405 | all DE421 | Venus DE405, Earth DE421 | Venus DE421, Earth DE405 |
|---|---|---|---|---|---|
| EM081a 2010-08-23T12:50 | 0.6570 | -1.06, +0.01 | +0.18, +0.20 | -0.50, -0.09 | -0.38, +0.30 |
| EM081b 2010-09-20T12:00 | 0.4445 | -1.28, +0.47 | +0.12, +0.13 | +0.10, +2.27 | -1.27, -1.68 |
| EM081c 2011-03-28T10:00 | 1.2367 | -0.58, -0.25 | +0.18, -0.21 | +0.15, -0.82 | -0.54, +0.35 |

A phase-referenced position from run b would separate the three ephemeris variants by more than 1 mas. These
are hypothetical offsets with nothing to compare against: the labels EM081a/b are an inference (the paper
names only EM081c), run a was Doppler only with three stations and run b had two stations and no published
result.

## What remains open

- The sign of Fig. 10 inside the processing chain. The paper presents measured minus nominal; its
  equations are not consistent in sign. Only the visibilities or the 2012 code can settle it.
- Which DE file VINT used in 2011, whether the spacecraft state came from the barycentric ESOC service or
  from the Venus-centred ESOC file, and which ESOC orbit version was the a priori. The mixed-ephemeris route
  is dead code in every surviving commit.
- Which delay model the calibrator was correlated with. If it was not the model used for the spacecraft,
  mas-level terms appear that this experiment can only bound.
- The troposphere of 2011-03-28 at the eight stations to better than 1 cm (GNSS zenith delays at the
  co-located receivers, ERA5 ray tracing). Without it neither the paper's suspicion nor a re-analysis can
  be confirmed. VMF1_OP and VMF3_OP disagree by far more at some other stations in the same files (12 cm
  of zenith wet delay at ARECIBO); which product is right was not investigated.
- The 2011 vintages of the EOP series (05 C04, 08 C04) and of the IGS ionosphere product were not tested;
  the rows use today's final files. Whether the stored 14 C04 file equals the IERS original was not checked.
- The true error of the final ESOC orbit is not bounded by comparing deliveries.
- Wrong 2-pi integers, ionosphere map errors and calibrator structure were not simulated.
- DE440 is taken as the truth. DE430 differs from it by (-0.16, -0.09) mas for Venus on this day (from an
  earlier notes file; no DE430 kernel in the store), DE442 by 0.01 mas.
- The first version read Fig. 10 by eye (about 0.1 km); the referees digitised it from pixels (mean Y
  +1.15 km against the +1.2 km used here). No point-by-point comparison with the per-scan series was made.
- pypride's handling of the geocentre in the Earth term was verified in its source. That the Matlab code of
  2012 did the same is an assumption; the +0.37 mas stands or falls with it.
- Not checked by a referee: the GPT3 row numerically (its sign and size are supported by the surface
  pressure of the day), the twelve legacy-defect rows below 0.01 mas, the second part of the pierce-point
  defect, and whether the ESOC web service offered barycentric states in 2011.

## Referee review

Two referees checked the 18 claims of the experiment on 2026-11-21. Referee I ("independent physics")
recomputed the ephemeris, orbit, troposphere, Earth-term, ionosphere, catalogue and two-chain rows with
SPICE, ERFA and numpy only, through an estimator written from scratch; more than twenty rows agree in sign
and to about 1 % in size. Referee P ("provenance") re-ran the example (the JSON came back byte-identical,
all four built-in checks passed), read the pypride history, the paper and the catalogue files, and
reproduced twelve rows to 0.001-0.03 mas with jplephem and a second estimator. The numbers and the sign
convention of the experiment stand; every open point is about attribution to the 2011 processing. Where
the verdicts differ, the weaker one is the one this report follows.

| claim | verdict I / P | independent number or reason |
|---|---|---|
| C1: spacecraft on DE405 with Earth on DE421 displaces the a priori by (-0.146, +0.817) mas, a pure shift | confirmed / confirmed | (-0.1455, +0.8173) and (-0.1455, +0.8171) mas at 10:00 TDB; dDec +0.8188 to +0.8153 over the session (drift 0.0035 mas); 5.7 ps before the fit, 0.0 after |
| C2: an analysis with that a priori reports (+0.15, -0.82) mas, opposite to the published (+0.06, +1.34) | confirmed / confirmed | o = (+0.1455, -0.8173); 61 %; reversed-sign remainder (-0.20, -0.52). Fig. 9 peaks from pixels +1.81, +1.34, +0.99, +1.50, +0.60 mas. Fig. 9 and Fig. 10 are one piece of evidence for the sign, not two |
| C3: the mixed-ephemeris code path existed | confirmed / weakened | every quoted fact checks, but `esa_sc_eph_down` is dead code in the first commit (call sites commented out) and no surviving commit before May 2016 has a reachable mixed path; the live route is self-consistent. Its use in 2011 is an inference |
| C4: DE405 throughout (-0.577, -0.251), DE421 throughout (+0.180, -0.212); every variant has dDec < 0 | confirmed / confirmed | (-0.5768, -0.2515), (+0.1797, -0.2120); +1.55 / +1.59 / +2.16 mas. With DE430 as truth about -0.12, -0.16, -0.73; an all-DE403 a priori also has dDec < 0 |
| C5: the published X is weak evidence for DE421 in 2011 | weakened / weakened | misses 0.09, 0.12, 0.63 mas as claimed; with the 2.1 cm troposphere term (+0.26 mas in X) they become 0.35, 0.38, 0.38. X is read to 0.11 mas, the truth is uncertain at 0.16 mas |
| C6: the double-counted gravitational delay gives (+5.78, +8.68) mas and was not in the 2012 processing | confirmed / confirmed | Sun only, own estimator: (+5.75, +8.67) mas, 82.8 / 10.2 ps. The history shows the term added under a commented-out copy without it. The exclusion rests on the paper's equations and on size |
| C7: Earth term dropped for the calibrator only gives (+0.098, +0.365) mas north | confirmed / confirmed | (+0.096, +0.364) and (+0.097, +0.364); the term spans 5.9-13.7 ps. Conditional on the 2012 code having pypride's special case |
| C8: EOP series in both chains change the offset by at most 0.02 mas; 14 C04 in one chain (+1.38, +0.03) | confirmed / weakened | 14 C04: both chains (+0.016, +0.025), one chain (+1.40, +0.01). The files are the final versions: pypride's 08 C04 of 2015-09-07 is +94.0 us from 20 C04 on this day (final: -21.9), pypride's 14 C04 copy -9.6 us (final: +139.8) |
| C9: calibrator at rfc_2011d (+0.086, -0.034); VEX-file position (+0.283, -0.070) | confirmed / confirmed | catalogue differences (+0.0862, -0.0348), (+0.2831, -0.0688), K (+0.0012, +0.1205), X/Ka (-0.2416, -0.1289) mas |
| C10: orbit prediction of 2011-03-22 gives (+1.39, -2.58) mas; first delivery after the pass (-0.07, +0.18) | confirmed / confirmed | own parser and Hermite interpolation: (+1.393, -2.582) and (+1.393, -2.585); (-0.067, +0.184); raw final file minus SPK 0.000 mas |
| C11: 1 cm of zenith delay gives (+0.12, +0.63) mas; 1 % of slant delay (+0.25, +1.39); VMF1 for VMF3 (+0.03, +0.44); GPT3 (-0.04, -3.91) | confirmed / confirmed | (+0.119, +0.627), scheduled array (+0.333, +1.037); 1 % (+0.245, +1.42) and (+0.248, +1.387); VMF1 from zenith delays alone (+0.02, +0.41); GPT3 from zenith delays alone (-0.04, -4.04) |
| C12: the offset corresponds to 2.1 cm (all stations) or 1.7 cm (low stations); VMF1 and VMF3 differ by 0.0-1.8 cm | confirmed / confirmed | 2.13 cm, 1.69 cm; 0.00-1.81 cm. The differences have mixed signs and are 0.0-0.4 cm at the low stations; a constant deficit does not follow Fig. 9 |
| C13: no ionosphere (-0.76, -1.17); group sign (-1.52, -2.33); pierce-point defect +387 ps at Yebes, (+0.48, +0.72) | confirmed / confirmed | own thin-shell model: (-0.753, -1.166) and (-0.762, -1.166); Yebes +388 ps. The Yebes effect is behaviour of the 2015 Python port, not a candidate for 2012 |
| C14: calibrator on VEX-file coordinates gives (+0.42, +0.62) or (+0.30, -2.55); glo.sit is 1.5-10.1 cm from ITRF2020 | weakened / weakened | offsets reproduced: (+0.416, +0.619), (+0.305, -2.553). The range is 1.5-8.9 cm with every row at 1997.0; 10.1 cm is Svetloe at 2000.0 |
| C15: a re-analysis would leave +1.41 to +2.02 mas in declination | weakened / weakened | arithmetic right: (+0.607, +1.451), (-0.116, +2.017), (-0.150, +1.412), A405 (+0.200, +0.509). Conditional on unverifiable scenario members; not a forecast |
| C16: the estimator recovers 1 mas to 1e-4 and twelve defects add up to 0.0001 mas | confirmed / confirmed | own estimators return (-1.000, 0.000) and (0.000, -1.000); JSON regenerated byte-identically; in-code tolerances are 2e-3 and 0.02 mas |
| C17: the offset is caused by differential troposphere (or other station-based) errors, not by an a priori error | weakened / weakened | sensitivities reproduced (+0.63 and +0.79 mas per cm); the elimination is incomplete (orbit error, 2-pi integers, ionosphere maps, sign of Fig. 10) and a constant deficit does not match the time pattern. Not checkable with the data at hand |
| C18: for EM081a/b only the ephemeris term can be given | confirmed / confirmed | (-0.4991, -0.0849) mas on 2010-08-23, (+0.1041, +2.2737) on 2010-09-20; the assumed hour of run b changes dDec by at most 0.06 mas |

Scripts of the referees are in the gitignored notes (`.notes/referee/v_em081-physics/`,
`.notes/referee/v_em081-provenance/`), not in the repository.

## Files

- `crates/doppio-validate/examples/em081c_offsets.rs`: the experiment.
- `docs/verification/em081c_offsets.json`: every row with per-scan series, per-station delay changes, the
  result for the array as scheduled, the scenario members, the re-analysis table.
- `crates/doppio-validate/tests/data/em081c/ORVV_{00353,00355,00357}.excerpt`: the blocks of the three raw
  ESOC orbit deliveries that cover 2011-03-28 (88-112 kB each), cut by `tools/oracle/em081c_esoc_orbits.py`
  from `ftp://ssols01.esac.esa.int/pub/data/ESOC/VEX/`.
- `crates/doppio-validate/Cargo.toml`: `doppio` added as a dev-dependency (the examples run the pipeline).
