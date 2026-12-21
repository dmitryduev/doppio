# gr035_doppler: Doppler of Mars Express against real data (GR035, 2013-12-28/29)

Experiment of Duev et al. 2016 (A&A 593, A34). Everything below was produced by
`DOPPIO_DATA=<store> cargo run -p doppio-validate --example gr035_doppler` (numbers in
`gr035_doppler.json`, same directory) and by `tools/oracle/gr035_uplink_stations.py`
(`gr035_uplink_stations.json`). All frequencies are X-band downlink, in mHz unless said otherwise;
O-C is observed minus computed.

This report was written by the author of the experiment and then checked by two referees, one with an
independent Doppler model that shares no code with doppio and one checking the provenance of the data and
of the claims. Every statement a referee weakened is corrected in place; the verdicts and the referees'
own numbers are in "Referee review" at the end. The table rows were re-read from the JSON after it was
regenerated on 2026-11-21 (a correction of doppio's axis-offset term moved seven values by 0.01 mHz),
and once more the same day after the GPT3 fallback lost its gradients where the site product has none:
the `tropo-vmf1` and all-defects rows moved by up to 0.02 mHz, nothing else. And again on 2026-12-11, after
the aberration of the uplink ray was corrected (see "Changes made to doppio"): the arc means moved by less
than 0.001 mHz, which carried four of the values printed here across a rounding boundary, by 0.01 each.

## Summary

* Differences between stations at the same reception second cancel the orbit and test the station side of
  the model. DSS-63 three-way minus New Norcia two-way: -0.14 mHz (5-minute means scatter by 0.54 mHz).
  Ur minus the closed-loop stations: +0.03 to +1.13 mHz. An independent implementation by a referee (own
  light-time solution, tides, troposphere, ionosphere and ODF reader; same input data) reproduces all 11
  arc means to 0.08 mHz and all 11 station differences to 0.07 mHz. That validates doppio's Doppler chain
  for this geometry, not its inputs.
* Absolute residuals are limited by the orbit. With the ESOC operational orbit the arc means are -10.7 to
  +1.9 mHz and the trends reach 32 mHz/h after a pericenter. With the ROB orbit the DSN two-way Doppler at
  DSS-63 is +1.05 and +1.09 mHz in the mean (sd 3.4 and 4.0 mHz at 1 s) over 3.6 and 3.1 h. That agreement
  is not an independent test of the absolute model: the ROB orbit is a fit (GINS, 6-day arcs, this arc
  starting 2013-12-28) to tracking data that very probably include these passes, so it compares doppio's
  Doppler model with the one the orbit was fitted with. The two orbits differ from each other by as much as
  the residuals.
* Ht carries a constant -4.1 mHz (sd 0.4 over four arcs), a fractional offset of +4.9e-13 of its frequency
  standard. The offset is real and of a normal size for a hydrogen maser. It is not explained: the first
  version of this report matched it to the VEX clock rate of Hh, the 26 m of the same observatory
  (-3.86 mHz), assuming one maser for both antennas, but the station's IVS annual report for 2013 says
  that they ran on different masers. The agreement of the two numbers is unexplained.
* Found and fixed in doppio: Doppler had no antenna axis-offset term (-1.6 to +1.1 mHz at Ht).
* PRIDE 1-s detections are instantaneous frequencies, not count means (0.91 ± 0.08 of the difference
  between the two is in the data; single station-arcs scatter from 0.75 to 1.28). At 1 s the difference is
  -0.5 to +0.3 mHz in an arc mean, up to 8 mHz after a pericenter; at 10 s it would be 100 times larger.
* Legacy defects. The Doppler noise the paper publishes (sd of 10-s averages within 2-minute scans:
  mean 2.5, median 2.2 mHz) comes out as mean 2.72 / median 2.52 (Ht) and 2.59 / 2.45 (Ur) and does not
  change when all defects are switched on: it measures the detections. What the defects do is shift stations against
  each other: all together they move the seven station differences by -4.6 to +4.2 mHz, the
  closed-loop pair from -0.14 to -4.73 mHz. Largest single ones: ionospheric Doppler with the group
  sign (to +5.0 mHz), point-mass Earth clocks (-0.9 to +2.7), glo.sit coordinates at epoch 2000 (Ht
  +-2.6), the misplaced Shapiro bracket (-1.80 everywhere), Mars barycenter for Mars center (+-1.6).
* The DSN-derived MaRS level-2 file is 1 s late: -5.8 Hz (sd 6.7 Hz) as written, the ODF statistics
  with the tags moved by -1 s. Its values equal the ODF observables one second earlier to 3 uHz.
* Uplink station coordinates: the adopted values are within 0.03-0.08 m of the catalog (DSS-63), 0.07 m
  (DSS-14) and 0.05 m (New Norcia), and the choice matters at 0.1-0.2 mHz here. How well they are known is
  less than the first version said: about 0.08 m for DSS-63, an estimate of about 0.1 m without a published
  accuracy for New Norcia.
* Not tested by these data: the ramped uplink. No usable observation falls on a ramp. Inside the two
  DSS-63 acquisition sweeps PRIDE has no detection of the carrier and the DSN delivered no two-way Doppler,
  so the data say nothing about the downlink during the sweeps.

## What was done

Observed sky frequencies, all at 1 s:

| data set | receiver | link | observations | reception UTC |
|---|---|---|---|---|
| Ht 3-way (PRIDE) | HART15M | three-way, PRIDE Fdets | 26103 | 12-28T22:57:02 .. 12-29T09:32:56 |
| Ur 3-way (PRIDE) | URUMQI | three-way, PRIDE Fdets | 10541 | 12-28T19:17:05 .. 12-29T05:28:28 |
| NNO 2-way (IFMS L2) | NWNORCIA | two-way, ESA IFMS (MaRS level 2) | 8443 | 12-29T01:20:45 .. 12-29T03:42:33 |
| DSS-63 2-way (ODF) | DSS63 | two-way, DSN ODF | 24091 | 12-29T03:48:20 .. 12-29T11:24:17 |
| DSS-63 3-way (ODF) | DSS63 | three-way (uplink New Norcia), DSN ODF | 8125 | 12-29T01:30:06 .. 12-29T03:45:34 |
| DSS-63 2-way (MaRS L2, tags as written) | DSS63 | two-way, MaRS level 2 made from the ODF | 13008 | 12-29T03:48:21 .. 12-29T07:25:08 |
| DSS-63 2-way (MaRS L2, tags - 1 s) | DSS63 | the same file, tags moved 1 s earlier | 13008 | 12-29T03:48:20 .. 12-29T07:25:07 |

Computed: `Context::doppler` of the pipeline crate with its defaults (ITRF2020 stations with solid
tide, pole tide and ocean loading; IERS 20 C04; DE440 with the Mars center from mar099s; VMF3 site
troposphere, CODE ionosphere maps with the phase sign; antenna axis offset), the ESOC operational
orbit (`ORMM_T19_131201000000_01033.BSP`), the uplink history of the legacy table `ramp.mex`
(its DSS-63 rows equal the ramp group of the ODF to the last digit of an f64;
the transmitter of the ODF three-way records is station id 74, taken as New Norcia), turnaround
880/749. Closed-loop data are predicted as means over the 1-s count; PRIDE detections as
instantaneous frequencies at their time tag (shown by the data, see "What the detections are").
The same computation was repeated with the ROB orbit (`MEX_ROB_130101_131231_001.BSP`), with each
Doppler-relevant legacy defect of `doppio::legacy::DEFECTS`, with all of them, and with a few model
switches. Variants use the observations of every 5th second; the reference, the ROB orbit, the
instantaneous/averaged runs, `single-f64-jd` and the all-defects run use every observation.

Bookkeeping that the data forced on the uplink table (transmit UTC):

* `ramp.mex` lists DSS63 for 00:33:05-00:45:32. Those are idle-exciter records; nobody transmitted.
* New Norcia's second pass is listed from 00:45:32, but the first two-way IFMS sample is received
  at 01:20:45.5, i.e. the transponder locked at about 00:57:35.
* During both acquisition sweeps of DSS-63 (03:21:27-03:25:03 and 07:52:30-07:56:18) PRIDE has no
  detection of the carrier. The Fdets entries inside the sweep windows have a signal-to-noise ratio of
  4.4-4.7 in the median (about 15000 in lock) and a noise column of about 100 Hz: a tracker with one phase
  polynomial per scan and a 20 Hz output band cannot follow a triangle of +-587 Hz/s. Their O-C against
  the ramp prediction runs over
  -51..+37 kHz (Ht 3-way, DSS-63 sweep 1, 214 entries),
  +12..+77 kHz (Ht 3-way, DSS-63 sweep 2, 205 entries),
  -10..+5 kHz (Ur 3-way, DSS-63 sweep 1, 98 entries),
  which mirrors the sweep only because the computed value contains the ramp and the "observed" one is a
  tracker without a signal. The DSN delivered no two-way Doppler during either sweep (first records 7-8 s
  after each sweep ends, which rather suggests that the transponder was locked by then). Whether the
  downlink was coherent with the tabulated ramps cannot be told from these data. No usable observation of
  this experiment falls on a ramp, so the ramp integration of doppio is NOT exercised by real data here.
* `ramp.mex` hands the uplink to DSS-63 at 03:21:27, but DSS-63 still receives New-Norcia-coherent
  three-way Doppler until 03:45:34.5 (transmit about 03:22:24).
* DSS-63 dropped the uplink at about 07:01:50, before the retune recorded at 07:04:00 (found by the
  io crate from the Doppler rate; here the two-way residuals leave the 5-sigma band from 07:24:29
  reception).

Four coherent arcs remain: New Norcia pass 1 (transmit 12-28 17:56:28 - 00:33:05), New Norcia pass 2
(00:57:36 - 03:21:27), DSS-63 pass 1 (03:25:03 - 07:01:50), DSS-63 pass 2 (07:56:18 - 11:02:25).
A PRIDE scan has one phase polynomial; a scan that contains a change of the downlink is unusable as
a whole (Hz to kHz residuals) and is dropped. Outliers are observations more than 0.5 Hz from the
median of their arc or more than 5 robust sigma from their 2-minute median.

| data set | observations | no coherent uplink | in broken scans | outliers | used |
|---|---|---|---|---|---|
| Ht 3-way (PRIDE) | 26103 | 683 | 2362 | 158 | 22900 |
| Ur 3-way (PRIDE) | 10541 | 213 | 13 | 129 | 10186 |
| NNO 2-way (IFMS L2) | 8443 | 4 | 0 | 33 | 8406 |
| DSS-63 2-way (ODF) | 24091 | 10 | 0 | 91 | 23990 |
| DSS-63 3-way (ODF) | 8125 | 59 | 0 | 41 | 8025 |

## Uplink station coordinates

The doppio catalog has New Norcia and DSS-14 only as pypride `glo.sit` rows. Agency values, brought
to ITRF2020 at 2013-12-29 (`tools/oracle/gr035_uplink_stations.py`):

| station | X m | Y m | Z m | source | how well known |
|---|---|---|---|---|---|
| DSS63 | 4849092.428 | -360180.164 | 4115109.365 | DSN 810-005 module 301 Rev. P, Table 2, tied locally to ITRF2020 | about 0.08 m (the catalog is 0.031 m away, the 810-005 value rotated to ITRF2020 0.076 m) |
| DSS14 | -2353621.574 | -4641341.430 | 3677052.264 | DSN 810-005 module 301 Rev. P, Table 2 | 0.03-0.07 m (sibling antennas scatter 0.031 m; glo.sit row 0.074 m away) |
| NWNORCIA | -2414067.594 | 4907869.487 | -3270604.725 | JPL IOM 343R-05-013 (Folkner 2006) via NAIF nondsn_itrf93_070218.bsp | about 0.1 m, an estimate (no published accuracy; the alternatives within 0.05-0.11 m share one JPL lineage) |

* DSN 810-005 module 301 Rev. P gives ITRF93 coordinates at 2003.0 (3 cm per coordinate when measured,
  "as much as 0.1 m" today). Checked on the eight DSN antennas that are also in ITRF2020-u2024: the
  table is ITRF93 in orientation only. As given it is 71 mm rms (3D) from ITRF2020, with the
  rotation part of the ITRF2020->ITRF93 transformation 43 mm, with the full 14 parameters
  69 mm. DSS-63 and DSS-14 were therefore tied locally to the ITRF2020 antennas of their own
  complex (DSS-56, DSS-65A; DSS-13, -15, -26). (The transformation parameters are from memory, the
  ITRF site was down; the check above is what supports them, and a referee's own recollection of the
  published table agrees.) "ITRF93 in orientation only" rests on three antennas (DSS-26, -45, -36: 10-18 mm
  after the rotation alone against 60-92 mm otherwise); DSS-43 prefers the full transformation and two
  antennas are indifferent. It does not matter for Doppler (below 0.1 mHz).
* The adopted DSS-63 value is therefore a local tie, not the agency's absolute position. The 810-005
  position of DSS-63 rotated to ITRF2020 is 0.076 m from it and would change the DSS-63 two-way arc means
  by -0.04 and +0.20 mHz.
* DSS-63: the doppio catalog value (RFC 2026c VLBI solution aligned to ITRF2020) is
  0.031 m from the agency value.
* New Norcia: JPL IOM 343R-05-013 (Folkner 2006) via NAIF `nondsn_itrf93_070218.bsp`, ITRF93 at 2003.0
  with velocity, rotated to ITRF2020. The pypride row with its velocity is 0.045 m away;
  the same row without velocity 0.92 m; the public ESA kernel `ESTRACK_V07.BSP`
  ("draft position information") is 3.8 m away, almost all of it in longitude, and must
  not be used for Doppler. The 0.045 m is not an independent agreement: the pypride row comes from a JPL
  table of 2008, the same lineage. The one independent source is the ESA kernel, 3.8 m away. The only
  independent constraint is these data: the closed-loop pair (2 mHz per meter on the New Norcia downlink
  leg) bounds the error to a few decimeters.
* Effect on this experiment of using the catalog instead of the adopted coordinates: at most
  0.10 mHz in any arc (0.20 mHz for the 810-005 position of DSS-63). The uplink coordinates are not what
  limits the residuals.

## Observed minus computed per station and arc

| data set | uplink arc | reception UTC | n | ESOC orbit: mean | sd | trend mHz/h | ROB orbit: mean | sd | trend mHz/h | troposphere | ionosphere | axis offset | elevation rx / tx deg |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Ht 3-way (PRIDE) | NNO pass 1 | 22:57-00:25 | 4137 | -9.38 | 9.07 | -2.49 | -8.67 | 9.15 | -3.59 | +42.2 | -0.21 | -0.91 | 9-29 / 53-61 |
| Ht 3-way (PRIDE) | NNO pass 2 | 01:36-03:33 | 6088 | -10.73 | 13.16 | +17.28 | -6.29 | 8.21 | -2.57 | -14.4 | +1.36 | -1.64 | 44-64 / 17-41 |
| Ht 3-way (PRIDE) | DSS-63 pass 1 | 03:56-07:24 | 9630 | -6.55 | 6.20 | -3.51 | -3.10 | 5.24 | +0.34 | +0.7 | +0.38 | +1.12 | 40-66 / 32-47 |
| Ht 3-way (PRIDE) | DSS-63 pass 2 | 08:36-09:32 | 3045 | +1.89 | 10.83 | -32.18 | -0.65 | 5.58 | -3.85 | -51.0 | +1.68 | +0.83 | 11-24 / 33-41 |
| Ur 3-way (PRIDE) | NNO pass 1 | 19:17-00:25 | 5749 | +0.75 | 9.98 | -4.01 | -0.87 | 9.96 | -3.29 | +17.7 | +0.02 | +0.00 | 8-44 / 32-61 |
| Ur 3-way (PRIDE) | NNO pass 2 | 01:21-03:43 | 2521 | -6.21 | 13.98 | +9.31 | -0.79 | 10.00 | -4.86 | -21.3 | +1.60 | -0.00 | 26-42 / 15-44 |
| Ur 3-way (PRIDE) | DSS-63 pass 1 | 03:51-05:28 | 1916 | +1.49 | 6.49 | -4.77 | +1.59 | 6.11 | -1.77 | -34.9 | +0.37 | -0.00 | 8-25 / 31-43 |
| NNO 2-way (IFMS L2) | NNO pass 2 | 01:20-03:42 | 8406 | -5.63 | 13.35 | +9.65 | -0.63 | 9.67 | -5.17 | -47.3 | +2.47 | -0.00 | 10-40 / 15-44 |
| DSS-63 2-way (ODF) | DSS-63 pass 1 | 03:48-07:24 | 12909 | -2.66 | 4.66 | -3.27 | +1.05 | 3.36 | +0.62 | +4.5 | -0.10 | -0.00 | 34-47 / 31-47 |
| DSS-63 2-way (ODF) | DSS-63 pass 2 | 08:19-11:24 | 11081 | +0.80 | 7.50 | -4.08 | +1.09 | 4.00 | -1.75 | -34.4 | +0.84 | -0.00 | 10-40 / 15-43 |
| DSS-63 3-way (ODF) | NNO pass 2 | 01:30-03:44 | 8025 | -6.69 | 11.93 | +14.53 | -1.87 | 7.46 | -3.35 | +7.7 | +1.28 | -0.00 | 10-33 / 15-42 |

sd is that of the 1-s values over the arc (noise plus slow structure); the three term columns are the
arc means of what the model applies (both legs). Reading:

* The absolute level is set by the orbit. The two orbit solutions predict frequencies that differ by
  up to 5.4 mHz in the arc mean and by 15.8 mHz (sd) within the arc after a pericenter, which
  is as large as the residuals themselves. With the ROB orbit the DSN two-way residuals are
  +1.05 mHz (sd 3.36) and +1.09 mHz (sd 4.00) in the two DSS-63 passes; with the ESOC orbit
  -2.66 (sd 4.66, trend -3.27 mHz/h) in the first. The ROB orbit is a fit to tracking data (kernel
  comments: GINS, successive 6-day arcs, this one starting 2013-12-28 00:00; drag from a model because
  tracking at pericenter is missing) that very probably include these DSS-63 passes, so this agreement
  compares doppio's Doppler model with the one the orbit was fitted with; it is not an independent test
  of the absolute level. The +1.1 mHz that remains in both passes with the ROB orbit is not explained
  (see open issues). The sd values depend on the outlier rule (5.3 instead of 3.4 mHz with a per-block
  robust sigma); the means do not.
* Residuals of tens of mHz occur only in the first 1-1.5 h after a pericenter (New Norcia pass 2 and
  the start of DSS-63 pass 2) and are common to all receivers; they change sign between the two
  orbit solutions. They are orbit error, not a station or bookkeeping effect: the differences
  between stations over the same minutes are flat (next table).
* Ur at the start of pass 1 (19:17-20:15, rising from 8 to 20 deg): 5-minute medians of +5.8 to +13.0 mHz
  with the ESOC orbit and +1.3 to +18.8 with ROB, against -9.2 to +1.4 and -9.6 to +0.5 after 22 h (bins of
  at least 60 detections). No second receiver observed then, so orbit and low-elevation troposphere
  cannot be separated there.

## Differences between stations

Residuals of two data sets at the same reception second. The spacecraft orbit and (same uplink) the
up leg cancel, so these test the station side of the model: coordinates, Earth rotation, tides,
media, clocks, time tags.

| pair | uplink arc | reception UTC | n | mean | sd (1 s) | sd of 5-min means | trend mHz/h | tags of the first late by ms |
|---|---|---|---|---|---|---|---|---|
| DSS-63 3-way (ODF) - NNO 2-way (IFMS L2) | NNO pass 2 | 01:30-03:42 | 7820 | -0.14 | 6.22 | 0.54 | +0.01 ± 0.11 | +0.005 ± 0.004 |
| Ht 3-way (PRIDE) - DSS-63 2-way (ODF) | DSS-63 pass 1 | 03:56-07:24 | 9600 | -4.06 | 4.63 | 1.47 | -0.07 ± 0.05 | -0.018 ± 0.019 |
| Ht 3-way (PRIDE) - DSS-63 2-way (ODF) | DSS-63 pass 2 | 08:36-09:32 | 3039 | -4.82 | 5.55 | 1.15 | -3.01 ± 0.35 | -0.002 ± 0.010 |
| Ht 3-way (PRIDE) - DSS-63 3-way (ODF) | NNO pass 2 | 01:36-03:33 | 6070 | -3.66 | 6.14 | 1.02 | -0.14 ± 0.14 | +0.033 ± 0.005 |
| Ht 3-way (PRIDE) - NNO 2-way (IFMS L2) | NNO pass 2 | 01:36-03:33 | 5981 | -3.75 | 8.03 | 1.17 | -0.07 ± 0.18 | +0.031 ± 0.007 |
| Ht 3-way (PRIDE) - Ur 3-way (PRIDE) | DSS-63 pass 1 | 03:56-05:28 | 1799 | -4.91 | 7.08 | 3.24 | +2.72 ± 0.35 | -6.831 ± 2.285 |
| Ht 3-way (PRIDE) - Ur 3-way (PRIDE) | NNO pass 1 | 22:57-00:25 | 1479 | -3.85 | 10.95 | 2.73 | +0.96 ± 0.67 | -0.207 ± 0.201 |
| Ht 3-way (PRIDE) - Ur 3-way (PRIDE) | NNO pass 2 | 01:36-03:22 | 2062 | -4.32 | 8.70 | 2.99 | +0.73 ± 0.37 | +0.009 ± 0.013 |
| Ur 3-way (PRIDE) - DSS-63 2-way (ODF) | DSS-63 pass 1 | 03:51-05:28 | 1887 | +1.13 | 6.35 | 2.27 | -2.73 ± 0.29 | +3.852 ± 1.432 |
| Ur 3-way (PRIDE) - DSS-63 3-way (ODF) | NNO pass 2 | 01:36-03:43 | 2256 | +0.39 | 7.27 | 2.87 | -0.81 ± 0.25 | +0.009 ± 0.009 |
| Ur 3-way (PRIDE) - NNO 2-way (IFMS L2) | NNO pass 2 | 01:21-03:42 | 2364 | +0.03 | 8.63 | 2.86 | +0.14 ± 0.27 | +0.022 ± 0.004 |

(The tag column is a joint fit of a linear trend and a time shift; it has no weight where the
frequency rate hardly changes, as in the Ur rows of DSS-63 pass 1.)

* Closed loop against closed loop: DSS-63 three-way (uplink New Norcia) minus New Norcia two-way is
  -0.14 mHz over 2.2 h, with 5-minute means scattering by 0.54 mHz and no trend
  (+0.01 ± 0.11 mHz/h), while New Norcia sets from 44 to 15 deg and DSS-63 rises from 10 to 33 deg
  (modeled troposphere terms from -167 to -12 mHz in the two-way set and from -49 to +84 mHz in the
  three-way set). The station side of the model is good to a few tenths of a mHz. Taken at face
  value, the frequency standards of New Norcia and DSS-63 differ by 2e-14.
* Ur agrees with the closed-loop stations to +0.03 and +0.39 mHz above 26 deg elevation, and to
  +1.13 mHz with a trend of -2.7 mHz/h while it sets from 25 to 8 deg.
* Ht is offset by a constant: -3.75, -3.66, -4.06, -4.82 mHz against the closed-loop
  stations and -3.85, -4.32, -4.91 against Ur, in four arcs with two different uplink stations,
  rising and setting (the most negative values are the low-elevation arcs, which carry a drift, so
  "constant" holds to about 1 mHz peak to peak). A constant of -4.1 mHz is a fractional frequency offset
  of +4.9e-13 of the station standard, a normal size for a hydrogen maser. Ht is not in the VEX file.
  Hh, the 26 m of the same observatory, has a `$CLOCK` rate of 4.58e-7 in the file, read as usec/s
  (+4.58e-13; the file gives no unit), which corresponds to -3.86 mHz; with that rate applied to Ht the
  differences become -0.09, -0.14, -1.12 and -0.56 mHz (every-5-s sampling). That is arithmetic, not an
  explanation. The IVS annual report of the station for 2013 (Nickola et al., "HartRAO Network Station",
  IVS 2013 Annual Report) says that the 26 m ran on the iMaser 72 and the 15 m on the EFOS-28, and that
  the 15-m maser was offset in frequency in dual 26-m/15-m experiments. So in 2013 Ht and Hh were on
  different masers and the Hh rate is not a prediction for Ht. Why -4.1 mHz is so close to -3.86 mHz is
  not known (coincidence, or a configuration during GR035 that differs from the reported one).
* Axis offset. The 15 m at Hartebeesthoek has a 1.49 m axis offset; doppio's Doppler had no such term
  (fixed, see below). Without it the same Ht differences are -5.38, -2.94, -4.00, -4.73 mHz (they span 2.4
  instead of 1.1 mHz) and Ht minus DSS-63 drifts by +0.59 ± 0.05 mHz/h through the transit of DSS-63 pass 1;
  with the term the drift is -0.07 ± 0.05 mHz/h.
* Time tags. Where the fit has weight (error below 0.03 ms), PRIDE tags are late against the
  closed-loop tags by +0.033 ± 0.005 ms at most (small, but 5-6 sigma, not zero); ODF against IFMS
  +0.005 ± 0.004 ms. Against the orbit, the apparent tag offsets of the closed-loop sets are -0.29 to
  +0.49 ms with the ESOC orbit and -0.08 to +0.05 ms with ROB. The ends of these ranges are not robust:
  the per-set number is a regression of O-C on df/dt without a trend term, and in DSS-63 pass 1 df/dt
  rises monotonically, so a linear residual trend maps into "lateness" (a joint fit by a referee gives
  -0.14 ± 0.05 ms instead of +0.49 for the ESOC orbit there; with ROB the result is between -0.20 and
  +0.27 ms depending on the fit, and the formal ± 0.004 ms means little). What stands: the tags of ODF and
  IFMS are mid-count UTC and those of Fdets are at mid-window, mutually consistent to 0.03 ms (an
  end-of-count tag would show as 500 ms). The Ur clock offset of the VEX file (1.000006 s) is NOT in the
  Ur time tags.

## What the detections are: instantaneous or count mean

With every data set predicted as a 1-s mean, the difference between a PRIDE set and a closed-loop
set must contain the curvature term (instantaneous minus mean, -(T^2/24) f'') once if the detection
is an instantaneous frequency and not at all if it is a mean. Joint fit with a trend and a tag shift:

| pair | uplink arc | n | fraction of the curvature term | sd of that term mHz | tags late ms |
|---|---|---|---|---|---|
| DSS-63 3-way (ODF) - NNO 2-way (IFMS L2) | NNO pass 2 | 7820 | -0.05 ± 0.04 | 2.19 | +0.002 ± 0.004 |
| Ht 3-way (PRIDE) - DSS-63 2-way (ODF) | DSS-63 pass 2 | 3039 | +1.08 ± 0.08 | 1.96 | +0.007 ± 0.014 |
| Ht 3-way (PRIDE) - DSS-63 3-way (ODF) | NNO pass 2 | 6070 | +0.75 ± 0.05 | 1.44 | +0.034 ± 0.005 |
| Ht 3-way (PRIDE) - NNO 2-way (IFMS L2) | NNO pass 2 | 5981 | +0.85 ± 0.07 | 1.44 | +0.031 ± 0.007 |
| Ur 3-way (PRIDE) - DSS-63 3-way (ODF) | NNO pass 2 | 2256 | +1.06 ± 0.09 | 1.69 | +0.010 ± 0.009 |
| Ur 3-way (PRIDE) - NNO 2-way (IFMS L2) | NNO pass 2 | 2364 | +1.13 ± 0.10 | 2.37 | +0.026 ± 0.005 |

The two closed-loop products are of the same kind (fraction 0). The PRIDE detections carry
0.91 ± 0.08 of the term (weighted mean of 5 pairs, error scaled by their scatter, chi2 21):
they are instantaneous frequencies at the time tag (the phase polynomial of the scan evaluated at
mid-window), not means over the second. The reference therefore predicts them with `count = None`.
A count mean (fraction 0) is excluded by more than 9 sigma in every pair. How close the fraction is to 1
is less certain than ± 0.08: the five pairs come from three PRIDE station-arcs, single pairs sit 3-4 sigma
from 1 (Ht in New Norcia pass 2: 0.75-0.85 in both implementations), and the low-elevation pair is model
dependent (1.08 here, 1.28 or 0.92 in the referee's model). "Instantaneous" is established to about
± 25 %.

Size of the difference, instantaneous minus count-averaged prediction at the same epoch (relativistic
part, every 20th used observation):

| data set | uplink arc | count s | mean | sd | largest |
|---|---|---|---|---|---|
| Ht 3-way (PRIDE) | NNO pass 1 | 1 | -0.17 | 0.10 | 0.4 |
| Ht 3-way (PRIDE) | NNO pass 2 | 1 | -0.37 | 1.45 | 6.6 |
| Ht 3-way (PRIDE) | DSS-63 pass 1 | 1 | -0.09 | 0.09 | 0.4 |
| Ht 3-way (PRIDE) | DSS-63 pass 2 | 1 | -0.54 | 1.99 | 6.4 |
| Ht 3-way (PRIDE) | NNO pass 1 | 10 | -17.08 | 9.61 | 40.6 |
| Ht 3-way (PRIDE) | NNO pass 2 | 10 | -36.84 | 144.66 | 655.0 |
| Ht 3-way (PRIDE) | DSS-63 pass 1 | 10 | -9.26 | 8.99 | 40.9 |
| Ht 3-way (PRIDE) | DSS-63 pass 2 | 10 | -53.46 | 198.85 | 644.7 |
| DSS-63 2-way (ODF) | DSS-63 pass 1 | 1 | -0.09 | 0.08 | 0.4 |
| DSS-63 2-way (ODF) | DSS-63 pass 2 | 1 | +0.26 | 2.26 | 8.2 |
| DSS-63 2-way (ODF) | DSS-63 pass 1 | 10 | -9.17 | 7.97 | 39.3 |
| DSS-63 2-way (ODF) | DSS-63 pass 2 | 10 | +26.30 | 225.80 | 818.2 |

At 1 s it is a few tenths of a mHz on the outer orbit and up to 6-8 mHz in the hour after a
pericenter: arc means from -0.54 to +0.26 mHz over the sets of the table. At the 10 s of the paper it is
100 times larger (arc means from -53.5 to +26.3 mHz, up to 0.8 Hz). A 60-s count gives 0.3-1.9 Hz in the
mean (in the JSON). Whether the paper's 10-s detections were instantaneous or means is not known.

## The DSN-derived MaRS level-2 file

`m63odfxl02_dpx_133630348_00.tab` against the same model (ESOC orbit, DSS-63 pass 1, 12879 rows):

| time tags | mean | sd | apparent tag lateness ms |
|---|---|---|---|
| as written | -5816.0 | 6723.0 | +1000.356 ± 0.004 |
| moved 1 s earlier | -2.60 | 4.68 | +0.491 ± 0.004 |
| the raw ODF | -2.66 | 4.66 | +0.493 ± 0.004 |

Confirmed with the orbit model: the tags of the level-2 product are 1 s late. As written the file is
-5.8 Hz (sd 6.7 Hz) from the prediction; with the tags moved by exactly -1 s it reproduces the
ODF statistics. The fitted lateness is 1000.36 ms against 0.49 ms for the ODF, i.e. 999.86 ms: the
0.14 ms short of 1000 is the second-order term of a 1-s shift in a linear fit, not a finding.

Both referees confirmed it without doppio: the level-2 values equal the raw ODF observables at the ODF
tag one second earlier to 3 uHz on 12820 common records (at equal tags they differ by 6.9 Hz rms). The
file is internally consistent: its own prediction column agrees with its observed column at the tags as
written (+35 to +46 mHz, no dependence on df/dt), and its ephemeris-time column matches its UTC column.
So what is 1 s late is the time label, common to observation and prediction; a user of the residual
column of that file would not notice. The ESA IFMS level-2 files of New Norcia do not have the shift.
Its cause is not established, and only this one pass was examined.

<a id="orbit-and-mars-centre"></a>
## Orbit and Mars center

Change of O-C against the reference, arc mean (sd within the arc):

| variant | Ht 3-way, NNO pass 1 | Ht 3-way, NNO pass 2 | Ht 3-way, DSS-63 pass 1 | Ht 3-way, DSS-63 pass 2 | Ur 3-way, NNO pass 1 | Ur 3-way, NNO pass 2 | Ur 3-way, DSS-63 pass 1 | NNO 2-way, NNO pass 2 | DSS-63 2-way, DSS-63 pass 1 | DSS-63 2-way, DSS-63 pass 2 | DSS-63 3-way, NNO pass 2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| ROB orbit | +0.71 (0.83) | +4.44 (15.52) | +3.44 (4.11) | -2.54 (8.42) | -1.61 (2.98) | +5.42 (15.82) | +0.10 (1.47) | +5.00 (15.42) | +3.71 (4.22) | +0.29 (5.96) | +4.82 (15.59) |
| ESOC orbit on the Mars-system barycenter | -0.30 (0.61) | -1.03 (0.63) | +1.34 (0.58) | -1.59 (0.05) | +0.60 (0.88) | -1.11 (0.69) | +1.48 (0.42) | -1.04 (0.70) | +1.28 (0.56) | -0.99 (0.68) | -0.97 (0.71) |
| ROB orbit on the Mars-system barycenter | +0.41 (1.27) | +3.41 (15.14) | +4.79 (3.83) | -4.13 (8.39) | -1.01 (2.60) | +4.30 (15.45) | +1.58 (1.87) | +3.96 (15.02) | +4.99 (3.98) | -0.70 (6.03) | +3.86 (15.17) |

* ESOC against ROB: -2.5 to +5.4 mHz in the arc mean, up to 15.8 mHz (sd) within the arcs that follow
  a pericenter. The ROB orbit lowers the sd of the two-way residuals from 4.66 to 3.36 and from 7.50 to
  4.00 mHz at DSS-63 and from 13.35 to 9.67 mHz at New Norcia. Differences between stations do not
  change (within 0.15 mHz).
* Mars center against Mars-system barycenter (the legacy defect `planet-centre-barycentre`): -1.6 to
  +1.5 mHz in the arc mean, 0.05-0.9 mHz within an arc, the same for both orbits. The data cannot
  say which convention the orbit products were built with: on the barycenter the two-way sd changes
  from 3.36 to 3.37 and from 4.00 to 3.76 mHz (ROB), from 4.66 to 4.91 and from 7.50 to 7.35
  (ESOC), which is no preference.

## Legacy defects

Change of O-C when one defect of the registry is switched on, arc mean (sd within the arc). Defects
whose largest effect is below 0.05 mHz in every arc are listed after the table.

| variant | Ht 3-way, NNO pass 1 | Ht 3-way, NNO pass 2 | Ht 3-way, DSS-63 pass 1 | Ht 3-way, DSS-63 pass 2 | Ur 3-way, NNO pass 1 | Ur 3-way, NNO pass 2 | Ur 3-way, DSS-63 pass 1 | NNO 2-way, NNO pass 2 | DSS-63 2-way, DSS-63 pass 1 | DSS-63 2-way, DSS-63 pass 2 | DSS-63 3-way, NNO pass 2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| shapiro-rate-bracket | -1.80 (0.00) | -1.80 (0.00) | -1.80 (0.00) | -1.79 (0.00) | -1.80 (0.00) | -1.80 (0.00) | -1.80 (0.00) | -1.80 (0.00) | -1.80 (0.00) | -1.79 (0.00) | -1.80 (0.00) |
| point-mass-earth-clock | +1.77 (0.00) | +1.77 (0.00) | +2.68 (0.00) | +2.68 (0.00) | -0.34 (0.00) | -0.34 (0.00) | +0.57 (0.00) | -0.00 (0.00) | -0.00 (0.00) | -0.00 (0.00) | -0.91 (0.00) |
| receiver-velocity | +0.10 (0.00) | +0.05 (0.02) | -0.04 (0.03) | -0.11 (0.00) | +0.05 (0.03) | -0.05 (0.01) | -0.08 (0.01) | -0.10 (0.01) | +0.02 (0.02) | -0.07 (0.01) | +0.08 (0.01) |
| frozen-eop-rate | -0.10 (0.02) | +0.06 (0.04) | +0.01 (0.09) | +0.32 (0.01) | -0.13 (0.11) | +0.19 (0.04) | +0.05 (0.03) | +0.27 (0.04) | -0.09 (0.08) | +0.25 (0.04) | +0.01 (0.03) |
| single-f64-jd | -0.00 (0.18) | +0.01 (0.65) | +0.00 (0.11) | -0.00 (0.91) | -0.00 (0.15) | +0.01 (0.67) | +0.00 (0.03) | -0.00 (0.45) | +0.00 (0.08) | +0.00 (0.40) | +0.00 (0.46) |
| planet-centre-barycentre | -0.30 (0.61) | -1.03 (0.63) | +1.34 (0.58) | -1.59 (0.05) | +0.61 (0.88) | -1.11 (0.69) | +1.48 (0.42) | -1.04 (0.70) | +1.28 (0.56) | -0.99 (0.68) | -0.97 (0.71) |
| ephemeris-de421 | +0.01 (0.58) | -1.01 (0.67) | +1.59 (0.55) | -1.62 (0.07) | +0.79 (0.89) | -1.07 (0.71) | +1.66 (0.45) | -1.00 (0.73) | +1.53 (0.54) | -0.93 (0.73) | -0.94 (0.75) |
| ephemeris-de405 | -0.74 (0.69) | -0.61 (0.47) | +1.09 (0.68) | -1.00 (0.07) | +0.53 (0.94) | -0.75 (0.66) | +1.42 (0.33) | -0.67 (0.66) | +1.03 (0.66) | -0.70 (0.54) | -0.57 (0.57) |
| site-epoch-2000 | +2.62 (0.05) | +1.61 (0.32) | -0.60 (0.66) | -2.43 (0.08) | -0.21 (0.04) | -0.17 (0.03) | -0.36 (0.03) | +0.08 (0.03) | -0.42 (0.06) | +0.02 (0.11) | -0.20 (0.01) |
| frozen-tide-rate | +0.59 (0.03) | +0.57 (0.05) | +0.64 (0.06) | +0.22 (0.03) | +0.46 (0.22) | +0.26 (0.12) | -0.01 (0.03) | +0.23 (0.15) | +0.15 (0.19) | +0.20 (0.11) | +0.01 (0.08) |
| iono-pierce-point | +0.04 (0.62) | -0.02 (0.22) | +0.12 (0.09) | +0.42 (0.13) | -0.03 (0.09) | -0.11 (0.13) | +0.29 (0.12) | -0.16 (0.19) | +0.38 (0.15) | +0.53 (0.15) | +0.36 (0.19) |
| iono-group-sign-for-phase | -0.42 (0.18) | +2.73 (1.24) | +0.76 (0.51) | +3.35 (0.08) | +0.03 (0.84) | +3.19 (0.79) | +0.75 (0.19) | +4.95 (1.45) | -0.19 (0.46) | +1.67 (0.38) | +2.57 (1.01) |
| iono-no-map-rotation | -0.15 (0.10) | -0.04 (0.26) | -0.05 (0.11) | +0.02 (0.14) | -0.04 (0.11) | +0.07 (0.10) | -0.10 (0.10) | +0.02 (0.06) | -0.10 (0.14) | +0.08 (0.23) | +0.00 (0.08) |
| ionex-igs | +0.02 (0.14) | -0.02 (0.11) | -0.03 (0.03) | -0.09 (0.03) | +0.02 (0.04) | -0.05 (0.06) | -0.04 (0.05) | -0.02 (0.10) | -0.03 (0.04) | -0.07 (0.09) | +0.01 (0.05) |
| tropo-vmf1 | +0.10 (0.10) | +0.08 (0.04) | +0.00 (0.01) | -0.14 (0.06) | -0.02 (0.01) | +0.07 (0.06) | -0.06 (0.07) | +0.22 (0.18) | +0.02 (0.01) | -0.04 (0.04) | +0.17 (0.05) |
| all legacy defects, instantaneous | +1.81 (0.69) | +4.59 (1.49) | +2.58 (0.72) | +0.76 (0.96) | -1.41 (1.18) | +0.74 (1.59) | +0.27 (0.50) | +3.07 (3.99) | -1.63 (0.50) | -1.27 (2.60) | -0.87 (2.99) |

Below 0.05 mHz everywhere: `ut1-utc-interpolation`, `nutation-iau2000a`, `no-ut1-libration`, `ocean-tides-iers2010`, `eop-c04-08`, `eop-c04-14`, `lagrange-tables`, `pole-tide`, `otl-en-swap`, `ramp-first-match`.
Not run: `eop-c04-05` (the series ends 2012-01-03). `lagrange-tables` applies to tabulated orbits
only and `ramp-first-match` only at row boundaries of the uplink table, which the arcs exclude.
`ephemeris-de421` and `ephemeris-de405` include the barycenter convention (NAIF's de421.bsp and
de405.bsp carry a zero Mars-center offset); the ephemeris itself is the difference to the
`planet-centre-barycentre` row, at most 0.3 mHz (DE421) and 0.6 mHz (DE405) in an arc
mean. The last row also predicts every set instantaneously, as pypride did.

Station differences (mean, mHz) under the variants that move them by more than 0.3 mHz:

| variant | DSS-63 3-way - NNO 2-way, NNO pass 2 | Ht 3-way - NNO 2-way, NNO pass 2 | Ur 3-way - NNO 2-way, NNO pass 2 | Ht 3-way - DSS-63 2-way, DSS-63 pass 1 | Ur 3-way - DSS-63 2-way, DSS-63 pass 1 | Ht 3-way - DSS-63 2-way, DSS-63 pass 2 | Ht 3-way - Ur 3-way, NNO pass 1 |
|---|---|---|---|---|---|---|---|
| reference, every observation | -0.14 | -3.75 | +0.03 | -4.06 | +1.13 | -4.82 | -3.85 |
| reference, every 5 s | -0.15 | -3.94 | -0.15 | -4.00 | +1.27 | -4.98 | -4.08 |
| without the axis-offset term | -0.14 | -5.38 | +0.03 | -2.94 | +1.13 | -4.00 | -4.73 |
| instantaneous prediction for every data set | -0.15 | -4.10 | +0.30 | -4.15 | +1.09 | -5.38 | -3.85 |
| 1-s count means for every data set | -0.14 | -4.10 | +0.30 | -4.15 | +1.08 | -5.38 | -3.84 |
| VEX clock rates (Ur; Hh's for Ht) | -0.15 | -0.09 | +0.19 | -0.14 | +1.60 | -1.12 | -0.56 |
| station clocks as proper time (J2 geopotential) | +0.41 | -2.88 | +1.49 | -3.50 | +2.34 | -4.48 | -4.66 |
| troposphere from GPT3 only | -0.47 | -4.00 | -0.27 | -4.07 | +1.25 | -6.57 | -2.75 |
| no solid tide, pole tide, ocean loading | +0.07 | -3.29 | +0.29 | -3.74 | +1.35 | -5.47 | -4.32 |
| point-mass-earth-clock | -1.06 | -2.17 | -0.48 | -1.32 | +1.84 | -2.30 | -1.97 |
| site-epoch-2000 | -0.43 | -2.41 | -0.39 | -4.18 | +1.38 | -7.33 | -1.22 |
| frozen-tide-rate | -0.35 | -3.58 | -0.13 | -3.51 | +1.27 | -5.06 | -4.18 |
| iono-pierce-point | +0.36 | -3.83 | -0.10 | -4.25 | +1.15 | -5.02 | -3.94 |
| iono-group-sign-for-phase | -2.71 | -6.31 | -1.75 | -3.02 | +2.55 | -2.86 | -5.42 |
| all legacy defects, instantaneous | -4.73 | -3.15 | -2.18 | +0.15 | +3.35 | -2.94 | -0.56 |

What this says about the published residuals:

* The 2 mHz level. The paper's statistic (sd of 10-s averages within 2-minute scans; mean 2.5, median
  2.2, mode 1.7 mHz over 26 stations) is reproduced by the detections whatever the model:

| run | Ht: 2-min blocks, mean, median | Ur | NNO two-way (IFMS) | DSS-63 two-way (ODF) |
|---|---|---|---|---|
| 1-s count means for every data set | 196, 2.73, 2.53 | 67, 2.59, 2.45 | 69, 2.87, 2.28 | 200, 1.47, 1.31 |
| ESOC orbit on the Mars-system barycenter | 196, 2.73, 2.52 | 67, 2.59, 2.44 | 69, 2.87, 2.28 | 200, 1.47, 1.31 |
| ROB orbit | 196, 2.74, 2.47 | 67, 2.60, 2.46 | 69, 2.80, 1.97 | 200, 1.47, 1.25 |
| ROB orbit on the Mars-system barycenter | 196, 2.74, 2.47 | 67, 2.60, 2.46 | 69, 2.80, 1.97 | 200, 1.47, 1.25 |
| all legacy defects, instantaneous | 196, 2.73, 2.51 | 67, 2.59, 2.44 | 69, 2.89, 2.31 | 200, 1.47, 1.30 |
| instantaneous prediction for every data set | 196, 2.72, 2.52 | 67, 2.59, 2.45 | 69, 2.89, 2.35 | 200, 1.47, 1.30 |
| reference (ESOC orbit) | 196, 2.72, 2.52 | 67, 2.59, 2.45 | 69, 2.87, 2.28 | 200, 1.47, 1.31 |
| single-f64-jd | 196, 2.73, 2.52 | 67, 2.60, 2.46 | 69, 2.87, 2.27 | 200, 1.47, 1.31 |

  All defects together change it by at most 0.03 mHz, and so does `single-f64-jd`, the only defect
  that adds noise from second to second (up to 0.9 mHz at 1 s). The statistic removes every offset
  and slow term, so it measures the detections (15-m and 25-m dishes: 2.5 mHz; DSS-63: 1.3 mHz), not
  the model. Only the orbit matters slightly, through the curvature it leaves within 2 minutes after
  a pericenter (New Norcia median 2.28 with ESOC, 1.97 with ROB). A referee obtained the same block counts
  and values within 0.1 mHz from a prediction without any media. Limits of the identification with the
  paper: these are 10-s averages of 1-s detections on a fixed 2-minute grid, not the paper's 10-s
  detections per scan (Ht observed in scans of about 17 minutes); and for Ur about 1.8 mHz (in quadrature)
  of the 2.6 mHz is slow content within a scan that PRIDE's own per-scan polynomial absorbs (1.78 / 1.64
  mHz against it), so "detection noise" is slightly too strong for Ur.
* Station-dependent offsets. These are what the defects produce. In order of size:
  `iono-group-sign-for-phase` (up to +5.0 mHz in an arc, 0.1-1.5 mHz of shape; it moves the closed-loop
  pair by -2.6 mHz), `point-mass-earth-clock` (-0.9 to +2.7 mHz, constant per station pair, zero
  two-way), `site-epoch-2000` (Ht: +2.6 to -2.4 mHz over the day, the 1.6 m error of its `glo.sit`
  row; others below 0.45), `shapiro-rate-bracket` (-1.80 mHz on every link, invisible in differences),
  `planet-centre-barycentre` and the DE405/DE421 switches (+-1.6 mHz per arc, common to all stations),
  `frozen-tide-rate` (0 to +0.64), `iono-pierce-point` (to 0.5), `frozen-eop-rate` (to 0.3),
  `tropo-vmf1` (to 0.2), `receiver-velocity` (to 0.1).
* All together, the legacy model moves the arc means by -1.6 to +4.6 mHz and adds 0.5-4.0 mHz of
  structure within an arc. This is doppio's legacy configuration, not a replay of pypride: it ends on the
  14 C04 series (published after the paper; below 0.02 mHz here), and under `tropo-vmf1` New Norcia falls
  back to GPT3 where pypride used the gridded VMF1 (none above about 0.2 mHz). The closed-loop pair, which needs no assumption about a maser, goes from
  -0.14 to -4.73 mHz; the seven differences of the table have an rms of 2.9 mHz under the legacy
  model and 3.2 mHz under the reference (all of it the Ht constant). (The 0.8 mHz of the first version,
  with VEX clock rates, gave Ht the rate of Hh, which the station's own report contradicts; with the Ur
  rate alone the rms stays at 3.3 mHz.) The Ht offset is constant across arcs to 0.42 mHz (population sd
  of four values) under the reference and
  varies by 1.4 mHz under the legacy model, where it nearly vanishes in two arcs (+0.15, -0.56) by
  compensation of the clock model, the coordinate error and the ionospheric sign.
* Does not matter for Doppler here (below 0.05 mHz): the EOP series and interpolation, nutation model,
  UT1 libration, sub-daily EOP model, pole tide, ocean-loading east/north swap, IGS instead of CODE maps
  (0.1), VMF1 instead of VMF3 (0.2).
* The paper's remark that geocentric frequencies of all stations agree to better than 1 mHz cannot be
  tested with two stations and no reduction to the geocenter. Under the legacy model Ht and Ur agree
  to -0.56 mHz in New Norcia pass 1, by compensation of defects; under the correct model they differ by
  -3.85 mHz, the frequency offset of the Ht standard.

## Other model choices

Change of O-C, arc mean (sd):

| variant | Ht 3-way, NNO pass 1 | Ht 3-way, NNO pass 2 | Ht 3-way, DSS-63 pass 1 | Ht 3-way, DSS-63 pass 2 | Ur 3-way, NNO pass 1 | Ur 3-way, NNO pass 2 | Ur 3-way, DSS-63 pass 1 | NNO 2-way, NNO pass 2 | DSS-63 2-way, DSS-63 pass 1 | DSS-63 2-way, DSS-63 pass 2 | DSS-63 3-way, NNO pass 2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| uplink stations at the doppio catalog coordinates | -0.03 (0.01) | +0.04 (0.01) | -0.05 (0.01) | -0.06 (0.00) | -0.06 (0.02) | +0.03 (0.01) | -0.04 (0.01) | +0.08 (0.03) | -0.10 (0.02) | -0.10 (0.02) | +0.02 (0.00) |
| VEX clock rates (Ur; Hh's for Ht) | +3.86 (0.00) | +3.86 (0.00) | +3.86 (0.00) | +3.86 (0.00) | +0.33 (0.00) | +0.33 (0.00) | +0.33 (0.00) | +0.00 (0.00) | +0.00 (0.00) | +0.00 (0.00) | +0.00 (0.00) |
| station clocks as proper time (J2 geopotential) | +1.06 (0.00) | +1.06 (0.00) | +0.50 (0.00) | +0.50 (0.00) | +1.63 (0.00) | +1.63 (0.00) | +1.07 (0.00) | +0.00 (0.00) | -0.00 (0.00) | +0.00 (0.00) | +0.56 (0.00) |
| solar plasma (Leblanc) | +0.01 (0.00) | +0.00 (0.00) | +0.00 (0.00) | +0.01 (0.00) | +0.00 (0.00) | +0.00 (0.00) | +0.00 (0.00) | +0.00 (0.00) | +0.00 (0.00) | +0.00 (0.00) | +0.00 (0.00) |
| troposphere from GPT3 only | +1.21 (0.93) | +0.14 (0.02) | -0.11 (0.05) | -1.57 (0.71) | -0.06 (0.05) | +0.06 (0.05) | -0.08 (0.01) | +0.21 (0.16) | -0.04 (0.02) | +0.10 (0.11) | -0.10 (0.17) |
| no solid tide, pole tide, ocean loading | +0.23 (0.08) | +0.07 (0.06) | +0.37 (0.16) | -0.24 (0.01) | +0.29 (0.19) | -0.10 (0.12) | +0.03 (0.04) | -0.55 (0.16) | +0.12 (0.18) | +0.20 (0.06) | -0.36 (0.11) |

* Station clocks as ideal proper-time clocks instead of TT: Ur (2 km above the geoid) would move by
  +1.1 to +1.6 mHz and its agreement with the closed-loop stations would be lost
  (+1.49 and +2.34 mHz instead of -0.15 and +1.27). The data favor the default (station standards
  realize TT, with their measured rate offset on top), but modestly: one station, about 2.5-3 sigma on the
  one pair that discriminates (the second is the low-elevation arc with a -2.7 mHz/h drift), and the test
  cannot separate proper time from TT plus a maser offset without a measured rate. The better argument is
  the VEX rate of Ur itself (4e-14, where g h/c^2 would be 2.2e-13), if that rate is absolute.
* Troposphere from the GPT3 climatology instead of the VMF3 site product: up to 1.6 mHz in an arc
  mean for Ht below 30 deg elevation, 0.2 mHz elsewhere. That is the order of what the troposphere
  can hide in the low-elevation trends.
* Tides and loading: 0.6 mHz at most. Solar plasma (steady model, 87 deg elongation): 0.01 mHz.

## Changes made to doppio

* Bug, fixed: Doppler had no antenna axis-offset term (`crates/doppio/src/observe.rs`). `LegTerms` has
  a new field `axis_offset` (shift of the received frequency, -f d/dt of the axis-offset delay along
  the track), it is part of `LegTerms::total()` and of `Doppler::frequency`, and the Doppler table has
  two more columns at the end (`axis_offset_down`, `axis_offset_up`). Size on these data: -1.6 to
  +1.1 mHz in the arc mean at Ht. Regression test `axis_offset_enters_doppler` in
  `crates/doppio/tests/offline.rs` (closed form for an azimuth-elevation mount).
* Documentation corrected in `Context::doppler` and `doppio_model::doppler`: PRIDE detections are
  instantaneous frequencies, not count means.
* After the first version of this report the axis-offset delay itself was corrected (it is now evaluated
  at the vacuum elevation; found by the comparison with Calc, see `calc_end_to_end.md`). The Doppler term
  follows it. The effect on these data is at most 0.01 mHz, and the tables above are from the JSON as
  regenerated after that correction.
* Bug, fixed after an external review: the ray of the up leg was aberrated with the sign of a received
  ray, which put the uplink direction off by twice the aberration (`leg_terms` in
  `crates/doppio/src/observe.rs`). An outgoing ray along n is `aberrate(n, -v)` in the frame of the station.
  The uplink azimuth and elevation move, and with them the troposphere, ionosphere and axis-offset terms of
  the up leg; vacuum and the down leg are untouched. The error grows with the angle between the ray and the
  velocity of the station, up to 41 arcsec at a right angle. On these data Mars lay about 3 degrees from the
  apex of the Earth's motion: 2.2 arcsec in the uplink direction (New Norcia, 02:00 UTC, elevation 36.5 deg)
  and 0.0001 to 0.0007 mHz in the arc means. Regression test in `experiment_to_products` of
  `crates/doppio/tests/offline.rs` (the up-leg photon boosted into the frame of the transmitter).

## Open

* The +1.1 mHz of the DSN two-way residuals with the ROB orbit is unexplained. It appears in a referee's
  implementation that shares no code with doppio (+1.03 and +1.11 mHz), so it is not a coding error of
  doppio; it can still be a shared input or model choice. Not the troposphere or ionosphere (they change
  sign over a pass), not the Mars center (+1.3 and -1.0 mHz in the two passes), and the planetary ephemeris
  is disfavored by the rows of this report (DE421 and DE405 differ from the barycenter row by at most
  0.3 mHz there, not by a common shift). Since the orbit was fitted to tracking that very probably includes
  these passes, the offset is a difference between two Doppler models and can sit on either side. The
  equality of the two passes may be chance: the other closed-loop arcs with ROB are at -0.6 and -1.9 mHz.
* Ht: a constant -4.1 mHz (population sd 0.4 over four arcs), i.e. +4.9e-13. Its cause is not established;
  the Hh maser is ruled out by the station's 2013 report. A station log would settle it.
* Low elevations: Ht minus DSS-63 drifts by -3.0 mHz/h while Ht sets from 24 to 11 deg, Ur minus DSS-63 by
  -2.7 mHz/h from 25 to 8 deg, about 4 % of the change of the modeled tropospheric term of the PRIDE set
  over the same time (not like for like: that term is both legs of one set, the drift is in a difference).
  Rising Ht (9-29 deg) shows no such drift against Ur (+1.0 ± 0.7 mHz/h). That the drift is tropospheric
  is not tested (the VMF3 site files carry no gradients; a horizontal gradient of 2-4 mm would do it, a
  zenith-delay error of that size at Ur is not credible).
* Ramped uplink: not tested by these data (no usable observation on a ramp). It remains covered by
  the synthetic tests only.
* The flyby itself (reception about 07:20) is inside DSS-63 pass 1; the last 30 s before loss of lock
  are rejected as outliers. No attempt was made to separate the Phobos signal from orbit error.
* The paper's remark that geocentric frequencies of all stations agree to better than 1 mHz could not be
  tested: two PRIDE stations, no reduction to the geocenter, and 1-s detections instead of the paper's.
* Thermal and gravitational antenna deformation rates are not in Doppler (estimate, not measured:
  below 0.02 mHz).
* The ITRF2020->ITRF93 parameters used for New Norcia are from memory; replace them with the
  published table when the ITRF site is reachable (effect on New Norcia below 0.1 m, 0.2 mHz).
* DSS-14 coordinates were derived but not used: no data set of this experiment has DSS-14 as
  transmitter before 11:25 reception, where the ODF two-way of DSS-63 ends.
* `ramp.mex` is wrong at three places for 2013-12-29 (idle DSS-63 rows, New Norcia listed 12 minutes before
  lock, the handover to DSS-63 about a minute early). The example corrects them with hard-coded arcs; the
  pipeline's experiment-level Doppler would predict through them.
* Not checked by a referee: the 0.031 m and 0.074 m catalog distances, the minor defects
  (`iono-pierce-point`, `frozen-eop-rate`, `receiver-velocity`, the ten below 0.05 mHz), and the combined
  all-defects run other than by additivity. One referee could not re-run the example and checked the JSON
  against independent calculations instead.

## Referee review

Two referees checked the 24 claims of the experiment on 2026-11-21. Referee I ("independent physics")
wrote a Doppler model without doppio code (SPICE and ERFA geometry, own light-time solution with analytic
derivative, TT station clocks, solar Shapiro rate, solid tide, VMF3 site coefficients, CODE maps with the
phase sign, own reader of the DSN ODF) and reproduced all 11 arc means of the reference run to 0.08 mHz
and all 11 station differences to 0.07 mHz at full rate. Referee P ("provenance") checked the data
products, the pypride history, the kernel comments and the station record, with a SPICE-only vacuum model
that reproduces doppio's residuals without media within -0.56 to +0.70 mHz. Where the verdicts differ, the
weaker one is the one this report follows.

| claim | verdict P / I | independent number or reason |
|---|---|---|
| C1: ROB orbit: DSS-63 two-way +1.05 and +1.09 mHz; ESOC: -2.65 and +0.80 (-2.66 in the JSON regenerated on 2026-12-11, after the aberration of the uplink ray was corrected) | confirmed / confirmed | I: ESOC -2.62 (sd 4.68) and +0.85 (sd 7.51); ROB +1.03 (sd 3.44) and +1.11 (sd 3.96). P: the ROB orbit very probably contains these passes, so this is doppio's model against GINS's, not an independent absolute test |
| C2: ESOC orbit: arc means -10.73 to +1.89 mHz, trends to +17.28 and -32.18 mHz/h | confirmed / confirmed | I: -10.71 to +1.97 mHz (largest difference 0.08), trends +17.06 and -31.76 mHz/h |
| C3: ROB for ESOC changes arc means by -2.54 to +5.42 mHz, station differences by at most 0.15 | confirmed / confirmed | -2.31 to +5.42 mHz; sd within an arc up to 15.81; station differences at most 0.16 mHz |
| C4: DSS-63 three-way minus New Norcia two-way: -0.14 mHz, 5-min scatter 0.54, trend +0.01 ± 0.11 mHz/h | confirmed / confirmed | I: -0.09 mHz, 0.54, -0.01 ± 0.11. With no ionosphere the pair would be about -1.3 mHz, with the group sign -2.5: the data want the phase sign. P (crude troposphere): -0.43 mHz |
| C5: Ht is offset by -3.75, -3.66, -4.06, -4.82 (closed loop) and -3.85, -4.32, -4.91 (Ur); mean -4.1, sd 0.4 | confirmed / confirmed | I: -3.68, -3.64, -4.10, -4.77; -3.82, -4.25, -4.93; mean -4.09, population sd 0.42 (sample sd 0.48) |
| C6: the VEX clock rate of Hh applied to Ht reduces the differences to -0.09 .. -1.12 mHz | weakened / weakened | arithmetic right (-3.857 mHz). The assumption is contradicted by the station's IVS 2013 report (different masers); the unit of the VEX rate and whether it is absolute are not stated in the file |
| C7: Ur agrees with the closed-loop stations to +0.03 and +0.39 mHz above 26 deg; +1.13 with -2.73 mHz/h while setting | confirmed / confirmed | I: +0.07, +0.37, +1.13 with -2.61 ± 0.29 mHz/h. The formal error of the first two means is about 0.5 mHz |
| C8: the axis-offset term doppio lacked is -1.64 to +1.12 mHz at Ht | confirmed / confirmed | closed form: -0.91, -1.65, +1.13, +0.83 mHz; trend +0.60 mHz/h without the term, -0.06 with it. pypride had the term; the omission was doppio's own |
| C9: PRIDE 1-s detections are instantaneous: fraction 0.91 ± 0.08, control -0.05 ± 0.04 | confirmed / confirmed | P: 0.93, 0.83, 1.13, 1.06, 1.04, control -0.07. I: weighted mean 0.96 ± 0.10 (ESOC), 0.90 ± 0.09 (ROB). Three station-arcs, not five; established to about ± 25 % |
| C10: instantaneous minus averaged is -0.09 to -0.54 mHz at 1 s, -9.3 to -53.5 at 10 s | weakened / confirmed | numbers right to 0.01-0.02 mHz; the quoted ranges are those of Ht only. Over all sets: -0.54 to +0.26 at 1 s, -53.5 to +26.3 at 10 s |
| C11: the DSN-derived MaRS level-2 file is 1 s late | confirmed / confirmed | level-2 values equal the ODF one second earlier to 3 uHz on 12820 records; own orbit model: -5.9 Hz as written, mHz with -1 s. The file is internally consistent, so the shift is in the labels |
| C12: ODF, IFMS and Fdets tags are mid-count UTC and consistent; against the ROB orbit -0.08 to +0.05 ms | weakened / confirmed | mutual consistency confirmed (0.000 ± 0.004 ms; PRIDE +0.008 to +0.035 ms). The per-set numbers against the orbit come from a fit without a trend term and are degenerate with a trend in DSS-63 pass 1 |
| C13: the paper's noise statistic is 2.72 / 2.52 (Ht) and 2.59 / 2.45 (Ur) and does not change with the defects | confirmed / confirmed | with a vacuum prediction: Ht 2.82 / 2.56, Ur 2.68 / 2.53; I: Ht 2.75 / 2.5, Ur 2.63 / 2.51. Against PRIDE's own polynomial Ur is 1.78 / 1.64 |
| C14: single defects change arc means by the amounts of the table | confirmed / confirmed | six defects re-derived without doppio to 0.05 mHz: Shapiro bracket -1.80; point-mass clock +1.77, +2.68, -0.34, +0.57, -0.91; group sign = 2 x ionosphere; glo.sit at Ht +2.61 .. -2.38; barycenter -1.54 .. +1.47; frozen tide rate |
| C15: all defects together move arc means by -1.63 to +4.59 mHz and the closed-loop pair to -4.72 (-4.73 in the JSON regenerated on 2026-11-21, after the GPT3 fallback under `tropo-vmf1` lost its gradients) | confirmed / confirmed | recomputed from the JSON; additivity with independently verified single terms: about -4.5 against -4.58 |
| C16: rms of the seven differences 2.9 (legacy), 3.2 (reference), 0.8 (VEX clock rates) | weakened / confirmed | arithmetic 2.86, 3.16, 0.78. The 0.8 gives Ht the Hh rate (see C6); with the Ur rate alone 3.3. Samplings are mixed; sd values are population sd |
| C17: Mars barycenter for Mars center changes arc means by -1.59 to +1.48 mHz; no preference in the data | confirmed / confirmed | +1.28, -0.99, -1.03 (SPICE); -1.54 to +1.47 (I) |
| C18: adopted coordinates differ from the catalog by 0.031, 0.074, 0.045 m; at most 0.10 mHz | confirmed / weakened | the DSS-63 value is a local tie; the 810-005 position rotated to ITRF2020 is 0.076 m away and moves one arc by 0.20 mHz. The New Norcia agreement is within one JPL lineage |
| C19: the DSN 810-005 table is ITRF93 in orientation only (70.7 / 43.4 / 69.2 mm) | confirmed / weakened | reproduced (I, seven antennas: 74.6 / 42.4 / 65.9 mm). The inference rests on three antennas |
| C20: New Norcia is known to about 0.1 m | weakened / weakened | the alternatives (0.045-0.113 m) are one lineage; the independent ESA value is 3.84 m away; the data bound the error to a few decimeters. An estimate |
| C21: during the DSS-63 sweeps the downlink is not coherent with the ramps | weakened / weakened | SNR inside the sweeps 4.4-4.7 in the median against about 15000 in lock: PRIDE has no detection there. Coherence is undetermined; that nothing tests the ramp integration stands |
| C22: the data favor TT for the station clocks | weakened / weakened | shifts exact (Ur +1.63 and +1.07 mHz); one station, 2.5-3 sigma |
| C23: low-elevation drifts are about 4 % of the modeled tropospheric term | weakened / confirmed | slopes reproduced (-2.73 ± 0.36, -2.61 ± 0.29, +0.92 ± 0.67 mHz/h); the percentage compares unlike quantities; the cause is not tested |
| C24: the +1.1 mHz with the ROB orbit comes from the orbit solution, not from doppio | not checkable / weakened | it appears in an implementation without doppio code (+1.03, +1.11), so it is not a doppio coding error; attribution to the orbit is untested and the ephemeris candidate is disfavored |

Scripts of the referees are in the gitignored notes (`.notes/referee/v_doppler-physics/`,
`.notes/referee/v_doppler-provenance/`), not in the repository.
