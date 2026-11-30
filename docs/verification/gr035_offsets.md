# gr035_offsets: the ~1 mas sky offset of Mars Express in Duev et al. 2016

Experiment GR035, 2013-12-28/29 (Mars Express Phobos fly-by). Fig. 14 of Duev et al. 2016 (A&A 593, A34)
shows the phase-referenced position of MEX displaced from its a priori position by about 1 mas; the paper
leaves the offset unexplained. This experiment asks whether it was a bug in pypride, an old planetary
ephemeris, something else, or undecidable.

Reproduce (18 s, offline): `DOPPIO_DATA=<store> DOPPIO_OFFLINE=1 cargo run -p doppio-validate --example gr035_offsets`.
Numbers: `docs/verification/gr035_offsets.json`. Code: `crates/doppio-validate/examples/gr035_offsets.rs`.

This report was written by the author of the experiment and then checked by two referees, one
re-deriving the physics without doppio and one checking the provenance in the pypride history and
in the paper. Every statement a referee weakened is corrected in place; the verdicts and the
referees' own numbers are in "Referee review" at the end. The table rows were re-read from the JSON
after it was regenerated on 2026-11-21 (a correction of doppio's axis-offset term changed a few
last digits, none by more than 0.001 mas or 0.1 ps).

## Short answer

No delay-model defect that survives in pypride's code explains the offset, and nothing here is a
record of what was run in 2014-2016. Two a priori inputs and the sum of pypride's smaller
differences, none of them tunable, add up to the published offset to 0.2 mas, but only under
assumptions about the original correlation that are not recorded anywhere:

| | dRA cos Dec [mas] | dDec [mas] |
|---|---|---|
| published, 01:00-14:30 UTC (digitized Fig. 14, 109 / 120 points) | -0.50 | -1.16 |
| Mars from DE405 instead of DE440 (DE405 is inferred, not recorded) | -0.66 | -0.53 |
| calibrator J1232-0224 at the pypride catalogue position (rfc_2013c) instead of ICRF3 | +0.06 | -0.35 |
| everything else pypride did differently (stations, EOP, tides, troposphere, Earth term) | +0.05 | -0.07 |
| predicted in total (`scenario-fukushima-de405/no-iono-sign`), ionosphere assumed harmless | -0.56 | -0.95 |
| published minus predicted, point by point | +0.06 | -0.19 |
| the same remainder if the correlator model had no ionosphere | +0.25 | -0.21 |
| the same remainder with pypride's default, the ionospheric delay at the group sign | +0.44 | -0.24 |
| the first remainder with RFC 2026c instead of ICRF3 as the true calibrator position | -0.11 | -0.12 |

What the 0.2 mas rests on:

- **The ionosphere did no harm in the original correlation.** This is an assumption made after
  looking at the figure. pypride's defaults (`do_ion_calc = True`, delay type `group`, no phase
  correction) put the ionospheric delay into the correlator model at the group sign, which leaves
  (+0.44, -0.24) mas, 0.50 mas in all; a model without ionosphere leaves (+0.25, -0.21). The code of
  the time had switches for both alternatives (`-ipc`, `-nid`). Which was used is not recorded.
- **DE405.** Inferred from the `inp.cfg` default of 2015-09-07 to 2016-06-28 and from the fit, not
  recorded: the paper does not name the ephemeris. With DE421 the same budget leaves
  (-0.81, -0.94) mas.
- **ICRF3 as the true calibrator position.** ICRF3 has 3 sessions on this source. The current
  Radio Fundamental Catalogue (rfc_2026c, 34 sessions, 2249 observations; downloaded by both
  referees) is (-0.170, +0.069) mas from ICRF3. With it as the truth the calibrator term is
  (+0.225, -0.420) mas, the predicted total (-0.39, -1.02) and the remainder (-0.11, -0.12) mas.

The budget separates hypotheses that differ by 0.6 mas or more (DE421 throughout, Mars on DE405
with the Earth on DE421, either variant with the double-counted gravitational delay). It does not
single out one configuration at the 0.2 mas level: an implausible mix, Mars on DE421 with the Earth
on DE405, would leave (-0.08, -0.05) mas.

## What the paper measured, and the sign

- Read again in the arXiv text (arXiv:1606.05841) and in the figure raster: Fig. 14 plots
  "displacements from the a priori lateral position of MEX" obtained by imaging; the text says the spacecraft
  appears shifted from the map centre, which is the a priori position. So the plotted value is **measured minus
  a priori**. The reading (-0.50, -1.16) mas stands: the digitized points (copied to
  `crates/doppio-validate/tests/data/gr035/fig14_digitized.csv`, accuracy about 0.03 mas) give RA -0.50
  (sd 0.15, n 109) and Dec -1.16 (sd 0.34, n 120) for 01:00-14:30 UTC on 2013-12-29. This is one
  digitization, not two; the referees made two independent estimates straight from the raster, (-0.497, -1.159)
  and (-0.49, -1.16) mas. Not stated in the paper: that positive RA means east. It is assumed (the usual
  convention) and supported by one fact: a calibrator correlated 32 mas from its catalogue position is
  recovered by the paper to 0.1 mas.
- Both the calibrator and the spacecraft were correlated at SFXC with pypride delays: IERS consensus model for
  the calibrator, a near-field model for MEX, geocentre as phase centre. The calibrator J1232-0224 was
  fringe-fitted and self-calibrated and its corrections were applied to MEX, each MEX scan using the two adjacent
  calibrator scans. So everything station-based that is common to the two directions cancels, and what does not
  cancel is the difference between the two model errors. The position was then read off an image
  (elevation cut-off 20 deg; reference stations Bd, Ys, Pt for three sub-arrays).

## Method

1. The VEX file `GR035.vix` gives 220 MEX scans. For each (mid-scan epoch) and each station of the paper's
   sub-array above 20 deg elevation, doppio computes the geocentre-station delay of MEX (light-time model, ESOC
   orbit `ORMM_T19_131201000000_01033.BSP`) and of J1232-0224 (consensus model) at the same epoch. Reference =
   "truth as far as doppio knows": DE440 with the Mars centre from mar099s, ITRF2020, 20 C04, VMF3, CODE maps,
   calibrator at its ICRF3 S/X position, 8420.77 MHz. 212 scans have at least 3 such stations (6.0 to 7.4 on average).
2. For a candidate, `D = (candidate - reference)_MEX - (candidate - reference)_calibrator` per station.
3. Per scan, the sky offset `x` solves `u x_ra + v x_dec = c D` by least squares over all baselines, equal
   weights, with doppio's analytic near-field partials. `x` is "measured minus a priori" if the correlator used
   the candidate and the reference is the truth.
4. Checks inside the example (it aborts if they fail): a worldline displaced by 1 mas east or north is recovered
   as 1 mas west or south to 1.1e-4 mas in all 212 scans; a calibrator moved in the catalogue moves the
   spacecraft by the catalogue difference to better than 0.005 mas; a body at rest 3e6 au away in the
   calibrator's direction, sent through the near-field path, gives the far-field delay to 0.13 ps (the wavefront
   curvature is 0.15 ps), so doppio's two paths do not produce an offset between themselves. Cross-checks against independent numbers of
   the notes: DE405 (-0.660, -0.532) against (-0.6595, -0.5305) from a Python SPK reader; a 10 ms time-tag
   error (-0.161, +0.072) against -(0.159, -0.075) from astropy.

Sub-arrays (Fig. 3 of the paper): until 00:45 Cd Yg Ww Km Hb Bd Ur (T6 dropped, as in the paper); until 07:45
Zc Hh Wz Sv Mc Wb On Ys; then the VLBA stations Sc Hn Nl Pt Kp Fd Br Ov Mk. Using every scheduled station of
the paper instead changes pure offsets by less than 0.001 mas (JSON key `best_window_all_stations_in_scan`).

## Table 1: cause -> offset (measured minus a priori, mas)

Columns: mean over the best-calibrated range, scatter of the per-scan values there, mean per window (time
dependence; hourly values are in the JSON), and the rms of the baseline delay differences before and after
removing the fitted offset (a large remainder means the error is not a sky offset and would smear the image).

### Every delay-relevant defect of the legacy registry, one at a time

| candidate | 01:00-14:30: dRA cos Dec, dDec | sd over scans | 18:15-00:30 | 01:00-07:30 | 08:00-14:30 | 14:30-18:30 | baseline rms before -> after fit [ps] |
|---|---|---|---|---|---|---|---|
| double-shapiro | +1.450, +0.683 | 1.948, 0.904 | +3.39, +0.16 | +2.34, +0.48 | +0.62, +0.87 | +4.00, +1.83 | 80.0 -> 36.5 |
| no-simultaneity | +0.015, +0.001 | 0.006, 0.005 | +0.02, +0.00 | +0.01, +0.00 | +0.02, +0.00 | +0.01, -0.00 | 0.7 -> 0.1 |
| earth-shapiro | -0.018, +0.065 | 0.087, 0.037 | +0.06, +0.05 | +0.02, +0.06 | -0.05, +0.07 | +0.09, +0.11 | 3.8 -> 1.6 |
| earth-shapiro/fukushima | +0.008, +0.001 | 0.001, 0.001 | +0.01, +0.00 | +0.01, +0.00 | +0.01, +0.00 | +0.01, +0.00 | 0.2 -> 0.0 |
| ut1-utc-interpolation | -0.000, +0.000 | 0.000, 0.000 | +0.00, +0.00 | +0.00, +0.00 | -0.00, +0.00 | +0.00, +0.00 | 0.0 -> 0.0 |
| nutation-iau2000a | -0.000, +0.003 | 0.000, 0.000 | -0.00, +0.00 | -0.00, +0.00 | -0.00, +0.00 | -0.00, +0.00 | 0.1 -> 0.0 |
| no-ut1-libration | +0.000, +0.000 | 0.001, 0.000 | -0.00, +0.00 | +0.00, +0.00 | -0.00, +0.00 | -0.00, -0.00 | 0.0 -> 0.0 |
| ocean-tides-iers2010 | -0.000, -0.000 | 0.000, 0.001 | +0.00, +0.00 | -0.00, -0.00 | +0.00, +0.00 | +0.00, -0.00 | 0.1 -> 0.0 |
| eop-c04-08 | -0.001, +0.004 | 0.001, 0.001 | +0.00, -0.00 | -0.00, +0.00 | -0.00, +0.00 | +0.00, +0.00 | 0.2 -> 0.0 |
| eop-c04-14 | +0.000, -0.000 | 0.002, 0.002 | -0.00, -0.00 | -0.00, -0.00 | +0.00, +0.00 | +0.00, +0.00 | 0.1 -> 0.0 |
| single-f64-jd | -0.000, +0.000 | 0.000, 0.000 | -0.00, +0.00 | -0.00, +0.00 | -0.00, +0.00 | -0.00, +0.00 | 0.0 -> 0.0 |
| planet-centre-barycentre | +0.000, -0.000 | 0.000, 0.000 | -0.00, +0.00 | +0.00, +0.00 | +0.00, -0.00 | -0.00, +0.00 | 0.0 -> 0.0 |
| ephemeris-de421 | +0.214, +0.219 | 0.000, 0.000 | +0.21, +0.22 | +0.21, +0.22 | +0.21, +0.22 | +0.21, +0.22 | 11.8 -> 0.0 |
| ephemeris-de405 | -0.660, -0.532 | 0.000, 0.002 | -0.66, -0.53 | -0.66, -0.53 | -0.66, -0.53 | -0.66, -0.54 | 31.5 -> 0.0 |
| site-epoch-2000 | +0.028, -0.081 | 0.032, 0.118 | -0.30, -0.00 | +0.02, +0.01 | +0.04, -0.16 | +0.20, +0.40 | 4.9 -> 2.9 |
| pole-tide | -0.000, -0.000 | 0.002, 0.001 | +0.00, +0.00 | -0.00, -0.00 | +0.00, +0.00 | +0.00, +0.00 | 0.1 -> 0.0 |
| otl-en-swap | -0.001, +0.006 | 0.006, 0.010 | -0.01, -0.01 | -0.00, -0.00 | +0.00, +0.01 | +0.01, -0.01 | 0.3 -> 0.2 |
| thermal-sign | -0.002, +0.001 | 0.004, 0.001 | -0.00, +0.00 | -0.00, +0.00 | -0.00, +0.00 | -0.00, -0.00 | 0.1 -> 0.1 |
| iono-pierce-point | +0.028, -0.017 | 0.113, 0.100 | -0.01, +0.04 | -0.03, +0.03 | +0.08, -0.06 | +0.48, -0.36 | 4.3 -> 1.8 |
| iono-no-map-rotation | +0.009, +0.001 | 0.036, 0.019 | +0.01, +0.01 | +0.01, -0.00 | +0.01, +0.01 | +0.03, -0.02 | 1.1 -> 0.7 |
| ionex-igs | -0.000, +0.007 | 0.013, 0.015 | -0.01, -0.01 | +0.00, -0.00 | -0.00, +0.01 | -0.01, +0.00 | 0.6 -> 0.3 |
| tropo-vmf1 | +0.009, -0.011 | 0.051, 0.040 | -0.05, +0.06 | +0.02, +0.00 | -0.01, -0.02 | +0.00, +0.05 | 1.4 -> 0.8 |
| mode-frequency | -0.004, +0.001 | 0.003, 0.002 | -0.00, -0.00 | -0.00, -0.00 | -0.00, +0.00 | -0.01, +0.01 | 0.1 -> 0.0 |

Not applicable to this experiment: `eop-c04-05` (series ends 2012), `lagrange-tables` (tabulated orbits only),
`dec-sign` (no source with -1 deg < Dec < 0), `del-negate-phase` (phase column is zero). The Doppler-only
defects do not change delays.

### Candidates outside the registry

| candidate | 01:00-14:30: dRA cos Dec, dDec | sd over scans | 18:15-00:30 | 01:00-07:30 | 08:00-14:30 | 14:30-18:30 | baseline rms before -> after fit [ps] |
|---|---|---|---|---|---|---|---|
| iono-group-sign | -0.391, +0.050 | 0.253, 0.186 | -0.46, -0.08 | -0.35, -0.01 | -0.43, +0.11 | -1.12, +0.55 | 14.0 -> 3.7 |
| calibrator-glo.src | +0.056, -0.351 | 0.000, 0.000 | +0.06, -0.35 | +0.06, -0.35 | +0.06, -0.35 | +0.06, -0.35 | 15.4 -> 0.0 |
| calibrator-rfc2014b | +0.011, -0.480 | 0.001, 0.001 | +0.01, -0.48 | +0.01, -0.48 | +0.01, -0.48 | +0.01, -0.48 | 20.5 -> 0.0 |
| calibrator-vex | +0.041, -0.301 | 0.000, 0.000 | +0.04, -0.30 | +0.04, -0.30 | +0.04, -0.30 | +0.04, -0.30 | 13.1 -> 0.0 |
| orbit-rob-is-truth | -0.358, +0.223 | 0.206, 0.133 | -0.34, +0.21 | -0.37, +0.23 | -0.34, +0.21 | -0.21, +0.10 | 18.9 -> 0.0 |
| ephemeris-mixed-405-421 | +0.076, +0.368 | 0.002, 0.002 | +0.08, +0.37 | +0.08, +0.37 | +0.07, +0.37 | +0.07, +0.36 | 15.7 -> 0.0 |
| orbit-time-tag-10ms | -0.161, +0.072 | 0.007, 0.013 | -0.16, +0.07 | -0.16, +0.07 | -0.16, +0.07 | -0.17, +0.06 | 6.9 -> 0.0 |
| gauge-troposphere-off | +13.410, +0.234 | 8.659, 4.049 | +8.78, -0.33 | +14.63, +1.86 | +12.27, -1.29 | +12.52, +9.71 | 404.8 -> 125.5 |
| gauge-troposphere-gpt3 | -0.025, -0.034 | 0.165, 0.082 | -0.10, -0.05 | +0.04, +0.00 | -0.08, -0.07 | -0.20, +0.47 | 6.2 -> 4.7 |
| gauge-ionosphere-off | -0.195, +0.025 | 0.126, 0.093 | -0.23, -0.04 | -0.17, -0.00 | -0.22, +0.05 | -0.56, +0.28 | 7.0 -> 1.9 |
| gauge-solar-plasma | -0.001, +0.000 | 0.000, 0.000 | -0.00, +0.00 | -0.00, +0.00 | -0.00, +0.00 | -0.00, +0.00 | 0.0 -> 0.0 |

- `iono-group-sign`: the correlator applies the model delay non-dispersively, so an ionospheric delay written
  with the group sign doubles the differential ionospheric phase instead of removing it (audit B7).
- `calibrator-*`: the catalogue position minus the ICRF3 position of J1232-0224 (ICRF3 formal errors 0.09 mas in
  RA cos Dec, 0.17 mas in Dec, 3 sessions).
- `orbit-rob-is-truth`: ESOC orbit as a priori, ROB orbit as truth (7 h periodic). The reverse is the negative.
- `ephemeris-mixed-405-421`: spacecraft barycentric state built on DE405 (what the TASC web route
  `esa_sc_eph_down` delivered; it is already commented out in the first commit), Earth from DE421.
- `gauge-*` are not hypotheses about pypride but sizes: the whole differential troposphere between the two
  directions 2.25 deg apart is 405 ps rms on baselines (13 mas), so a 1 % error of it is 0.13 mas; GPT3 against
  VMF3 moves single scans by 0.17 / 0.08 mas rms; the whole differential ionosphere is 7 ps rms (0.2 mas).

### All at once: what the correlator model of the paper could have been

Common to the four: glo.sit at epoch 2000, 08 C04 (the series in pypride's first commit), legacy nutation,
tides and thermal sign, VMF1, IGS maps without rotation, one frequency per mode, calibrator at the glo.src
position. `fukushima` = no Earth term in either path; `moyer` = double Shapiro, no simultaneity, Moyer Earth term.
Plain id: ionosphere at the group sign against the phase delay of the reference; `/no-iono-sign`: ionosphere
harmless. `iono-pierce-point` is not in the scenarios (its row above adds linearly).

| candidate | 01:00-14:30: dRA cos Dec, dDec | sd over scans | 18:15-00:30 | 01:00-07:30 | 08:00-14:30 | 14:30-18:30 | baseline rms before -> after fit [ps] |
|---|---|---|---|---|---|---|---|
| scenario-fukushima-de405 | -0.949, -0.900 | 0.285, 0.222 | -1.43, -0.91 | -0.90, -0.88 | -0.99, -0.91 | -1.50, +0.10 | 48.9 -> 5.4 |
| scenario-fukushima-de405/no-iono-sign | -0.558, -0.951 | 0.080, 0.090 | -0.97, -0.83 | -0.56, -0.88 | -0.56, -1.02 | -0.38, -0.46 | 42.4 -> 3.0 |
| scenario-fukushima-de421 | -0.075, -0.149 | 0.285, 0.222 | -0.56, -0.16 | -0.03, -0.13 | -0.12, -0.16 | -0.62, +0.85 | 11.2 -> 5.4 |
| scenario-fukushima-de421/no-iono-sign | +0.315, -0.199 | 0.080, 0.090 | -0.10, -0.08 | +0.32, -0.13 | +0.31, -0.27 | +0.49, +0.30 | 14.6 -> 3.0 |
| scenario-moyer-de405 | +0.490, -0.151 | 2.121, 0.825 | +2.03, -0.70 | +1.47, -0.34 | -0.42, +0.03 | +2.60, +2.04 | 73.3 -> 35.7 |
| scenario-moyer-de405/no-iono-sign | +0.881, -0.202 | 2.041, 0.903 | +2.49, -0.62 | +1.81, -0.33 | +0.01, -0.08 | +3.71, +1.48 | 77.2 -> 37.4 |
| scenario-moyer-de421 | +1.364, +0.600 | 2.121, 0.824 | +2.90, +0.05 | +2.34, +0.41 | +0.45, +0.78 | +3.47, +2.79 | 79.6 -> 35.7 |

## Table 2: which combination does the figure support?

Observed minus predicted for the digitized points of 01:00-14:30 UTC, the prediction interpolated to each point.
The scatter of the observed points alone is 0.15 / 0.34 mas; a model term that is really in the data lowers the
scatter, one that is not raises it.

| correlator model minus doppio | predicted mean [mas] | observed - predicted, mean [mas] | sd [mas] |
|---|---|---|---|
| nothing (the published offsets themselves) | +0.00, +0.00 | -0.50, -1.16 | 0.15, 0.34 |
| ephemeris-de405 | -0.66, -0.53 | +0.16, -0.62 | 0.15, 0.34 |
| ephemeris-de405 + calibrator-glo.src | -0.60, -0.88 | +0.10, -0.27 | 0.15, 0.34 |
| scenario-fukushima-de405, ionosphere harmless (phase sign) | -0.56, -0.95 | +0.06, -0.19 | 0.19, 0.35 |
| the same, no ionosphere in the correlator model | -0.75, -0.93 | +0.25, -0.21 | 0.25, 0.38 |
| the same, ionosphere at the group sign | -0.95, -0.90 | +0.44, -0.24 | 0.34, 0.43 |
| the same, group sign and legacy pierce point | -0.92, -0.92 | +0.40, -0.21 | 0.25, 0.39 |
| scenario-fukushima-de405 (phase sign) + ROB orbit as truth | -0.92, -0.73 | +0.42, -0.40 | 0.28, 0.34 |
| scenario-fukushima-de421 (phase sign) | +0.32, -0.20 | -0.81, -0.94 | 0.19, 0.35 |
| ephemeris-mixed-405-421 + calibrator-glo.src | +0.13, +0.02 | -0.63, -1.17 | 0.15, 0.34 |
| scenario-moyer-de405 (phase sign) | +0.88, -0.20 | -1.07, -1.04 | 1.92, 1.01 |
| scenario-moyer-de421 (phase sign) | +1.75, +0.55 | -1.95, -1.79 | 1.92, 1.01 |

## What it means

1. **Old planetary ephemeris: the largest term, if DE405 was used.** DE405 puts Mars (0.66, 0.53) mas
   north-east of DE440; constant to 0.01 mas over the 25 h. It has the sign of the published offset in both
   coordinates. DE421 gives (+0.21, +0.22), the wrong sign; the mixed DE405/DE421 geometry (+0.08, +0.37) too.
   The size is confirmed with SPICE by both referees; that DE405 was the ephemeris of the correlator model
   is an inference (next section).
2. **Calibrator position: the second term.** The position pypride correlated J1232-0224 at is 0.35 mas
   south of ICRF3 (0.30 for the VEX file's rfc_2012b, 0.48 for rfc_2014b). Phase referencing transfers that
   one to one. Against RFC 2026c it is 0.42 mas south and 0.23 mas east: the Dec term is supported by two
   modern catalogues (which share data), the RA term is uncertain at 0.17 mas.
3. **pypride's double-counted gravitational delay: excluded by the figure.** The second `T_g_21` of
   `delay_nf_moyer` would give +1.5 mas in RA with a scatter of 1.9 mas and leave 36 ps rms that no position
   absorbs; the figure has 0.09-0.21 mas of RA scatter. What the figure excludes is this double counting, not
   "the Moyer model": the first commit also holds an older `delay_moyer` (docstring "see Duev et al. 2012",
   call sites commented out) that solves both light-time legs with the gravitational term inside and adds
   nothing twice. The 2016 paper says the correlator used the models of Duev et al. 2012, which is that
   light-time solution. The figure cannot tell it from the Fukushima model (they differ by less than 0.1 mas),
   so which near-field model made the correlator delays is not known. All other model defects stay below
   0.1 mas in the 01:00-14:30 mean: Earth term 0.02-0.07, simultaneity 0.015, station catalogue 0.03-0.08
   (-0.16 in Dec in 08:00-14:30, +0.20 / +0.40 in the late window), pole tide, ocean loading, UT1
   interpolation, nutation, EOP series, Mars centre against barycentre, single-double epochs each below 0.01.
4. **Ionosphere at the group sign: not seen in the figure, at the size the maps give.** With CODE maps as
   the truth it would add (-0.39, +0.05) mas with 0.25 mas of scatter in RA and up to -1.0 mas near 08 UT;
   subtracting it raises the RA scatter of the figure from 0.19 to 0.34 mas (0.25 with pypride's pierce-point
   error on top) and the RA remainder from +0.06 to +0.40..+0.44, and the observed RA scatter of 08:00-14:30
   is 0.095 mas. The size rests on an assumption that was not verified: that global maps give the true
   differential slant TEC between two directions 2.25 deg apart. Either the ionosphere was not in the
   correlator model in this form, or the real differential ionosphere was much smaller than the maps say. The
   code of the time offers a mechanism for the first: `-ipc` writes the ionospheric phase correction into
   the phase column of the `.del` file, which GR035 used anyway for the Doppler phase correction the paper
   describes, and `-nid` drops the term. Which flag was used is not recorded.
5. **ROB orbit as the truth: not supported by the figure.** If the ROB orbit were the truth and this ESOC
   solution the a priori, the offset would swing by 0.6 mas in RA with the 7 h orbital period; the figure is
   flat to 0.1 mas there, and adding the term raises the RA scatter from 0.19 to 0.28 mas and the remainder
   to (+0.42, -0.40). What this shows is that truth minus the a priori actually used has no 7 h term above
   0.1 mas. It favours the ESOC orbit over the ROB orbit only if the 2014 a priori was this ESOC solution
   (ORMM 01033, created 2014-01-16), which is not recorded: pypride reused a cached spacecraft ephemeris
   silently, and the first-commit route read orbit files of the same format from another ESOC server.
6. **Late session (14:30-18:30) not explained.** Observed (-0.86, -0.88) against predicted (-0.38, -0.46).
   The size of the unexplained part is not robust: (+0.20, +0.40) mas of the prediction is the
   station-catalogue term (Mk moves by 21 cm), and without it the remainder is (-0.28, -0.03) instead of
   (-0.48, -0.42). The observed mean is soft as well: the points trend from -0.4 to -1.7 mas in RA inside
   the window, and a differently weighted digitization moves it by 0.10-0.15 mas. Every propagation term
   is large there (GPT3 against VMF3: 0.2 / 0.47 mas mean, legacy pierce point +0.48 / -0.36, ionosphere
   -0.56 / +0.28), so the paper's "propagation effects" is a fair description of that part only.
   Before 00:30 the paper shows the solution nearest to the phase centre (ambiguity), so (-0.63, -0.19)
   observed against (-0.97, -0.83) predicted is not a test.

## Which code and options could the paper have used?

Nothing below is a record. The legacy git history starts on 2015-09-07; GR035 was observed in December
2013, its VEX file was made on 2014-03-21, and the paper was received on 2016-05-07 and accepted on
2016-05-31, so the correlator models were made with code that is not in the repository.

- **Two sets of defaults.** The first commits carry `inp.cfg` with `jpl_eph = JPLEPH.405`,
  `nf_model = Fukushima`, `do_ion_calc = True` (changed to DE430 on 2016-06-28, commit bc72e81, and to
  Moyer on 2016-07-01, commit 32f5e76, both after acceptance), and the generator `ipy/inp.py` (created
  2013-09-17) with DE421 and Moyer. The first commit is a packaging refactor, so the committed `inp.cfg`
  is a hand edit of unknown date before 2015-09-07.
- **For DE405 at GR035:** `ipy/handy.py` in the first commit has a GR035 delay run as its active case
  (geocentre to Mk, 2013-12-29 08:20-18:30) reading `inp.cfg`; this is the only direct sign in the
  repository that GR035 was processed with the September 2015 state. A docstring of 2016-05-03 notes that
  ESOC uses DE405 for MEX. And the figure: Fukushima or the 2012 light-time model with DE405 leaves
  0.20 mas (ionosphere harmless), with DE421 1.25 mas.
- **Against reading it as a fact:** the 0.20 mas needs the ionosphere assumption of the short answer;
  the truth proxies are uncertain at 0.2-0.4 mas per coordinate; and an (implausible) Mars-DE421 /
  Earth-DE405 mix fits better (0.10 mas) than DE405 throughout.
- **Near-field model.** The figure excludes `delay_nf_moyer` with its second gravitational term (ten times
  the observed scatter). It does not decide between the Fukushima model and the older `delay_moyer`.
- **Catalogues.** `cats/glo.src` (rfc_2013c position of the calibrator) and `cats/eopc04.cat` (08 C04) are
  in the second commit of 2015-09-07; glo.src never changed, and its own change log ends with an entry for
  December 2013. The glo.sit rows of the stations of 01:00-14:30 are identical in the first commit and
  today, so `site-epoch-2000` represents the 2015 code there. It does not for the first sub-array: the
  first-commit glo.sit had YARRA12M at KATH12M's coordinates (2360 km off, fixed on 2016-06-06), so the
  -0.30 mas in RA before 00:30 is not what that catalogue would have given.
- **Orbit.** The spacecraft orbit came from ESOC planetocentric files plus the planet of the configured DE
  file. Which orbit delivery was the a priori is unknowable from the repository (cached ephemeris files
  were reused); the kernel used here was created 2014-01-16, the ROB kernel 2015-07-26. The alternative
  route to barycentric states from ESOC was already commented out in the first commit.

## What a re-analysis with doppio would show

If the visibilities were re-correlated today with doppio's reference model (DE440, ICRF3 calibrator, ESOC
orbit), the expected displacement in 01:00-14:30 depends on what the original correlator model was, which
is not recorded:

| if the original model had | expected displacement [mas] |
|---|---|
| DE405, ionosphere harmless | (+0.06, -0.19) |
| DE405, no ionosphere | (+0.25, -0.21) |
| DE405, ionosphere at the group sign (pypride's default) | (+0.44, -0.24) |
| DE421, ionosphere harmless | (-0.81, -0.94) |

Each row shifts by (-0.17, +0.07) mas if RFC 2026c replaces ICRF3 as the calibrator position, for example
(-0.11, -0.12) for the first. The uncertainty of each row is about 0.4 mas per coordinate (quadrature of
the ICRF3 against RFC 2026c difference, the DE440 against INPOP13c difference, the catalogue-version spread
and the ROB against ESOC orbit difference; an estimate, not a fit). Calibrator structure and core shift
are not in that budget, and no visibilities were processed.

One condition on doppio itself, and what was done about it: pypride's default puts the ionosphere into
the `.del` delay with the group sign (pypride also offered `-ipc` and `-nid`). For phase-referenced
astrometry that would by itself add (-0.39, +0.05) mas and 0.25 mas of scatter, if the global maps are
right for a 2.25 deg differential. doppio's `.del` writer therefore leaves the dispersive terms out by
default (`doppio sfxc --ionosphere off`: geometry, troposphere and antenna terms only); `group` and
`phase` write them with that sign, and the legacy id `iono-group-sign-for-phase` (so `--legacy all`)
brings pypride's group-sign default back. The three choices are checked against the columns of the
delay table by reading the `.del` files back; none was tested through a correlator.

## What remains open

- Which pypride version and options made the GR035 correlator model: ephemeris, near-field model,
  ionosphere handling, orbit delivery. Only the original configuration or the visibilities can settle it.
- The remainder is not attributed. It is (+0.06, -0.19) mas against ICRF3 and (-0.11, -0.12) against
  RFC 2026c (formal error of the mean 0.02 / 0.03), i.e. of the size of the spread of the truth proxies:
  ICRF3 against RFC 2026c (0.17 / 0.07 mas); calibrator catalogue version (rfc_2014b instead of rfc_2013c:
  -0.13 in Dec); truth ephemeris (DE405 minus INPOP13c is (+0.66, +0.71), 0.18 mas more in Dec than against
  DE440; DE421, DE430, DE440 and INPOP13c scatter by about 0.2 mas for Mars at this epoch); orbit solution
  (ROB minus ESOC: 0.36 / 0.22 mas mean). That it is "calibrator and ephemeris rather than a further model
  error" cannot be supported: the unrecorded ionosphere handling alone moves the RA remainder by 0.2-0.4 mas.
- Offsets come from model delays, not from visibilities: equal baseline weights, the calibrator evaluated at the
  MEX scan epoch, sub-array membership read off Fig. 3, no 2 pi ambiguities, no source structure or core shift.
- The ionospheric statements rest on global maps (CODE as truth, IGS as the legacy input) for two directions
  2.25 deg apart.
- The observed values are a digitization of the arXiv figure, not the authors' numbers.
- DE430 was not available locally and was not run as a candidate.
- Not reproduced independently by either referee: the GPT3-against-VMF3 row, `iono-pierce-point`,
  `tropo-vmf1`, `no-simultaneity` (bounded by estimate only) and the defects reported below 0.01 mas.

## Referee review

Two referees checked the 16 claims of the experiment on 2026-11-21. Referee P ("provenance") re-ran the
example (the JSON came back byte-identical), read the pypride history and the paper, and repeated the key
numbers with SPICE. Referee I ("independent physics") wrote a far-field model from scratch (SPICE geometry,
ERFA Earth rotation, VEX station coordinates, own IONEX reader, baseline least squares) and reproduced
nine rows of Table 1 to about 0.001 mas, hour by hour, in all 212 scans. Neither found a sign, unit or
partial-derivative error. Where the verdicts differ, the weaker one is the one this report follows.

| claim | verdict P / I | independent number or reason |
|---|---|---|
| C1: Fig. 14 is measured minus a priori; (-0.50, -1.16) mas in 01:00-14:30 | confirmed / confirmed | CSV recomputed: RA -0.500 (sd 0.153, n 109), Dec -1.156 (sd 0.337, n 120); two pixel estimates from the raster: (-0.497, -1.159) and (-0.49, -1.16). East-positive remains an assumption |
| C2: DE405 instead of DE440 moves MEX by (-0.660, -0.532) mas; DE421 (+0.214, +0.219); Mars DE405 with Earth DE421 (+0.076, +0.368) | confirmed / confirmed | SPICE: (-0.660, -0.532) and (-0.6597, -0.5324); (+0.214, +0.219); (+0.076, +0.368). This is the size of the effect, not evidence that DE405 was used |
| C3: calibrator at glo.src minus ICRF3 moves MEX by (+0.056, -0.351) mas; VEX position (+0.040, -0.301); rfc_2014b (+0.011, -0.480) | confirmed / confirmed | catalogue arithmetic (+0.055, -0.351), (+0.040, -0.301), (+0.010, -0.481); own model (+0.056, -0.351). New: glo.src minus RFC 2026c = (+0.225, -0.420) |
| C4: pypride's defaults plus glo.sit, 08 C04, VMF1, IGS maps and the glo.src calibrator predict (-0.558, -0.951), leaving (+0.06, -0.19) | weakened / weakened | sum of rows (-0.556, -0.958). The actual defaults put the ionosphere at the group sign: (-0.949, -0.900), remainder (+0.44, -0.24) = 0.50 mas; no ionosphere (+0.25, -0.21). With RFC 2026c as calibrator truth the remainder is (-0.11, -0.12) |
| C5: the correlator model used DE405 and Fukushima rather than DE421 or Moyer | weakened / weakened | git facts right; an inference, not a fact. `ipy/inp.py` (2013) has DE421 and Moyer; an older `delay_moyer` without the double counting exists and cannot be told from Fukushima; Mars DE421 with Earth DE405 = (-0.522, -0.682) would leave (-0.08, -0.05) |
| C6: the double-counted gravitational delay of `delay_nf_moyer` gives (+1.45, +0.68) mas, scatter (1.95, 0.90), 36.5 ps left | confirmed / confirmed | Sun only, no doppio: (+1.48, +0.68), sd (1.90, 0.87); and (+1.450, +0.683), sd (1.948, 0.904), 80.0 -> 36.5 ps. Excludes `delay_nf_moyer` only |
| C7: every other registry defect moves the 01:00-14:30 position by less than 0.1 mas | confirmed / confirmed | Earth-term rows (-0.018, +0.065) and (+0.008, +0.001) reproduced; station-epoch gauge (+0.04, -0.08). A statement about window means: site-epoch-2000 reaches -0.16 mas in Dec in 08:00-14:30 |
| C8: ionosphere at the group sign adds (-0.391, +0.050) mas, scatter (0.253, 0.186); the figure does not show it | weakened / confirmed | own thin-shell model on the CODE maps: (-0.390, +0.050), sd (0.252, 0.186), -1.02 mas at 08 UT. The size assumes that global maps are right for a 2.25 deg differential, which was not verified |
| C9: with ROB as truth the offset averages (-0.358, +0.223) and swings by 7 h; the figure prefers ESOC | weakened / confirmed | SPICE: (-0.358, +0.222), sd (0.206, 0.133); uniform-time mean (-0.309, +0.196). "Prefers ESOC" assumes the 2014 a priori was this ESOC solution, which is not recorded |
| C10: differential troposphere 405 ps rms (13.4 mas); GPT3 against VMF3 (-0.025, -0.034); differential ionosphere 7.0 ps | confirmed / confirmed | crude models: 404.6 ps, (+13.41, +0.29) mas and 400 ps, (+11.0, +0.2); ionosphere 7.0 ps, (-0.195, +0.025). GPT3 row not reproduced |
| C11: late session, (-0.48, -0.42) mas not explained | confirmed / weakened | observed (-0.862, -0.881); unexplained part between (-0.28, -0.03) and (-0.48, -0.42) depending on the station-epoch term; the window mean depends on weighting at 0.10-0.15 mas |
| C12: 1 mas recovered to 1.1e-4 mas; near and far field agree to 0.133 ps; 10 ms time tag gives (-0.161, +0.072) | confirmed / confirmed | 10 ms with SPICE: (-0.159, +0.074) and (-0.160, +0.072); 0.1333 ps is the wavefront curvature at the 20 deg cut-off; own 1 mas test recovered in all 212 scans |
| C13: DE405 minus INPOP13c is (+0.659, +0.708), 0.18 mas more in Dec than against DE440 | confirmed / confirmed | re-run of the script: (+0.659, +0.708); reader checked against SPICE to 0.001 mas. A gauge of the truth uncertainty, not a correction |
| C14: a re-correlation would show (+0.06, -0.19) with about 0.3 mas uncertainty | weakened / weakened | (+0.06, -0.19) ionosphere harmless; (+0.25, -0.21) none; (+0.44, -0.24) group sign; (-0.81, -0.94) DE421; each shifts by (-0.17, +0.07) with RFC 2026c. Quadrature of the listed terms: 0.40 / 0.38 mas |
| C15: a `.del` table with the ionosphere at the group sign would bias the position by (-0.39, +0.05) | weakened / confirmed | the writer does write the group delay (checked in `products.rs`); own model (-0.390, +0.050). Untested through a `.del` file or a correlator; size rests on the maps |
| C16: the remainder is calibrator and ephemeris uncertainty rather than a further model error | weakened / not checkable | with RFC 2026c the remainder is (-0.11, -0.12); with INPOP13c as well about (-0.11, +0.06). The second half cannot be supported |

Further findings of the referees that changed this report: the older `delay_moyer` (item 3 of "What it
means"); the switches `-ipc` and `-nid` in the first commit (item 4); the caching of spacecraft
ephemerides (item 5); the role of the station-epoch term in the late window (item 6); the first-commit
YARRA12M row; RFC 2026c as a second calibrator truth. Scripts of the referees are in the gitignored notes
(`.notes/referee/v_gr035-provenance/`, `.notes/referee/v_gr035-physics/`), not in the repository.
