# Verification: were the residual offsets of the 2012 and 2016 papers a bug?

Two papers that used the predecessor of doppio report a spacecraft position displaced from its a priori
position and leave the displacement unexplained: Duev et al. 2012 (A&A 541, A43; Venus Express,
experiment EM081c) and Duev et al. 2016 (A&A 593, A34; Mars Express, experiment GR035). doppio was
used to ask whether either was a bug of the delay model.

Short answers:

- **Mars Express, 2016: not a bug of the delay model, as far as it can be reconstructed.** The published
  offset of about 1 mas agrees to 0.2-0.5 mas with two a priori inputs of the time: the planetary ephemeris
  DE405 and the catalog position of the phase calibrator. The sizes are confirmed. That these inputs were
  the ones used is inferred from the code defaults of 2015, not recorded.
- **Venus Express, 2012: not explained.** No a priori or model error that can be computed reproduces the
  1.3 mas offset in declination: every candidate is too small or has the wrong sign. The paper's own
  suspicion, a propagation error at low elevation, is plausible in sign and size and is not proven.

Each statement below was produced by an experiment in `crates/doppio-validate/examples/` and then checked
by two referees, one re-deriving the numbers without doppio code and one checking the provenance in the
pypride history, the papers and the data products. A referee's verdict overrides the experiment's own
claim. The full reports, with every claim and verdict, are in [docs/verification/](verification/).
Offsets are "measured minus a priori" in (RA cos Dec, Dec).

doppio and these reports were written with an AI coding assistant (Claude Code) under the author's
direction. A "referee" is an independent automated pass that re-derived the numbers with separate
code or checked the provenance; it is not a human reviewer.

## Mars Express, GR035, 2013-12-28/29 (Duev et al. 2016, Fig. 14)

Published: (-0.50, -1.16) mas for 01:00-14:30 UTC, from 109 / 120 digitized points of the figure
(scatter 0.15 / 0.34 mas). Report: [gr035_offsets.md](verification/gr035_offsets.md).

| cause | size [mas] | confidence |
|---|---|---|
| Mars from DE405 instead of DE440 | (-0.66, -0.53) | size confirmed with SPICE by both referees; that DE405 was used is inferred |
| calibrator J1232-0224 at the pypride catalog position instead of ICRF3 | (+0.06, -0.35) | size and code path confirmed; with RFC 2026c as the truth (+0.23, -0.42) |
| everything else pypride did differently (stations, EOP, tides, troposphere, Earth term) | (+0.05, -0.07) | computed with doppio's legacy switches; partly reproduced independently |
| sum | (-0.56, -0.95) | |
| published minus predicted, point by point over the digitized points | (+0.06, -0.19) | (-0.11, -0.12) with RFC 2026c as calibrator truth |
| the same if the original correlator model had no ionosphere / the ionosphere at the group sign | (+0.25, -0.21) / (+0.44, -0.24) | which was the case is not recorded |

- **Confirmed.** The sign and size of the published offset (three independent readings of the figure agree
  to 0.01 mas). The size of the ephemeris term, of the calibrator term, of the double-counted
  gravitational delay and of the orbit and ionosphere terms: an independent far-field model reproduces nine
  rows of the experiment to about 0.001 mas.
- **Inferred.** That the correlator model used DE405: it was the `inp.cfg` default from the first day of
  the history (2015-09-07) until 2016-06-28, and with DE421 the same budget leaves (-0.81, -0.94) mas. The generator of
  that file, dated 2013, has DE421. That the ionosphere did no harm in the original correlation: pypride's
  defaults would have put it into the model at the group sign, which leaves 0.50 mas instead of 0.20.
- **Refuted.** pypride's double-counted gravitational delay (`delay_nf_moyer`) as the cause: it would give
  (+1.45, +0.68) mas with a scatter of 1.9 mas between scans, ten times what the figure shows. The other
  model defects of the registry stay below 0.1 mas each in that window.
- **Cannot be known without the original configuration or the visibilities.** Which ephemeris, near-field
  model, ionosphere option and ESOC orbit delivery made the correlator delays (the pypride history starts
  20 months after the observation). The remainder of 0.1-0.2 mas, which is of the size of the uncertainty of
  the truth: calibrator catalogs differ by 0.17 mas, planetary ephemerides by about 0.2 mas for Mars at
  that epoch. The 14:30-18:30 window, where (-0.28, -0.03) to (-0.48, -0.42) mas remain.

## Venus Express, EM081c, 2011-03-28 (Duev et al. 2012, Fig. 10)

Published: about X = +0.05 km, Y = +1.2 km on the sky at 1.2367 au, i.e. (+0.06, +1.34) mas, read by eye.
Digitized from the figure by a referee: mean Y +1.15 km, declining from +1.62 km to +0.83 km over 2.5 h.
Report: [em081c_offsets.md](verification/em081c_offsets.md).

| cause | offset it would produce [mas] | confidence |
|---|---|---|
| spacecraft on DE405, Earth on DE421 | (+0.15, -0.82) | size confirmed; wrong sign; the code route that could mix is dead code in every surviving commit |
| DE405 throughout / DE421 throughout | (-0.58, -0.25) / (+0.18, -0.21) | sizes confirmed; wrong sign in declination |
| Earth's gravitational delay kept for the spacecraft, dropped for the calibrator | (+0.10, +0.37) | size confirmed; that the 2012 code did this is an assumption |
| double-counted gravitational delay | (+5.8, +8.7) | refuted for 2012: not in the paper's equations, and X of 5 km is excluded by the figure |
| calibrator at the paper's position instead of ICRF3 | (+0.09, -0.03) | confirmed |
| EOP series 05 C04 or 08 C04 instead of 20 C04, in both delay chains | at most 0.01 | confirmed for the final series; the 2011 vintages were not tested |
| first ESOC orbit delivery after the pass instead of the final one | (-0.07, +0.18) | confirmed; the true error of the final orbit is not bounded by this |
| ionosphere not applied / applied to phases with the group sign | (-0.76, -1.17) / (-1.52, -2.33) | sizes confirmed; wrong sign |
| zenith troposphere under-modeled by 1 cm at every station | (+0.12, +0.63) per cm | sensitivity confirmed; the offset would need 2.1 cm |

- **Confirmed.** The sizes above (two independent estimators reproduce the rows to 0.001-0.03 mas), and that
  the paper presents the offset as measured minus a priori, north positive.
- **Inferred, weakly.** That a station-based propagation error caused the offset: it has the right sign and
  enough leverage (the differential slant delay between the spacecraft and the calibrator 1.86 deg below
  it is worth 139 mas in declination). But the required 2.1 cm is not measured, has to have the same sign at
  all stations, and a constant deficit does not follow the time pattern of the figures.
- **Refuted.** The mixed-ephemeris hypothesis as an explanation of the figure as published: it moves the
  position south, not north. pypride's double-counted gravitational delay.
- **Cannot be known without the visibilities or the 2012 code.** The sign of Fig. 10 inside the processing
  (the paper's equations are not consistent in sign; with the sign reversed the mixed ephemeris would explain
  61 % of the offset). Which ephemeris and which orbit delivery were used, and which delay model the
  calibrator was correlated with. The troposphere of that day at the eight stations to better than 1 cm.

## What doppio's own model was checked against

**Calc/Solve, 6344 observations** in five IVS sessions of 2011, 2013 and 2026 (vgosDB, Calc 10.02 to 11.02).
Report: [calc_end_to_end.md](verification/calc_end_to_end.md).

| what | level |
|---|---|
| pipeline on Calc's rotation matrices against Calc's theoretical delay (geometry and gravitation; tides, axis offsets and the atmosphere term taken from Calc) | 0.035-0.060 ps rms, 0.15 ps at most |
| gravitational delay (terms up to 4193 ps) | 0.0003 ps at most |
| axis offset (after a correction of doppio found by this comparison) | 0.008 ps at most |
| ocean loading on Calc 11's coefficients; UT1 and polar-motion libration against Calc 11 | 0.017 ps; 0.0001 ps at most |
| pole tide with Calc's reference pole | 0.044 ps at most |
| station directions | 0.0023 arcsec |
| total on Calc's own a priori | 1.4-11.9 ps rms, 22.0 ps at most |
| fits with the same a priori and troposphere | WRMS within 0.6 ps, UT1 within 2.0 us, baseline lengths within 2.0 mm |
| fully independent doppio, 24-hour session R1618 (2896 observations) | 43.1 ps WRMS without estimating positions; Calc with positions 42.9 ps |

The totals are differences of convention, attributed term by term: the pole-tide reference pole (2.2-11.9 ps
rms), the EOP interpolator (0.3-3.4) and the solid tide (0.2-0.6). Terms outside the total differ by model
generation: the sub-daily EOP model (1.6-6.5 ps rms) and, against Calc 10, ocean loading (2.0-4.2) and UT1
libration (0.8-1.9). Three small defects of Calc 11 were found on the way (EOP table read 66-69 s late,
0.4-1.7 ps rms; single-precision constants in the sub-daily EOP routine, 0.1-0.4; Earth rotation angle for
sidereal time in the diurnal solid tide, 0.1-0.2). Not in doppio: ocean pole tide loading (0.4-1.0 ps rms).
Not compared: delay rates, S band, mounts other than azimuth-elevation.

**Gridded VMF3 against the site-wise product**, GR035, 2013-12-28/29. A station that TU Wien's site
files lack is read from the 1 x 1 degree grid of the same product. What that is worth can be measured
at the stations the files do have: for each of the 29 stations of GR035 (Yamaguchi under the name the
files give it, YAMAGUCH) its records were taken out of the site files, so that the pipeline's chain
read the grid, and the result was compared with the complete files at every hour of the experiment
(25 epochs; `cargo test -p doppio --test data gridded_vmf3 -- --nocapture` prints the table). Grid
minus site in mm; `nodes` is the mean height of the four nodes around the station above the station;
the slant delay is at 10 deg elevation; the last column is the GPT3 climatology minus site, which is
what such a station ran on before.

| station | height [m] | nodes [m] | zhd mean | zhd rms | zwd mean | zwd rms | slant mean | slant rms | slant max | GPT3 slant rms |
|---|---|---|---|---|---|---|---|---|---|---|
| Cd CEDUNA | 165 | -95 | -0.3 | 0.4 | +3.1 | 3.6 | +15.3 | 19.6 | 38.8 | 409.7 |
| Hb HOBART12 | 41 | +131 | -0.7 | 0.7 | +0.2 | 0.4 | -2.9 | 3.7 | 6.2 | 307.6 |
| Yg YARRA12M | 248 | -113 | -0.4 | 0.4 | -1.4 | 2.7 | -8.9 | 15.6 | 23.5 | 14.2 |
| Ke KATH12M | 189 | +11 | +0.3 | 0.3 | +0.8 | 1.3 | +6.5 | 8.7 | 15.7 | 297.4 |
| Ww WARK12M | 128 | -83 | -0.5 | 0.5 | +1.5 | 2.1 | +6.0 | 9.5 | 16.3 | 57.1 |
| Ym YAMAGUCH | 166 | +58 | -0.3 | 0.3 | -0.6 | 0.7 | -5.2 | 5.7 | 11.9 | 193.3 |
| T6 TIANMA65 | 49 | -12 | +0.2 | 0.2 | -0.1 | 0.7 | +0.5 | 3.9 | 6.9 | 304.4 |
| Km KUNMING | 1974 | -24 | +0.0 | 0.2 | +1.8 | 2.1 | +11.9 | 13.8 | 25.0 | 88.3 |
| Ku KVNUS | 161 | +45 | +0.4 | 0.4 | +0.7 | 0.7 | +6.0 | 6.1 | 7.7 | 191.6 |
| Bd BADARY | 822 | +475 | -12.6 | 12.6 | +2.0 | 2.0 | -57.1 | 57.1 | 62.6 | 152.6 |
| Ur URUMQI | 2033 | +32 | +1.4 | 1.4 | +0.1 | 0.2 | +10.9 | 11.0 | 12.7 | 15.9 |
| Zc ZELENCHK | 1175 | +18 | -3.0 | 3.0 | +1.5 | 1.5 | -6.2 | 6.7 | 9.6 | 79.5 |
| Hh HARTRAO | 1416 | +46 | -0.1 | 0.1 | -0.6 | 2.4 | -2.0 | 12.5 | 27.6 | 370.6 |
| Wz WETTZELL | 669 | -104 | +1.0 | 1.0 | -1.7 | 2.7 | -2.9 | 11.3 | 24.8 | 72.1 |
| Sv SVETLOE | 86 | -17 | +0.4 | 0.4 | -0.4 | 0.8 | -0.2 | 3.6 | 6.6 | 177.0 |
| Mc MEDICINA | 67 | +149 | -0.4 | 0.4 | +0.1 | 0.5 | -1.4 | 3.1 | 7.7 | 112.1 |
| Wb WSTRBORK | 71 | -17 | +0.2 | 0.2 | +2.2 | 2.9 | +13.6 | 16.7 | 31.9 | 154.4 |
| On ONSALA60 | 59 | +14 | -0.5 | 0.5 | +0.2 | 0.6 | -1.5 | 3.2 | 10.1 | 157.8 |
| Ys YEBES40M | 989 | +100 | -0.6 | 0.6 | +0.0 | 0.2 | -2.1 | 2.3 | 4.7 | 80.1 |
| Sc SC-VLBA | -15 | -33 | -0.5 | 0.5 | +1.9 | 2.1 | +7.6 | 8.8 | 16.9 | 135.9 |
| Hn HN-VLBA | 296 | -52 | +0.6 | 0.7 | -1.1 | 4.1 | -1.6 | 21.0 | 47.0 | 136.8 |
| Nl NL-VLBA | 222 | +22 | +0.1 | 0.2 | +1.6 | 2.9 | +9.7 | 15.6 | 29.1 | 113.0 |
| Fd FD-VLBA | 1606 | -461 | +1.5 | 1.6 | +3.5 | 4.2 | +29.8 | 31.9 | 45.8 | 117.4 |
| La LA-VLBA | 1962 | +343 | -2.8 | 2.8 | +0.2 | 0.3 | -12.0 | 12.1 | 15.7 | 37.2 |
| Kp KP-VLBA | 1902 | -1226 | +1.2 | 1.4 | -1.1 | 2.1 | +1.0 | 12.2 | 23.6 | 54.3 |
| Pt PIETOWN | 2365 | -304 | +2.3 | 2.3 | -0.6 | 0.9 | +11.7 | 12.3 | 20.5 | 23.5 |
| Br BR-VLBA | 250 | +750 | -10.2 | 10.2 | +8.6 | 10.8 | -7.2 | 33.6 | 52.3 | 137.8 |
| Ov OV-VLBA | 1196 | +537 | -7.7 | 7.8 | -1.4 | 1.9 | -48.6 | 48.9 | 56.9 | 119.3 |
| Mk MK-VLBA | 3763 | -3605 | -19.8 | 19.8 | +15.0 | 17.7 | -23.1 | 57.7 | 134.5 | 154.8 |

Over the 29 stations the slant delay at 10 deg differs by 22.1 mm rms (74 ps) and 134.5 mm at most;
the climatology by 178.7 mm rms (596 ps) and 458.2 mm at most. The hydrostatic zenith delay agrees
within 1.4 mm in the mean at 20 of the 21 stations whose nodes lie within 150 m of their height
(Zelenchukskaya, in the Caucasus: -3.0 mm). The larger differences go with the distance over
which the node values are reduced to the station height, a reduction that takes a standard
atmosphere and a fixed scale height of the wet delay (Kouba 2008): Badary (nodes 475 m above the
station: -12.6 mm), Brewster (+750 m: -10.2 mm), Owens Valley (+537 m: -7.7 mm), Mauna Kea (nodes
3605 m below the summit: -19.8 mm hydrostatic, +15.0 mm wet). Not compared: the horizontal
gradients of the gridded V3GR product against the site-wise ones.

Two stations in the GR035 uplink table lack site records. The differences below are grid minus
GPT3 in mm at the same 25 epochs.

| station | height [m] | nodes [m] | zenith delay, mean | rms | slant at 10 deg, mean | rms | largest |
|---|---|---|---|---|---|---|---|
| CEBREROS | 794 | +61 | -16.0 | 17.0 | -87.8 | 93.1 | 131.6 |
| MALARGUE | 1572 | -168 | -32.4 | 32.5 | -184.5 | 185.4 | 208.3 |

All 29 GR035 receivers have site records, including Yamaguchi under its alias YAMAGUCH. The grid
thus leaves their delay tables unchanged. The Doppler rows printed in the examples use New Norcia
for the uplink, which also has site records.

**Real two- and three-way Doppler** of Mars Express on 2013-12-28/29, 1-s data: PRIDE detections at
Hartebeesthoek (26103) and Urumqi (10541), ESA closed-loop Doppler at New Norcia (8443), DSN closed-loop
Doppler at DSS-63 (24091 two-way, 8125 three-way). Report: [gr035_doppler.md](verification/gr035_doppler.md).

| what | level |
|---|---|
| DSS-63 three-way minus New Norcia two-way (the orbit cancels) | -0.14 mHz; 5-minute means scatter by 0.54 mHz |
| Urumqi minus the closed-loop stations | +0.03 to +1.13 mHz |
| Hartebeesthoek 15 m minus the others | a constant -4.1 mHz (sd 0.4): a frequency offset of its standard of +4.9e-13, cause not established |
| DSS-63 two-way, ROB orbit | +1.05 and +1.09 mHz (sd 3.4 and 4.0); not an independent test, the orbit was fitted to tracking that very probably includes these passes |
| DSS-63 two-way, ESOC operational orbit | -2.66 and +0.80 mHz (sd 4.7 and 7.5): limited by the orbit |

One defect of doppio was found and fixed here (Doppler had no antenna axis-offset term, -1.6 to +1.1 mHz).
Not tested by real data: the ramped uplink (no usable observation falls on a ramp).

**Station kernels against the catalog** (`[stations] kernels`; ITRF93 brought to ITRF2020, distances in
3D). Printed by `cargo test -p doppio --test data -- --nocapture dsn_stations mex_two_way`; the ESTRACK
rows and the sign of the transformation are also tests without the data store.

| what | level |
|---|---|
| NAIF's DSN kernel (810-005 module 301 Rev. P) minus the catalog, the antennas in both (eleven, ten after 2010) and DSS-65 against DSS65A | 0.03-0.10 m at 2003.0, the epoch of the table; 0.03-0.15 m on 2013-12-29; 0.08-0.20 m at 2026.0 |
| sign of the transformation: DSS-26, DSS-43 and DSS-56 of that table against ITRF2020 at 2003.0 | 34-64 mm and 4-5 mm/yr; applied the other way around 114-243 mm and 6.5-17 mm/yr |
| ESTRACK kernel (`ESTRACK_V07.BSP`) minus the catalog on 2013-12-29 | New Norcia 3.85 m (3.24 m at 2000.0, 4.44 m at 2026.0; 3.86 m from the value adopted for the Doppler experiment), Cebreros 0.54 m, Malargue 22.67 m |
| two-way Doppler at New Norcia, 140 ten-second counts, catalog position against the kernel's | mean -5.6 mHz (sd 11.8) against -16.2 mHz (sd 12.9) |

The catalog is therefore never replaced by a kernel unless the configuration names the station.

**Independent re-implementations by the referees**, sharing no code with doppio (SPICE or jplephem, ERFA,
numpy): the sky offsets of both astrometry experiments to 0.001-0.03 mas; all 11 Doppler arc means to
0.08 mHz and all 11 station differences to 0.07 mHz; the consensus delay of the Calc comparison to 0.01 ps
rms, its gravitational delay, pole tide, solid tide, EOP interpolation and sub-daily EOP terms to the
printed digits. They use the same input data, so they validate the computation, not the inputs.

**The SCHED locations catalog** of 2026-05-07 has 258 entries for 256 antennas and pads.
It adds 140 station entries to the 238 built in. Thirteen more names resolve to existing stations
within one meter. It supplies one missing schedule name, Cambridge (`CAMBG32M`) in N08C1. Its delays agree with those
from the VEX coordinates within 0.04 ps at 30 s steps, with GPT3 and no ionosphere. GR035,
EM081c and N11X1 need no extra names. With `[stations] catalog = "sched"`, the median position difference
across the 29 stations of GR035 is 1.1 cm on 2013-12-29, the maximum 21 cm at Urumqi. In 84,105 rows
at 10 s steps, the maximum geometric delay change per station, expressed as a length, has a median
of 0.9 cm and reaches 17 cm. At the same epoch the SCHED entry for Dwingeloo differs by 32.245 m from
the map position it replaces, with ellipsoidal heights of 70.3 m and 43.0 m respectively. Its
`FRAME` identifies a contribution dated 2018-08-07 but gives no survey method or uncertainty.

**What SFXC expects in a delay table**, for the two columns where doppio and the Python 3 pyPRIDE
(github.com/alfonsoSR/pride) wrote different things. "Read" is a reading of source code, "run" a computation
by doppio against numbers another program wrote. SFXC's source was read at github.com/jive-vlbi/sfxc (revision
e920923 of 2017-11-16, with its history) and github.com/aardk/sfxc (d42dde9 of 2025-09-10); nothing of it is
in doppio.

| column | evidence | what it shows |
|---|---|---|
| u, v, w | read: SFXC's generator writes Calc's `UVW/m` (`generate_delay_model_calc.c`). Calc projects its baseline, site 1 minus site 2, on east, north and the source direction (`cuvm.f`, `csitu.f`), and the generator makes the geocenter site 1 and the station site 2 | the vector from the station to the geocenter: `w = c * delay` to the size of the aberration |
| | read: the correlator interpolates the three columns and writes them per station into its output (`uvw_model.cc`, `correlation_core.cc`) | it applies no sign of its own: what the table has is what the post-processing gets |
| | run: the table SFXC's generator wrote for Effelsberg in EC094A (2023-10-19, 34 scans at 1 s), against doppio at its time tags for the 20 blocks on the 4 sources of ICRF3, 3480 rows | SFXC's u, v, w are minus doppio's baseline from the geocenter to the station to 0.05, 0.11 and 0.12 m (their difference, not their sum, is up to 12 197 km). The delays agree to 0.38 ns with the GPT3 troposphere |
| | read: pypride, whose tables SFXC correlated for the 2012 and 2016 papers (`vintlib.py:12542-12578`): `c (dtau/dRA / cos Dec, dtau/dDec, tau)` with `tau = t_station - t_geocenter` | the same sign as SFXC's generator |
| | the file `EC094A_Ef.del` of doppio's test data | no evidence: the Python 3 pyPRIDE wrote it at a revision that left u, v, w at 0 |
| phase | read: the fringe-stopping phase of a station in turns is `f * delay + ... + phase / 2 pi` (`delay_correction.cc`), for both sidebands since the revision of 2014-04-14 ("correct sign for both lower and upper sidebands"); the revision of 2012-04-03 that introduced the column subtracted it in the upper sideband. The 2025 source has the line of 2014 | the column adds to `2 pi f delay`. Delay compensation and fringe rotation turn the signal of a station into that of an observer at the geocenter (Keimpema et al. 2015, section 2.1), so the column adds to the sky phase of that signal: a carrier received at the geocenter at `f(t)` stands at `f_ref` with `phase = 2 pi * integral of (f_ref - f)`, and drifts twice as fast with the other sign |
| | read: pypride wrote both signs. `vispy.py:919` (option `-dpc`) writes `+2 pi * integral of (f - f(scan start))`, what SFXC took in the upper sideband before 2014-04-14; `bindel.phaseCor` with `bindel.dump` (`classes.py:2405-2495`) writes the opposite. The Python 3 pyPRIDE writes `2 pi * integral of (f_ref - f)` | the later pypride route and the Python 3 pyPRIDE agree with SFXC as it is now |
| | run: the rate of doppio's column, by central differences over its 1 s rows, against the instantaneous three-way prediction at the geocenter | equal to 6e-6 Hz on a synthetic orbit whose frequency drifts by 1171 Hz in the scan, and to 5e-6 Hz on scan No0123 of GR035 through the New Norcia uplink (the ulp of 8.4 GHz is 2e-6 Hz) |

doppio 0.2.0 wrote u, v, w with the sign of its own baseline, the opposite of SFXC's generator; the tables now
carry the generator's sign (the `u`, `v`, `w` columns of `doppio delay` and `doppio uvw` keep theirs). The
Doppler phase is `doppio sfxc --doppler-phase`, off by default. What the column does to a carrier inside SFXC
is derived from the source. In a scan with several phase centers, `delay_correction.cc` calls
`phase(time)`, whose phase-center argument defaults to 0 in `delay_table_akima.h`. Fringe rotation
thus uses the first center's phase. The offline test also gives the two stations unequal stop
times and ends the uplink between them. Both stations then keep phase zero on the whole scan.

**Not verified.** No SFXC correlation was run on doppio's delay tables (they were read back, not
correlated). No visibilities of either paper were reprocessed. The unit-level oracles of each crate (ERFA,
SPICE, IERS test cases) are described in the crate tests, not here.

## Configuration checks

A repeated entry in `[model] bodies` used to enter the gravity sum twice. In a
far-field test with DE440s, repeating the Sun in `[10, 399]` shifted the Hh–Wb
delay by 49.47 ps. This was a calculation at 2013-12-29 00:30 UTC for a synthetic
source at RA 0.9 rad, Dec 0.5 rad, with the troposphere and ionosphere off.
An infinite PPN gamma returned a NaN delay. Both inputs now fail at configuration
load. The SDK tests also check finite station coordinates, velocities and model
parameters, zero plasma density, and spacecraft names that differ only in case.

For a valid-input comparison, `config show` round-tripped all 33 legacy ids
individually, the alternate spelling `planet-center-barycenter`, `all`, and
`all,ephemeris-de421`. On GR035, scans No0122 and No0123 at Hh and Ur with
a 30 s step, the JSON delay rows matched byte for byte before and after validation.
The comparison covered both `catalog` and `catalogue` with the default models,
`--legacy planet-center-barycenter` and `--legacy all` (20 rows per run).

## The pypride defects, with measured sizes

The registry `crates/doppio/src/legacy.rs` holds 33 places where pypride deviated from the correct model or
used an input that has since been superseded; each has a switch, and `doppio museum` lists them. "Size" is
what the tests of the crate that owns the switch measured. The last two columns are what the defect does to
the two GR035 observables when switched on alone: the phase-referenced sky position (01:00-14:30 UTC) and
the change of the arc means of observed minus computed Doppler over the eleven data-set arcs. A dash means
not applicable. The three EOP series share a row.

| id | what pypride did | size | GR035 position [mas] | GR035 Doppler, O-C [mHz] |
|---|---|---|---|---|
| `double-shapiro` | gravitational delay counted twice in the near-field delay | +-479 ps diurnal, geocenter to station | +1.45, +0.68 | - |
| `shapiro-rate-bracket` | 2GM/c^2 added to range rates instead of distances | 1.80 mHz on 2/3-way X-band Doppler, constant over a pass | - | -1.80 |
| `point-mass-earth-clock` | station clocks as proper time in a point-mass potential | 4.66 mHz three-way between latitudes -31 and 60 deg | - | -0.91 .. +2.68 |
| `no-simultaneity` | station 2 at the epoch of station 1 | at most 3.3 ps | +0.02, +0.00 | - |
| `earth-shapiro` | Earth's own gravitational delay dropped or unregularized | -18.4 ps at 60 deg elevation (far field) | -0.02, +0.07 | - |
| `receiver-velocity` | element-wise v^2 in the receiver velocity | 0.096 mHz | - | -0.11 .. +0.10 |
| `ut1-utc-interpolation` | UT1-UTC interpolated across leap seconds, no zonal tides | 0.2-0.5 mm away from leap seconds; 0.5 s on a leap-second day | below 0.01 | below 0.01 |
| `frozen-eop-rate` | Earth-rotation rate with EOP frozen | 9.0e-6 m/s at the equator | - | -0.13 .. +0.32 |
| `nutation-iau2000a` | IAU 2000A with pole offsets referred to IAU 2006/2000A | 1.9-2.3 mm at the surface | below 0.01 | below 0.01 |
| `no-ut1-libration` | libration in polar motion but not in UT1 | 1.26 mm at the equator | below 0.01 | below 0.01 |
| `ocean-tides-iers2010` | sub-daily EOP of IERS 2010 (superseded model) | 2.0-2.1 mm | below 0.01 | below 0.01 |
| `eop-c04-05`, `-08`, `-14` | older EOP series (superseded input) | UT1 within 50 us of 20 C04 at the paper epochs, except +140 us in the final 14 C04 on 2011-03-28 | below 0.01 | at most 0.02 |
| `single-f64-jd` | ephemeris epoch in one double (40 us steps) | Earth: 0.61 m at most, 0.35 m rms | below 0.01 | 0.01 (and up to 0.9 mHz of noise at 1 s) |
| `planet-centre-barycentre` | orbit attached to the planetary-system barycenter | Mars Express: 0.10-0.21 m, up to 39 um/s | below 0.01 | -1.59 .. +1.48 |
| `lagrange-tables` | component-wise Lagrange interpolation of tabulated orbits | at most 3.1e-4 m | - | - |
| `ephemeris-de421` | DE421 (superseded input) | Mars: (+0.21, +0.22) mas | +0.21, +0.22 | -1.62 .. +1.66 |
| `ephemeris-de405` | DE405 (superseded input) | Mars: (-0.66, -0.53) mas | -0.66, -0.53 | -1.00 .. +1.42 |
| `site-epoch-2000` | every catalog row taken at epoch 2000.0, first row of a name only | 5.6 cm median, 21.3 cm at most on the 39 ITRF2000 rows; other rows of pypride's catalog are further off (Ht 1.6 m, Ke 246 m) | +0.03, -0.08 | -2.43 .. +2.62 |
| `frozen-tide-rate` | solid tide frozen in the station velocity | 0.47-0.81 mHz one-way per station | - | -0.01 .. +0.64 |
| `pole-tide` | co-latitude, sign and mean pole of the pole tide | 1.4-6.9 mm | below 0.01 | 0.01 |
| `otl-en-swap` | east and north ocean loading swapped | up to 16.6 mm | below 0.01 | 0.03 |
| `thermal-sign` | antenna thermal deformation with the opposite sign | up to 39.9 ps | below 0.01 | - |
| `iono-pierce-point` | pierce-point longitude and latitude formulas | 87-629 ps rms of slant delay, by station | +0.03, -0.02 | -0.16 .. +0.53 |
| `iono-group-sign-for-phase` | ionospheric Doppler with the group sign | twice the true term | - | -0.42 .. +4.95 |
| `iono-no-map-rotation` | TEC maps interpolated at fixed longitude | 16-38 ps rms | +0.01, +0.00 | -0.15 .. +0.08 |
| `ionex-igs` | IGS instead of CODE maps (superseded input) | 32 ps rms at zenith | below 0.01 | -0.09 .. +0.02 |
| `tropo-vmf1` | VMF1 instead of VMF3 (superseded input) | within 4e-3 of the mapping at 5 deg | +0.01, -0.01 | -0.14 .. +0.22 |
| `dec-sign` | declination sign lost for -1 deg < Dec < 0 | source misplaced by up to 2 deg | - | - |
| `mode-frequency` | one frequency per VEX mode for the ionosphere | ionospheric delay x 1.0214 at GR035 | below 0.01 | - |
| `ramp-first-match` | first matching row of the uplink table wins | 43780 Hz at a row boundary | - | 0.00 |
| `del-negate-phase` | phase column of the `.del` file negated | twice the phase column | - | - |

All 26 Doppler-relevant defects together move the GR035 arc means by -1.6 to +4.6 mHz and the seven station
differences by -4.6 to +4.2 mHz; they do not change the 2.5 mHz Doppler noise the paper publishes, which
measures the detections. Of the delay-relevant ones only the double-counted gravitational delay and the
superseded ephemerides move a phase-referenced position by more than 0.1 mas at GR035 (in the 01:00-14:30
mean). At EM081c six more do: the Earth-term asymmetry (+0.10, +0.37), VMF1 for VMF3 (+0.03, +0.44), the
catalog epoch (-0.06, -0.21), IGS for CODE maps (-0.04, -0.16), the unrotated maps (+0.00, +0.13) and the
pierce-point defect (+0.48, +0.72), the last a property of the 2015 Python code and not of the 2012 processing.

## Fringe fitting: frifit, GR035 T6-Zc (2013-12-28)

![Residual delays of Mars Express and J1232-0224 on Torun-Svetloe, frifit's flags, and how far frifit's reported phases are from the measured ones](verification/gr035_fringe.svg)

`doppio-fringe` is a port of frifit as it stood on 2015-08-14 (commit `622de0c`, the version behind the
GR035 analysis), checked against frifit itself run under the Python 2.7 stack of 2015
(`tools/oracle/fringe_frifit.py`). The only visibilities left are those of one baseline, Torun-Svetloe,
sub-band 5, for MEX, J1232-0224, J1222+0413 and CAL5, correlated twice: without and with the ionosphere in
the correlator model. The ten-station data set of the paper is gone, so Fig. 14 cannot be re-derived from
visibilities.

- **frifit 2015 reproduces its own output of 2015-06-08 for delays and flags, not for phases.** On all
  eight runs the delays and the kept epochs equal the text files frifit wrote that day. The phases differ
  by 0.06-0.78 rad, the raw ones before connection too: the settings of that run were not recorded.
- **doppio with `--frifit all` reproduces frifit 2015** to rounding: delays, phases and SNR per scan;
  the one-class SVM's decision values within 2e-3 and the same flags; the Kalman filter and its
  Chebyshev cross-validation; the dirty image, the ambiguity search and the Gaussian fit of the solve
  (`crates/doppio-fringe/tests/frifit.rs`, 8 tests). End to end, the delay file of `T6Zc.CAL5.sub5` is the
  one of 2015-06-08 line for line (`crates/doppio/tests/fringe.rs`).
- **What frifit's defects did to these data.** Flagging always removed a tenth of the points, rounded up
  (95 to 85 for J1232-0224, 70 to 63 for MEX, 10 to 9 and 5 to 4 for the two short runs); doppio's robust
  flagging removes none of them on any of the eight runs, and of the two long ones it flags any one point
  moved by 20 ns, alone (in runs of 5 to 15 points it can miss an outlier at an end or next to a scan gap).
  The phase frifit reported was the Kalman filter's state, not the measurement: up to 0.96 rad off
  (rms 0.12) for MEX and 0.08 rad (rms 0.01) for the calibrator, 0.65 and 0.24 rad with the ionosphere in
  the correlator model.
- **The solve has an oracle in parts.** frifit's dirty image, ambiguity search (with its half-turn steps)
  and Gaussian fit are reproduced on its own inputs. Its least squares and the solution of an epoch as a
  whole have no oracle; they are checked on a synthetic epoch (ten baselines up to 7000 km at X band, a
  source 0.5 mas off): both estimates find the offset within 0.02 mas, frifit's formal errors are 2 pi
  times the default ones, its image widths 1/7.06 of the fitted ones
  (`crates/doppio-fringe/src/solve.rs`). One baseline cannot measure what any of this did to a position.
- **Not compared with frifit:** `--peak poly9` (frifit's `line`; the oracle ran `continuum`). The delays
  of Mars Express in the figure above are fitted with it; with the default parabola they are 3.7 ns
  higher in the first interval, and on a flat spectrum `poly9` is off by up to 0.10 lag (3.1 ns).

| id | what frifit did | where |
|---|---|---|
| `no-detection-limit` | took every lag peak for a fringe, however low, and never looked for a fringe rate | `frilib.py:1586-1612` |
| `flag-tenth` | flagged the lowest tenth of the SVM's decision values, outliers or not | `frilib.py:1834-1845` |
| `kalman-state-phase` | reported the Kalman filter's state as the phase | `frilib.py:2023-2028` |
| `peak-wrap` | a peak in lag 0 took its neighbor from the last lag | `frilib.py:193` |
| `half-turn-ambiguity` | searched ambiguities in steps of pi, by unweighted residual norm | `solve.py:2159-2168` |
| `sigma-unweighted-radians` | least-squares errors unweighted, in radians instead of cycles | `solve.py:1687-1688` |
| `gauss-sigma-third` | image errors: the fitted Gaussian width, a standard deviation, over 2 sqrt(2 ln 2) and over 3 | `solve.py:1773-1774` |

The first four act in `doppio fringe`, the last three in the solve (`doppio_fringe::solve::solve_epoch`),
which no command runs. On the GR035 spectra every fringe is detected (the lowest `detection` is 20 on
the quasars and over 400 on Mars Express, against a limit of 7), so the first changes nothing there. One
more defect has no id: without an offset window frifit's ambiguity search
searched nothing (`solve.py:2162`). It is `AmbiguityOptions::legacy_window_required`, reproduced by the
oracle; an epoch's solution always passes a window, as frifit's GR035 call did.

**The GPU.** The feature `gpu` of the crate `doppio-fringe` computes the dirty image with wgpu (Metal,
Vulkan, DX12), in f32 with the phase reduced to a turn before the cosine. It is a library feature: the
`doppio` command, the wheel and the release archives are built without it, CI does not build it, and it
has run on Metal only. Against the f64 image (`tests/gpu.rs`: 10 baselines up to 8000 km in u and v at
X band) the largest difference, over the sum of the weights, is 2e-6 on frifit's grid (200 pixels of
0.1 mas) and 3e-5 at 256 pixels of 1 mas; it grows with the turns of phase across the grid, to 5e-4 at
4000 pixels of 1 mas, where the brightest pixel is still the same. One image is at most 5792 x 5792
pixels. Timings on an Apple M5 Pro (`cargo run --release -p doppio-fringe --features gpu --example
image_bench`), in ms:

| grid | baselines | CPU, 1 thread | CPU, all cores | GPU |
|---|---|---|---|---|
| 200 x 200 (frifit's) | 10 | 2.0 | 0.4 | 0.5 |
| 200 x 200 | 45 | 11 | 1.0 | 0.4 |
| 1000 x 1000 | 45 | 280 | 25 | 2.7 |
| 2000 x 2000 | 45 | 1120 | 73 | 5.5 |
| 4000 x 4000 | 45 | - | 291 | 13 |

At GR035's size the GPU buys nothing; it starts to matter for fine grids over wide fields or many
epochs. The rows with 45 baselines time the image alone: an epoch's solution searches the ambiguities by
brute force and refuses more than 16 baselines (2 s at 16). Fringe fitting itself takes milliseconds per
baseline.

## Phase referencing

`doppio phaseref` is checked on simulated runs (`crates/doppio/tests/phaseref.rs`; the simulator
is `doppio_image::synth`, its files are written by `doppio::phaseref::synthetic_idi`) and on one
public observation with published positions ([below](#a-public-observation-eg069f)). The run of
the tests: five stations (near the VLBA's Mauna Kea, Los Alamos, St. Croix, Brewster and
Fort Davis) nod for 2.9 hours at 8.4 GHz between a 2 Jy calibrator (60 s every 220 s), a 0.2 Jy
target 2 deg north of it and a 0.2 Jy check source 1.7 deg to its south-east, two bands
of 16 MHz in 1 MHz channels, 0.5 Jy of noise per channel and 10 s.

![Simulated phase referencing: station delays, the calibrated target, and position errors with and without a zenith-delay error](verification/phaseref.png)

- **What every source shares is removed.** With clocks up to 42 ns off and running by up to
  0.9 ps/s, the station solutions are the clocks that were put in (delay, rate and phase within
  their errors: normalized scatter 0.9 to 1.1 over 392 solutions), all 384 gaps between solutions
  are bridged though the phase turns up to 1.7 times in each, and without noise the target comes
  back to a millionth of a mas. With noise, over 300 realizations, (fitted - true) / sigma has:

  | | mean | rms |
  |---|---|---|
  | target, east | +0.03 | 0.98 |
  | target, north | +0.06 | 0.99 |
  | check source, east | -0.05 | 1.03 |
  | check source, north | +0.02 | 1.05 |

  The errors are the Fisher errors of the position fit, 0.0026 mas east and 0.0067 mas north.
  The noise of the calibration (0.9 deg per station solution against 36 deg per visibility of
  the target) adds a tenth of that, 0.0003 and 0.0007 mas, which the output now gives beside
  them; with a weak calibrator it is most of the error ([below](#bands-and-hands-together)).
- **What they do not share is not, by the amount geometry predicts.** A zenith delay left in the
  model of one station (Mauna Kea, where the sources rise from 20 to 60 deg) reaches each source
  through the mapping function `1 / sin(el)` at its own elevation. After the calibrator is taken
  out, the delay left is the error times the difference of the mapping function between source
  and calibrator, and the offset it mimics is the least-squares fit of `-2 pi (u l + v m)` to
  those phases. Predicted and measured without noise, east and north [mas]:

  | zenith delay | source | delay left, at most | predicted | measured | sigma of the fit |
  |---|---|---|---|---|---|
  | 50 ps (1.5 cm) | target | 3.2 ps | -0.0034, -0.0002 | -0.0035, -0.0003 | 0.0026, 0.0066 |
  | 50 ps | check | 9.0 ps | +0.0211, +0.0196 | +0.0209, +0.0195 | 0.0026, 0.0067 |
  | 200 ps (6 cm) | target | 12.7 ps | -0.0137, -0.0010 | -0.0138, -0.0012 | 0.0026, 0.0067 |
  | 200 ps | check | 35.9 ps | +0.0846, +0.0784 | +0.0779, +0.0758 | 0.0029, 0.0076 |

  At 1.5 cm the two agree to 4 %, and to better than 1 % once the prediction takes the
  calibrator's mapping function where the transfer has it, on a straight line between two scans.
  At 6 cm the phases left reach a third of a turn and the linear prediction is 8 % high for the
  check source. With noise the check source is 11 sigma (1.5 cm) and 31 sigma (6 cm) from where
  it is, the target 0.3 and 4.8: **the bias of the check source, 0.029 mas per 1.5 cm of zenith
  delay at one station in this geometry, is the number a fit of station errors has to bring
  down.** It is 8 times that of the target here, because of where the two lie relative to the
  calibrator: a check source shows that an error is there and its size, not the target's bias.
- **The position is relative to the calibrator as assumed.** A calibrator 0.3 mas east and
  0.2 mas north of its coordinates moves the target by (-0.3014, -0.2017) mas and the check
  source by (-0.3016, -0.1973) mas.
- **Phase connection.** With the target observed for 40 minutes between calibrator scans, the
  prediction of two scans across the gap is good to 1.7 rad and all 24 such gaps are refused by
  them: the 14 400 visibilities of the target are left out and counted, none is wrapped by
  guess, and the check source, still in gaps of 220 s (0.15 rad), is calibrated. The whole run
  ([below](#connection-over-the-whole-run)) bridges the 24, the short gaps having fixed the
  rates, and the target is 1.4 and 0.1 of its errors from where it was put. A phase slip of 0.4 turns between two
  calibrator scans is flagged as a jump, and a station that records noise has no solutions.
- **Frequency.** A line 5.5 MHz from the middle of its band, under clocks of tens of ns, is
  calibrated to 5e-8 of its amplitude; applied at the middle of the band the solution would be up
  to 3.1 rad off (`the_solution_is_applied_at_the_frequency_of_a_line`).
- **Signs.** The simulator's baselines are the negative of `doppio_model::uvw` (station 2 minus
  station 1) to a micrometer; a station 20 ns late has the phase slope `-2 pi 20 ns` over the
  band on its baseline to the reference and a delay of +20 ns in the solutions, where
  `doppio fringe` reports -20 ns for the same spectra (`doppio_fringe::antenna`). A UVFITS file
  is the conjugate of that with the same baseline (AIPS Memo 114, section 2.1): the run above,
  written as AIPS writes it, gives the station that is 31 ns late +31 ns again
  (`files_in_and_out`). That rests on the memo: no file written by AIPS with known station
  delays was read.
- **Station solutions on their own** (`doppio_fringe::antenna`): over 200 realizations the
  errors of phase, delay and rate are their scatter (0.9 to 1.1); a station without fringes is
  flagged, not guessed. Near the detection limit the errors are a few percent too small. The
  rms of (fitted - true) / sigma over 3000 realizations, 45 integrations of 2 s in 32 channels,
  every baseline at the signal to noise given:

  | stations | signal to noise of a baseline in the scan | phase | delay | rate |
  |---|---|---|---|---|
  | 8 | 6 (below the detection limit of 7 on 9 % of the stations) | 1.06 | 1.03 | 1.05 |
  | 8 | 7 | 1.04 | 1.01 | 1.03 |
  | 8 | 10 | 1.03 | 1.00 | 1.01 |
  | 8 | 20 | 1.02 | 0.99 | 1.00 |
  | 4 | 10 | 1.02 | 1.01 | 1.01 |

  (150 realizations, as in a first look at this, give 1.13 at 8 stations: the errors of the
  seven stations share the reference station and do not average like 1050 independent ones.)
- **A detection is not yet a solution.** A strong station that is on source for 2 of the 45
  integrations of a scan is detected on all its baselines and determines no rate. Started along
  the strongest detections, the fit put two healthy stations more than 6 sigma off in 115 and
  118 of 300 realizations and called them solved. Started along the baselines that determine
  the most, and with every station tried at every other rate afterwards, it has none off by
  5 sigma in 600, and the errors of those stations are their scatter (0.9 to 1.1;
  `a_station_late_on_source_does_not_mislead_the_others`); in 40 such cases of 300 realizations
  each (the station early or late, 2 to 6 integrations, three signal levels) no solution is off
  by 6 sigma and no scan is lost. Through the pipeline, with that station at 4 times the gain
  in the last 6 s of every calibrator scan: 0 of 900 solutions of the other stations off by
  6 sigma, no gap of theirs refused (`a_station_late_on_the_calibrator_spoils_no_other`). Nor
  does that station cost the others their solutions: whether another rate is as good is asked
  of the baselines whose sampling can tell the two apart, not of a sum that the strong short
  station dominates (which refused 84 % of the healthy solutions beside a station at a signal
  to noise of 30 in 4 integrations). In 8 such cases of 100 realizations (the others at 10 to
  20, the station at 15 to 60 in 3 to 6 integrations, early or late) the full stations have a
  solution wherever they have one with that station left out, 200 of 200 each, and none is off
  by more than 3.7 sigma (`a_strong_short_station_costs_the_others_no_solution`). A
  station with fringes in two bursts has a second rate that fits 96 % as well, and no solution
  at any signal to noise (`a_rate_that_is_not_unique_is_not_a_solution`); a baseline 150 ns off
  the others is left out and the stations are solved
  (`a_baseline_that_does_not_close_is_left_out`).
- **Sources at the same time, files of the other direction.** A target observed together with
  its calibrator has scans of its own (13 fits, none failed; cut by the change of source, every
  integration was a scan and every fit failed: `sources_observed_at_once_keep_their_scans`). A
  FITS-IDI file with projections of station 2 minus station 1 gives the same positions and a
  warning, in `image`, `position` and `phaseref`; one without station coordinates says that it
  could not be checked (`projections_that_run_the_other_way_are_turned`).

### A public observation: EG069F

EVN experiment EG069F (e-EVN, 5 GHz, 3 December 2013, correlated at JIVE with SFXC): eight
stations nod for 2.5 hours between the calibrator J1818+5017 (1.5 of every 5 minutes), the weak
star AM Her 0.56 deg away and, every fifth cycle, the check source J1809+5007 at 1.49 deg. The
file is `eg069f_1_1.IDI` of the [EVN archive](https://doi.org/10.48717/4796-nx26) (944 MB, kept
outside the repository): 8 bands of 16 MHz in 32 channels, RR and LL, 2 s. Gawroński et al.
(2018) publish the positions of both sources at this epoch, 46 + 29 mas and 13 + 14 mas from
the coordinates the file was correlated at.

```
$ doppio phaseref eg069f_1_1.IDI --calibrator J1818+5017 --target AMHER --check J1809+5007 \
    --check-position 18:09:15.0691825 +50:07:28.20155
solutions     reference JB; 30 intervals (one per scan) x 8 bands: 1604 station solutions, 68 not detected, 8 without data
connection    1550 of 1550 gaps between solutions bridged (1547 by the rates of two scans, 3 by the whole run)
              the phases miss the predictions by 22.9 deg rms, 1.8 times the errors of the fits (1550 gaps, bridged or not)
note: reference station JB: EF has the most visibilities of the calibrator and no solution to hang the others on in 8 of 240 fits
$ doppio phaseref eg069f_1_1.IDI --calibrator J1818+5017 --target AMHER --check J1809+5007 \
    --check-position 18:09:15.0691825 +50:07:28.20155 --polarization LL
solutions     reference JB; 30 intervals (one per scan) x 8 bands: 1664 station solutions, 0 not detected, 8 without data
              8 detected and NOT SOLVED: 8 with another rate that fits as well
connection    1608 of 1608 gaps between solutions bridged (1592 by the rates of two scans, 16 by the whole run)
              the phases miss the predictions by 24.5 deg rms, 1.9 times the errors of the fits (1608 gaps, bridged or not)
```

| | offset east [mas] | offset north [mas] | minus published, east | north |
|---|---:|---:|---:|---:|
| AM Her, published (formal errors) | -45.97 +- 0.24 | +28.66 +- 0.20 | | |
| AM Her, RR (the default) | -45.93 +- 0.50 | +28.38 +- 0.31 | -0.09 | -0.42 |
| AM Her, `--polarization LL` | -45.47 +- 0.49 | +28.56 +- 0.45 | +0.37 | -0.24 |
| J1809+5007, published (formal errors) | -12.80 +- 0.02 | +14.41 +- 0.02 | | |
| J1809+5007, RR | -12.40 +- 0.07 | +13.97 +- 0.08 | +0.27 | -0.58 |
| J1809+5007, LL | -12.38 +- 0.06 | +14.07 +- 0.08 | +0.29 | -0.48 |

Offsets are from the phase centers of the file; ours with the bootstrap error. The paper moved
its positions by -0.13 and -0.14 mas for a newer position of the calibrator than the one the
file was correlated with; the differences in the last two columns have that taken out. So has
`--check-position`: it is the published position of J1809+5007 relative to the calibrator as the
file has it, -12.67 and +14.55 mas from the phase center, worked out from this table. A run
takes 5 to 6 s. In LL every visibility of the target and of the check source is calibrated (6
of 6 check scans); in RR Torun is not detected in 60 of its 240 fits and its visibilities
there are left out (33 280 of 529 984 of the target).

- **The target is recovered within its error**: 46 mas and 29 mas to 0.1 to 0.4 mas, in both
  hands, against errors of 0.3 to 0.5 mas (ours) and 0.2 mas (published). The star is 0.3 mJy
  and nothing was known of where it is.
- **The output still says not to rely on the formal errors**, for the check source:
  `DO NOT TRUST  this position: the check source J1809+5007 is 7.7 sigma from the position given
  for it (0.639 mas)` in RR, 6.4 sigma (0.560 mas) in LL, 7.1 sigma with `--combine hands`
  (0.597 mas) and `--combine all` (0.598 mas); with `--mount YS=nasmyth-right` added, 7.1 sigma
  (0.599 mas) with either. Without `--check-position` it is measured from the coordinates in the
  file, 185 sigma and 18.7 mas in RR.
- **The check source is not, and why is not known**: 0.3 mas east and 0.5 mas south of the
  published position in both hands, 4 to 7 of its own errors, at 1.5 deg from the calibrator
  and 5 GHz; the two hands agree on it to 0.1 mas, so it is not noise. What is left is tied to
  stations and steady in time: at the published position the phase on Effelsberg-Onsala is -22
  to -45 deg in each of the six scans and both hands, on Effelsberg-Jodrell Bank -5 to -15
  deg, and leaving out Noto alone moves the source by +0.6 mas (RR) and +0.5 mas (LL) east.
  That suits an error of station coordinates or the structure of the calibrator (which the
  paper modeled and this takes for a point) at least as well as the atmosphere: 40 deg at
  5 GHz are 22 ps, and between directions 1.5 deg apart the mapping function differs by about
  5 % at an elevation of 40 deg, so a zenith delay would have to be off by 0.4 ns (13 cm) at
  one station, steadily for 2.5 hours. The paper's own systematic errors, which its formal
  errors leave out, are a fourth candidate. None of them is separated here.
- **A scan the fit refuses.** In the calibrator scan at 17:34:40 UT Effelsberg, the most
  sensitive station, has fringes in two bursts of about 12 s, 30 s apart, with weaker ones of the opposite sign
  between them, as from a dish moving across the source. Rates 33 mHz to either side fit LL as
  well as the right one: its baselines keep more than 80 % of their coherence there in all 8
  bands, and at no other rate of any other station and scan of the file. The fit used to take
  one of them, call it
  solved with an error of 1.6 deg, and the connection then refused the gaps on both sides: 99
  of 1616 gaps in LL. Now Effelsberg has no solution in that scan (in RR it is not detected
  there), and because it would take the others with it as the reference, the run hangs them on
  Jodrell Bank and says so: every gap is bridged in both hands. With `--reference EF` the scan
  is lost for all stations (56 `where the reference has another rate` in LL, 54 `on baselines
  that do not lead to the reference` in RR), and the positions move by 0.02 mas at most.
  **Joining the hands must not hide it**, and first did: RR has next to nothing of Effelsberg
  in that scan, and its noise in the sum brought the other rates below the 80 % in two bands.
  `--combine hands` then called them solved at +6.69 +- 0.10 and -6.52 +- 0.08 ps/s (the scans
  on either side: 0.00 +- 0.02) and bridged one gap with 4 turns. Each band and hand of a
  joint fit is now asked by itself too: the scan is refused in all 8 bands (and in the one fit
  of `--combine all`), no solved rate of the run is above 0.35 ps/s, and with `--reference EF`
  the 56 solutions of the other stations in that scan are refused with it.
- **What the file taught the reader**, all fixed and tested: its primary header is that of
  random groups without groups (it was taken for UVFITS); the weights are the third component of
  the data, not a `WEIGHT` column; the reference date stands with the array table; and with
  its baselines as station 1 minus station 2 its phases are the conjugate of what an AIPS
  UVFITS file has (AIPS Memo 114), where one reading was assumed for both, so that both sources
  first came out mirrored through their phase centers. `image`, `position` and `phaseref` now
  check the direction of the projections of every FITS-IDI file against its station coordinates
  (this file passes), turn them around when it is the other one, and say so.

### Bands and hands together

`--combine` is checked on a simulated run (`crates/doppio/tests/combine.rs`; the run is
`doppio::phaseref::weak_calibrator`, the example `weak` writes it) and on EG069F. The run: three
12 m stations (AA and BB alt-azimuth, CC equatorial), 4 bands of 32 MHz at 8.4 GHz, RR and LL,
an hour; the calibrator in scans of 60 s every 300 s at a signal to noise per band and hand of
9 on AA-BB and 3.6 on the baselines to CC; a bright source (115 and 40) for 3 minutes at both
ends; every station, band and hand with a phase anywhere on the circle and a delay of a few ns
of its own, and clocks tens of ns off.

![Simulated run on a weak calibrator: detection of the weak station, phase errors against the number of bands and hands in one fit, gaps bridged](verification/combine.png)

- **It solves where per band does not.** Per band in RR: BB in 44 of 44 fits (6.0 deg), CC in 0
  of 44, and two scans bridge 0 of BB's 40 gaps. All together: 22 of 22 station solutions,
  coherence 1.00 and 1.01, and two scans bridge BB's 10 gaps and 4 of CC's 10; its rate error
  over 300 s is a fifth of a turn. What two scans leave open the whole run decides
  ([below](#connection-over-the-whole-run); the pale bars): BB's 40 per band, which gives the
  target one baseline, and CC's other six, which gives it all three.
- **The gain is the square root of what is joined.** Median phase error of BB per band and
  hand over that of the joint fit, mean of 6 runs: RR and LL 1.42 (1.41), 4 bands 2.04 (2.00),
  all eight 2.88 (2.83).
- **The errors are the scatter**, over 120 realizations, (fitted - true) / sigma:

  | | mean | rms | rms without the calibration's part |
  |---|---|---|---|
  | station phase (2640 solutions) | -0.03 | 0.99 | |
  | station delay | -0.02 | 1.10 | |
  | station rate | +0.02 | 1.01 | |
  | target, east | -0.09 | 0.95 | 1.16 |
  | target, north | +0.01 | 0.91 | 1.01 |
  | check source, east | +0.08 | 1.00 | 2.53 |
  | check source, north | -0.27 | 1.02 | 1.90 |

  The truth of a solution is the clock plus what the electronics of the station have in common
  over its bands and hands. The errors of the positions are the Fisher errors with the
  calibration's part in quadrature; the Fisher errors alone are up to three times too small
  for the 1 Jy check source. Positions are fitted in the lobe of the phase center: an hour of
  three stations leaves the neighboring lobes of the 0.3 Jy target nearly as good, and the fit
  marks it `AMBIGUOUS`. Without noise both positions come back to 1e-5 mas. (The mean of -0.27
  is 2.9 of its own error of 0.09; with the gaps that two scans bridge alone it was -0.22, and
  nothing was found behind it.)
- **A band that is off shows by the predicted amount.** One band of one hand of BB turned on
  the calibrator after a correct alignment, coherence measured (predicted `|7 + exp(i e)| / 8`):
  60 deg 0.949 (0.944), 100 deg 0.866 (0.862), 180 deg 0.743 (0.750); the warning below 0.90
  names the station, band and hand.
- **Feed rotation, sign and mounts.** With almost no noise, RR minus LL of the solutions parts
  over the hour by up to 28 deg at BB and 46 deg at CC, as minus twice the difference of the
  parallactic angles says to 0.6 deg (CC, equatorial, has none of its own); taken out it stays
  within 0.06 deg. Left in, the coherence of the joint fit is 0.87 and 0.95 and the alignment
  moves between the two bright scans; CC taken for alt-azimuth gives 0.35.
- **A delay ambiguity is refused, not guessed.** Two bands 64 MHz apart leave lobes of 10.4 ns.
  Over 12 runs of 11 scans BB is solved in 132 of 132; CC is solved in 82 and has
  `delay_ambiguous` in 45; no solution is off by 0.3 of a lobe.
- **Bright scans that disagree.** With LL of BB drifting from RR by 150 deg an hour, the two
  bright scans differ by 68 deg in each band and hand (half of 136, as predicted), 100 times
  their errors: all eight are reported, the alignment is interpolated and the coherence stays
  above 0.97. With the first scan alone it is 0.80, with a warning.
- **Bright scans that agree are seen to.** The common delay of a scan is a mean of noisy
  single-band delays; the difference of two scans, times the distance of the outer bands, can
  pass half a turn, and phases wrapped before the comparison then show a move of 145 deg that
  is not there. The two scans are now brought to one common part first, the delay between them
  taken from the delays. Electronics that do not move, 600 runs each (half with a band missing
  in the second scan): bands at 8.40, 8.44, 8.48, 8.60 GHz of 8 MHz and at 8.2, 8.4, 8.6,
  8.9 GHz of 32 MHz, bright-scan signal to noise from 58 and 20 down to 12 and 8 per band and
  hand: no change above 0.5 rad in any (largest 0.46), 13 to 17 runs with something reported
  at 3 sigma, and a true move of 1.2 rad seen in 1199 of 1200. In the whole run with the wide
  bands (24 runs) the check source keeps 0.96 to 1.00 of its amplitude on every baseline.
- **A bright scan with a band missing is used for the rest.** LL of BB drifting by 90 deg an
  hour, band 1 RR of BB flagged in the second bright scan: the scan used to be dropped for BB
  without a word, and the drift went unseen. Now a warning names the band, hand and scan, 7
  bands and hands are reported as moved, and the coherence is 0.99 (1.00 with the scan
  whole), the check source at 0.99 of its flux.
- **The alignment source is chosen by its errors.** With CC missing from the bright source,
  the bright source is still chosen in 24 of 24 runs (worth 7.9 against 3.7 for the
  calibrator, which finds CC in a band and hand now and then and used to win by the count of
  stations). The target is refused as a source to align on.
- **A hand or band that is noise does not hide a rate that is not unique.** A station with
  fringes in two bursts in one hand and none in the other (and the same over 4 and 8 bands), 60
  runs each: the piece alone is refused in 43 to 58; the sum alone passed 10 to 44 of them,
  17, 5 and 5 at a wrong rate; with each piece asked, all 180 are refused and none is wrong,
  and the steady source next to it is solved in 180 of 180.
- **Linear feeds keep the amplitude at every feed angle** (`tests/linear.rs`). Three stations
  with linear feeds on an X-Y, an equatorial and an alt-azimuth mount for 7 hours, all four
  products under circular labels, each feed leaking a tenth into the other, the bright source
  polarized by 4 %. One labeled hand holds 0.001 to 1.000 of the check source, the cosine of
  the angle between the feeds to 1e-4. The four products together hold 0.989 to 1.014 on every
  baseline in every scan (117), with the stations found linear from the cross hands (1.39 of
  the parallel hands as labeled, 0.14 after) and all 158 gaps bridged. The phase between X and
  Y comes back as simulated: 108 measurements, the furthest 17 deg off (the leakage; without
  it, and with the source polarized by 10 %, 0.3 deg). With the third station circular, the
  mixed baselines hold 0.993 to 1.011; with one station's feeds a quarter turn on, that is
  found and said, 0.995 to 1.005.
- **Signs of the linear feeds.** Products made feed by feed from the field (`X` at the feed
  angle, `Y` a quarter turn on, `Y` ahead by `d`): the estimator returns `d` as put in on
  baselines of two linear stations and of a linear and a circular one, and the converted hands
  turn as RR and LL of circular feeds do. With the feed angles of the other sign `d` comes
  back half a turn off; with `d` of the other sign the cross hands do not empty.
- **Solutions with linear feeds are unbiased.** The weak calibrator with linear feeds, 300
  realizations, 6600 station solutions, (fitted - true) / sigma: phase mean +0.01, rms 1.03;
  rate +0.01, 1.01; target and check positions rms 0.97 to 1.03. The delays have rms 1.37:
  the delay between X and Y of the one bright scan is the same for a whole run and in no
  error bar; about the mean of their run they have 0.96 (0.95 expected), and it is the same
  on the target, where it cancels.
- **Phases between X and Y that step and drift** (`tests/linear.rs`, `doppio::xy`). Linear
  feeds under circular labels, two bright scans 100 minutes apart, the weak calibrator every
  300 s, and a target that is a tone of 6 Jy in one channel, all in the hand R. The Y feed of
  one station is set anew in a scan of the check source (another phase in every band, 1.2 to
  2.6 rad, and 1.5 ns), that of a second in the middle of a target scan (1.3 to 2.4 rad), and
  two feeds drift by 0.3 and 0.4 rad an hour. With `--target-circular R` and no station
  named, 100 realizations: the feeds are found linear and the two steps at their stations in
  all 100, each inside its reported interval. In this geometry none of the phases come
  from the wrong side of a step. A step inside a calibrator scan can still leave integrations
  on the wrong side because the scan average cannot locate it. In these trials every
  calibrator scan has a phase at its midpoint. The largest error there is 14.8 deg,
  which keeps at least 0.989 of the calibrator on every baseline, band and scan (0.95
  asked). All 4000 station solutions are there. The mean errors in phase, delay and
  rate in units of their uncertainty are −0.079, +0.015 and −0.032. Their rms values
  are 1.349, 1.225 and 1.009. A station's phase and delay include half the error in
  their X–Y counterparts, a contribution missing from the error bars that cancels
  on the target. Removing this contribution gives −0.014 and 1.003 for phase.
  The level of the tone is measured on the calibrator's scans, to 2 deg,
  and that is in every phase the tone gives. With the tone in a zoom band of another file and
  none in the data: 0.995, 6.5 deg. The same run from its two bright scans alone is refused
  (the phases step at all three stations, by 119, -135 and 39 deg, and nothing of the
  calibrator is left between them), and one labeled product with `--combine bands` solves 38
  of 40.
- **What the tone is, from the scans** (`tests/linear.rs`). The same run with the tone taken
  for L: it is 179, -179 and 177 deg from the calibrator's scans at the three stations, each
  to 2 deg over 20 scans or more; a warning says it is the other hand, that is taken out, and
  the calibrator keeps 0.997 (the run was refused before). A tone that is an ellipse of axial
  ratio 2, taken as R: it is off by up to 39 deg, by another amount at each station, and
  changes as the feeds turn; the level and its rate per station are taken out and the
  calibrator keeps 0.987 in four runs, against 0.79 with the tone as the hand gives it. The
  target under three names, one per pointing: all three are the tone, the step inside a scan
  of the second name is found within that scan, and the calibrator keeps 0.998; without a
  word of a tone the two other names are not measured as unpolarized sources.
- **Bright scans in another state** (`tests/linear.rs`). Two stations whose Y feed has
  another phase in every band (1.1 to 2.4 rad) and 8 ns more on the three scans of the bright
  source than on the scans between them: four steps at each, all at an end of a bright scan,
  each reported as between the scans of BRIGHT and CAL and as no more than that; the
  calibrator keeps 0.996 with the delay of its own scans (0.5 ns off at the most). This
  assumes that X is stable. A change in X can invalidate the band and hand alignment,
  which still refers to X across the step. The step warning calls out that risk.
- **Weak-scan regressions** (`tests/linear.rs`, `doppio::linear`, `doppio::xy`). One channel
  at four times its usual amplitude in one of four bands leaves BRIGHT available for
  the feed fit. With only that channel left, the refusal names BRIGHT. Tests also cover
  the leverage of precise scans on a tone, a step after the last tone, drifts of 190
  and 220 deg, a disagreement visible only across bands, and uncertain scan edges.
- **The parts of that.** Weak scans whose products are found together where one alone is
  found in 5 of 300, with phases that are 1.03 of their errors (`doppio_fringe::antenna`).
  The pairs of products return `d` on an unpolarized source and on a tone of either hand,
  half a turn off for the wrong hand, with an error that is the scatter (0.93 to 1.07 over
  2000). A drift of 2 rad an hour among scans of 0.3 rad is never cut in 200 runs (in 2 the
  scans do not tell it from a step, and the middle is then not known); a step of 2 rad among
  them is found in 189. A step of 1 rad among six scans of 0.15 rad is too small to be found
  in 411 of 500 runs, and is not followed as a drift: of the 2806 phases then given to 0.35
  rad, 6 are off by more than 3 of their errors. Two good measurements with a step between
  them are not joined by a line; a measurement of a tone with the step in its own data is
  taken out; after a step of 7 ns with no bright scan, the delay comes back from the tone 8
  MHz off the middle against four scans at the middle, within its error.
- **What cannot be done with linear feeds is refused.** No cross products; three equatorial
  mounts named linear (feeds always parallel: nothing says how far Y is ahead of X); a bright
  source polarized by 35 % (0.35 in the cross hands after the conversion, limit 0.25); a
  circular station named linear (its baselines contradict each other). Circular feeds with
  10 % leakage: 0.09, and nothing changes.
- **The kinds of the feeds are found or asked, not guessed** (`tests/linear.rs`, each a run
  that was wrong or refused before). One scan of the bright source: three linear stations on
  alt-azimuth mounts were taken as two circular and one linear (check amplitude 0.78 to 0.88),
  now found (0.995 to 1.036); an array that was refused though naming it worked is found; two
  X-Y mounts whose feeds stay parallel passed as circular and are refused. A linear and two
  circular stations against the reverse, and a feed 30 deg off its mount among linear ones:
  refused with both sets to choose from, right when named; with a second scan the first is
  told by the phases between X and Y staying put. A dead Y feed: refused, the station named.
  A phase between X and Y that goes a quarter turn where one of two scans measures none:
  refused (it was 0.80 of the amplitude without a word). A bright source polarized by 20 %:
  three linear stations are found (they passed as circular); a linear and two circular ones
  are asked (the wrong ones were taken).
- **What leakage costs.** Twelve runs, three linear stations on six sets of mounts, a tenth of
  each feed in the other. Every scan is made with the phase of its own time, so phases that
  leakage moves from scan to scan refuse no run: all twelve are made, the worst phase between
  X and Y is 10 deg off in the median, 17 deg at the most, the amplitudes are held to 10 %
  (0.905 at the least), and ten carry the warning for what is left in the cross hands.
- **Misses and a target that is not there.** Each scan of the calibrator at a phase of its own:
  the misses are 105 deg rms (random: 104) and the run says that no setting bridges them; the
  design case has 76 deg per band and 46 deg together, at 1.0 of the errors, and is not called
  random. A target of zero flux fits to 0.9 of its error: `NOT DETECTED`, no position; the
  check source of the same run, 104 of its errors, has one.

### Connection over the whole run

Where two scans leave a gap open, all scans of a station decide it together
(`doppio_fringe::whole`, tests there, in `tests/combine.rs` and in `tests/phaseref.rs`). The
series of the tests: 24 scans of 60 s every 270 s at 8.4 GHz, phases to 4 deg, rates to
0.1 ps/s (82 deg over a cycle), delays to 0.3 ns, a clock with a rate and a drift.

- **It bridges what two scans cannot, and nothing wrongly.** 300 realizations, 6900 gaps: two
  scans bridge 627 (9 %), the whole run 6899, none with a wrong number of turns. A gap that
  two scans bridged is opened again only where the run finds the errors of the rates larger
  than stated (39 of the 627 here, by chance), and is bridged with the same turns.
- **Phases without relation are not bridged.** Every scan at a phase of its own, 200 runs,
  4468 open gaps: 0 bridged, 0 called jumps, a scatter of 64 deg found, and what is needed is
  said (no cycle, scan or bandwidth closes them).
- **A jump is found, not smoothed over.** One step of 140 deg in the middle of a run, 200 runs:
  found as a jump in 199, left open in 1, never bridged; the 4400 other gaps all bridged, none
  wrong. A step of 100 deg before the second scan, where nothing is behind it to predict
  from, is seen from the scans after it: bridged in 6 of 200 runs (in those it is within 3
  errors of that prediction, and no wrong turn: the first phase is off by what a poor scan
  is), where it was 52 before the rule that a phase 3 errors from the better prediction
  stays open.
- **A phase that wanders is bridged less, never wrongly.** Random steps per cycle on top of
  the clock, 40 runs each: the run bridges 91 %, 91 %, 84 % and 31 % of the gaps at 5, 10, 20
  and 30 deg rms, and none from 45 deg on; 0 wrong at every level. (Two scans bridge 4 to 9 %
  by themselves at every level, by chance where the steps are large: 3 of their 50 at 120 deg
  are wrong. That is the test of two scans as it was, and the run leaves it as it is.)
- **What the target gains.** The simulated run of this page with a calibrator weak enough
  that two scans rarely decide (rates predict the phase 220 s on to 50 deg), 40 realizations,
  14 598 gaps: two scans bridge 5634 and the run 14 587, each with the turns of the clocks
  it was made with. The target keeps 229 368 visibilities for 57 060, its position errors
  fall by 1.94 (east) and 2.09 (north), and it is 0.95 of them rms from where it was put. In
  the weak-calibrator run per band, the target goes from nothing to its baseline with BB.
- **A prediction that is loose by turns.** Rates to 0.3 ps/s and a first gap of three cycles:
  every number of turns the prediction allows is followed (up to 64 each way; beyond, nothing
  is bridged). 300 runs: 4756 of 6900 gaps bridged, none wrong. With the nearest few alone a
  run could settle a whole turn per cycle off in every gap, which an independent review of
  this change found.
- **Too few scans.** Four scans are not fitted: nothing is bridged, and the cycle, scan
  length and bandwidth that would let two scans decide are given.
- **Rate errors larger than the fits state are found.** Where the rates say least (errors of
  140 deg over the cycle as stated, phases to 9 deg; two scans decide nothing), a series that
  is one turn per cycle off fits the phases as well as the right one, and rates with twice
  their errors made it the better one by more than the margin. The run now finds the factor
  (1 to 7) with the stiffness. Wrong of bridged, 12 000 runs each, before and now:

  | true rate errors | 12 scans, before | now | 24 scans, before | now |
  |---|---|---|---|---|
  | 2 times the stated | 176 of 97 566 | 0 of 3232 | 46 of 270 969 | 0 of 94 423 |
  | 2.5 times | 891 of 63 062 | 0 of 429 | 183 of 22 821 (1200 runs) | 0 of 27 785 |

  The price where the errors are right (1200 runs each): 8, 12 and 24 scans bridged 5642,
  12 991 and 27 581 gaps, and bridge 3661, 11 341 and 27 535. At the 82 deg over a cycle of
  the other tests, 1.5, 2 and 3 times the stated errors cost no wrong turn with 6 scans (of
  964, 505 and 110 bridged) or with 24 (of 920, 920 and 667), where 3 times had 5 of 446 with
  6 scans. (A gap that two scans bridged on the stated errors is opened again for this: one
  such gap that is wrong holds the run to it, 110 of 733 wrong at 3 times with 24 scans
  otherwise.) With phases
  of every station that jitter by 32 deg from one integration to the next in the
  weak-calibrator run, the run finds 1.5 to 2 times in half of the bands or more, warns, and
  bridges none of 87 gaps (all 40 without the jitter).
- **What is named for the open gaps is a floor.** 60 runs of 24 scans whose rate walks 90 deg
  over a cycle of 300 s, with a scatter of 10 deg: the run bridges nothing; 20 of them name a
  cycle, a scan length or a bandwidth. Observed again a little short of what each names (a
  cycle 15 % longer, scans 15 % shorter, 30 % less bandwidth), the run bridges 0, 0 and 6 of
  460 gaps; with what is named, 0, 3 and 3. It is the least that could bridge a gap, and the
  output says so.
- **Inside a gap that the run bridged**, the phase in the middle is off the straight line
  between the two scans by 1.2, 2.5 and 4.5 times the error of the line, for rates that walk
  10, 25 and 40 deg over the cycle (916, 522 and 113 gaps); the error given to the target has
  what the run found added, and the phase is 0.6 to 0.8 of it off.
- **What the model does not hold**, counted (wrong of bridged; 300 runs of 6 scans, 40 of 24):

  | | 6 scans | 24 scans |
  |---|---|---|
  | every rate off by 0.2 turns a cycle | 0 of 672 | 0 of 908 |
  | by 0.4 turns a cycle | 0 of 34 | 0 of 115 |
  | a phase that swings by 0.35 turns every 3 or 4 cycles | 0 of 0 | 0 of 0 |

  (The same runs had 5 of 355 wrong at 0.4 turns with 6 scans, and 7 of 18 and 32 of 89 with
  the swing every 3 cycles, before the errors of the rates were found: rates that do not fit
  are now taken for less.) Two cases are left. Rates with twice their
  stated errors that happen to lie no further apart than the stated ones allow say nothing of
  it: one such run of 12 scans in 3000 is a turn per cycle off in all 11 gaps. And short runs
  with long gaps under a rough atmosphere: gaps of 220 s alternating with 3, 6 or 11 times
  that, 6 to 12 scans, a phase that wanders by 30 to 80 deg rms in 270 s. One turn too many
  can make such a phase look straight, and a stiff phase is then the most likely. Of 96 such
  cases of 2000 runs each, ten had wrong turns: 12 of the 167 gaps that the run bridged in
  them (of 48 644 in all 96). With more allowed in runs under 24 scans it is 1 of 19 in those
  ten: little is bridged in such a run, and that little is not to be trusted. (Two scans by
  themselves, in the same ten: 159 of 73 673 wrong.) The price: three calm cases of the same
  kind (15 deg rms) bridge 9287 gaps for 13 073. The delays are
  not used: a dispersive delay moves against the phase, and a delay good to a quarter turn
  forced wrong turns in an independent review.

**Independent phase-connection follow-up.** The preceding counts describe the initial
implementation. The following checks use the review simulators in
`12-24-review-tools`, comparing complete decisions against the injected turns.

- In `rv73_mc under 480`, 38,400 runs had 414 wrong turns among the 125,998 gaps that
  two scans alone connected. Of those 414, the original run still accepted 79 wrongly.
  Checking successive rates before fixing turns corrected 190 and declined the other 224.
  This replay scores those 414 pairs specifically. It does not rule out a common rate bias
  that shifts all turns together. At three times the stated scatter, inspect the warning
  even when the median across stations looks good.
- In `rv73_fix` at eight regular scans with 9 deg phase errors, the ordinary likelihood
  range for runs with nominal rate errors recovered 5033 of 8400 gaps, up from 3661.
  At 1.5, 2, 2.5 and 3 times the stated rate errors it recovered 1526, 308, 126 and 42.
  Zero wrong turns in these five batches of 1200 runs. The wider range still applies to
  irregular runs and to fewer than eight scans.
- The 80% planning estimate is separate from the floor. With `rv73_need`'s model, 24 scans
  and a 600 s cycle, phase error 15 deg at 60 s and rate wander 40 deg, 18 of 21 trials
  suggested longer scans. At their median of 332.91 s, independent seeds 900–1099 connected
  4486 of 4600 gaps (97.5%). With a 300 s cycle, phase error 6 deg, wander 90 deg and
  scatter 10 deg, only the shorter cycle was offered. At the median 126.16 s it connected
  4537 of 4600 (98.6%). Zero wrong turns in both replays. Changes in the atmosphere and
  sparse measurements can invalidate predictions for a particular run.
- For the synthetic five-station visibility experiment (`rv73_e2e`, 2400 s on target,
  noise 0.5, six cycles), measure every bridged 2500 s gap including runs with too few
  visibilities to fit a position. At zenith-delay wander of 10 ps per square-root hour,
  only six of 1920 gaps in 40 runs connected, all in one realization. Their midpoint
  error was 18.3 deg rms, 3.70 times the original uncertainty and 0.72 times the revised
  one. The excess rate variance is also interpreted as a possible random walk of phase.
  At 3 ps, 959 of 1152 connected across 24 runs and the rms was 0.97 times the estimate.
  **Three cycles are less reliable.** At 3 ps only 132 of 576 connected, with a 7.2 deg
  rms miss. Including the spread of plausible stiffnesses reduced the rms standardized
  error from 2.50 to 1.47. On held-out seeds starting at 2000, 180 further runs at 3 ps
  gave 829 of 4320 connected, 0.88 times the stated error. Forty runs with clocks alone
  gave 960 of 960 at 0.74, and 90 runs at 5 ps gave 48 of 2160 at 1.43. None of the
  connected gaps had a wrong turn. Report these as conditional checks. A handful of
  surviving gaps cannot establish coverage. Check a second source before relying on
  these uncertainties.

**EG069F**, whose calibrator needs none of this, as a test that joining changes nothing it
should not. Aligned on NRAO512 (chosen by the run: one scan of 4 minutes, median error
0.24 deg), reference JB:

| | station solutions | median phase error | AM Her, east and north [mas] | J1809+5007 [mas] |
|---|---|---|---|---|
| RR per band | 1604 of 1680 | 1.15 deg | -45.93 +- 0.50, +28.38 +- 0.31 | -12.40 +- 0.07, +13.97 +- 0.08 |
| LL per band | 1664 of 1680 | 1.19 deg | -45.47 +- 0.49, +28.56 +- 0.45 | -12.38 +- 0.06, +14.07 +- 0.08 |
| `--combine hands --mount YS=nasmyth-right` | 1664 of 1680 | 0.91 deg | -45.70 +- 0.35, +28.47 +- 0.25 | -12.39 +- 0.06, +14.02 +- 0.07 |
| `--combine all` | 208 of 210 | 0.33 deg | -45.70 +- 0.35, +28.49 +- 0.26 | -12.39 +- 0.06, +14.02 +- 0.08 |
| `--combine all --mount YS=nasmyth-right` | 208 of 210 | 0.33 deg | -45.70 +- 0.35, +28.47 +- 0.25 | -12.39 +- 0.06, +14.02 +- 0.07 |

Errors are the larger of Fisher and bootstrap with the calibration's part (0.001 to 0.002 mas
here). The joint positions lie between those of the two hands and agree with both within the
errors; the target's error falls from 0.5 to 0.35 mas east. All gaps are bridged (201 of 201
with `all`, 1608 of 1608 with `hands`, where the 8 fits of Effelsberg in its scan of 17:34:40
are refused), every visibility of the target is calibrated in both (529 984, against 496 704
in RR per band), and the coherence is 1.00 at every station (0.99 at Yebes with the file's
mount). That figure is a check because the alignment is from NRAO512: with `--align
J1818+5017` it is 1.00 by construction, and the output says so. The file has no cross hands, so
that its feeds are circular is taken from its labels (a note). Torun's RR is dead
in two bands: it is aligned and fitted in the other fourteen. The phase error falls by 3.5
(16 bands and hands: 4 at best).
**The check source does not move**: 0.28 mas east and 0.53 mas south of the published position
(0.27 to 0.29 and 0.48 to 0.58 per hand). That rules out two more causes of its offset: bands
or hands that do not line up (coherence 1.00) and the noise of the calibration (0.002 mas).

The sign of the feed rotation, on the same data: RR minus LL of the per-band solutions of the
calibrator, about its mean over the run (one alignment), rms over 30 scans, median of the bands:

| station (mount) | left in | taken out | |
|---|---|---|---|
| Effelsberg (alt-azimuth) | 2.8 deg | 1.5 deg | |
| Medicina (alt-azimuth) | 4.3 | 1.8 | |
| Noto (alt-azimuth) | 6.5 | 2.0 | |
| Onsala (equatorial) | 8.2 | 2.4 | the reference, Jodrell Bank, turns |
| Westerbork (equatorial) | 7.7 | 1.6 | |
| Yebes (alt-azimuth in the file) | 19.7 | 13.7 | 1.7 as `nasmyth-right` |
| Torun (alt-azimuth) | 4.6 | 4.7 | its feeds turn 1.5 deg against Jodrell Bank's |

What is left, 1.5 to 2.4 deg, is the noise of the two solutions (1.6 deg). With the opposite
sign the scatter about doubles. The Yebes 40 m is a Nasmyth telescope and the file calls it
alt-azimuth: its hands follow the parallactic angle plus the elevation (`nasmyth-right`, code
4), and the joint fit shows the same (coherence 0.96 with the feeds left in, 0.99 as
alt-azimuth, 1.00 as Nasmyth). Torun's 4.6 deg are not feed rotation and stay: a drift between
its hands, which costs 0.2 % of coherence. In one hand per band, taking the feeds out (Yebes
as Nasmyth) moves AM Her by 0.02 mas at most and the check source by up to 0.04 mas, and brings
its two hands from 0.10 to 0.02 mas of each other north and from 0.01 to 0.04 east; the default
there still leaves them in.

Not verified: a DiFX file (the same checks apply to it, and a check source with a catalog
position shows a mirrored sky at once; no file written by `difx2fits` under 1 GB was found at a
public address without a login: the NRAO tutorial's `TL016B.idifits` is 3.8 GB, the other
public sets are UVFITS, Measurement Sets or raw correlator output); an X-Y mount on real data
(DiFX writes both kinds with one code, taken for east-west); a UVFITS file written by AIPS with known station delays
(the sign of delays from UVFITS rests on the memo; positions from a UVFITS file are verified on
MOJAVE's); amplitude calibration, flag tables, sources with structure, near-field targets; a
second public data set.

## JUICE, August 2024

[JUICE Doppler and delay checks](verification/juice.md) compare a one-way signal and a common wavefront with independent CSPICE calculations on August 3. The report also checks station differences on August 14 and 20 using digitized PRIDE measurements. It gives the effects of time tags and annual aberration separately.

## Reproduce

```
export DOPPIO_DATA=<store> DOPPIO_OFFLINE=1
cargo run -p doppio-validate --example gr035_offsets      # 18 s
cargo run -p doppio-validate --example em081c_offsets     # 25 s
cargo run -p doppio-validate --example gr035_doppler      # about 2 min
cargo run -p doppio-validate --example calc_end_to_end    # 40 s
```

The fringe oracle needs frifit's history (`../frifit/.git_orig`) and its GR035 debug files; it builds the
Python 2.7 environment of 2015 with micromamba and rewrites the fixtures of `doppio-fringe`:

```
tools/oracle/fringe_frifit_env.sh setup
tools/oracle/fringe_frifit_env.sh python -E -s tools/oracle/fringe_frifit.py
```

Each run aborts if one of its built-in checks fails and rewrites its JSON under `docs/verification/`.
`gr035_doppler` and `calc_end_to_end` also read observation files from `$DOPPIO_VALIDATION_DATA` (default
`.notes/downloads`, which is not in the repository): the complete ODF, level-2 and PRIDE Doppler products
and the vgosDB sessions. The reports name them.
