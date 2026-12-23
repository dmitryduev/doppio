# A radio telescope on the Moon as one more VLBI station

A design study, run on one laptop (Apple M4 Max, torch on MPS) in an evening, then checked independently and partly
re-made (see Independent check). It is a first pass, not a mission study. Every number below comes from a run of the
code in this directory or from a source listed at the end.

## The question

Artemis IV is to land crew near the lunar south pole in early 2028 and a base is planned there. China's LOVEX has
already obtained Earth-Moon VLBI fringes from lunar orbit (Hong et al., arXiv:2507.16317: a 4.2 m antenna on Queqiao-2,
X band, on-board passive hydrogen maser, SEFD about 50 000 Jy). What would one antenna at a lunar site, or in lunar
orbit, add to an Earth array for imaging compact radio sources; which design choices matter; and what does it cost in
compute to find out?

## The short answer

1. **The south pole is the wrong place for the sources VLBI people care about, and the right place for sources it
   cannot image.** A polar site sees only southern ecliptic latitudes. BL Lac, 3C 273, M87, OJ 287, 3C 84, 3C 454.3 and
   AO 0235+164 never rise there (smooth sphere, 2028: the margins for the near-ecliptic ones are 2-3 deg, the size of
   the 18.6-year swing of the lunar pole and of the horizon dip of a site a kilometer or two high). What it sees all
   month (ecliptic latitude below about -15 deg) has a projected baseline that never drops below 10-28 Earth
   diameters, 13 to 34 times the longest Earth baseline, and with that hole in the (u, v) plane the image improves
   little or not at all (0454-234: fidelity 0.57 without the Moon, 0.56-0.62 with it over all lunar elements and
   dishes; another truth 0.68 -> 0.72-0.75).
2. **Brightness temperature, a property of the sky and not of the design, decides whether there is any signal.** On a
   baseline B a component of brightness temperature T gives at most T / (3.09 B_km^2) mJy of correlated flux, at any
   frequency: 2.2 mJy per 10^12 K at the Earth-Moon distance. With a core at 2x10^12 K the lunar antenna is detected in
   13 % of its scans (only on projections below about 12 Earth diameters, whatever the dish up to 25 m); at 2x10^13 K,
   the most RadioAstron has reported, in 88 %. Interstellar scattering, which is not simulated, is predicted to take
   a further factor 0.34-0.62 off the full-distance visibility at 8.4 GHz on a typical line of sight away from the
   Galactic plane (0.86-0.93 at 22 GHz).
3. **Imaging works for sources within about 10 deg of the Moon's orbital plane, and what it needs is the passage,
   not a month.** When the Moon goes through the point opposite the source (or through the source) the projected
   baseline falls to 1.7-4.6 Earth diameters and turns through all position angles within a day or two. Fidelity at
   20 uas goes from 0.56-0.58 (Earth only) to 0.78 with one day on the passage, 0.95-0.96 with the four or five days
   ending on it, and 0.93-0.98 with the whole month (3C 279, 3C 273, OJ 287, AO 0235+164; six noise seeds for
   3C 279: 0.92-0.98). A day taken two or more days from the passage gives stripes and 0.56-0.61. Sources 17-19 deg
   from the plane (shortest
   projection 8-9 D) are recovered partly and unreliably (0.64-0.86), at 20 deg not at all. A knot moving 1 uas/day
   costs nothing in a week (0.95) and shows in a month (0.92, chi-squared 2.5). Flux changes are the harder problem:
   the two compact components varying by 5 % rms from one two-day span to the next, which scintillation surveys make
   ordinary and which the brightness temperature itself allows, take the month-long image to 0.86.
4. **What the Moon adds everywhere, for a bright enough source, is model-fitting resolution, not images:** with a
   week or a month an equal double is told from a single component down to 4-7 uas instead of about 200 uas
   (confirmed by an independent fit; thermal noise only, so optimistic on both sides). For a near-plane source that
   is the median over position angle, the worst angle being 23-31 uas; and at 8.4 GHz these separations are inside
   the predicted scattering disk of 7-11 uas.
5. Among the hardware choices, going from a LOVEX-class 4.2 m to a 12 m dish matters; 12 m to 25 m, system temperature
   40 to 90 K and bandwidth above 512 MHz barely do. For detection and for the double test near side, far side and
   orbit are equivalent; for imaging they are not (they see different halves of the month, and the far side needs a
   relay): over a month an orbiter, which sees nearly all of it, is best or equal best wherever the Moon adds
   anything.

## Method

Four files, plain functions:

- `geom.py`: geometry. Moon from SPICE (DE440s ephemeris, DE440 lunar orientation `moon_pa_de440_200625.bpc`, frame
  kernel `moon_de440_250416.tf`; selenographic coordinates in MOON_ME). Earth stations from ITRF2020-u2024 coordinates
  (`crates/doppio-station/data/itrf2020-u2024_vlbi.ssc`, reference-epoch positions, velocities ignored), rotated with
  astropy (IAU 2006/2000A). Sources from ICRF3 S/X. A surface site is a point on a 1737.4 km sphere; an orbiter is a
  two-body Keplerian orbit about the Moon. Visibility: source above 10 deg at the Earth station and not behind the
  Moon; above the local horizon (0 deg unless stated) of the lunar site and not behind the Earth; for the orbiter, not
  behind the Moon. Geometric positions, no light-time correction (1.3 km, 3x10^-6 of the baseline).
- `sim.py`: sensitivity, truth models, simulated visibilities, the imager and the double test.
- `run.py`: the study (`geometry`, `physics`, `triptych`, `sweep`, `summary`, `film`, `one`); `sweep.yaml` is the
  wandb sweep configuration for a cluster.
- `check.py`: the independent check (`geometry`, `sens`, `imaging`, `campaign`, `double`); `run.py` does not use it.

**Truth.** A blazar core region at 8.4 GHz: a core (0.26 Jy) and a knot 45 uas away (0.13 Jy) at brightness
temperatures T and T/2, a knot at 160 uas (0.40 Jy, 2x10^12 K, 59 uas across) and jet emission at 355 uas (0.60 Jy,
3x10^11 K, 186 uas). T = 2x10^13 K makes the two inner components 15 uas across, T = 2x10^12 K makes them 47 uas. The
layout is of the kind RadioAstron found in BL Lac at 22 GHz (features 40, 100 and 250 uas from the jet apex). All
angles scale as 8.4/nu (self-absorbed conical jet: flat spectrum, constant T_b), so in units of the fringe spacing the
source is the same at every frequency and frequency acts only through SEFD and coherence time. That is an assumption.

**Data.** One scan of one coherent integration every 15 min. Thermal noise from the SEFDs (VLBA: NRAO OSS table 5.1;
EVN: EVN status table II; system efficiency 0.7), dual polarization, 2-bit. Earth-Earth visibilities get an extra 1 %
of their amplitude as noise, a stand-in for non-closing errors (an assumed number). Coherent integration is
min(300 s, the time in which the LOVEX passive maser gives 1 rad): 300, 168, 80, 21 s at 8.4, 15, 22, 43 GHz.

**The lunar phase is not assumed known.** In every scan the phase of the lunar antenna (clock, position) is free, as
it is in practice where it is solved against the model: the likelihood keeps the lunar amplitudes and the phase
differences between Earth stations at the same time, nothing else. A lunar scan is used only if the antenna is
detected: SNR >= 7 with all Earth stations stacked (computed from the noise-free visibilities).

**Imager.** Regularized maximum likelihood on the lines of `labs/jets/jets.py` (image = theta^2, direct Fourier
transform, l1 + total squared variation, L-BFGS; `forward`, `regularizers`, `ncc`, `device` are imported from it,
read-only), 256 x 256 pixels of 5 uas x (8.4/nu). Earth-only first; Earth + Moon starts from that image and is then
restarted from a blurred copy of its best result (3, 6, 12, 6, 3 pixels): once always, and again while the reduced
chi-squared of the lunar data is above 1.1. The image with the lowest lunar chi-squared is kept (the truth plays no
part). Fidelity = normalized cross-correlation (NCC) with the truth, both convolved to 20 uas x (8.4/nu), about one
fringe spacing of the longest baseline, maximized over a shift. A lunar chi-squared well above 1 means the fit did not
converge and the image should not be believed; such cases are listed in `out/sweep_summary.json`.

**Double test.** An equal double (0.3 Jy in total, each component at the design's T_b) against the best single
elliptical Gaussian, on the same (u, v) points, noise and lunar-phase treatment. "Told apart" = expected (noise-free)
delta chi-squared >= 25. Reported: the smallest such separation, median and worst over six position angles.

**Campaigns.** One month = a sidereal month from 2028-03-01. One pass and one week are 1 and 7 days placed on the
passage: centered on the detected lunar scan with the shortest projected baseline and shifted to stay inside the
month. For a source near the lunar orbit plane that is when the Moon goes through the point opposite the source
(near side) or through the source (far side) and the projected baseline turns through all position angles within
a day or two. The first version of this study took the day and the week with the most detected lunar scans; for
3C 279 that week ended a day before the passage, and the conclusion drawn from it, that imaging needs a full month,
was wrong (see Imaging).

## Validation

**Geometry against LOVEX** (`python -I geom.py`). The paper gives two fringe detections on AO 0235+164 with Tianma,
Kunming and Nanshan, and the orbit as period ~24 h, periselene ~300 km, inclination ~118.2 deg. (It prints "aposelene
about 160,000 km"; a 24 h period with that periselene gives 15 727 km by Kepler's third law, so 16 000 km is meant.)

| epoch (UTC) | paper | source elevation Tm / Km / Ur | Moon-source angle | station to Moon center | reachable from the published orbit |
|---|---|---|---|---|---|
| 2024-10-18 13:30-13:50 | ~0.37 D | 45.7 / 29.5 / 18.4 deg | 2.5 deg | 0.89 / 0.82 / 0.78 D | 0.00-1.35 D |
| 2025-01-23 10:20-10:40 | ~5.5 D | 75.7 / 72.4 / 51.9 deg | 171.4 deg | 4.80 / 4.66 / 4.72 D | 4.36-5.92 D |

(D = 12 742 km.) The source is up at all three stations at both epochs, the Moon was 2.5 deg from the source in October
(a short projection, as the paper says it chose) and nearly opposite in January, and both published values lie inside
the range the published orbit allows. That is as far as it goes: the node and the mean anomaly of Queqiao-2 are not
published, so I scanned both, and I assumed the perilune is at the northern end of the orbit (apolune over the south,
argument of perilune 90 deg; with either end allowed the ranges are 0.00-2.25 and 3.70-5.92 D). The satellite sits up
to 17 465 km (1.37 D) from the Moon's center, so this checks the Earth-Moon-source-time geometry to +-1.4 D and does
not check the orbit propagation. 8.6 % (October) and 68.5 % (January) of the allowed orbit positions give the quoted
value on all three baselines. The third detection (Chang'e-6 near Sun-Earth L2, "about 12 D") cannot be reproduced:
its position is not given.

**Independent checks of the lunar part.** SPICE DE440s against astropy's built-in lunar theory over 100 days: 29 km
median, 43 km maximum of 384 000 km. Lunar pole to ecliptic pole 1.52-1.57 deg (Cassini: 1.54). Sub-Earth point:
longitude -6.4 to +7.9 deg, latitude +-6.8 deg (the optical librations).

**Sensitivity** (`python -I sim.py`). The noise formula reproduces table 3 of the LOVEX paper (5.01, 7.09, 10.02,
14.17 mJy against 5.0, 7.1, 10.1, 14.1) and the VLBA baseline sensitivity of the NRAO OSS (3.3 mJy); the SEFD formula
gives 50 852 Jy for LOVEX's 4.2 m, 89.3 K, 35 %. Table 3 is an estimate, not a measurement: what the paper reports
achieving is fringes on AO 0235+164 in 300 s of integration with 64 MHz at ~0.37 D and with 512 MHz at ~5.5 D. It
quotes no signal-to-noise ratio and no correlated flux density, and says of its own table that "such estimates are
usually excessively optimistic". So 512 MHz and 300 s, which this study assumes throughout, have been used in flight,
on a projected baseline 5.5 times shorter than the Earth-Moon distance; the noise level itself is unvalidated. This
study's convention (two polarizations, efficiency 0.7) gives a noise 1.74 times lower than the paper's (one
polarization, 1/eta = 1.7566) for the same SEFDs, bandwidth and time.

**Imager, Earth only, first.** The same truth 20 times larger (0.3-7 mas, which the VLBA does resolve), one VLBA pass,
1399 visibilities: chi-squared 0.81, flux 1.41 of 1.39 Jy, NCC 0.9999 at the nominal beam and 0.9985 at half of it.
The pixel-grid forward model agrees with the analytic visibilities to 1.4x10^-7 Jy.

## Independent check

A second pass over the study (`check.py`, results in `out/check_*.json`), made after the first version was written.
It changed two things in the code, the restarts of the imager and the placing of short campaigns, and through them
the conclusions on campaign length and on sources away from the orbit plane; everything below is from the re-made
runs. The superseded outputs of the first version are in `out/superseded/` and `wandb_superseded/`.

- **Geometry** (`check.py geometry`): Earth and Moon from astropy with jplephem on DE440s, lunar orientation from the
  IAU analytic series (constants as printed in `pck00011.tpc`), no SPICE and no line of `geom.py`. Projected
  baselines of 3C 279, BL Lac and 0454-234 on 2028-03-01 00:00, 03-10 12:00 and 03-20 06:00 UTC, geocenter to Moon
  center: 8.855, 15.314, 31.103; 25.238, 20.626, 29.846; 27.342, 28.066, 27.725 D; Mauna Kea to the site at 89.5 S:
  8.798, 15.262, 31.601; 25.016, 20.109, 30.356; 26.783, 27.658, 28.198 D. `geom.py` gives the same to 0.1 km. The
  zenith of the polar site agrees to 0.002 deg (analytic series against the DE440 orientation); astropy's built-in
  lunar theory is 15 km from DE440s. In the month of 655.7 h a site at 89.5 S on a smooth sphere has 0454-234
  (ecliptic latitude -45.7 deg) up for all of it at 44.0-45.0 deg; 3C 279 (+0.2 deg) for all of it at 0.8-1.8 deg and
  for no hour above 5 deg; 1334-127 for all of it at 3.6-4.7 deg; AO 0235+164, OJ 287, 3C 273 and BL Lac never.
- **LOVEX** (the paper read again in full): dates, stations, bandwidths, "~0.37" and "~5.5 Earth diameters", the
  orbit and tables 2-4 are as quoted here. My numbers for the two sessions: Moon 2.52 deg and 171.39 deg from
  AO 0235+164, stations to Moon center 0.89 / 0.82 / 0.78 D and 4.80 / 4.66 / 4.72 D, elevations 45.7 / 29.5 / 18.4
  and 75.7 / 72.4 / 51.9 deg; a 24 h orbit with a 300 km perilune reaches 17 464 km (1.37 D) from the center. All as
  in the table above, so the published baselines are reachable and the check stays as weak as stated: a search of
  JPL Horizons for "Queqiao" returns nothing, so the orbiter's position cannot be tested.
- **Sensitivity** (`check.py sens`, by hand): 12 m at 60 % is 67.86 m^2, 40 K gives 1628 Jy; with a 327 Jy VLBA
  dish, 512 MHz, 300 s, two polarizations and efficiency 0.7 the noise is 1.330 mJy, 7 sigma is 9.31 mJy, and the
  least brightness temperature at 384 400 km is 4.25x10^12 K; 10^12 K gives at most 2.188 mJy. Units and factors
  are right. What is assumed against what LOVEX reports is under Validation and under Sensitivity below.
- **Double test** (`check.py double`): my own fit of a single elliptical Gaussian, float64, L-BFGS to convergence
  from three starts, same rules. It returns the study's thresholds exactly: 4.9 uas in the median and 23 uas at the
  worst angle for 3C 279 from the near side, 200 uas (405 at the worst angle) for the Earth alone, 4.2 (5.6) uas
  for 0454-234 from the pole. By position angle the first is 9.9, 23.2, 5.6, 4.2, 4.2, 4.2 uas: the median hides a
  factor of five. Letting the amplitude scale of the lunar antenna float changes nothing (worst angle 31 uas). A
  different truth, an unequal double of 0.2 and 0.1 Jy, both 15 uas across: 6.5 uas (worst 31) against 150 uas
  (worst 305) for the Earth alone. With noise, at 40 deg where delta chi-squared is expected to be 61 for 12 uas,
  five seeds give 32, 61, 52, 52 and 58; a single component fitted to itself gives -21 to -1. So the threshold of 25
  is where a double is recognized about half the time, and it is never crossed by noise. The gain is real and of
  the stated size, for thermal noise and perfectly calibrated Earth phases.
- **Imaging** (`check.py imaging`): the default design (3C 279, near side, one month) with six new noise seeds gives
  NCC 0.56-0.57 for the Earth alone and 0.98, 0.98, 0.97, 0.97, 0.96, 0.92 with the Moon, all converged. (With the
  first version's single restart one seed in four stopped at 0.77 with a lunar chi-squared of 2.3; three more
  restarts took it to 0.97.) A different truth, an unequal double 80 uas apart with no extended emission, four
  seeds: 0.68-0.70 -> 1.00. The same double on 0454-234 from the pole, two seeds: 0.68-0.69 -> 0.72-0.75; the study
  truth there, a new seed: 0.56 -> 0.57. The difference is therefore far outside the scatter between seeds (0.01
  without the Moon, 0.02 with it, one seed at 0.92) for a source near the orbit plane, and small or zero for a ring.
- **Is the Earth-only image given a fair chance?** Same regularization weights, same Earth data and noise. Given
  the same three rounds as the lunar fit it scores 0.568 instead of 0.567 (study truth) and 0.75 instead of 0.68
  (double truth); with regularization ten times weaker or stronger 0.56-0.57 (0.67-0.69). The truth itself scores
  0.50 when smoothed to 150 uas and 0.62 at 100 uas, so the Earth-only image (0.56) is worth a resolution of about
  125 uas, a seventh of the 850 uas fringe spacing: it is already super-resolving hard. The noise is not the same
  in one respect: Earth baselines carry 1 % of non-closing error and lunar ones none. Giving the lunar baselines
  the same 1 % leaves the image at 0.97; a lunar amplitude scale wrong by 3 % or 10 % (not solved for) gives 0.99
  and 0.96, the latter with chi-squared 1.4.
- **Source changing during the month** (same design, static imaging): core flux drifting by +-10 % gives 0.97
  (chi-squared of the Earth data 1.7), by +-25 % 0.92 (5.2 and 3.5); the two compact components scintillating by
  5 % rms with a new value every two days 0.86 (Earth 3.1); the knot moving 1 uas/day 0.92 (lunar 2.5).

## Results

### Geometry (out/uv_coverage.png, out/geometry.json)

Month from 2028-03-01. "lat. orbit" is the angle to the Moon's orbital plane that month (the node regresses in
18.6 years, so it moves by up to +-5 deg for a given source). |B| is the geocenter - Moon-center projected baseline.
Gap = shortest lunar projection / longest Earth baseline. The last five columns are the fraction of the month the
element sees the source (in parentheses: highest elevation at the site).

| source | ecl. lat. | lat. orbit | \|B\| (D) | gap | pole 89.5 S | 84 S, 0 E | near side | far side | orbiter |
|---|---|---|---|---|---|---|---|---|---|
| BL Lac | +49.6 | +45.4 | 20.0-31.0 | x25 | 0 | 0 | 0.50 (39) | 0.50 | 1.00 |
| 3C 273 | +4.8 | +9.4 | 4.6-31.2 | x6 | 0 (-2.8) | 0.31 (2.7) | 0.50 (87) | 0.50 | 1.00 |
| 3C 279 | +0.2 | +5.1 | 2.5-31.4 | x3 | 1.00 (1.8) | 0.57 (7.3) | 0.50 (89) | 0.50 | 0.97 |
| M87 | +14.4 | +18.9 | 9.1-31.0 | x11 | 0 | 0 | 0.50 (77) | 0.50 | 1.00 |
| OJ 287 | +2.6 | +3.5 | 1.7-31.0 | x2 | 0 (-1.8) | 0.38 (3.7) | 0.50 (88) | 0.50 | 1.00 |
| 3C 84 | +22.3 | +17.8 | 9.1-31.9 | x11 | 0 | 0 | 0.50 (66) | 0.50 | 0.95 |
| 3C 454.3 | +21.3 | +17.3 | 8.4-30.8 | x11 | 0 | 0 | 0.50 (68) | 0.50 | 1.00 |
| AO 0235+164 | +1.1 | -3.9 | 2.0-31.8 | x2 | 0 (-2.1) | 0.36 (3.4) | 0.50 (87) | 0.50 | 0.97 |
| 1334-127 | -2.6 | +2.5 | 1.3-31.6 | x2 | 1.00 (4.7) | 0.74 (10.2) | 0.50 (86) | 0.50 | 0.96 |
| 3C 120 | -16.4 | -20.5 | 10.5-31.8 | x13 | 1.00 (15.7) | 1.00 (21.2) | 0.50 (75) | 0.50 | 1.00 |
| 0454-234 | -45.7 | -49.6 | 22.8-31.8 | x28 | 1.00 (45.0) | 1.00 (50.5) | 0.50 (46) | 0.50 | 0.99 |
| 0537-441 | -67.3 | -70.3 | 27.3-31.7 | x33 | 1.00 (66.9) | 1.00 (72.4) | 0.50 (24) | 0.50 | 0.98 |
| 0637-752 | -80.8 | -76.7 | 28.0-31.9 | x34 | 1.00 (82.4) | 1.00 (87.9) | 0.50 (8) | 0.50 | 0.98 |

- The track is an ellipse with semi-major axis the Earth-Moon distance and semi-minor axis distance x sin(lat. orbit).
  Near the lunar orbit plane the projected baseline goes through every length; at high latitude it stays long.
- Fringe spacing at the longest projection: 18.1-18.7 uas at 8.4 GHz, 9.9-10.3 at 15, 6.8-7.1 at 22, 3.5-3.7 at
  43 GHz; it scales inversely with the projection (3C 279 at its shortest, 2.5 D: 230 uas at 8.4 GHz).
- Joint visibility with an Earth array cuts these fractions: with the VLBA (one station above 10 deg) the near side
  has 0.28-0.42 of the month, the orbiter 0.54-0.83, the pole 0.56-0.71 for its southern sources; 0637-752 is never
  seen by the VLBA, and the southern stations (Parkes, Hobart, Tidbinbilla, HartRAO, Warkworth, Katherine,
  Yarragadee) cover the polar sources 0.82-1.00 of the month.
- **Topography is ignored, and at the pole that is the whole question for ecliptic sources.** On a smooth sphere the
  pole "sees" 3C 279 all month at 0.8-1.8 deg elevation and 1334-127 at 3.6-4.7 deg. A 5 deg horizon mask removes both
  (sweep: with the mask the source never rises). Real polar terrain has relief of kilometers; whether a rim site has a clear
  horizon toward the ecliptic at a given azimuth needs a terrain model, which this study does not have. A dish
  pointed at 1-5 deg elevation also looks at warm regolith (LOVEX takes 235 K for the Moon at X band).
- A site at 84 S on the near-side meridian (the edge of the zone in which NASA placed its Artemis III candidate
  regions, all within 6 deg of the pole) sees the ecliptic sources for 0.31-0.74 of the month at 3-10 deg elevation.
- **The polar columns are for 2028.** The lunar equator is tilted 1.5 deg to the ecliptic and its pole precesses with
  the node in 18.6 years, so the elevation of a near-ecliptic source at the pole swings by +-1.5 deg. On 1 March of
  each year 2028-2046, at the exact pole on a smooth sphere (`check.py geometry`): 3C 279 goes from +1.3 deg (2028)
  through 0 (2033) to -1.7 deg (2038-2039) and is above the horizon in 9 of the 19 years; 1334-127 stays up
  (+1.1 to +4.2 deg); AO 0235+164 is below the horizon in 2028 (-2.6 deg) and up to +0.4 deg above it in 2035-2037;
  OJ 287 (-1.1 to -4.1 deg) and 3C 273 (-3.3 to -6.3 deg) never rise. Height works the other way: a dish standing
  1 km (5 km) above the surrounding surface sees 1.9 deg (4.3 deg) below the smooth-sphere horizon, which is the size
  of these margins. Neither changes the conclusion (nothing near the ecliptic is ever more than a few degrees up at
  the pole), but "never rises" and "seen all month" are statements about a smooth sphere in 2028.

### Sensitivity and physical limits (out/physics.json)

- Minimum brightness temperature for a visibility V on a baseline B: T = (pi e / 2k) B^2 V = 3.09 (B/km)^2 (V/mJy) K,
  independent of wavelength (derived here and re-derived in `check.py sens`; Lobanov 2015 treats such limits, only
  its abstract was read). So 10^12 K gives at most 2.19 mJy at 384 400 km, 11.1 mJy at 171 000 km, 65.8 mJy at 5.5 D.
- 7 sigma, 300 s, 512 MHz, at the full Earth-Moon distance:

| lunar antenna | SEFD (Jy) | with one VLBA dish | with Effelsberg | with 10 VLBA dishes stacked |
|---|---|---|---|---|
| LOVEX: 4.2 m, 89 K, 35 % | 50 852 | 52 mJy, 2.4x10^13 K | 12.9 mJy, 5.9x10^12 K | 16.5 mJy, 7.5x10^12 K |
| 12 m, 40 K, 60 % | 1 628 | 9.3 mJy, 4.3x10^12 K | 2.3 mJy, 1.05x10^12 K | 2.9 mJy, 1.35x10^12 K |
| 25 m, 40 K, 60 % | 375 | 4.5 mJy, 2.0x10^12 K | 1.1 mJy, 5.0x10^11 K | 1.4 mJy, 6.5x10^11 K |

  These are floors, reached by a component of the ideal size (about half a fringe spacing, a few mJy). A core of
  0.26 Jy must exceed 1.6x10^13, 9.8x10^12 and 8.4x10^12 K (three rows, stacked VLBA) to be seen at the full distance,
  and 4.4x10^11, 2.7x10^11, 2.3x10^11 K at 5 D. With LOVEX's own convention (single polarization, 1/eta = 1.7566)
  LOVEX-Tianma needs 1.6x10^13 K at the full distance, 5.3x10^11 K at 5.5 D and 6.8x10^9 K at 0.37 D (64 MHz): its two
  published detections are on the easy side by construction.
- RadioAstron: 3C 273 on baselines up to 171 000 km, structure down to 26 uas, T_b > 10^13 K (Kovalev et al. 2016); at
  18 cm that figure is mostly refractive substructure of interstellar scattering, at 6.2 cm it is "appreciably"
  affected, at 1.35 cm it is not (Johnson et al. 2016). BL Lac at 22 GHz: fringes to 7.9 D, intrinsic T_b > 3x10^12 K
  (Gomez et al. 2016). Two-thirds of a complete sample of strong AGN were detected on ground-space baselines (Kovalev
  et al. 2020). The Earth-Moon distance is 2.2 times the 3C 273 baseline, so the same 10^13 K gives 22 mJy instead of
  111 mJy. The inverse-Compton limit is 10^11.5 K; everything above is Doppler boosting or not understood.
- What can exist at tens of microarcseconds at centimeter wavelengths: only emission at >= 10^12 K in the observer's
  frame, that is Doppler-boosted synchrotron cores of blazars, and refractive scattering substructure, which mimics
  them and grows as lambda^2. Scattering is not simulated here, and at 8.4 GHz it should have been. Johnson et al.
  (2016) take the NE2001 prediction for the line of sight to 3C 273, which they call typical of extragalactic
  sources away from the Galactic plane: 0.75 mas at 1 GHz, scaling as lambda^2 to lambda^2.2. That is a scattering
  disk of 7-11 uas at 8.4 GHz and a phase coherence length of 260 000-400 000 km, the Earth-Moon distance itself
  (`check.py sens`). The ensemble-average visibility of a point source at 384 400 km is then multiplied by 0.34-0.62
  at 8.4 GHz, 0.72-0.87 at 15 GHz, 0.86-0.93 at 22 GHz and 0.96-0.98 at 43 GHz, before any refractive substructure.
  The correlated-flux ceilings above are that much lower at 8.4 GHz, the 15 uas core of the truth model is blurred
  to 16-18 uas, and the separations of 4-7 uas quoted for the double test are inside the scattering disk. This is a
  model prediction for one line of sight, not a measurement; it argues for 22 GHz, where the clock is the problem.
- **The brightness temperature that makes the Moon useful also lets the source change within the month.** With the
  10^11.5 K limit, 2x10^13 K observed needs a Doppler factor delta/(1+z) of 63 (20 if the intrinsic limit is taken
  as 10^12 K); Kovalev et al. (2016) note that even their 10^13 K asks for much more boosting than the jet's
  apparent motions give. A 15 uas core at redshift 0.5 (an example value) is 0.094 pc or 112 light-days across and
  may then vary in 1.8 days (5.6 days), where the 47 uas core of the 2x10^12 K model needs 56 (178) days.
  Independently, interstellar scintillation modulates exactly this kind of component: in the MASIV survey at 5 GHz
  over half of 443 compact flat-spectrum sources varied by 2-10 % rms on timescales over 2 days, attributed to
  components of 10-50 uas (Lovell et al. 2008). The lunar baselines measure amplitudes, so both act directly on the
  data; see the variability runs under Independent check.
- **A black-hole shadow at 8 GHz is not on the table**: the emission near a horizon is optically thick at 8 GHz and
  orders of magnitude below 10^12 K, and Sgr A* is scatter-broadened to 17.5 mas at 8.4 GHz (1.38 mas x lambda_cm^2,
  Johnson et al. 2018), a thousand fringe spacings.
- Data volume: 2 x bandwidth x 2 bit x 2 polarizations = 0.51, 4.1, 16.4 Gbit/s at 64, 512, 2048 MHz, that is 0.23,
  1.84, 7.37 TB per hour of recording. LOVEX itself samples at most 2048 Msps and stores at 2048 Mbit/s (its table 2),
  half of the 4.1 Gbit/s this study assumes at 512 MHz: at 2 bits it can record one polarization of 512 MHz, not two.
  Its 4 Tbit store holds 33 min at its own top rate (16 min at 4.1 Gbit/s); its 500 Mbit/s downlink needs 4.1 h per
  recorded hour at 2.05 Gbit/s and 8.2 h at 4.1 Gbit/s. A month on 0454-234 from the pole in this study's mode
  (1693 scans of 300 s = 141 h) is 260 TB, 48 days of that downlink. The downlink, not the dish, sizes the mission.
- Clock: the LOVEX passive maser (8x10^-14 at 100 s, 3.6x10^-14 at 500 s, i.e. white frequency noise 8x10^-13 /
  sqrt(tau)) gives 1 rad after 558, 168, 80, 21 s at 8.4, 15, 22, 43 GHz. For 300 s one needs sigma_y(300 s) <
  6.3x10^-14, 3.5x10^-14, 2.4x10^-14, 1.2x10^-14. No atmosphere on the lunar end.
- Position: on Mauna Kea - lunar pole the delay rate reaches 5.0 us/s and the fringe rate 42 kHz at 8.4 GHz; (u, v)
  moves at up to 1.5 km/s. One meter along the line of sight is 3.3 ns. For a surface site the only unknown is a
  constant vector in the lunar frame, and it enters the rate through the lunar rotation (2.66x10^-6 rad/s): 7 m of
  site error gives 1 rad in 300 s at 8.4 GHz (2.7 m at 22 GHz, 1.4 m at 43 GHz). So a few meters a priori are enough
  to correlate without a search, and the fringes then refine it. An orbiter has no such luxury (the LOVEX correlator
  searches +-10 ms of delay). How well the lunar ephemeris and orientation themselves predict the site is not
  examined here.

### Imaging (out/triptych_*.png, out/moon_month.mp4)

VLBA + a 12 m / 40 K dish, 8.4 GHz, 512 MHz, core at 2x10^13 K. NCC at 20 uas; double = smallest separation told from
a single component (median over position angle, worst angle in parentheses); Earth only is 317, 267, 200 uas.

| case | campaign | lunar scans, \|B\| | NCC Earth -> + Moon | + Moon, knot moving 1 uas/day | double (uas) |
|---|---|---|---|---|---|
| 3C 279, near side | one pass, day 25.6-26.6 | 65, 2.6-4.8 D | 0.56 -> 0.78 | 0.71 | 48 (55) |
| | one week, day 20.3-27.3 | 458, 2.6-30 D | 0.55 -> 0.93 | 0.95, chi2 1.0 | 6.5 (31) |
| | one month | 893, 2.6-32 D | 0.56 -> 0.97 | 0.92, chi2 2.5 | 4.9 (23) |
| 0454-234, pole | one pass, day 3.5-4.5 | 62, 22.3-22.6 D | 0.57 -> 0.56 | 0.56 | 17 (31) |
| | one week, day 0.5-7.5 | 428, 22-26 D | 0.58 -> 0.59 | 0.57 | 5.6 (7.4) |
| | one month | 1693, 22-32 D | 0.57 -> 0.57 | 0.55, chi2 1.1 | 4.2 (5.6) |

- **What an image of a near-plane source needs is the passage, not the month.** On the day of the passage the
  projected baseline of 3C 279 is 2.6-7 D long and turns through 180 deg of position angle; one day there gives
  0.78 (two crossed fans with the core where they meet, not yet a picture: see the figure), the week ending with it
  0.93, the month 0.97. Campaigns ending at the end of the month (`check.py campaign`,
  two noise seeds): the last 2 days 0.88 and 0.91; 3 days 0.74 (stopped at chi-squared 1.19) and 0.92; 4 days 0.96
  and 0.95; 5 days 0.96 and 0.96; 7 days 0.93 and 0.95; 10 days 0.95 and 0.95. Four or five days are as good as the
  month. Away from the passage a pass is a fan beam, because the Earth-Moon direction turns only 13 deg a day: one
  day centered on the passage 0.77 and 0.78 (position angles over 180 deg, |B| 2.6-4.8 D); a day earlier 0.71 and
  0.74 (29 deg, 3.4-9.3 D); two days earlier 0.61 and 0.61 (7 deg, 9-15 D); four days earlier 0.56 and 0.59 (2 deg,
  21-25 D), which is the Earth alone.
  The first version of this study placed its pass and its week by the number of detected scans (days 0-1, |B|
  9-13 D: 0.59; days 19-26, which stop a day short of the passage: 0.63) and concluded that a month is needed.
- The price of a pass at the passage is model-fitting resolution: the double test gives 48 uas there (20 uas in the
  median and 97 at the worst angle for the pass at 9-13 D), because only short projections are sampled.
- The film (a month from 2028-03-01, an arbitrary start) shows the same thing: NCC stays at 0.52-0.67 for 24 days,
  is 0.76 and 0.66 on days 25 and 26, and 0.97 on day 27, when the passage is complete. On days 6-19 the near side
  does not see the source and the lunar data do not change, yet NCC moves between 0.52 and 0.67 as Earth data are
  added: that is the scatter of a reconstruction that is not unique, at a lunar chi-squared of 0.87-1.07 throughout.
- With a ring only (0454-234), the lunar data are fitted (chi-squared 0.9) and the image is no better: the
  reconstruction is not unique. The information is there for a model fit (double: 4.2 uas, nearly isotropic).
- Source evolution: 1 uas/day is 0.37 mas/yr, an assumed but ordinary speed for a blazar knot. Over the week it is
  7 uas and costs nothing (0.95, lunar chi-squared 1.0); over the month it is 27 uas, 1.5 fringe spacings, and the
  static image shows it (0.92, chi-squared 2.5). So the remedy for a moving source is the short campaign on the
  passage, at the cost of the longest projections on one side. Flux changes act within days and are not cured by
  it: see the variability runs under Independent check (they were made for the month).
- A LOVEX-class 4.2 m dish in a Queqiao-2-like orbit with the VLBA, one month on 3C 279: lunar antenna detected in 87 %
  of scans (2x10^13 K) or 20 % (2x10^12 K), NCC 0.56 -> 0.97 and 0.75 -> 0.99. With the noise of LOVEX's own
  convention (1.74 times higher on the lunar baselines) detection falls to 73 % and 16 % and the images stay at 0.97
  and 0.99 (`check.py imaging`). This assumes two polarizations of 512 MHz at 2 bits, twice what LOVEX's recorder
  takes, perfect calibration, and 1519 scans of 300 s (127 h, 0.93 Pbit at LOVEX's own 2.05 Gbit/s, 233 fills of
  its 4 Tbit store and 22 days of its downlink). In this idealized simulation the dish and receiver that exist
  could image a near-ecliptic blazar, as the LOVEX paper argues for AO 0235+164; the data path that exists could not.

### The sweep (out/sweep_*.png, out/sweep.jsonl, out/sweep_summary.json)

215 designs, each an offline wandb run under `wandb/`: a factorial of 192 (site: pole, near side, far side, orbiter;
source: 3C 279, 1334-127, 0454-234, BL Lac; dish: 4.2 m/89 K, 12 m/40 K, 25 m/40 K; campaign: one pass, one month;
core T_b: 2x10^12, 2x10^13 K; all at 8.4 GHz, 512 MHz, VLBA) and 23 single changes around near side / 3C 279 / 12 m /
one month / 2x10^13 K.

Range of the level means in the factorial (larger = the choice matters more):

| variable | lunar scans detected | smallest double (dex) | gain in NCC |
|---|---|---|---|
| core T_b (2x10^12 / 2x10^13 K) | 0.76 (0.13 / 0.88) | 0.76 (84 / 15 uas) | 0.08 (0.09 / 0.17) |
| source (3C 279, 1334-127, 0454-234, BL Lac) | 0.24 | 0.45 (22, 22, 50, 61 uas) | 0.26 (0.26, 0.22, 0.00, 0.02) |
| campaign (pass on the passage / month) | 0 | 0.55 (66 / 19 uas) | 0.04 (0.11 / 0.15) |
| lunar dish (4.2 / 12 / 25 m) | 0.11 (0.44 / 0.54 / 0.54) | 0.20 (46 / 32 / 29 uas) | 0.00 |
| site (pole / near / far / orbiter) | 0.13 | 0.20 (47 / 32 / 34 / 30 uas) | 0.02 |

The pole's deficit is BL Lac, which it never sees. The means hide two things that the month-long, 2x10^13 K designs
show one by one (NCC Earth only -> with the Moon, the three dishes):

| source | pole | near side | far side | orbiter |
|---|---|---|---|---|
| 3C 279 (+5.1 deg from the orbit plane) | 0.56 -> 0.96-0.97 | 0.96-0.97 | 0.92-0.93 | 0.97-0.98 |
| 1334-127 (+2.5 deg) | 0.56 -> 0.93-0.96 | 0.89-0.95 | 0.75-0.83 | 0.96-0.97 |
| 0454-234 (-49.6 deg) | 0.57 -> 0.57-0.60 | 0.57-0.58 | 0.61-0.62 | 0.56-0.57 |
| BL Lac (+45.4 deg) | not seen | 0.60 -> 0.59-0.65 | 0.71-0.72 | 0.74-0.78 |

The same for one day on the passage: 3C 279 0.78-0.80, 0.78-0.81, 0.85-0.86, 0.77-0.82; 1334-127 0.84-0.87,
0.85-0.88, 0.71-0.75, 0.76-0.77; 0454-234 0.54-0.58 and BL Lac 0.60-0.67 everywhere (Earth only 0.55-0.62). A single
well-placed day does most of what a month does for a near-plane source, which is why the campaign matters so little
for the image (0.04 in the table) and so much for the double test (66 against 19 uas).

First, the elements are not interchangeable for imaging: the near side and the far side observe opposite halves of
the month, which trace the same ellipse but not the same data, and they differ by 0.1-0.2 for 1334-127 (0.89-0.95
against 0.75-0.83); the orbiter, which sees nearly the whole month, is the best or equal best wherever anything is
gained. Second, ring-only coverage is not always worthless: BL Lac gains 0.11-0.18 from the far side or from orbit
and at most 0.05 from the near side, 0454-234 gains at most 0.05 from anywhere. That spread, with one noise seed
per design, is the uncertainty of any statement here about imaging far from the orbit plane.

Convergence: after the restarts 16 of the 215 designs end with a lunar chi-squared above 1.2 (`not_converged` in
`out/sweep_summary.json`). Twelve are one-day passes on the passage, ten of them with the 25 m dish, at 1.2-2.2:
under-fitted at very high signal-to-noise on short projections, with NCC like their neighbors. Four are month-long:
1334-127 with a core at 2x10^12 K from orbit with the 12 and 25 m dishes (chi-squared 5.2 and 14.6, NCC 0.76 ->
0.57-0.59, worse than without the Moon; with the 4.2 m dish 0.76 -> 0.69 at 1.2) and from the near side with 25 m
(1.9), and 3C 84 below (1.5). The orbiter cases are failures of the optimizer, not results; more restarts did not
cure them, and neither did a float32-safe rewriting of the lunar term (tried, no change, not kept). (With the
single restart of the first version of this study 23 designs were above 1.2, including every source 17-20 deg off
the plane.)

One change at a time (default: detected 1.00, double 200 -> 4.9 uas, NCC 0.56 -> 0.97):

- one week on the passage instead of a month: double 6.5 uas, NCC 0.93; one day: 48 uas, 0.78.
- 15 / 22 / 43 GHz: detected 0.99 / 0.96 / 0.82 (coherence 168 / 80 / 21 s), double 3.6 / 2.5 / 1.7 uas, NCC 0.97 /
  0.98 / 0.96 at the scaled resolution. A clock ten times better restores 300 s and detection 1.00 / 0.99 at 22 /
  43 GHz (the Earth's troposphere, which would then limit, is not modeled).
- 64 MHz: detected 0.96, double 6.5 uas. 2048 MHz: no change. System temperature 90 K: double 6.5 uas.
- EVN, EVN + VLBA instead of VLBA: Earth-only double 172, 129 uas and NCC 0.63, 0.67; with the Moon 4.9 uas and 0.97,
  0.97. A better Earth array narrows the Moon's margin a little; it does not replace it.
- 84 S site: as the default (NCC 0.96; 1334-127: 0.92). Pole with a 5 deg horizon mask: 3C 279 and 1334-127 lost.
- other sources from the near side, by angle from the lunar orbit plane and shortest projection (Earth only
  0.57-0.61): OJ 287 (3.5 deg, 1.7 D) 0.97; AO 0235+164 (3.9 deg, 2.0 D) 0.98; 3C 273 (9.4 deg, 4.6 D) 0.93;
  3C 454.3 (17.3 deg, 8.4 D) 0.80; 3C 84 (17.8 deg, 9.1 D) 0.84, not converged; M87 (18.9 deg, 9.1 D) 0.64;
  3C 120 (20.5 deg, 10.5 D) 0.55. Up to 9 deg the image is recovered, at 17-19 deg partly and unreliably, at 20 deg
  not; nothing was tried between 9 and 17 deg. The double is 4.9 uas for all of them.

### Compute

215 designs took 1948 s of wall time and 1852 GPU-seconds on MPS (M4 Max): 8.6 GPU-s per design (2.6 s for a pass,
13.5 s for a month, 9.8 s for the one week-long design; the slowest design, with all five restarts, 55 s), with the
Earth-only parts shared between designs in one process. The grid of `sweep.yaml` (5 sites x 11 sources x 3 dishes x
2 system temperatures x 4 frequencies x 3 bandwidths x 3 campaigns x 3 arrays x 2 T_b x 2 clocks) is 142 560
designs: about **340 GPU-hours** at the measured throughput. The sweep was run three times while the study was
corrected (1821, 1866 and 1852 GPU-seconds) and the same rule gave 420, 356 and 342 GPU-hours, mostly because the
single week-long design took 15.9, 10.7 and 9.8 s: the extrapolation is no better than that. Run as independent
processes on a cluster nothing is shared and a design then cost 9-39 s in the first version (a month with EVN +
VLBA: 39 s; not measured again), so 650 GPU-hours of this GPU is the safer figure, less the 20 % or so of
combinations that return at once because the site never sees the source. Nothing was run on any other GPU. Geometry
is free (a month for 13 sources and 5 elements in 3 s of CPU); the cost is L-BFGS on 10^3-10^5 visibilities and
65 536 pixels.

## What a mission designer could act on

1. Decide first whether the instrument is an imager or a brightness-temperature and model-fitting instrument. At the
   pole it can only be the second, for sources at southern ecliptic latitude, with a southern Earth array.
2. If imaging is wanted: a site or an orbit that sees the ecliptic well above its horizon (not the pole), targets
   within about 10 deg of the lunar orbit plane in the years of observation (shortest projection below about 5 D),
   and campaigns of a few days on the passage: once a month per source from a near-side or far-side site, twice
   from orbit. A month is not needed, and a short campaign is also the answer to a source that moves. It is not an
   answer to a source whose compact flux changes from day to day: that needs amplitudes modeled in time, which was
   not tried.
3. Size the dish for the brightness temperatures one believes in. 4.2 m reaches 7.5x10^12 K at the full distance with
   the whole VLBA, 12 m reaches 1.35x10^12 K, 25 m only 6.5x10^11 K: 12 m is the knee.
4. Record 512 MHz, not more, and spend the mass on the downlink: 1.84 TB per recorded hour.
5. A LOVEX-class maser is enough at 8.4 GHz, marginal at 15 GHz, limiting at 22 and 43 GHz. But 8.4 GHz is where
   interstellar scattering is predicted to reach the Earth-Moon baseline; the frequency choice is between the clock
   and the scattering, and this study has simulated only the clock.
6. Know the site to a few meters before the first fringe search; a surface site then needs no orbit determination.
7. Before any of this, a terrain horizon mask for the candidate sites: it decides whether a polar dish has an
   ecliptic sky at all.

## Limits and doubts

- **Noise model.** Thermal noise plus 1 % on Earth baselines. No station gains, no troposphere, known source position.
  The Earth-only array therefore super-resolves about sevenfold (an image worth 125 uas, a 200 uas double, with an
  850 uas fringe), and the lunar "4-5 uas" is a quarter of a fringe spacing at SNR above 100. Both would be worse in
  practice; I do not know which by more. The noise level on the lunar baselines is validated against LOVEX's
  estimates only, which that paper itself calls optimistic.
- **The answer hinges on T_b**, which nobody has measured at 8-43 GHz on 300 000 km baselines. 2x10^13 K is the top
  of what RadioAstron reported; it needs more Doppler boosting than jets are usually credited with, it lets the
  core vary within days, and scattering substructure can fake it at the long wavelengths.
- **Scattering** is not simulated. The prediction quoted (visibility at the full distance multiplied by 0.34-0.62 at
  8.4 GHz) is for one line of sight from one model, and says nothing about refractive noise.
- **Detection** is computed from the noise-free visibilities with all Earth stations stacked, at known delay and rate.
  For an orbiter the search raises the threshold.
- **The double test** is against one alternative (a single elliptical Gaussian) and is defined on expected, not
  realized, chi-squared; the check with noise covered one case.
- **The imager.** The lunar term is not convex. With restarts 199 of 215 designs end at a lunar chi-squared below
  1.2; the others are described above, and three of them are outright failures. Where the coverage does not
  determine the image (a ring, or days away from the passage) the result moves by +-0.07 with nothing but more Earth
  data, and by up to 0.18 between lunar elements, at a good chi-squared; one noise seed per design in the sweep;
  regularization weights fixed after the Earth-only check and not tuned. MPS and CPU give slightly different images,
  and two MPS runs of the same design differ by up to 0.02.
- **Short campaigns** of 2-10 days were tried for 3C 279 from the near side only, two noise seeds, and those windows
  end at the end of the simulated month, a day after the passage, rather than being centered on it. The three-day
  case stopped at 0.74 for one seed. Their success leans on the same super-resolution as everything else here: one
  day on the passage has no projection longer than 4.8 D (a fringe of 110 uas) and is scored at 20 uas.
- **Variability** was tried in four forms on one design (a knot moving, a flux drift, a stand-in for scintillation
  with an assumed 5 % and two days, a wrong lunar amplitude scale), all with static imaging of a month. Nothing
  time-dependent was attempted, and flux changes were not tried on the short campaigns.
- **Bandwidth.** One (u, v) point per scan at the band center. 512 MHz is 6 % of 8.4 GHz: a visibility averaged over
  the band is washed out beyond about 300 uas from the phase center at the longest projections, so real data would
  have to be imaged channel by channel; 2048 MHz more so.
- **Geometry.** Smooth sphere, no terrain. No Sun avoidance, no thermal or power constraints through the lunar night,
  no pointing limits for the orbiter (Queqiao-2's antenna is body-fixed), two-body orbit. UT1-UTC and polar motion
  are zero for 2028 (under 0.5 km). Earth elevations are geocentric (0.2 deg). SEFDs are zenith values. The pole's
  system temperature is taken independent of elevation. Polar visibility is for 2028.
- **Validation** of the orbiter against LOVEX is weak for the reason given above.
- **Frequency** acts only through sensitivity and coherence because the truth scales with wavelength.
- **Compute extrapolation** rests on 215 heterogeneous designs on one machine; three runs of the sweep gave 420, 356
  and 342 GPU-hours.
- Of the RadioAstron papers, Lobanov (2015), Lovell et al. (2008) and Johnson et al. (2018) the abstracts only were
  read; Johnson et al. (2016) sections 2 and 4. ICRF3 and ITRF2020 were read from the copies in
  `crates/doppio-station/data/` (the ICRF3 table could not be fetched from the IERS site or from Paris Observatory).

## Outputs

- `out/uv_coverage.png`: (u, v) tracks of the 13 sources over a month, by lunar element.
- `out/triptych_3C279_nearside.png`, `out/triptych_0454-234_pole.png`: truth / Earth only / Earth + Moon (/ moving knot).
- `out/sweep_main_effects.png`, `out/sweep_importance.png`, `out/sweep_site_source.png`, `out/sweep_one_at_a_time.png`.
- `out/moon_month.mp4`: 3C 279, the lunar track building up over 27 days beside the reconstruction (12 s; each
  frame carries its NCC and lunar chi-squared).
- `out/geometry.json`, `out/physics.json`, `out/triptych.json`, `out/film.json`, `out/sweep.jsonl`,
  `out/sweep_summary.json`, `out/sweep_timing.json`; `wandb/`: 215 offline runs. Nothing was uploaded anywhere.
- `out/check_geometry.json`, `out/check_sens.json`, `out/check_imaging.json`, `out/check_campaign.json`,
  `out/check_double.json`: the independent check.
- `out/superseded/`, `wandb_superseded/`: the first version's outputs (one restart, campaigns placed by scan count)
  and the offline runs of the two earlier sweeps. Kept for comparison, not used.

## Running it

```
uv venv .venv && uv pip install --python .venv/bin/python torch numpy astropy matplotlib wandb spiceypy jplephem
# kernels into data/kernels/ from https://naif.jpl.nasa.gov/pub/naif/generic_kernels/ :
#   pck/moon_pa_de440_200625.bpc  pck/pck00011.tpc  pck/gm_de440.tpc  fk/satellites/moon_de440_250416.tf
# (de440s.bsp and naif0012.tls are read from ../../data/kernels/)
.venv/bin/python -I geom.py          # self-check and the LOVEX validation
.venv/bin/python -I sim.py           # sensitivity, forward model and Earth-only imager checks
.venv/bin/python -I run.py all       # everything, about 45 min
for c in geometry sens imaging campaign double; do .venv/bin/python -I check.py $c; done   # the check, about 20 min
```

## Sources

- Hong et al. 2025, "Lunar Orbital VLBI Experiment: motivation, scientific purposes and status", arXiv:2507.16317,
  https://arxiv.org/abs/2507.16317 (read in full: orbit, tables 2-4, section 6, Fig. 17).
- NAIF generic kernels, https://naif.jpl.nasa.gov/pub/naif/generic_kernels/ (lunar orientation, frame kernel, constants).
- ITRF2020-u2024 VLBI station positions; ICRF3 S/X (Charlot et al. 2020, A&A 644, A159).
- EVN status table, 29 April 2024, https://www.evlbi.org/sites/default/files/shared/EVNstatus.txt (SEFDs).
- NRAO VLBA Observational Status Summary 2027A, https://science.nrao.edu/facilities/vlba/docs/manuals/oss/bands-perf
  and https://science.nrao.edu/facilities/vlba/docs/manuals/oss/bsln-sens (SEFDs, noise formula, efficiencies).
- Kovalev et al. 2016, 3C 273 with RadioAstron, https://arxiv.org/abs/1601.05806 (abstract).
- Johnson et al. 2016, refractive substructure in 3C 273, https://arxiv.org/abs/1601.05810 (abstract).
- Gomez et al. 2016, BL Lac with RadioAstron at 22 GHz, https://arxiv.org/abs/1512.04690 (abstract).
- Kovalev et al. 2020, RadioAstron AGN survey detection statistics, https://arxiv.org/abs/1909.00785 (abstract).
- Lobanov 2015, brightness temperature from visibilities, https://arxiv.org/abs/1412.2121 (abstract).
- Johnson et al. 2016, as above, sections 2 and 4 from https://ar5iv.labs.arxiv.org/html/1601.05810 (scattering size
  of 3C 273 from NE2001, the relation between scattered size and phase coherence length).
- Lovell et al. 2008, MASIV survey II, https://arxiv.org/abs/0808.1140 (abstract: scintillation of compact sources).
- NAIF `pck00011.tpc` (IAU lunar rotation series, used by `check.py`), same NAIF address as above.
- Johnson et al. 2018, scattering of Sgr A*, https://arxiv.org/abs/1808.08966 (abstract).
- NASA, Artemis III candidate landing regions ("within six degrees of latitude of the lunar South Pole"),
  https://www.nasa.gov/news-release/nasa-identifies-candidate-regions-for-landing-next-americans-on-moon/
