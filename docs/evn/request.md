# Draft request for a JUICE verification sample

Unsent. The [EC094C station reports](https://archive.jive.nl/scripts/getfeed.php?exp=EC094C_240604) identify a JUICE detection. Start by checking whether a simultaneous recording and reference products survive.

**Subject**

Small EC094C JUICE recording and SFXC reference for correlator testing

Hello,

We are testing a VLBI correlator against an independent reference. Could you share a short, simultaneous segment from **EC094C on 4 June 2024** for three stations with good data, plus matching segments from the nearest phase calibrator? A 10–30 second interval per scan with a few seconds of padding would help us compare the carrier, baseline phases and closure. If available, a longer scan would also help with fringe rates.

Could you include the following items, or point us to the authorised location for each?

- Raw station recordings with UTC bounds, scan IDs, station and antenna identifiers, file checksums and a download link. Please identify the spacecraft link mode, uplink station if applicable, carrier reference, frequency ramps and any Doppler compensation.
- Final VEX and `.vix`, station logs, clock offsets and rates with reference epochs, units and signs, and details of clock jumps or sampler offsets.
- Recording modes for each antenna, including format, sample rate, bit depth, real or complex sampling, frame and thread map, channel ordering, RF and LO frequencies, bandwidths, sidebands, IF settings and polarisations.
- Matching SFXC `.ctrl`, `.cor` and clean station delay tables for both sources. Please identify the software version, orbit and Earth orientation inputs, time scales, phase and delay conventions, and any applied clock or fringe corrections.
- Station spectra or Fdets with their time and frequency references, plus known dropouts, receiver changes and any reference fringe results.
- Permission for local validation, and separate guidance on publishing derived measurements or redistributing a small test fixture, including any required citation or embargo.

If C is unavailable, **EC094D on 5 March 2025** would also help. Please select a stable interval away from [the reported Effelsberg IF change](https://archive.jive.nl/scripts/getfeed.php?exp=EC094D_250305), confirm the recorded polarisation and identify the participating antennas. Noto reported missing that session.

Thank you.
